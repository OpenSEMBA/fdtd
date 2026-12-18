#include "semba/report/logger.hpp"

#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"

#ifdef CompileWithMPI
#include "semba/interop/mpi_comm.hpp"
#endif

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>

namespace semba::report {

namespace {

constexpr std::string_view LEVEL_NAMES[] = {"INFO", "WARN", "ERROR", "FATAL"};
constexpr std::string_view SEPARATOR = "__________________________________________";

std::string_view trim_left(std::string_view text)
{
    const auto first = text.find_first_not_of(' ');
    return first == std::string_view::npos ? std::string_view{} : text.substr(first);
}

std::string_view trim_right(std::string_view text)
{
    const auto last = text.find_last_not_of(' ');
    return last == std::string_view::npos ? std::string_view{} : text.substr(0, last + 1);
}

std::string_view trim(std::string_view text)
{
    return trim_right(trim_left(text));
}

std::string_view level_name(Level level)
{
    const int index = static_cast<int>(level) - 1;
    if (index < 0 || index > 3) {
        return "UNKNOWN";
    }
    return LEVEL_NAMES[index];
}

// The text of a warnings file line as the merge keeps it: NULs become blanks
// and the line is trimmed on both sides.
std::string clean_line(std::string line)
{
    std::replace(line.begin(), line.end(), '\0', ' ');
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    return std::string(trim(line));
}

#ifdef CompileWithMPI
bool mpi_is_running()
{
    int initialized = 0;
    int finalized = 0;
    MPI_Initialized(&initialized);
    MPI_Finalized(&finalized);
    return initialized && !finalized;
}
#endif

} // namespace

Logger::Logger() = default;

Logger::~Logger()
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    close_report_locked();
    close_warnings_file_locked();
}

Logger& logger()
{
    static Logger instance;
    return instance;
}

void log(Level level, std::string_view origin, std::string_view message)
{
    logger().log(level, origin, message);
}

void Logger::set_rank(int rank, int numProcs, int fortranComm)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    rank_ = rank;
    numProcs_ = numProcs;
    fortranComm_ = fortranComm;
}

void Logger::set_step(int step)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    step_ = step;
}

int Logger::rank() const
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    return rank_;
}

std::string Logger::format(Level level, std::string_view origin, std::string_view message) const
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    std::string line;
    if (step_ >= 0) {
        line = "[n=" + std::to_string(step_) + "] ";
    }
    const auto trimmedOrigin = trim(origin);
    if (!trimmedOrigin.empty()) {
        line += "[";
        line += trimmedOrigin;
        line += "] ";
    }
    line += level_name(level);
    line += ": ";
    line += trim(message);
    return line;
}

std::string Logger::prefixed_line(Level level, std::string_view origin, std::string_view message) const
{
    char prefix[32];
    std::snprintf(prefix, sizeof(prefix), "(%5d/%5d) ", rank_ + 1, numProcs_);
    std::string line = prefix + format(level, origin, message);
    std::replace(line.begin(), line.end(), '\0', ' ');
    return std::string(trim(line));
}

void Logger::write_line(std::FILE* stream, std::string_view line)
{
    if (stream == nullptr) {
        return;
    }
    std::fwrite(line.data(), 1, line.size(), stream);
    std::fputc('\n', stream);
    std::fflush(stream);
}

bool Logger::record(Level level, std::string_view origin, std::string_view message)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    if (level >= Level::error) {
        error_ = true;
    }
    const std::string line = prefixed_line(level, origin, message);
    if (level == Level::fatal) {
        print_rank_locked(rank_, line, true);
        write_line(warnings_, line);
        if (rank_ == 0) {
            for (const char* lockFile : {"running", "pause", "relaunch"}) {
                std::remove(lockFile);
            }
        }
        return true;
    }
    write_line(warnings_, line);
    write_line(err_, line);
    return false;
}

void Logger::log(Level level, std::string_view origin, std::string_view message)
{
    if (record(level, origin, message)) {
        abort();
    }
}

bool Logger::has_error() const
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    return error_;
}

void Logger::reset_error()
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    error_ = false;
}

void Logger::set_abort_handler(AbortHandler handler)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    abortHandler_ = handler;
}

void Logger::abort()
{
    AbortHandler handler = nullptr;
    {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
        handler = abortHandler_;
    }
    if (handler != nullptr) {
        handler();
    }
    // Without a handler, or if it returned.
    {
        std::lock_guard<std::recursive_mutex> lock(mutex_);
#ifdef CompileWithMPI
        if (mpi_is_running()) {
            print_rank_locked(rank_, "Trying to kill all MPI processes (may fail!)...", true);
            MPI_Abort(semba::interop::comm_or_world(fortranComm_), -1);
        }
#endif
        close_report_locked();
        close_warnings_file_locked();
    }
    std::exit(1);
}

void Logger::open_warnings(std::string_view root, bool ignoreErrors)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    close_warnings_file_locked();
    warningsRoot_ = std::string(trim(root));
    ignoreErrors_ = ignoreErrors;
    error_ = false;
    const std::string path = warningsRoot_ + std::to_string(rank_ + 1) + "_tmpWarnings.txt";
    warnings_ = std::fopen(path.c_str(), "w");
    if (warnings_ == nullptr) {
        throw interop::InteropError(SEMBA_ERR_IO, "cannot open warnings file " + path);
    }
}

void Logger::close_warnings_file_locked()
{
    if (warnings_ != nullptr) {
        std::fclose(warnings_);
        warnings_ = nullptr;
    }
}

bool Logger::close_warnings(bool stochasticUndivided, bool deviationRun, bool& errorsFound)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    if (warnings_ == nullptr) {
        return false;
    }
    close_warnings_file_locked();

#ifdef CompileWithMPI
    const bool useMpi = mpi_is_running();
    const MPI_Comm comm = semba::interop::comm_or_world(fortranComm_);
    if (useMpi) {
        MPI_Barrier(comm);
    }
#endif

    if (rank_ == 0 || (rank_ == numProcs_ / 2 && stochasticUndivided)) {
        std::ofstream merged(warningsRoot_ + "_Warnings.txt");
        int messages = 0;
        for (int i = 0; i < numProcs_; ++i) {
            const int number = (!stochasticUndivided && deviationRun) ? numProcs_ + i + 1 : i + 1;
            const std::string path = warningsRoot_ + std::to_string(number) + "_tmpWarnings.txt";
            std::ifstream rankFile(path);
            if (!rankFile) {
                continue;
            }
            std::string line;
            while (std::getline(rankFile, line)) {
                const std::string text = clean_line(line);
                if (!text.empty()) {
                    merged << text << '\n';
                    ++messages;
                }
            }
            rankFile.close();
            std::remove(path.c_str());
        }
        print_rank_locked(rank_, SEPARATOR, false);
        print_rank_locked(rank_, "Closing warning file. Number of messages: " + std::to_string(messages), false);
        print_rank_locked(rank_, SEPARATOR, false);
    }

    bool anyError = error_;
#ifdef CompileWithMPI
    if (useMpi) {
        MPI_Barrier(comm);
        int local = error_ ? 1 : 0;
        int global = 0;
        MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_LOR, comm);
        anyError = global != 0;
    }
#endif

    if (anyError && ignoreErrors_) {
        print_rank_locked(rank_, SEPARATOR, false);
        print_rank_locked(rank_, "There are ERRORS: The simulation will continue but Revise *Warnings file", false);
        print_rank_locked(rank_, SEPARATOR, false);
    }
    errorsFound = anyError && !ignoreErrors_;
    return true;
}

void Logger::set_console(bool enabled)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    console_ = enabled;
}

void Logger::open_report(const std::string& path, bool append)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    close_report_locked();
    report_ = std::fopen(path.c_str(), append ? "a" : "w");
    if (report_ == nullptr) {
        throw interop::InteropError(SEMBA_ERR_IO, "cannot open report file " + path);
    }
}

void Logger::close_report_locked()
{
    if (report_ != nullptr) {
        std::fclose(report_);
        report_ = nullptr;
    }
}

void Logger::close_report()
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    close_report_locked();
}

void Logger::flush_report()
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    if (report_ != nullptr) {
        std::fflush(report_);
    }
}

bool Logger::report_is_open() const
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    return report_ != nullptr;
}

void Logger::print_rank_locked(int rank, std::string_view message, bool force)
{
    std::string_view text;
    if (!message.empty() && message.front() == '&') {
        text = trim_right(message.substr(1));
    } else {
        text = trim(message);
    }
    if ((rank == 0 || force) && console_) {
        write_line(out_, text);
    }
    if (rank == 0) {
        write_line(report_, text);
    }
}

void Logger::print_rank(int rank, std::string_view message, bool force)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    print_rank_locked(rank, message, force);
}

void Logger::print(std::string_view message, bool toConsole, bool toReport)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    const auto text = trim(message);
    if (toConsole) {
        write_line(out_, text);
    }
    if (toReport) {
        write_line(report_, text);
    }
}

void Logger::set_console_streams(std::FILE* out, std::FILE* err)
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    out_ = out;
    err_ = err;
}

void Logger::reset_locked()
{
    close_report_locked();
    close_warnings_file_locked();
    rank_ = 0;
    numProcs_ = 1;
    fortranComm_ = 0;
    step_ = -1;
    error_ = false;
    ignoreErrors_ = false;
    console_ = false;
    out_ = stdout;
    err_ = stderr;
    warningsRoot_.clear();
    abortHandler_ = nullptr;
}

void Logger::reset()
{
    std::lock_guard<std::recursive_mutex> lock(mutex_);
    reset_locked();
}

} // namespace semba::report

using semba::interop::from_fortran;
using semba::interop::guard;
using semba::report::Level;
using semba::report::logger;

extern "C" {

void semba_log_set_rank(int rank, int num_procs, int comm)
{
    logger().set_rank(rank, num_procs, comm);
}

void semba_log_set_step(int step)
{
    logger().set_step(step);
}

void semba_log_line(int level, const char* origin, size_t origin_length,
                    const char* message, size_t message_length,
                    char* buffer, size_t buffer_length)
{
    const std::string line = logger().format(static_cast<Level>(level),
                                             from_fortran(origin, origin_length),
                                             from_fortran(message, message_length));
    semba::interop::to_fortran(line, buffer, buffer_length);
}

int semba_log_message(int level, const char* origin, size_t origin_length,
                      const char* message, size_t message_length)
{
    return logger().record(static_cast<Level>(level), from_fortran(origin, origin_length),
                           from_fortran(message, message_length))
               ? 1
               : 0;
}

int semba_log_has_error(void)
{
    return logger().has_error() ? 1 : 0;
}

void semba_log_reset_error(void)
{
    logger().reset_error();
}

void semba_log_set_abort_handler(void (*handler)(void))
{
    logger().set_abort_handler(handler);
}

int semba_log_open_warnings(const char* root, size_t root_length, int ignore_errors)
{
    return guard([&] { logger().open_warnings(from_fortran(root, root_length), ignore_errors != 0); });
}

int semba_log_close_warnings(int stochastic_undivided, int deviation_run, int* errors_found)
{
    bool errors = false;
    const bool closed = logger().close_warnings(stochastic_undivided != 0, deviation_run != 0, errors);
    if (closed && errors_found != nullptr) {
        *errors_found = errors ? 1 : 0;
    }
    return closed ? 1 : 0;
}

void semba_report_set_console(int enabled)
{
    logger().set_console(enabled != 0);
}

int semba_report_open(const char* path, size_t path_length, int append)
{
    return guard([&] {
        logger().open_report(std::string(semba::report::trim(from_fortran(path, path_length))),
                             append != 0);
    });
}

void semba_report_close(void)
{
    logger().close_report();
}

void semba_report_flush(void)
{
    logger().flush_report();
}

int semba_report_is_open(void)
{
    return logger().report_is_open() ? 1 : 0;
}

void semba_report_print_rank(int rank, const char* message, size_t message_length, int force)
{
    logger().print_rank(rank, from_fortran(message, message_length), force != 0);
}

void semba_report_print(const char* message, size_t message_length, int to_console, int to_report)
{
    logger().print(from_fortran(message, message_length), to_console != 0, to_report != 0);
}

} // extern "C"
