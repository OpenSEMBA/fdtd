#ifndef SEMBA_REPORT_LOGGER_HPP
#define SEMBA_REPORT_LOGGER_HPP

#include "semba/report/log.h"

#include <cstdio>
#include <mutex>
#include <string>
#include <string_view>

namespace semba::report {

enum class Level : int {
    info = SEMBA_LOG_INFO,
    warn = SEMBA_LOG_WARN,
    error = SEMBA_LOG_ERROR,
    fatal = SEMBA_LOG_FATAL,
};

// Process-wide solver log shared by Fortran (through log.h) and C++. See
// doc/logging.md for the message format and the files it writes.
class Logger {
public:
    Logger();
    ~Logger();
    Logger(const Logger&) = delete;
    Logger& operator=(const Logger&) = delete;

    void set_rank(int rank, int numProcs, int fortranComm = 0);
    void set_step(int step);
    int rank() const;

    // '[n=step] [ORIGIN] LEVEL: message', without the rank prefix.
    std::string format(Level level, std::string_view origin, std::string_view message) const;

    // Writes a leveled message. For Level::fatal it writes it everywhere and
    // then stops every rank through the abort handler; it does not return.
    void log(Level level, std::string_view origin, std::string_view message);
    // Same as log, but returns after writing a fatal message, so that the
    // Fortran caller can abort. Returns true for Level::fatal.
    bool record(Level level, std::string_view origin, std::string_view message);

    bool has_error() const;
    void reset_error();

    using AbortHandler = void (*)();
    void set_abort_handler(AbortHandler handler);
    [[noreturn]] void abort();

    void open_warnings(std::string_view root, bool ignoreErrors);
    // Returns false if no warnings file was open. Otherwise sets errorsFound
    // as described for semba_log_close_warnings.
    bool close_warnings(bool stochasticUndivided, bool deviationRun, bool& errorsFound);

    void set_console(bool enabled);
    void open_report(const std::string& path, bool append);
    void close_report();
    void flush_report();
    bool report_is_open() const;
    void print_rank(int rank, std::string_view message, bool force);
    void print(std::string_view message, bool toConsole, bool toReport);

    // Redirects the console streams (tests).
    void set_console_streams(std::FILE* out, std::FILE* err);
    // Closes the files and restores the initial state (tests).
    void reset();

private:
    std::string prefixed_line(Level level, std::string_view origin, std::string_view message) const;
    void write_line(std::FILE* stream, std::string_view line);
    void print_rank_locked(int rank, std::string_view message, bool force);
    void close_report_locked();
    void close_warnings_file_locked();
    void reset_locked();

    mutable std::recursive_mutex mutex_;
    int rank_ = 0;
    int numProcs_ = 1;
    int fortranComm_ = 0;
    int step_ = -1;
    bool error_ = false;
    bool ignoreErrors_ = false;
    bool console_ = false;
    std::FILE* out_ = stdout;
    std::FILE* err_ = stderr;
    std::FILE* report_ = nullptr;
    std::FILE* warnings_ = nullptr;
    std::string warningsRoot_;
    AbortHandler abortHandler_ = nullptr;
};

Logger& logger();

// Shorthand for logger().log(level, origin, message).
void log(Level level, std::string_view origin, std::string_view message);

} // namespace semba::report

#endif // SEMBA_REPORT_LOGGER_HPP
