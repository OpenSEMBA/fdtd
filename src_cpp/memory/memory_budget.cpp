#include "semba/memory/memory_budget.hpp"

#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"
#include "semba/report/logger.hpp"

#ifdef CompileWithMPI
#include "semba/interop/mpi_comm.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

namespace semba::memory {

namespace {

using utils::SystemMemory;

// Memory used by this process, as the process limit counts it.
std::int64_t process_used_bytes(const SystemMemory& memory)
{
    if (memory.virtualBytes) {
        return *memory.virtualBytes;
    }
    return memory.residentBytes.value_or(0);
}

// Caps headroom with the process limit, if there is one.
std::int64_t apply_process_limit(std::int64_t headroom, const SystemMemory& memory)
{
    if (memory.processLimitBytes && *memory.processLimitBytes > 0) {
        headroom = std::min(headroom, std::max<std::int64_t>(0, *memory.processLimitBytes - process_used_bytes(memory)));
    }
    return headroom;
}

std::string host_name_or_unknown()
{
    std::string name = utils::host_name();
    return name.empty() ? "unknown" : name;
}

std::string_view trim(std::string_view text)
{
    const auto first = text.find_first_not_of(' ');
    if (first == std::string_view::npos) {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

} // namespace

#ifdef CompileWithMPI

MemoryVerdict evaluate_memory_budget(std::int64_t pendingBytes, const SystemMemory& memory, int fortranComm)
{
    constexpr std::int64_t UNKNOWN_MEMORY = std::numeric_limits<std::int64_t>::max() / 4;
    const MPI_Comm comm = interop::comm_or_world(fortranComm);

    MemoryVerdict verdict;
    int commRank = 0;
    int commSize = 1;
    MPI_Comm_rank(comm, &commRank);
    MPI_Comm_size(comm, &commSize);
    verdict.reportingRank = commRank;
    verdict.commSize = commSize;

    // Ranks on the same node share its available memory.
    MPI_Comm nodeComm = comm;
    const bool splitSucceeded =
        MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &nodeComm) == MPI_SUCCESS;
    if (!splitSucceeded) {
        nodeComm = comm;
    }
    int nodeSize = 1;
    MPI_Comm_size(nodeComm, &nodeSize);

    std::int64_t localAvailable = memory.availableBytes.value_or(UNKNOWN_MEMORY);
    std::int64_t nodeAvailable = 0;
    MPI_Allreduce(&localAvailable, &nodeAvailable, 1, MPI_INT64_T, MPI_MIN, nodeComm);

    int localKnown = memory.availableBytes ? 1 : 0;
    int allKnown = 0;
    MPI_Allreduce(&localKnown, &allKnown, 1, MPI_INT, MPI_LAND, comm);
    if (!allKnown) {
        verdict.checked = false;
        verdict.fits = true;
        if (splitSucceeded) {
            MPI_Comm_free(&nodeComm);
        }
        return verdict;
    }

    std::int64_t headroom = 0;
    if (nodeAvailable != UNKNOWN_MEMORY) {
        headroom = nodeAvailable / std::max(1, nodeSize);
    }
    headroom = apply_process_limit(headroom, memory);

    verdict.checked = nodeAvailable != UNKNOWN_MEMORY;
    verdict.requiredBytes = pendingBytes;
    verdict.availableBytes = headroom;
    verdict.shortfallBytes = std::max<std::int64_t>(0, pendingBytes - headroom);
    verdict.offenderRank = commRank;

    std::int64_t maxShortfall = 0;
    MPI_Allreduce(&verdict.shortfallBytes, &maxShortfall, 1, MPI_INT64_T, MPI_MAX, comm);
    if (maxShortfall <= 0) {
        verdict.fits = true;
        verdict.shortfallBytes = 0;
    } else {
        verdict.fits = false;
        int candidate = verdict.shortfallBytes == maxShortfall ? commRank : -1;
        MPI_Allreduce(&candidate, &verdict.offenderRank, 1, MPI_INT, MPI_MAX, comm);

        char hostName[SEMBA_HOST_NAME_LENGTH] = {};
        const std::string localHost = host_name_or_unknown();
        std::strncpy(hostName, localHost.c_str(), sizeof(hostName) - 1);
        MPI_Bcast(hostName, SEMBA_HOST_NAME_LENGTH, MPI_CHAR, verdict.offenderRank, comm);
        verdict.offenderNode = hostName;

        std::int64_t shareBytes[2] = {verdict.requiredBytes, verdict.availableBytes};
        MPI_Bcast(shareBytes, 2, MPI_INT64_T, verdict.offenderRank, comm);
        verdict.requiredBytes = shareBytes[0];
        verdict.availableBytes = shareBytes[1];
        verdict.shortfallBytes = std::max<std::int64_t>(0, verdict.requiredBytes - verdict.availableBytes);
    }

    if (splitSucceeded) {
        MPI_Comm_free(&nodeComm);
    }
    return verdict;
}

#else

MemoryVerdict evaluate_memory_budget(std::int64_t pendingBytes, const SystemMemory& memory, int /*fortranComm*/)
{
    MemoryVerdict verdict;
    verdict.commSize = 1;
    if (memory.availableBytes) {
        const std::int64_t headroom = apply_process_limit(*memory.availableBytes, memory);
        verdict.checked = true;
        verdict.requiredBytes = pendingBytes;
        verdict.availableBytes = headroom;
        verdict.offenderRank = 0;
        verdict.offenderNode = host_name_or_unknown();
        verdict.fits = pendingBytes <= headroom;
        verdict.shortfallBytes = std::max<std::int64_t>(0, pendingBytes - headroom);
    }
    return verdict;
}

#endif

std::string format_memory_amount(std::int64_t bytes)
{
    const double value = static_cast<double>(bytes);
    double scaled = value / 1024.0;
    const char* unit = "KB";
    if (std::fabs(value) >= 1073741824.0) {
        scaled = value / 1073741824.0;
        unit = "GB";
    } else if (std::fabs(value) >= 1048576.0) {
        scaled = value / 1048576.0;
        unit = "MB";
    }
    char buffer[64];
    std::snprintf(buffer, sizeof(buffer), "%.1f %s", scaled, unit);
    return buffer;
}

std::string format_memory_verdict_message(const MemoryVerdict& verdict, std::string_view context)
{
    if (verdict.commSize <= 1) {
        return "Not enough memory to run the simulation.\n"
               "  Required:  " + format_memory_amount(verdict.requiredBytes) + "\n"
               "  Available:  " + format_memory_amount(verdict.availableBytes);
    }
    std::string suffix;
    const auto trimmedContext = trim(context);
    if (!trimmedContext.empty()) {
        suffix = " [" + std::string(trimmedContext) + "]";
    }
    return "Not enough memory on rank " + std::to_string(verdict.offenderRank) + " (" +
           std::string(trim(verdict.offenderNode)) + ")." + suffix + "\n"
           "  Required by process:  " + format_memory_amount(verdict.requiredBytes) + "\n"
           "  Available to process:  " + format_memory_amount(verdict.availableBytes);
}

bool record_memory_verdict(const MemoryVerdict& verdict, std::string_view context)
{
    auto& log = report::logger();
    const std::string where(trim(context));
    if (!verdict.checked) {
        if (verdict.reportingRank == 0) {
            log.record(report::Level::warn, "MEMORY",
                       "memory check skipped (" + where + "): available memory could not be determined");
        }
        return false;
    }
    if (verdict.fits) {
        if (verdict.reportingRank == 0) {
            log.record(report::Level::info, "MEMORY",
                       "memory check passed (" + where + "): required " +
                       format_memory_amount(verdict.requiredBytes) + ", available " +
                       format_memory_amount(verdict.availableBytes));
        }
        return false;
    }
    if (verdict.reportingRank != 0) {
        return false;
    }
    return log.record(report::Level::fatal, "MEMORY", format_memory_verdict_message(verdict, context));
}

void check_memory_budget(std::int64_t pendingBytes, std::string_view context, int fortranComm)
{
    const auto verdict = evaluate_memory_budget(pendingBytes, utils::read_system_memory(), fortranComm);
    if (record_memory_verdict(verdict, context)) {
        report::logger().abort();
    }
}

MemoryVerdict from_c(const semba_memory_verdict_t& verdict)
{
    MemoryVerdict result;
    result.checked = verdict.checked != 0;
    result.fits = verdict.fits != 0;
    result.requiredBytes = verdict.required_bytes;
    result.availableBytes = verdict.available_bytes;
    result.shortfallBytes = verdict.shortfall_bytes;
    result.offenderRank = verdict.offender_rank;
    result.reportingRank = verdict.reporting_rank;
    result.commSize = verdict.comm_size;
    result.offenderNode = std::string(interop::from_fortran(verdict.offender_node, SEMBA_HOST_NAME_LENGTH));
    return result;
}

semba_memory_verdict_t to_c(const MemoryVerdict& verdict)
{
    semba_memory_verdict_t result{};
    result.checked = verdict.checked ? 1 : 0;
    result.fits = verdict.fits ? 1 : 0;
    result.required_bytes = verdict.requiredBytes;
    result.available_bytes = verdict.availableBytes;
    result.shortfall_bytes = verdict.shortfallBytes;
    result.offender_rank = verdict.offenderRank;
    result.reporting_rank = verdict.reportingRank;
    result.comm_size = verdict.commSize;
    interop::to_fortran(verdict.offenderNode, result.offender_node, SEMBA_HOST_NAME_LENGTH);
    return result;
}

} // namespace semba::memory

using semba::interop::from_fortran;

extern "C" {

int semba_evaluate_memory_budget(int64_t pending_bytes, const semba_system_memory_t* memory,
                                 int comm, semba_memory_verdict_t* verdict)
{
    return semba::interop::guard([&] {
        if (memory == nullptr || verdict == nullptr) {
            throw std::invalid_argument("semba_evaluate_memory_budget: null argument");
        }
        *verdict = semba::memory::to_c(
            semba::memory::evaluate_memory_budget(pending_bytes, semba::utils::from_c(*memory), comm));
    });
}

int semba_report_memory_verdict(const semba_memory_verdict_t* verdict,
                                const char* context, size_t context_length)
{
    if (verdict == nullptr) {
        return 0;
    }
    return semba::memory::record_memory_verdict(semba::memory::from_c(*verdict),
                                                from_fortran(context, context_length))
               ? 1
               : 0;
}

void semba_format_memory_amount(int64_t bytes, char* buffer, size_t length)
{
    semba::interop::to_fortran(semba::memory::format_memory_amount(bytes), buffer, length);
}

void semba_format_memory_verdict_message(const semba_memory_verdict_t* verdict,
                                         const char* context, size_t context_length,
                                         char* buffer, size_t length)
{
    if (verdict == nullptr) {
        semba::interop::to_fortran("", buffer, length);
        return;
    }
    semba::interop::to_fortran(
        semba::memory::format_memory_verdict_message(semba::memory::from_c(*verdict),
                                                     from_fortran(context, context_length)),
        buffer, length);
}

} // extern "C"
