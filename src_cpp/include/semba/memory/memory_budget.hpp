#ifndef SEMBA_MEMORY_MEMORY_BUDGET_HPP
#define SEMBA_MEMORY_MEMORY_BUDGET_HPP

#include "semba/memory/memory_budget.h"
#include "semba/utils/system_memory.hpp"

#include <cstdint>
#include <string>
#include <string_view>

namespace semba::memory {

// Whether the memory still to be allocated fits, and if not, on which rank.
struct MemoryVerdict {
    bool checked = false;
    bool fits = true;
    std::int64_t requiredBytes = 0;
    std::int64_t availableBytes = 0;
    std::int64_t shortfallBytes = 0;
    int offenderRank = 0;
    int reportingRank = 0;
    int commSize = 1;
    std::string offenderNode;
};

// Decides whether pendingBytes still fit in the memory reported by memory.
// With MPI it is collective over the communicator whose Fortran handle is
// fortranComm: ranks on one node share that node's available memory, and the
// verdict names the rank with the largest shortfall.
MemoryVerdict evaluate_memory_budget(std::int64_t pendingBytes, const utils::SystemMemory& memory,
                                     int fortranComm = 0);

// Logs the verdict. A run that does not fit is a fatal error on the
// reporting rank. Returns true in that case and logs it without aborting;
// use check_memory_budget to abort.
bool record_memory_verdict(const MemoryVerdict& verdict, std::string_view context);

// Reads the system memory, evaluates the budget and stops the run if
// pendingBytes do not fit.
void check_memory_budget(std::int64_t pendingBytes, std::string_view context, int fortranComm = 0);

std::string format_memory_amount(std::int64_t bytes);
std::string format_memory_verdict_message(const MemoryVerdict& verdict, std::string_view context);

MemoryVerdict from_c(const semba_memory_verdict_t& verdict);
semba_memory_verdict_t to_c(const MemoryVerdict& verdict);

} // namespace semba::memory

#endif // SEMBA_MEMORY_MEMORY_BUDGET_HPP
