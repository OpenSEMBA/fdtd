#ifndef SEMBA_UTILS_SYSTEM_MEMORY_HPP
#define SEMBA_UTILS_SYSTEM_MEMORY_HPP

#include "semba/utils/system_memory.h"

#include <cstdint>
#include <optional>
#include <string>

namespace semba::utils {

// Snapshot of the memory available to this process. Quantities the platform
// cannot report are empty.
struct SystemMemory {
    std::optional<std::int64_t> totalBytes;
    std::optional<std::int64_t> availableBytes;
    std::optional<std::int64_t> residentBytes;
    // Size of the virtual address space on Linux (VmSize, or VmData if
    // larger). On Windows it is the committed private memory (PagefileUsage),
    // the quantity a Job Object process memory limit constrains. It can be
    // smaller than residentBytes there, because the working set also counts
    // shared DLL pages.
    std::optional<std::int64_t> virtualBytes;
    // Address-space or Job Object limit of the process; 0 means no limit.
    std::optional<std::int64_t> processLimitBytes;
};

SystemMemory read_system_memory();

// Name of this machine; empty if it cannot be determined.
std::string host_name();

SystemMemory from_c(const semba_system_memory_t& memory);
semba_system_memory_t to_c(const SystemMemory& memory);

} // namespace semba::utils

#endif // SEMBA_UTILS_SYSTEM_MEMORY_HPP
