// Operating-system memory probe used by the startup memory check.

#include "semba/utils/system_memory.hpp"

#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"

#include <cstdint>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#include <unistd.h>
#endif

namespace semba::utils {

namespace {

using Bytes = std::optional<std::int64_t>;

#if defined(__linux__)

// Value in bytes of the 'key: value kB' line of a /proc file.
Bytes read_kb_entry(const char* file, std::string_view key)
{
    std::ifstream input(file);
    std::string line;
    while (std::getline(input, line)) {
        if (line.compare(0, key.size(), key) != 0 || line.size() <= key.size() || line[key.size()] != ':') {
            continue;
        }
        std::istringstream fields(line.substr(key.size() + 1));
        unsigned long long value = 0;
        if (fields >> value) {
            return static_cast<std::int64_t>(value) * 1024;
        }
    }
    return std::nullopt;
}

// First line of a cgroup file as an integer; 'max' means no limit.
Bytes read_first_integer(const std::string& path)
{
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line) || line.compare(0, 3, "max") == 0) {
        return std::nullopt;
    }
    std::istringstream fields(line);
    long long value = 0;
    if (!(fields >> value)) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(value);
}

bool is_unlimited_cgroup_value(std::int64_t value)
{
    return value < 0 || value > (std::int64_t{1} << 60);
}

// Memory left under the cgroup limit of path (v2 first, then v1).
Bytes cgroup_headroom_for_path(const std::string& base, const std::string& path)
{
    const auto limitV2 = read_first_integer(base + path + "/memory.max");
    const auto usageV2 = read_first_integer(base + path + "/memory.current");
    if (limitV2 && usageV2 && *usageV2 >= 0 && !is_unlimited_cgroup_value(*limitV2)) {
        return *limitV2 - *usageV2;
    }
    const auto limitV1 = read_first_integer(base + "/memory" + path + "/memory.limit_in_bytes");
    const auto usageV1 = read_first_integer(base + "/memory" + path + "/memory.usage_in_bytes");
    if (limitV1 && usageV1 && *usageV1 >= 0 && !is_unlimited_cgroup_value(*limitV1)) {
        return *limitV1 - *usageV1;
    }
    return std::nullopt;
}

Bytes cgroup_available_bytes()
{
    // cgroup v2: "0::/path". cgroup v1: "...:memory:/path".
    std::string path;
    std::ifstream cgroups("/proc/self/cgroup");
    std::string line;
    while (std::getline(cgroups, line)) {
        if (line.compare(0, 3, "0::") == 0) {
            path = line.substr(3);
            break;
        }
        if (line.compare(0, 9, "1:memory:") == 0) {
            path = line.substr(9);
            break;
        }
    }

    const std::string base = "/sys/fs/cgroup";
    Bytes headroom;
    if (!path.empty()) {
        headroom = cgroup_headroom_for_path(base, path);
    }
    if (!headroom) {
        headroom = cgroup_headroom_for_path(base, "");
    }
    const auto rootHeadroom = cgroup_headroom_for_path(base, "");
    if (rootHeadroom && (!headroom || *rootHeadroom < *headroom)) {
        headroom = rootHeadroom;
    }
    if (headroom && *headroom < 0) {
        headroom = 0;
    }
    return headroom;
}

Bytes total_bytes()
{
    return read_kb_entry("/proc/meminfo", "MemTotal");
}

Bytes available_bytes()
{
    auto available = read_kb_entry("/proc/meminfo", "MemAvailable");
    if (!available) {
        const auto freeBytes = read_kb_entry("/proc/meminfo", "MemFree");
        const auto buffers = read_kb_entry("/proc/meminfo", "Buffers");
        const auto cached = read_kb_entry("/proc/meminfo", "Cached");
        if (freeBytes && buffers && cached) {
            available = *freeBytes + *buffers + *cached;
        }
    }
    const auto cgroup = cgroup_available_bytes();
    if (!available) {
        return cgroup;
    }
    if (cgroup && *cgroup < *available) {
        return cgroup;
    }
    return available;
}

Bytes resident_bytes()
{
    return read_kb_entry("/proc/self/status", "VmRSS");
}

Bytes virtual_bytes()
{
    const auto size = read_kb_entry("/proc/self/status", "VmSize");
    const auto data = read_kb_entry("/proc/self/status", "VmData");
    if (!size) {
        return data;
    }
    if (!data) {
        return size;
    }
    return *size > *data ? size : data;
}

Bytes process_limit_bytes()
{
    Bytes limit;
    struct rlimit addressLimit {};
    if (getrlimit(RLIMIT_AS, &addressLimit) == 0 && addressLimit.rlim_cur != RLIM_INFINITY) {
        limit = static_cast<std::int64_t>(addressLimit.rlim_cur);
    }
    struct rlimit dataLimit {};
    if (getrlimit(RLIMIT_DATA, &dataLimit) == 0 && dataLimit.rlim_cur != RLIM_INFINITY) {
        const auto dataBytes = static_cast<std::int64_t>(dataLimit.rlim_cur);
        if (!limit || dataBytes < *limit) {
            limit = dataBytes;
        }
    }
    return limit.value_or(0);
}

#elif defined(_WIN32)

Bytes total_bytes()
{
    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);
    if (!GlobalMemoryStatusEx(&status)) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(status.ullTotalPhys);
}

Bytes available_bytes()
{
    MEMORYSTATUSEX status;
    status.dwLength = sizeof(status);
    if (!GlobalMemoryStatusEx(&status)) {
        return std::nullopt;
    }
    auto available = static_cast<std::int64_t>(status.ullAvailPhys);
    const auto commitAvailable = static_cast<std::int64_t>(status.ullAvailPageFile);
    if (commitAvailable > 0 && commitAvailable < available) {
        available = commitAvailable;
    }
    return available;
}

Bytes resident_bytes()
{
    PROCESS_MEMORY_COUNTERS counters;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(counters.WorkingSetSize);
}

// The private commit charge, which a Job Object's
// JOB_OBJECT_LIMIT_PROCESS_MEMORY constrains.
Bytes virtual_bytes()
{
    PROCESS_MEMORY_COUNTERS counters;
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
        return std::nullopt;
    }
    return static_cast<std::int64_t>(counters.PagefileUsage);
}

Bytes process_limit_bytes()
{
    BOOL inJob = FALSE;
    if (!IsProcessInJob(GetCurrentProcess(), nullptr, &inJob) || !inJob) {
        return 0;
    }
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION information;
    if (!QueryInformationJobObject(nullptr, JobObjectExtendedLimitInformation, &information,
                                   sizeof(information), nullptr)) {
        return 0;
    }
    if ((information.BasicLimitInformation.LimitFlags & JOB_OBJECT_LIMIT_PROCESS_MEMORY) == 0) {
        return 0;
    }
    return static_cast<std::int64_t>(information.ProcessMemoryLimit);
}

#else

Bytes total_bytes() { return std::nullopt; }
Bytes available_bytes() { return std::nullopt; }
Bytes resident_bytes() { return std::nullopt; }
Bytes virtual_bytes() { return std::nullopt; }
Bytes process_limit_bytes() { return 0; }

#endif

} // namespace

SystemMemory read_system_memory()
{
    SystemMemory memory;
    memory.totalBytes = total_bytes();
    memory.availableBytes = available_bytes();
    memory.residentBytes = resident_bytes();
    memory.virtualBytes = virtual_bytes();
    memory.processLimitBytes = process_limit_bytes();
    return memory;
}

std::string host_name()
{
#if defined(_WIN32)
    char buffer[MAX_COMPUTERNAME_LENGTH + 1] = {};
    DWORD length = sizeof(buffer);
    if (!GetComputerNameA(buffer, &length)) {
        return {};
    }
    return std::string(buffer, length);
#elif defined(__unix__) || defined(__APPLE__)
    char buffer[256] = {};
    if (gethostname(buffer, sizeof(buffer) - 1) != 0) {
        return {};
    }
    return std::string(buffer);
#else
    return {};
#endif
}

SystemMemory from_c(const semba_system_memory_t& memory)
{
    auto value = [](std::int32_t known, std::int64_t bytes) -> Bytes {
        return known ? Bytes(bytes) : std::nullopt;
    };
    SystemMemory result;
    result.totalBytes = value(memory.total_known, memory.total_bytes);
    result.availableBytes = value(memory.available_known, memory.available_bytes);
    result.residentBytes = value(memory.resident_known, memory.resident_bytes);
    result.virtualBytes = value(memory.virtual_known, memory.virtual_bytes);
    result.processLimitBytes = value(memory.limit_known, memory.process_limit_bytes);
    return result;
}

semba_system_memory_t to_c(const SystemMemory& memory)
{
    semba_system_memory_t result{};
    result.total_bytes = memory.totalBytes.value_or(0);
    result.available_bytes = memory.availableBytes.value_or(0);
    result.resident_bytes = memory.residentBytes.value_or(0);
    result.virtual_bytes = memory.virtualBytes.value_or(0);
    result.process_limit_bytes = memory.processLimitBytes.value_or(0);
    result.total_known = memory.totalBytes.has_value();
    result.available_known = memory.availableBytes.has_value();
    result.resident_known = memory.residentBytes.has_value();
    result.virtual_known = memory.virtualBytes.has_value();
    result.limit_known = memory.processLimitBytes.has_value();
    return result;
}

} // namespace semba::utils

extern "C" {

void semba_read_system_memory(semba_system_memory_t* memory)
{
    if (memory != nullptr) {
        *memory = semba::utils::to_c(semba::utils::read_system_memory());
    }
}

int semba_host_name(char* buffer, size_t length)
{
    return semba::interop::guard([&] {
        const std::string name = semba::utils::host_name();
        if (name.empty()) {
            throw semba::interop::InteropError(SEMBA_ERR_IO, "host name not available");
        }
        semba::interop::to_fortran(name, buffer, length);
    });
}

} // extern "C"
