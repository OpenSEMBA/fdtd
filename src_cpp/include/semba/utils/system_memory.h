#ifndef SEMBA_UTILS_SYSTEM_MEMORY_H
#define SEMBA_UTILS_SYSTEM_MEMORY_H

/*
 * C ABI of semba::utils::read_system_memory, used by systemMemory_m. The
 * struct layout matches system_memory_c_t in systemMemory.F90.
 */

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* A *_known flag is 0 when the platform cannot report that quantity. */
typedef struct semba_system_memory {
    int64_t total_bytes;
    int64_t available_bytes;
    int64_t resident_bytes;
    int64_t virtual_bytes;
    int64_t process_limit_bytes;
    int32_t total_known;
    int32_t available_known;
    int32_t resident_known;
    int32_t virtual_known;
    int32_t limit_known;
    int32_t padding;
} semba_system_memory_t;

void semba_read_system_memory(semba_system_memory_t* memory);

/* Writes the host name into buffer, blank padded. Returns a semba_status. */
int semba_host_name(char* buffer, size_t length);

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_UTILS_SYSTEM_MEMORY_H */
