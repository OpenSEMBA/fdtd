#ifndef SEMBA_MEMORY_MEMORY_BUDGET_H
#define SEMBA_MEMORY_MEMORY_BUDGET_H

/*
 * C ABI of semba::memory, used by memoryBudget_m. The verdict layout matches
 * memory_verdict_c_t in memoryBudget.F90. Communicators are Fortran handles
 * and are ignored without MPI.
 */

#include "semba/utils/system_memory.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define SEMBA_HOST_NAME_LENGTH 256

typedef struct semba_memory_verdict {
    int64_t required_bytes;
    int64_t available_bytes;
    int64_t shortfall_bytes;
    int32_t checked;
    int32_t fits;
    int32_t offender_rank;
    int32_t reporting_rank;
    int32_t comm_size;
    char offender_node[SEMBA_HOST_NAME_LENGTH];
} semba_memory_verdict_t;

/* Collective under MPI: decides whether pending_bytes still fit on every rank. */
int semba_evaluate_memory_budget(int64_t pending_bytes, const semba_system_memory_t* memory,
                                 int comm, semba_memory_verdict_t* verdict);

/* Logs the verdict; a run that does not fit stops with LOG_FATAL on the
 * reporting rank. Returns 1 when that happened, so the Fortran caller
 * aborts. */
int semba_report_memory_verdict(const semba_memory_verdict_t* verdict,
                                const char* context, size_t context_length);

/* '1.5 GB', '20.0 MB', '3.0 KB', written blank padded into buffer. */
void semba_format_memory_amount(int64_t bytes, char* buffer, size_t length);

void semba_format_memory_verdict_message(const semba_memory_verdict_t* verdict,
                                         const char* context, size_t context_length,
                                         char* buffer, size_t length);

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_MEMORY_MEMORY_BUDGET_H */
