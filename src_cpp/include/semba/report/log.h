#ifndef SEMBA_REPORT_LOG_H
#define SEMBA_REPORT_LOG_H

/*
 * C ABI of the solver log (semba::report::Logger), called from Report_m
 * (src_main_pub/errorreport.F90) and logUtils_m. Strings are Fortran
 * character variables passed as (chars, length), without a terminating NUL.
 *
 * The log owns three streams that both languages share:
 *  - the console (stdout, and stderr for leveled messages),
 *  - the human-oriented report file (<root>_Report.txt, unit 11 before),
 *  - the per-rank warnings file (<root><rank>_tmpWarnings.txt, unit 17
 *    before), merged into <root>_Warnings.txt when it is closed.
 */

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Mirrors LOG_INFO, LOG_WARN, LOG_ERROR and LOG_FATAL in Report_m. */
enum semba_log_level {
    SEMBA_LOG_INFO = 1,
    SEMBA_LOG_WARN = 2,
    SEMBA_LOG_ERROR = 3,
    SEMBA_LOG_FATAL = 4
};

/* Rank shown in the '(rank/nprocs)' prefix. comm is the Fortran handle of
 * the communicator used to merge warnings and to abort (ignored without MPI). */
void semba_log_set_rank(int rank, int num_procs, int comm);
/* Time step shown as '[n=step]'; negative values hide it. */
void semba_log_set_step(int step);

/* Writes '[n=step] [ORIGIN] LEVEL: message' into buffer, blank padded. */
void semba_log_line(int level, const char* origin, size_t origin_length,
                    const char* message, size_t message_length,
                    char* buffer, size_t buffer_length);

/* Writes a leveled message. LOG_ERROR and LOG_FATAL set the error flag.
 * For LOG_FATAL it writes the message to every stream and deletes the
 * running/pause/relaunch files, but does NOT stop the process: it returns 1
 * and the caller aborts. It returns 0 for other levels. */
int semba_log_message(int level, const char* origin, size_t origin_length,
                      const char* message, size_t message_length);

int semba_log_has_error(void);
void semba_log_reset_error(void);

/* Function that stops every rank; LOG_FATAL raised from C++ calls it. */
void semba_log_set_abort_handler(void (*handler)(void));

/* Opens <root><rank+1>_tmpWarnings.txt for this rank and clears the error flag. */
int semba_log_open_warnings(const char* root, size_t root_length, int ignore_errors);
/* Closes the warnings file, merges every rank's file into <root>_Warnings.txt
 * and reduces the error flag over the ranks. Returns 0 if no warnings file
 * was open; otherwise returns 1 and sets *errors_found to 1 when an error was
 * logged on any rank and errors are not ignored. Collective under MPI. */
int semba_log_close_warnings(int stochastic_undivided, int deviation_run, int* errors_found);

/* Enables (1) or disables (0) console output of semba_report_print_rank. */
void semba_report_set_console(int enabled);
/* Opens the report file, replacing it unless append is 1. Returns a semba_status. */
int semba_report_open(const char* path, size_t path_length, int append);
void semba_report_close(void);
void semba_report_flush(void);
int semba_report_is_open(void);
/* print11: rank 0 (or force) prints to the console when it is enabled, and
 * rank 0 writes to the report file. A leading '&' keeps the leading blanks
 * of the rest of the message; otherwise the message is left-adjusted. */
void semba_report_print_rank(int rank, const char* message, size_t message_length, int force);
/* Left-adjusted message to the console and/or the report file. */
void semba_report_print(const char* message, size_t message_length, int to_console, int to_report);

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_REPORT_LOG_H */
