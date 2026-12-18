#ifndef SEMBA_INTEROP_STATUS_H
#define SEMBA_INTEROP_STATUS_H

/*
 * Status codes returned by every extern "C" function exposed to Fortran.
 * The values are mirrored as parameters in cpp_interop_m (cpp_interop.F90);
 * keep both lists in sync.
 */

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

enum semba_status {
    SEMBA_OK = 0,
    SEMBA_ERR_INVALID_ARGUMENT = 1,
    SEMBA_ERR_OUT_OF_RANGE = 2,
    SEMBA_ERR_IO = 3,
    SEMBA_ERR_MPI = 4,
    SEMBA_ERR_OUT_OF_MEMORY = 5,
    SEMBA_ERR_INTERNAL = 6
};

/* Copies the message of the last error raised on this thread into buffer,
 * blank-padded to length as a Fortran character variable expects. */
void semba_last_error_message(char* buffer, size_t length);

/* Size in bytes of real_t, so Fortran can check that it matches RKIND. */
int semba_real_bytes(void);

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_INTEROP_STATUS_H */
