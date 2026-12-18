#ifndef SEMBA_UTILS_FILESYSTEM_H
#define SEMBA_UTILS_FILESYSTEM_H

/*
 * C ABI of semba::utils filesystem operations, used by directoryUtils_m.
 * Paths are Fortran character variables passed as (chars, length); trailing
 * blanks are ignored. Operations return a semba_status (SEMBA_ERR_IO on
 * failure, with the reason in semba_last_error_message).
 */

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 1 if path is an existing directory, 0 otherwise. */
int semba_fs_is_directory(const char* path, size_t path_length);
/* Creates path and its missing parents; an existing directory is not an error. */
int semba_fs_create_directories(const char* path, size_t path_length);
/* Removes path and everything below it; a missing path is not an error. */
int semba_fs_remove_tree(const char* path, size_t path_length);
/* Removes a file; a missing file is not an error. */
int semba_fs_remove_file(const char* path, size_t path_length);
/* Renames source to target, replacing target if it exists. */
int semba_fs_replace_file(const char* source, size_t source_length,
                          const char* target, size_t target_length);

#ifdef __cplusplus
}
#endif

#endif /* SEMBA_UTILS_FILESYSTEM_H */
