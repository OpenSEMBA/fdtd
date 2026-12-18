#ifndef SEMBA_UTILS_FILESYSTEM_HPP
#define SEMBA_UTILS_FILESYSTEM_HPP

#include "semba/utils/filesystem.h"

#include <filesystem>

namespace semba::utils {

// Filesystem operations shared by Fortran and C++. They throw
// interop::InteropError(SEMBA_ERR_IO) on failure.

bool is_directory(const std::filesystem::path& path);
void create_directories(const std::filesystem::path& path);
void remove_tree(const std::filesystem::path& path);
void remove_file(const std::filesystem::path& path);
void replace_file(const std::filesystem::path& source, const std::filesystem::path& target);

} // namespace semba::utils

#endif // SEMBA_UTILS_FILESYSTEM_HPP
