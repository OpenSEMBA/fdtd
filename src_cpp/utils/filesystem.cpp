#include "semba/utils/filesystem.hpp"

#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"

#include <string>
#include <system_error>

namespace semba::utils {

namespace fs = std::filesystem;

namespace {

[[noreturn]] void fail(const std::string& action, const fs::path& path, const std::error_code& error)
{
    throw interop::InteropError(SEMBA_ERR_IO,
        "cannot " + action + " '" + path.string() + "': " + error.message());
}

} // namespace

bool is_directory(const fs::path& path)
{
    std::error_code error;
    return fs::is_directory(path, error);
}

void create_directories(const fs::path& path)
{
    if (path.empty()) {
        throw interop::InteropError(SEMBA_ERR_INVALID_ARGUMENT, "cannot create a folder with an empty path");
    }
    std::error_code error;
    fs::create_directories(path, error);
    if (error && !fs::is_directory(path)) {
        fail("create folder", path, error);
    }
}

void remove_tree(const fs::path& path)
{
    std::error_code error;
    fs::remove_all(path, error);
    if (error) {
        fail("remove folder", path, error);
    }
}

void remove_file(const fs::path& path)
{
    std::error_code error;
    fs::remove(path, error);
    if (error) {
        fail("delete file", path, error);
    }
}

void replace_file(const fs::path& source, const fs::path& target)
{
    if (source.empty() || target.empty()) {
        throw interop::InteropError(SEMBA_ERR_INVALID_ARGUMENT, "cannot move a file with an empty path");
    }
    std::error_code error;
    fs::rename(source, target, error);
    if (error) {
        fail("move '" + source.string() + "' to", target, error);
    }
}

} // namespace semba::utils

namespace {

std::filesystem::path fortran_path(const char* path, size_t length)
{
    return std::filesystem::path(std::string(semba::interop::from_fortran(path, length)));
}

} // namespace

using semba::interop::guard;

extern "C" {

int semba_fs_is_directory(const char* path, size_t path_length)
{
    return semba::utils::is_directory(fortran_path(path, path_length)) ? 1 : 0;
}

int semba_fs_create_directories(const char* path, size_t path_length)
{
    return guard([&] { semba::utils::create_directories(fortran_path(path, path_length)); });
}

int semba_fs_remove_tree(const char* path, size_t path_length)
{
    return guard([&] { semba::utils::remove_tree(fortran_path(path, path_length)); });
}

int semba_fs_remove_file(const char* path, size_t path_length)
{
    return guard([&] { semba::utils::remove_file(fortran_path(path, path_length)); });
}

int semba_fs_replace_file(const char* source, size_t source_length,
                          const char* target, size_t target_length)
{
    return guard([&] {
        semba::utils::replace_file(fortran_path(source, source_length), fortran_path(target, target_length));
    });
}

} // extern "C"
