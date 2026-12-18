#ifndef FILESYSTEM_TESTS_H
#define FILESYSTEM_TESTS_H

#include <gtest/gtest.h>

#include "semba/interop/error.hpp"
#include "semba/utils/filesystem.h"
#include "semba/utils/filesystem.hpp"

#include <cstdint>
#include <random>
#include <filesystem>
#include <fstream>
#include <string>

namespace filesystem_test {

namespace fs = std::filesystem;

class FilesystemTest : public ::testing::Test {
protected:
    void SetUp() override
    {
        folder_ = fs::temp_directory_path() /
                  ("semba_filesystem_test_" + std::to_string(std::random_device{}()));
        fs::remove_all(folder_);
        fs::create_directories(folder_);
    }

    void TearDown() override { fs::remove_all(folder_); }

    static void write(const fs::path& path, const std::string& text) { std::ofstream(path) << text; }

    static std::string read(const fs::path& path)
    {
        std::string text;
        std::getline(std::ifstream(path), text);
        return text;
    }

    fs::path folder_;
};

} // namespace filesystem_test

using filesystem_test::FilesystemTest;

TEST_F(FilesystemTest, creates_and_removes_folder_trees)
{
    const auto nested = folder_ / "a" / "b" / "c";
    EXPECT_FALSE(semba::utils::is_directory(nested));
    semba::utils::create_directories(nested);
    EXPECT_TRUE(semba::utils::is_directory(nested));
    EXPECT_NO_THROW(semba::utils::create_directories(nested));

    write(nested / "file.txt", "content");
    EXPECT_FALSE(semba::utils::is_directory(nested / "file.txt"));
    semba::utils::remove_tree(folder_ / "a");
    EXPECT_FALSE(std::filesystem::exists(folder_ / "a"));
    EXPECT_NO_THROW(semba::utils::remove_tree(folder_ / "a"));
}

TEST_F(FilesystemTest, replaces_and_removes_files)
{
    write(folder_ / "new.txt", "new");
    write(folder_ / "old.txt", "old");
    semba::utils::replace_file(folder_ / "new.txt", folder_ / "old.txt");
    EXPECT_FALSE(std::filesystem::exists(folder_ / "new.txt"));
    EXPECT_EQ("new", read(folder_ / "old.txt"));

    semba::utils::remove_file(folder_ / "old.txt");
    EXPECT_FALSE(std::filesystem::exists(folder_ / "old.txt"));
    EXPECT_NO_THROW(semba::utils::remove_file(folder_ / "old.txt"));
}

TEST_F(FilesystemTest, failures_are_io_errors)
{
    try {
        semba::utils::replace_file(folder_ / "missing.txt", folder_ / "target.txt");
        FAIL() << "expected an InteropError";
    } catch (const semba::interop::InteropError& error) {
        EXPECT_EQ(SEMBA_ERR_IO, error.status());
        EXPECT_NE(std::string::npos, std::string(error.what()).find("missing.txt"));
    }

    write(folder_ / "file.txt", "content");
    EXPECT_THROW(semba::utils::create_directories(folder_ / "file.txt" / "sub"), semba::interop::InteropError);
}

TEST_F(FilesystemTest, c_interface_takes_blank_padded_fortran_paths)
{
    const std::string path = (folder_ / "padded").string();
    const std::string padded = path + "     ";
    EXPECT_EQ(SEMBA_OK, semba_fs_create_directories(padded.data(), padded.size()));
    EXPECT_EQ(1, semba_fs_is_directory(padded.data(), padded.size()));
    EXPECT_EQ(SEMBA_OK, semba_fs_remove_tree(padded.data(), padded.size()));
    EXPECT_EQ(0, semba_fs_is_directory(padded.data(), padded.size()));

    const std::string missing = (folder_ / "missing").string();
    const std::string target = (folder_ / "target").string();
    EXPECT_EQ(SEMBA_ERR_IO, semba_fs_replace_file(missing.data(), missing.size(), target.data(), target.size()));
}

#endif // FILESYSTEM_TESTS_H
