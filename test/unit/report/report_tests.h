#ifndef REPORT_TESTS_H
#define REPORT_TESTS_H

#include <gtest/gtest.h>

#include "semba/report/logger.hpp"

#include <cstdint>
#include <random>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

extern "C" {
    int test_log_line_format();
    int test_log_msg_sets_fatal_error();
    int test_print11_writes_report();
}

namespace report_test {

namespace fs = std::filesystem;

inline std::string read_stream(std::FILE* stream)
{
    std::fflush(stream);
    std::rewind(stream);
    std::string text;
    char buffer[512];
    size_t read = 0;
    while ((read = std::fread(buffer, 1, sizeof(buffer), stream)) > 0) {
        text.append(buffer, read);
    }
    return text;
}

inline std::string read_file(const fs::path& path)
{
    std::ifstream input(path);
    std::stringstream text;
    text << input.rdbuf();
    return text.str();
}

// Gives each test a clean logger writing to temporary console streams and
// a temporary folder, and restores the logger afterwards.
class LoggerTest : public ::testing::Test {
protected:
    void SetUp() override
    {
        folder_ = fs::temp_directory_path() /
                  ("semba_report_test_" + std::to_string(std::random_device{}()));
        fs::remove_all(folder_);
        fs::create_directories(folder_);
        out_ = std::tmpfile();
        err_ = std::tmpfile();
        log().reset();
        log().set_console_streams(out_, err_);
    }

    void TearDown() override
    {
        log().reset();
        std::fclose(out_);
        std::fclose(err_);
        fs::remove_all(folder_);
    }

    static semba::report::Logger& log() { return semba::report::logger(); }
    std::string out() { return read_stream(out_); }
    std::string err() { return read_stream(err_); }
    std::string root() const { return (folder_ / "case").string(); }

    fs::path folder_;
    std::FILE* out_ = nullptr;
    std::FILE* err_ = nullptr;
};

} // namespace report_test

using report_test::LoggerTest;
using semba::report::Level;

TEST_F(LoggerTest, formats_step_origin_and_level)
{
    EXPECT_EQ("WARN: plain message", log().format(Level::warn, "", "plain message"));
    EXPECT_EQ("[MTLN] INFO: with origin", log().format(Level::info, "MTLN", "with origin"));
    EXPECT_EQ("[MTLN] INFO: trimmed", log().format(Level::info, "  MTLN  ", "  trimmed   "));

    log().set_step(42);
    EXPECT_EQ("[n=42] [WIRES] ERROR: in loop", log().format(Level::error, "WIRES", "in loop"));
    EXPECT_EQ("[n=42] WARN: no origin", log().format(Level::warn, "", "no origin"));
    EXPECT_EQ("[n=42] FATAL: stop", log().format(Level::fatal, "", "stop"));
}

TEST_F(LoggerTest, messages_go_to_stderr_and_warnings_file_with_rank_prefix)
{
    log().set_rank(1, 4);
    log().open_warnings(root(), false);
    log().log(Level::info, "TEST", "hello");
    log().log(Level::warn, "TEST", std::string("with\0nul", 8));

    EXPECT_EQ("(    2/    4) [TEST] INFO: hello\n(    2/    4) [TEST] WARN: with nul\n", err());
    EXPECT_EQ(err(), report_test::read_file(folder_ / "case2_tmpWarnings.txt"));
    EXPECT_EQ("", out());
}

TEST_F(LoggerTest, errors_set_the_error_flag)
{
    log().log(Level::info, "TEST", "info does not flag");
    log().log(Level::warn, "TEST", "warning does not flag");
    EXPECT_FALSE(log().has_error());

    log().log(Level::error, "TEST", "error flags");
    EXPECT_TRUE(log().has_error());

    log().reset_error();
    EXPECT_FALSE(log().has_error());
}

TEST_F(LoggerTest, fatal_is_recorded_everywhere_and_left_to_the_caller)
{
    // Rank 1, so that the test does not delete lock files in the working folder.
    log().set_rank(1, 2);
    log().set_console(true);
    log().open_warnings(root(), false);

    EXPECT_TRUE(log().record(Level::fatal, "MAIN", "cannot continue"));
    EXPECT_TRUE(log().has_error());
    EXPECT_EQ("(    2/    2) [MAIN] FATAL: cannot continue\n", out());
    EXPECT_EQ("(    2/    2) [MAIN] FATAL: cannot continue\n",
              report_test::read_file(folder_ / "case2_tmpWarnings.txt"));
    EXPECT_EQ("", err());
}

TEST_F(LoggerTest, closing_warnings_merges_them_and_reports_errors)
{
    log().set_console(true);
    log().open_report((folder_ / "case_Report.txt").string(), false);
    log().open_warnings(root(), false);
    log().log(Level::warn, "TEST", "first");
    log().log(Level::error, "TEST", "second");

    bool errorsFound = false;
    EXPECT_TRUE(log().close_warnings(false, false, errorsFound));
    EXPECT_TRUE(errorsFound);
    EXPECT_FALSE(std::filesystem::exists(folder_ / "case1_tmpWarnings.txt"));
    EXPECT_EQ("(    1/    1) [TEST] WARN: first\n(    1/    1) [TEST] ERROR: second\n",
              report_test::read_file(folder_ / "case_Warnings.txt"));
    EXPECT_NE(std::string::npos, out().find("Closing warning file. Number of messages: 2"));

    EXPECT_FALSE(log().close_warnings(false, false, errorsFound));
}

TEST_F(LoggerTest, ignored_errors_do_not_stop_the_run)
{
    log().set_console(true);
    log().open_warnings(root(), true);
    log().log(Level::error, "TEST", "ignored");

    bool errorsFound = true;
    EXPECT_TRUE(log().close_warnings(false, false, errorsFound));
    EXPECT_FALSE(errorsFound);
    EXPECT_NE(std::string::npos, out().find("There are ERRORS: The simulation will continue"));
}

TEST_F(LoggerTest, print_rank_follows_print11_rules)
{
    const auto reportPath = folder_ / "case_Report.txt";
    log().open_report(reportPath.string(), false);
    log().set_console(true);

    log().print_rank(0, "   left adjusted   ", false);
    log().print_rank(0, "&   keeps leading blanks   ", false);
    log().print_rank(1, "other rank", false);
    log().print_rank(1, "forced", true);
    log().set_console(false);
    log().print_rank(0, "report only", false);
    log().close_report();

    EXPECT_EQ("left adjusted\n   keeps leading blanks\nforced\n", out());
    EXPECT_EQ("left adjusted\n   keeps leading blanks\nreport only\n", report_test::read_file(reportPath));

    log().open_report(reportPath.string(), true);
    log().print("  appended  ", false, true);
    log().print("console", true, false);
    log().close_report();
    EXPECT_EQ("left adjusted\n   keeps leading blanks\nreport only\nappended\n",
              report_test::read_file(reportPath));
}

TEST(report, log_line_format) {
    EXPECT_EQ(0, test_log_line_format());
}

TEST(report, log_msg_sets_fatal_error) {
    EXPECT_EQ(0, test_log_msg_sets_fatal_error());
}

TEST(report, print11_writes_report) {
    EXPECT_EQ(0, test_print11_writes_report());
}

#endif // REPORT_TESTS_H
