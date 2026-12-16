#ifndef MEMORY_TESTS_H
#define MEMORY_TESTS_H

#include <gtest/gtest.h>

#include "semba/memory/memory_budget.hpp"
#include "semba/utils/system_memory.hpp"

#include <cstdint>

#ifdef CompileWithMPI
#include <mpi.h>
#endif

extern "C" {
    int test_memory_amount_format();
    int test_solver_memory_estimate();
    int test_system_memory_probe();
    int test_memory_failure_message();
    int test_cpml_estimate();
    int test_holland_wire_estimate();
    int test_conformal_estimate();
#ifndef CompileWithStochastic
    int test_sgbc_estimate();
    int test_parallel_info();
#endif
}

TEST(memory, amount_format) {
    EXPECT_EQ(0, test_memory_amount_format());
}

TEST(memory, solver_estimate) {
    EXPECT_EQ(0, test_solver_memory_estimate());
}

TEST(memory, system_probe) {
    EXPECT_EQ(0, test_system_memory_probe());
}

TEST(memory, failure_message) {
    EXPECT_EQ(0, test_memory_failure_message());
}

TEST(memory, cpml_estimate) {
    EXPECT_EQ(0, test_cpml_estimate());
}

TEST(memory, holland_wire_estimate) {
    EXPECT_EQ(0, test_holland_wire_estimate());
}

TEST(memory, conformal_estimate) {
    EXPECT_EQ(0, test_conformal_estimate());
}

#ifndef CompileWithStochastic
TEST(memory, sgbc_estimate) {
    EXPECT_EQ(0, test_sgbc_estimate());
}
#endif

TEST(memory, parallel_info) {
    EXPECT_EQ(0, test_parallel_info());
}

namespace memory_test {

// Fortran handle of the world communicator, or 0 without MPI. The budget is
// shared by the ranks of a node, so the expected values assume one rank.
inline int world_comm()
{
#ifdef CompileWithMPI
    return static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD));
#else
    return 0;
#endif
}

inline bool single_rank()
{
#ifdef CompileWithMPI
    int ranks = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    return ranks == 1;
#else
    return true;
#endif
}

inline semba::utils::SystemMemory memory_with_available(std::int64_t available)
{
    semba::utils::SystemMemory memory;
    memory.availableBytes = available;
    memory.residentBytes = 100;
    memory.virtualBytes = 100;
    memory.processLimitBytes = 0;
    return memory;
}

} // namespace memory_test

TEST(memory_cpp, amount_format)
{
    using semba::memory::format_memory_amount;
    EXPECT_EQ("1.0 GB", format_memory_amount(1073741824));
    EXPECT_EQ("1.5 GB", format_memory_amount(1610612736));
    EXPECT_EQ("1.0 MB", format_memory_amount(1048576));
    EXPECT_EQ("0.0 KB", format_memory_amount(0));
    EXPECT_EQ("2.0 KB", format_memory_amount(2048));
}

TEST(memory_cpp, failure_message)
{
    semba::memory::MemoryVerdict verdict;
    verdict.commSize = 1;
    verdict.requiredBytes = 51754345988;
    verdict.availableBytes = 33715493274;
    EXPECT_EQ("Not enough memory to run the simulation.\n"
              "  Required:  48.2 GB\n"
              "  Available:  31.4 GB",
              semba::memory::format_memory_verdict_message(verdict, "before time stepping"));

    verdict.commSize = 4;
    verdict.offenderRank = 3;
    verdict.offenderNode = "node03";
    EXPECT_EQ("Not enough memory on rank 3 (node03). [before SGBC initialization]\n"
              "  Required by process:  48.2 GB\n"
              "  Available to process:  31.4 GB",
              semba::memory::format_memory_verdict_message(verdict, "before SGBC initialization"));
}

TEST(memory_cpp, budget_fits_or_reports_the_shortfall)
{
    if (!memory_test::single_rank()) {
        GTEST_SKIP() << "expected values assume a single rank";
    }
    using semba::memory::evaluate_memory_budget;
    const auto memory = memory_test::memory_with_available(1000);

    auto verdict = evaluate_memory_budget(100, memory, memory_test::world_comm());
    EXPECT_TRUE(verdict.checked);
    EXPECT_TRUE(verdict.fits);
    EXPECT_EQ(100, verdict.requiredBytes);
    EXPECT_EQ(1000, verdict.availableBytes);
    EXPECT_EQ(0, verdict.shortfallBytes);

    verdict = evaluate_memory_budget(2500, memory, memory_test::world_comm());
    EXPECT_TRUE(verdict.checked);
    EXPECT_FALSE(verdict.fits);
    EXPECT_EQ(1500, verdict.shortfallBytes);
    EXPECT_EQ(0, verdict.offenderRank);
    EXPECT_FALSE(verdict.offenderNode.empty());
}

TEST(memory_cpp, process_limit_caps_the_headroom)
{
    if (!memory_test::single_rank()) {
        GTEST_SKIP() << "expected values assume a single rank";
    }
    auto memory = memory_test::memory_with_available(1000);
    memory.processLimitBytes = 500;
    memory.virtualBytes = 200;

    const auto verdict = semba::memory::evaluate_memory_budget(350, memory, memory_test::world_comm());
    EXPECT_EQ(300, verdict.availableBytes);
    EXPECT_FALSE(verdict.fits);
    EXPECT_EQ(50, verdict.shortfallBytes);
}

TEST(memory_cpp, unknown_memory_skips_the_check)
{
    semba::utils::SystemMemory memory;
    const auto verdict = semba::memory::evaluate_memory_budget(100, memory, memory_test::world_comm());
    EXPECT_FALSE(verdict.checked);
    EXPECT_TRUE(verdict.fits);
}

TEST(memory_cpp, system_probe)
{
    const auto memory = semba::utils::read_system_memory();
#if defined(__linux__) || defined(_WIN32)
    ASSERT_TRUE(memory.totalBytes.has_value());
    ASSERT_TRUE(memory.availableBytes.has_value());
    ASSERT_TRUE(memory.residentBytes.has_value());
    ASSERT_TRUE(memory.virtualBytes.has_value());
    EXPECT_FALSE(semba::utils::host_name().empty());
#endif
    ASSERT_TRUE(memory.processLimitBytes.has_value());
    EXPECT_GE(*memory.processLimitBytes, 0);
    if (memory.totalBytes) {
        EXPECT_GT(*memory.totalBytes, 0);
    }
    if (memory.availableBytes) {
        EXPECT_GE(*memory.availableBytes, 0);
        if (memory.totalBytes) {
            EXPECT_LE(*memory.availableBytes, *memory.totalBytes);
        }
    }
    if (memory.residentBytes) {
        EXPECT_GT(*memory.residentBytes, 0);
        if (memory.totalBytes) {
            EXPECT_LE(*memory.residentBytes, *memory.totalBytes);
        }
    }
    if (memory.virtualBytes) {
        EXPECT_GT(*memory.virtualBytes, 0);
    }
#if defined(__linux__)
    // VmSize bounds the resident set on Linux only; see SystemMemory::virtualBytes.
    if (memory.residentBytes && memory.virtualBytes) {
        EXPECT_LE(*memory.residentBytes, *memory.virtualBytes);
    }
#endif

    const auto roundTrip = semba::utils::from_c(semba::utils::to_c(memory));
    EXPECT_EQ(memory.totalBytes, roundTrip.totalBytes);
    EXPECT_EQ(memory.availableBytes, roundTrip.availableBytes);
    EXPECT_EQ(memory.processLimitBytes, roundTrip.processLimitBytes);
}

#endif // MEMORY_TESTS_H
