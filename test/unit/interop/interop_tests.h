#ifndef INTEROP_TESTS_H
#define INTEROP_TESTS_H

#include <gtest/gtest.h>

#include "semba/interop/array_view.hpp"
#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" {
    int test_interop_array_view();
    int test_interop_reports_errors();
    int test_interop_strings();
    int test_interop_callback();
    int test_interop_real_bytes();
#ifdef CompileWithMPI
    int test_interop_mpi_comm();
#endif
}

namespace interop_test {

inline semba_array_view_t describe(void* data, std::int32_t kind,
                                   std::vector<std::int64_t> lower,
                                   std::vector<std::int64_t> extent)
{
    semba_array_view_t raw{};
    raw.data = data;
    raw.element_kind = kind;
    raw.rank = static_cast<std::int32_t>(lower.size());
    for (std::size_t d = 0; d < lower.size(); ++d) {
        raw.lower[d] = lower[d];
        raw.extent[d] = extent[d];
    }
    return raw;
}

} // namespace interop_test

TEST(interop, array_view_uses_fortran_bounds_and_column_major_order)
{
    // Fortran array a(0:2, -1:0): a(i, j) is stored at (i - 0) + 3 * (j + 1).
    std::vector<double> storage{0, 1, 2, 3, 4, 5};
    const auto raw = interop_test::describe(storage.data(), SEMBA_ELEMENT_FLOAT64, {0, -1}, {3, 2});
    const auto view = semba::interop::ArrayView<double, 2>::from(raw);

    EXPECT_EQ(6, view.size());
    EXPECT_EQ(0, view.lower(0));
    EXPECT_EQ(2, view.upper(0));
    EXPECT_EQ(-1, view.lower(1));
    EXPECT_EQ(0, view.upper(1));
    EXPECT_EQ(0.0, view(0, -1));
    EXPECT_EQ(2.0, view(2, -1));
    EXPECT_EQ(3.0, view(0, 0));
    EXPECT_EQ(5.0, view.at(2, 0));

    view(1, 0) = 40.0;
    EXPECT_EQ(40.0, storage[4]);
}

TEST(interop, array_view_at_rejects_out_of_bounds_indices)
{
    std::vector<float> storage(4);
    const auto raw = interop_test::describe(storage.data(), SEMBA_ELEMENT_FLOAT32, {1}, {4});
    const auto view = semba::interop::ArrayView<float, 1>::from(raw);

    EXPECT_NO_THROW(view.at(4));
    try {
        view.at(5);
        FAIL() << "expected an InteropError";
    } catch (const semba::interop::InteropError& error) {
        EXPECT_EQ(SEMBA_ERR_OUT_OF_RANGE, error.status());
    }
}

TEST(interop, array_view_checks_its_description)
{
    using semba::interop::ArrayView;
    using semba::interop::InteropError;
    std::vector<std::int32_t> storage(6);

    auto raw = interop_test::describe(storage.data(), SEMBA_ELEMENT_INT32, {1, 1}, {2, 3});
    EXPECT_NO_THROW((ArrayView<std::int32_t, 2>::from(raw)));
    EXPECT_THROW((ArrayView<float, 2>::from(raw)), InteropError);
    EXPECT_THROW((ArrayView<std::int32_t, 3>::from(raw)), InteropError);

    raw.data = nullptr;
    EXPECT_THROW((ArrayView<std::int32_t, 2>::from(raw)), InteropError);

    const auto empty = interop_test::describe(nullptr, SEMBA_ELEMENT_INT32, {1, 1}, {0, 3});
    EXPECT_EQ(0, (ArrayView<std::int32_t, 2>::from(empty).size()));

    const auto unassociated = interop_test::describe(nullptr, SEMBA_ELEMENT_NONE, {}, {});
    EXPECT_THROW((ArrayView<std::int32_t, 1>::from(unassociated)), InteropError);
}

TEST(interop, fortran_strings_are_trimmed_and_padded)
{
    using semba::interop::from_fortran;
    using semba::interop::to_fortran;

    const char fortranText[] = {'a', 'b', ' ', 'c', ' ', ' '};
    EXPECT_EQ("ab c", from_fortran(fortranText, sizeof(fortranText)));
    EXPECT_EQ("", from_fortran("   ", 3));
    EXPECT_EQ("", from_fortran(nullptr, 4));

    char buffer[6];
    EXPECT_TRUE(to_fortran("abc", buffer, sizeof(buffer)));
    EXPECT_EQ("abc   ", std::string(buffer, sizeof(buffer)));
    EXPECT_FALSE(to_fortran("abcdefgh", buffer, sizeof(buffer)));
    EXPECT_EQ("abcdef", std::string(buffer, sizeof(buffer)));
}

TEST(interop, guard_turns_exceptions_into_status_codes)
{
    using semba::interop::guard;
    using semba::interop::InteropError;
    using semba::interop::last_error;

    EXPECT_EQ(SEMBA_OK, guard([] {}));
    EXPECT_EQ("", last_error());

    EXPECT_EQ(SEMBA_ERR_IO, guard([] { throw InteropError(SEMBA_ERR_IO, "cannot open"); }));
    EXPECT_EQ("cannot open", last_error());

    EXPECT_EQ(SEMBA_ERR_INVALID_ARGUMENT, guard([] { throw std::invalid_argument("bad"); }));
    EXPECT_EQ(SEMBA_ERR_OUT_OF_RANGE, guard([] { throw std::out_of_range("far"); }));
    EXPECT_EQ(SEMBA_ERR_INTERNAL, guard([] { throw std::runtime_error("boom"); }));
    EXPECT_EQ("boom", last_error());
    EXPECT_EQ(SEMBA_ERR_INTERNAL, guard([] { throw 42; }));

    EXPECT_EQ(SEMBA_OK, guard([] {}));
    EXPECT_EQ("", last_error());
}

TEST(interop, fortran_array_view_round_trip)
{
    EXPECT_EQ(0, test_interop_array_view());
}

TEST(interop, fortran_receives_cpp_errors)
{
    EXPECT_EQ(0, test_interop_reports_errors());
}

TEST(interop, fortran_string_round_trip)
{
    EXPECT_EQ(0, test_interop_strings());
}

TEST(interop, cpp_calls_back_into_fortran)
{
    EXPECT_EQ(0, test_interop_callback());
}

TEST(interop, cpp_real_matches_fortran_rkind)
{
    EXPECT_EQ(0, test_interop_real_bytes());
}

#ifdef CompileWithMPI
TEST(interop, fortran_communicator_converts_to_cpp)
{
    EXPECT_EQ(0, test_interop_mpi_comm());
}
#endif

#endif // INTEROP_TESTS_H
