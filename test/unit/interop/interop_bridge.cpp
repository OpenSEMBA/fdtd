// C++ functions called by the Fortran tests in test_interop.F90. Together they
// exercise the Fortran -> C++ -> Fortran path through the interop helpers.

#include "semba/interop/array_view.hpp"
#include "semba/interop/error.hpp"
#include "semba/interop/fortran_string.hpp"
#include "semba/interop/mpi_comm.hpp"
#include "semba/interop/real.hpp"

#include <cctype>
#include <cstdint>
#include <string>

using semba::real_t;
using semba::interop::ArrayView;
using semba::interop::guard;
using semba::interop::InteropError;

extern "C" {

// Sums a rank-3 real_t array through its Fortran indices, then scales every
// element in place so that Fortran can check that the view is not a copy.
int interop_test_scale_view(semba_array_view_t raw, real_t factor, double* sum)
{
    return guard([&] {
        const auto field = ArrayView<real_t, 3>::from(raw);
        double total = 0.0;
        for (std::int64_t k = field.lower(2); k <= field.upper(2); ++k) {
            for (std::int64_t j = field.lower(1); j <= field.upper(1); ++j) {
                for (std::int64_t i = field.lower(0); i <= field.upper(0); ++i) {
                    total += field(i, j, k);
                    field(i, j, k) *= factor;
                }
            }
        }
        *sum = total;
    });
}

// Reads one element of a rank-3 real_t array with bounds checking.
int interop_test_element(semba_array_view_t raw, std::int64_t i, std::int64_t j,
                         std::int64_t k, real_t* element)
{
    return guard([&] { *element = ArrayView<real_t, 3>::from(raw).at(i, j, k); });
}

// Writes the upper-case version of a Fortran string into a Fortran buffer.
int interop_test_upper_case(const char* text, size_t textLength, char* buffer, size_t bufferLength)
{
    return guard([&] {
        std::string upper(semba::interop::from_fortran(text, textLength));
        for (char& c : upper) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        if (!semba::interop::to_fortran(upper, buffer, bufferLength)) {
            throw InteropError(SEMBA_ERR_OUT_OF_RANGE, "buffer too short for '" + upper + "'");
        }
    });
}

// Calls back into Fortran count times.
int interop_test_call_back(void (*callback)(std::int32_t, double), std::int32_t count)
{
    return guard([&] {
        if (callback == nullptr) {
            throw std::invalid_argument("no callback");
        }
        for (std::int32_t n = 1; n <= count; ++n) {
            callback(n, 0.5 * n);
        }
    });
}

#ifdef CompileWithMPI
// Size of a communicator received as a Fortran handle.
int interop_test_comm_size(MPI_Fint comm, int* commSize)
{
    return guard([&] {
        if (MPI_Comm_size(semba::interop::comm_from_fortran(comm), commSize) != MPI_SUCCESS) {
            throw InteropError(SEMBA_ERR_MPI, "MPI_Comm_size failed");
        }
    });
}
#endif

} // extern "C"
