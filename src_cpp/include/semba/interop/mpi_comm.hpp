#ifndef SEMBA_INTEROP_MPI_COMM_HPP
#define SEMBA_INTEROP_MPI_COMM_HPP

#ifdef CompileWithMPI

#include <mpi.h>

namespace semba::interop {

// Fortran passes communicators as integer handles (MPI_COMM_WORLD,
// SUBCOMM_MPI, ...); extern "C" functions take them as MPI_Fint and convert
// them here before calling the MPI C API.
inline MPI_Comm comm_from_fortran(MPI_Fint handle) noexcept
{
    return MPI_Comm_f2c(handle);
}

inline MPI_Fint comm_to_fortran(MPI_Comm comm) noexcept
{
    return MPI_Comm_c2f(comm);
}

} // namespace semba::interop

#endif // CompileWithMPI

#endif // SEMBA_INTEROP_MPI_COMM_HPP
