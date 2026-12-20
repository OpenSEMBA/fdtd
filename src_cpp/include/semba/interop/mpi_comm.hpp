#ifndef SEMBA_INTEROP_MPI_COMM_HPP
#define SEMBA_INTEROP_MPI_COMM_HPP

#ifdef CompileWithMPI

// Use only the MPI C API, without introducing a link dependency on the
// optional MPI C++ bindings.
#ifndef MPICH_SKIP_MPICXX
#define MPICH_SKIP_MPICXX 1
#endif
#ifndef OMPI_SKIP_MPICXX
#define OMPI_SKIP_MPICXX 1
#endif
#include <mpi.h>

namespace semba::interop {

// Fortran passes communicators as integer handles (MPI_COMM_WORLD,
// SUBCOMM_MPI, ...); extern "C" functions take them as MPI_Fint and convert
// them here before calling the MPI C API.
inline MPI_Comm comm_from_fortran(MPI_Fint handle) noexcept
{
    return MPI_Comm_f2c(handle);
}

// Like comm_from_fortran, but a handle of 0 (a communicator that was never
// set, such as SUBCOMM_MPI before it is assigned) means MPI_COMM_WORLD.
// Open MPI uses 0 for MPI_COMM_WORLD, while for Intel MPI it is invalid.
inline MPI_Comm comm_or_world(MPI_Fint handle) noexcept
{
    return handle == 0 ? MPI_COMM_WORLD : MPI_Comm_f2c(handle);
}

inline MPI_Fint comm_to_fortran(MPI_Comm comm) noexcept
{
    return MPI_Comm_c2f(comm);
}

} // namespace semba::interop

#endif // CompileWithMPI

#endif // SEMBA_INTEROP_MPI_COMM_HPP
