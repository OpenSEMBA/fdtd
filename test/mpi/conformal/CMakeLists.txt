message(STATUS "Creating build system for test/mpi/conformal")

add_executable(z_neighbour_exchange_mpi_test "test_z_neighbour_exchange.F90")
target_link_libraries(z_neighbour_exchange_mpi_test PRIVATE semba-outputs semba-reports MPI::MPI_Fortran)
set_target_properties(z_neighbour_exchange_mpi_test PROPERTIES LINKER_LANGUAGE Fortran)

add_test(
    NAME conformal_z_neighbour_exchange
    COMMAND ${MPIEXEC_EXECUTABLE}
        ${MPIEXEC_NUMPROC_FLAG} 3
        ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:z_neighbour_exchange_mpi_test>
        ${MPIEXEC_POSTFLAGS}
)
set_tests_properties(
    conformal_z_neighbour_exchange
    PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120
)
