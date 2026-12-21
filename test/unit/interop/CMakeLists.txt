message(STATUS "Creating build system for test/unit/interop")

set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)

add_library(interop_tests
    "interop_bridge.cpp"
    "test_interop.F90"
)

target_link_libraries(interop_tests
    PUBLIC semba-cpp
    PRIVATE semba-types GTest::gtest
)

if(SEMBA_FDTD_ENABLE_MPI)
    target_link_libraries(interop_tests PRIVATE MPI::MPI_Fortran)
endif()
