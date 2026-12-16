message(STATUS "Creating build system for semba-cpp")

# C++ side of the Fortran to C++ migration (#550). C++ exposes extern "C"
# functions declared in include/semba; Fortran calls them through the bind(c)
# interfaces in the *.F90 files of this library and of the Fortran wrappers.
add_library(semba-cpp
	"interop/interop.cpp"
	"interop/cpp_interop.F90"
	"report/logger.cpp"
	"utils/filesystem.cpp"
	"utils/system_memory.cpp"
	"memory/memory_budget.cpp"
)
target_include_directories(semba-cpp PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_features(semba-cpp PUBLIC cxx_std_17)
set_target_properties(semba-cpp PROPERTIES CXX_EXTENSIONS OFF)
if(NOT WIN32)
	target_compile_options(semba-cpp PRIVATE
		$<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wpedantic>)
endif()
if(WIN32)
	target_link_libraries(semba-cpp PRIVATE psapi)
endif()

if(SEMBA_FDTD_ENABLE_MPI)
	find_package(MPI REQUIRED COMPONENTS C)
	target_link_libraries(semba-cpp PUBLIC MPI::MPI_C)
endif()
