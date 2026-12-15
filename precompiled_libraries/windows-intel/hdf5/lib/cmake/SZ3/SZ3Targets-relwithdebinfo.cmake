#----------------------------------------------------------------
# Generated CMake target import file for configuration "RelWithDebInfo".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "SZ3::zstd" for configuration "RelWithDebInfo"
set_property(TARGET SZ3::zstd APPEND PROPERTY IMPORTED_CONFIGURATIONS RELWITHDEBINFO)
set_target_properties(SZ3::zstd PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELWITHDEBINFO "C"
  IMPORTED_LOCATION_RELWITHDEBINFO "${_IMPORT_PREFIX}/lib/sz3_zstd.lib"
  )

list(APPEND _cmake_import_check_targets SZ3::zstd )
list(APPEND _cmake_import_check_files_for_SZ3::zstd "${_IMPORT_PREFIX}/lib/sz3_zstd.lib" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
