#----------------------------------------------------------------
# Generated CMake target import file for configuration "RelWithDebInfo".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "libaec::aec-static" for configuration "RelWithDebInfo"
set_property(TARGET libaec::aec-static APPEND PROPERTY IMPORTED_CONFIGURATIONS RELWITHDEBINFO)
set_target_properties(libaec::aec-static PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELWITHDEBINFO "C"
  IMPORTED_LOCATION_RELWITHDEBINFO "${_IMPORT_PREFIX}/lib/aec-static.lib"
  )

list(APPEND _cmake_import_check_targets libaec::aec-static )
list(APPEND _cmake_import_check_files_for_libaec::aec-static "${_IMPORT_PREFIX}/lib/aec-static.lib" )

# Import target "libaec::sz-static" for configuration "RelWithDebInfo"
set_property(TARGET libaec::sz-static APPEND PROPERTY IMPORTED_CONFIGURATIONS RELWITHDEBINFO)
set_target_properties(libaec::sz-static PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELWITHDEBINFO "C"
  IMPORTED_LOCATION_RELWITHDEBINFO "${_IMPORT_PREFIX}/lib/szip-static.lib"
  )

list(APPEND _cmake_import_check_targets libaec::sz-static )
list(APPEND _cmake_import_check_files_for_libaec::sz-static "${_IMPORT_PREFIX}/lib/szip-static.lib" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
