message(STATUS "Creating build system for test/smbjson")

add_library (smbjson_test_fortran 
    "smbjson_testingTools.F90" 
    "test_idchildtable.F90"
    "test_cells.F90"
    "test_mesh.F90"
    "test_parser.F90"    
    "test_read_planewave.F90"
    "test_read_dielectricSlab.F90"
    "test_read_lorentz.F90"
    "test_read_dispersive.F90"
    "test_read_thinSlot.F90"
    "test_read_thinSlot_ez.F90"
    "test_read_thinSlot_surface.F90"
    "test_read_sgbc.F90"
    "test_read_currentInjection.F90"
    "test_read_nodal_source_resistance.F90"
    "test_read_nodal_source_intervals.F90"
    "test_read_sphere.F90"
    "test_read_airplane.F90"
    "test_read_lumped_fixture.F90"
    "test_read_lumped_multi_element.F90"
    "test_read_background.F90"
    "test_read_wire_probe_defaults.F90"
    "test_read_restart_flush.F90"
)
if(SEMBA_FDTD_ENABLE_MTLN)
    target_sources(smbjson_test_fortran PRIVATE
        "test_read_holland1981_unshielded.F90"
        "test_read_connectedWires.F90"
        "test_read_shieldedPair.F90"
        "test_read_mtln.F90"
        "test_read_large_airplane_mtln.F90"
        "test_read_unshielded_multiwires_multipolar_expansion.F90"
        "test_read_towelHanger.F90"
    )
else()
    target_sources(smbjson_test_fortran PRIVATE
        "test_read_nodal_source_resistance.F90"
        "test_read_holland1981.F90"
    )
endif()


target_link_libraries(smbjson_test_fortran
    smbjson 
    fhash 

    ${JSONFORTRAN_LIB}
)
if(SEMBA_FDTD_ENABLE_MTLN)
    target_link_libraries(smbjson_test_fortran mtlnsolver)
endif()

add_library(smbjson_tests "smbjson_tests.cpp")

target_link_libraries(smbjson_tests
    smbjson 
    smbjson_test_fortran
    GTest::gtest
)
