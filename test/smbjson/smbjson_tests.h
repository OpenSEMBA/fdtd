#include <gtest/gtest.h>

extern "C" int test_idchildtable_fhash();
extern "C" int test_idchildtable();

extern "C" int test_cells();
extern "C" int test_mesh_add_get();
extern "C" int test_mesh_add_get_long_list();
extern "C" int test_mesh_node_to_pixel();
extern "C" int test_mesh_polyline_to_linel();

extern "C" int test_parser_ctor();
extern "C" int test_parser_read_mesh();
extern "C" int test_parser_tools_get_children();
extern "C" int test_parser_read_mesh_many_intervals();
extern "C" int test_parser_read_conformal_volume();
extern "C" int test_parser_read_conformal_local_coordinates();
extern "C" int test_parser_reject_conformal_missing_coordinates();
extern "C" int test_parser_reject_conformal_unknown_coordinate();
extern "C" int test_parser_reject_conformal_duplicate_coordinate();
extern "C" int test_parser_reject_conformal_nonpec_material();

extern "C" int test_read_planewave();
extern "C" int test_read_planewave_empty_elementids();
extern "C" int test_read_sgbc();
extern "C" int test_read_dielectricslab();
extern "C" int test_read_lorentz_material();
extern "C" int test_read_thinslot();
extern "C" int test_read_thinslot_ez();
extern "C" int test_read_thinslot_surface();
extern "C" int test_read_thinslot_surface_negativenormal();
extern "C" int test_read_thinslot_zerolength();
extern "C" int test_read_currentinjection();
extern "C" int test_read_sphere();
extern "C" int test_read_airplane();
extern "C" int test_read_mtln();
extern "C" int test_read_towelhanger();
extern "C" int test_read_holland1981();
extern "C" int test_read_holland1981_unshielded();
extern "C" int test_read_connectedwires();
extern "C" int test_read_shieldedpair();
extern "C" int test_read_large_airplane_mtln();
extern "C" int test_read_lumped_fixture();
extern "C" int test_read_lumped_multi_element();
extern "C" int test_read_unshielded_multiwires_multipolar_expansion();

extern "C" int test_read_background_defaults();
extern "C" int test_read_background_set();
extern "C" int test_read_wire_probe_defaults();
extern "C" int test_read_restart_flush_minutes();
extern "C" int test_read_restart_flush_default();
extern "C" int test_read_wire_flavor_default();
extern "C" int test_read_wire_flavor_holland_valid();
extern "C" int test_read_wire_flavor_argument_replaces_input();
extern "C" int test_read_wire_flavor_argument_is_validated();
extern "C" int test_read_wire_flavor_holland_rejects_mtln_problem();
extern "C" int test_read_wire_flavor_holland_rejects_shielded_multiwire();
extern "C" int test_read_wire_flavor_holland_rejects_circuit_terminal();
extern "C" int test_read_wire_flavor_holland_rejects_connector();
extern "C" int test_read_wire_flavor_holland_rejects_transfer_impedance();
extern "C" int test_read_nodal_source_resistance_per_meter();
extern "C" int test_read_nodal_source_total_resistance();
extern "C" int test_read_nodal_source_zero_length();
extern "C" int test_read_nodal_source_non_line_interval();
extern "C" int test_read_nodal_source_one_cell_interval();

TEST(smbjson, idchildtable_fhash)     {EXPECT_EQ(0, test_idchildtable_fhash()); }
TEST(smbjson, idchildtable_add_get)   {EXPECT_EQ(0, test_idchildtable()); }

TEST(smbjson, mesh_cells)                { EXPECT_EQ(0, test_cells()); }
TEST(smbjson, mesh_add_get)              { EXPECT_EQ(0, test_mesh_add_get()); }
TEST(smbjson, mesh_add_get_long_list)    { EXPECT_EQ(0, test_mesh_add_get_long_list()); }
TEST(smbjson, mesh_node_to_pixel)        { EXPECT_EQ(0, test_mesh_node_to_pixel()); }
TEST(smbjson, mesh_polyline_to_linel)    { EXPECT_EQ(0, test_mesh_polyline_to_linel()); }



TEST(smbjson, parser_ctor)               { EXPECT_EQ(0, test_parser_ctor()); }
TEST(smbjson, parser_read_mesh)          { EXPECT_EQ(0, test_parser_read_mesh()); }
TEST(smbjson, parser_tools_get_children) { EXPECT_EQ(0, test_parser_tools_get_children()); }
TEST(smbjson, parser_read_mesh_many_intervals) { EXPECT_EQ(0, test_parser_read_mesh_many_intervals()); }
TEST(smbjson, parser_read_conf_volume)   { EXPECT_EQ(0, test_parser_read_conformal_volume()); }
TEST(smbjson, parser_read_conf_local_coordinates) { EXPECT_EQ(0, test_parser_read_conformal_local_coordinates()); }
TEST(smbjson, parser_reject_conf_missing_coordinates) { EXPECT_EQ(0, test_parser_reject_conformal_missing_coordinates()); }
TEST(smbjson, parser_reject_conf_unknown_coordinate) { EXPECT_EQ(0, test_parser_reject_conformal_unknown_coordinate()); }
TEST(smbjson, parser_reject_conf_duplicate_coordinate) { EXPECT_EQ(0, test_parser_reject_conformal_duplicate_coordinate()); }
TEST(smbjson, parser_reject_conformal_nonpec_material) { EXPECT_EQ(0, test_parser_reject_conformal_nonpec_material()); }
TEST(smbjson, read_planewave)            { EXPECT_EQ(0, test_read_planewave()); }
TEST(smbjson, read_planewave_empty_elementids) { EXPECT_EQ(0, test_read_planewave_empty_elementids()); }
TEST(smbjson, read_dielectricslab)       { EXPECT_EQ(0, test_read_dielectricslab()); }
TEST(smbjson, read_lorentz_material)     { EXPECT_EQ(0, test_read_lorentz_material()); }
TEST(smbjson, read_thinslot)             { EXPECT_EQ(0, test_read_thinslot()); }
TEST(smbjson, read_thinslot_ez)          { EXPECT_EQ(0, test_read_thinslot_ez()); }
TEST(smbjson, read_thinslot_surface)     { EXPECT_EQ(0, test_read_thinslot_surface()); }
TEST(smbjson, read_thinslot_surface_negativeNormal) {
                                           EXPECT_EQ(0, test_read_thinslot_surface_negativenormal()); }
TEST(smbjson, read_thinslot_zeroLength)  { EXPECT_EQ(0, test_read_thinslot_zerolength()); }
TEST(smbjson, read_sgbc)                 { EXPECT_EQ(0, test_read_sgbc()); }
TEST(smbjson, read_sphere)               { EXPECT_EQ(0, test_read_sphere()); }
TEST(smbjson, read_airplane)             { EXPECT_EQ(0, test_read_airplane()); }
TEST(smbjson, read_lumped_fixture)       { EXPECT_EQ(0, test_read_lumped_fixture()); }
TEST(smbjson, read_lumped_multi_element) { EXPECT_EQ(0, test_read_lumped_multi_element()); }
TEST(smbjson, read_background_defaults) { EXPECT_EQ(0, test_read_background_defaults()); }
TEST(smbjson, read_background_set)      { EXPECT_EQ(0, test_read_background_set()); }
TEST(smbjson, read_wire_probe_defaults) { EXPECT_EQ(0, test_read_wire_probe_defaults()); }
TEST(smbjson, read_restart_flush_minutes) { EXPECT_EQ(0, test_read_restart_flush_minutes()); }
TEST(smbjson, read_restart_flush_default) { EXPECT_EQ(0, test_read_restart_flush_default()); }
TEST(smbjson, read_nodal_source_resistance_per_meter) {
                                           EXPECT_EQ(0, test_read_nodal_source_resistance_per_meter()); }
TEST(smbjson, read_nodal_source_total_resistance) {
                                           EXPECT_EQ(0, test_read_nodal_source_total_resistance()); }
TEST(smbjson, read_nodal_source_zero_length) {
                                           EXPECT_EQ(0, test_read_nodal_source_zero_length()); }
TEST(smbjson, read_nodal_source_non_line_interval) {
                                           EXPECT_EQ(0, test_read_nodal_source_non_line_interval()); }
TEST(smbjson, read_nodal_source_one_cell_interval) {
                                           EXPECT_EQ(0, test_read_nodal_source_one_cell_interval()); }

#ifdef CompileWithMTLN
TEST(smbjson, read_towelhanger)             { EXPECT_EQ(0, test_read_towelhanger()); }
TEST(smbjson, read_holland1981_unshielded)  { EXPECT_EQ(0, test_read_holland1981_unshielded()); }
TEST(smbjson, read_connectedwires)          { EXPECT_EQ(0, test_read_connectedwires()); }
TEST(smbjson, read_currentinjection)     { EXPECT_EQ(0, test_read_currentinjection()); }
TEST(smbjson, read_shieldedpair)         { EXPECT_EQ(0, test_read_shieldedpair()); }
TEST(smbjson, read_mtln)                 { EXPECT_EQ(0, test_read_mtln()); }
TEST(smbjson, read_large_airplane_mtln)  { EXPECT_EQ(0, test_read_large_airplane_mtln()); }
TEST(smbjson, read_unshielded_multiwires_multipolar_expansion) {
                                           EXPECT_EQ(0,  test_read_unshielded_multiwires_multipolar_expansion()); }
TEST(smbjson, read_wireFlavor_default_mtln) { EXPECT_EQ(0, test_read_wire_flavor_default()); }
#endif
TEST(smbjson, read_holland1981)             { EXPECT_EQ(0, test_read_holland1981()); }
TEST(smbjson, read_wireFlavor_holland_valid) { EXPECT_EQ(0, test_read_wire_flavor_holland_valid()); }
TEST(smbjson, read_wireFlavor_argument_replaces_input) {
                                           EXPECT_EQ(0, test_read_wire_flavor_argument_replaces_input()); }
TEST(smbjson, read_wireFlavor_argument_is_validated) {
                                           EXPECT_EQ(0, test_read_wire_flavor_argument_is_validated()); }
TEST(smbjson, read_wireFlavor_holland_rejects_mtlnProblem) {
                                           EXPECT_EQ(0, test_read_wire_flavor_holland_rejects_mtln_problem()); }
TEST(smbjson, read_wireFlavor_holland_rejects_shieldedMultiwire) {
                                           EXPECT_EQ(0, test_read_wire_flavor_holland_rejects_shielded_multiwire()); }
TEST(smbjson, read_wireFlavor_holland_rejects_circuitTerminal) {
                                           EXPECT_EQ(0, test_read_wire_flavor_holland_rejects_circuit_terminal()); }
TEST(smbjson, read_wireFlavor_holland_rejects_connector) {
                                           EXPECT_EQ(0, test_read_wire_flavor_holland_rejects_connector()); }
TEST(smbjson, read_wireFlavor_holland_rejects_transferImpedance) {
                                           EXPECT_EQ(0, test_read_wire_flavor_holland_rejects_transfer_impedance()); }
