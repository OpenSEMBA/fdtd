from test.utils.utils import *
from pathlib import Path
import re


def assert_current_movie_has_tag_number(solver, expected_tags=None):
    import h5py

    xdmf_path = Path(solver.getCurrentMovie())
    hdf_path = xdmf_path.with_suffix(".h5")
    xdmf_contents = xdmf_path.read_text()

    assert xdmf_path.is_file()
    assert hdf_path.is_file()
    tag_match = re.search(
        r'<Attribute Name="tagnumber".*?/attributes/(a\d+)/values',
        xdmf_contents,
        re.DOTALL,
    )
    assert tag_match is not None
    with h5py.File(hdf_path, "r") as hdf_file:
        tag_values = hdf_file[f"attributes/{tag_match.group(1)}/values"][()]
        for coordinates, expected_tag in (expected_tags or {}).items():
            assert tag_values[coordinates] == expected_tag


def current_movie_geometry_tag_counts(solver):
    import h5py

    geometry_path = Path(solver.getCurrentMovieGeometry())
    assert geometry_path.is_file()
    with h5py.File(geometry_path.with_suffix(".h5"), "r") as hdf_file:
        tags = hdf_file["attributes/a0001/values"][()]
    values, counts = np.unique(tags, return_counts=True)
    return dict(zip(values, counts))


def current_movie_geometry_all_tag_counts(solver):
    import h5py

    geometry_path = Path(solver.getCurrentMovieGeometry())
    attribute_ids = re.findall(
        r'<Attribute Name="tagnumber".*?/attributes/(a\d+)/values',
        geometry_path.read_text(),
        re.DOTALL,
    )
    with h5py.File(geometry_path.with_suffix(".h5"), "r") as hdf_file:
        tags = np.concatenate(
            [hdf_file[f"attributes/{attribute_id}/values"][()] for attribute_id in attribute_ids]
        )
    values, counts = np.unique(tags, return_counts=True)
    return dict(zip(values, counts))


@pytest.mark.planewave
def test_fdtd_set_new_folder_to_run(tmp_path):
    input_filename = os.path.join(CASES_FOLDER, "planewave", "pw-in-box.fdtd.json")
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()

@pytest.mark.planewave
def test_report_contains_parallel_configuration(tmp_path):
    input_filename = os.path.join(CASES_FOLDER, "planewave", "pw-in-box.fdtd.json")
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()

    report = Path(tmp_path) / f"{solver.getCaseName()}_Report.txt"
    assert report.is_file()
    text = report.read_text()
    assert "Parallel configuration:" in text
    assert "MPI processes:" in text
    assert "OpenMP threads per process:" in text


@pytest.mark.planewave
def test_fdtd_with_string_args(tmp_path):
    input_filename = os.path.join(CASES_FOLDER, "planewave", "pw-in-box.fdtd.json")
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path, flags="-h")
    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.planewave
def test_fdtd_with_mpi_run(tmp_path):
    input_filename = os.path.join(CASES_FOLDER, "planewave", "pw-in-box.fdtd.json")
    solver = FDTD(
        input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-h"],
        mpi_command="mpirun -np 2",
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()


@pytest.mark.planewave
def test_fdtd_clean_up_after_run(tmp_path):
    input = CASES_FOLDER + "planewave/pw-in-box.fdtd.json"
    solver = FDTD(input, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    solver["general"]["numberOfSteps"] = 1

    solver.run()

    solved_probe_files = solver.getSolvedProbeFolders("inbox")
    assert len(solved_probe_files) == 2
    assert all(os.path.isfile(path) for path in solved_probe_files)

    solver.cleanUp()

    assert all(not os.path.exists(path) for path in solved_probe_files)


@pytest.mark.planewave
def test_fdtd_scalar_probe_discovery_returns_only_dat_output(tmp_path):
    input = CASES_FOLDER + "planewave/pw-in-box.fdtd.json"
    solver = FDTD(input, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1
    solver.run()

    probe_folders = solver.getSolvedProbeFolders("inbox")

    assert len(probe_folders) == 2
    probes = [Probe(path) for path in probe_folders]
    assert {probe.domainType for probe in probes} == {"time", "frequency"}
    assert all(probe.getDatFile() is not None for probe in probes)
    assert all(probe.getBinFile() is None for probe in probes)


@pytest.mark.planewave
def test_fdtd_clean_up_does_not_delete_other_cases_files(tmp_path):
    input = CASES_FOLDER + "planewave/pw-in-box.fdtd.json"
    solver = FDTD(input, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    case_name = solver.getCaseName()
    other_case_name = "other_case.fdtd"

    own_file = os.path.join(str(tmp_path), case_name + "_probe_Ex_1_2_3.dat")
    other_file = os.path.join(str(tmp_path), other_case_name + "_probe_Ex_1_2_3.dat")
    own_pvtu = os.path.join(str(tmp_path), case_name + "__MAP.pvtu")
    other_pvtu = os.path.join(str(tmp_path), other_case_name + "__MAP.pvtu")

    open(own_file, "w").close()
    open(other_file, "w").close()
    open(own_pvtu, "w").close()
    open(other_pvtu, "w").close()

    solver.cleanUp()

    assert not os.path.isfile(own_file)
    assert os.path.isfile(other_file)
    assert not os.path.isfile(own_pvtu)
    assert os.path.isfile(other_pvtu)


@pytest.mark.wires
@pytest.mark.termination
def test_holland_case_checking_number_of_outputs_single_wire(tmp_path):
    input_filename = CASES_FOLDER + "holland/holland1981.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    number_of_steps = 10
    solver["general"]["numberOfSteps"] = number_of_steps

    solver["materials"][0] = createWire(id=1, r=0.02)
    solver.run()

    probe_files = solver.getSolvedProbeFolders("mid_point")

    assert len(probe_files) == 1
    output_probe = Probe(probe_files[0])
    assert len(output_probe["current"]) == 11


@no_mtln_skip
@pytest.mark.mtln
@pytest.mark.wires
@pytest.mark.multiwire
@pytest.mark.termination
def test_holland_case_checking_number_of_outputs_wire(tmp_path):
    input_filename = CASES_FOLDER + "holland/holland1981.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    number_of_steps = 10
    solver["general"]["numberOfSteps"] = number_of_steps

    solver["materials"][0] = createWire(id=1, r=0.02)
    solver.run()

    probe_files = solver.getSolvedProbeFolders("mid_point")

    assert len(probe_files) == 1
    output_probe = Probe(probe_files[0])
    assert len(output_probe["current"]) == 11


@no_mtln_skip
@pytest.mark.mtln
@pytest.mark.wires
@pytest.mark.multiwire
@pytest.mark.termination
def test_holland_case_checking_number_of_outputs_unshielded(tmp_path):
    input_filename = CASES_FOLDER + "holland/holland1981.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    number_of_steps = 10
    solver["general"]["numberOfSteps"] = number_of_steps
    solver["materials"][0] = createUnshieldedWire(
        id=1, lpul=6.52188703e-08, cpul=1.7060247700000001e-10
    )
    expected_output_filename = "holland1981.fdtd_mid_point_single_wire_I_11_11_12.dat"
    solver.run()

    probe_files = solver.getSolvedProbeFolders("mid_point")

    assert len(probe_files) == 1
    output_probe = Probe(probe_files[0])
    assert len(output_probe["current"]) == 11


@mtln_skip
@pytest.mark.wires
@pytest.mark.probes
@pytest.mark.termination
def test_towel_hanger_case_creates_output_probes(tmp_path):
    input_filename = CASES_FOLDER + "towelHanger/towelHanger.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    probe_start = solver.getSolvedProbeFolders("wire_start")
    probe_mid = solver.getSolvedProbeFolders("wire_mid")
    probe_end = solver.getSolvedProbeFolders("wire_end")

    assert len(probe_start) == 1
    assert len(probe_mid) == 1
    assert len(probe_end) == 1

    assert "towelHanger.fdtd_wire_start_Wz_27_25_30_s3_tm.dat" == Path(probe_start[0]).name
    assert "towelHanger.fdtd_wire_mid_Wx_35_25_32_s13_tm.dat" == Path(probe_mid[0]).name
    assert "towelHanger.fdtd_wire_end_Wz_43_25_30_s22_tm.dat" == Path(probe_end[0]).name
    assert countLinesInFile(Probe(probe_start[0]).getDatFile()) == 3
    assert countLinesInFile(Probe(probe_mid[0]).getDatFile()) == 3
    assert countLinesInFile(Probe(probe_end[0]).getDatFile()) == 3


@pytest.mark.wires
def test_simple_cabin_initialization(tmp_path):
    input_filename = CASES_FOLDER + "simple_cabin/simple_cabin.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    fn = CASES_FOLDER + 'simple_cabin/simple_cabin.fdtd.json'
    solver = FDTD(input_filename=fn,
                  path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path)
    solver.run()


    assert solver.hasFinishedSuccessfully()


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.wires
def test_simple_cabin_initialization_with_mpi(tmp_path):
    fn = CASES_FOLDER + 'simple_cabin/simple_cabin.fdtd.json'
    solver = FDTD(fn,
                  path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path,
                  flags=['-mapvtk'],
                  mpi_command='mpirun -np 2')
    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)


@pytest.mark.probes
@pytest.mark.hdf
@pytest.mark.farfield
def test_sphere_case_with_far_field_probe_launches(tmp_path):
    input_filename = CASES_FOLDER + "sphere/sphere.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1
    solver["probes"][0]["domain"]["numberOfFrequencies"] = 1
    solver["mesh"]["grid"]["numberOfCells"] = [4, 4, 4]
    solver["mesh"]["elements"] = solver["mesh"]["elements"][:2]
    solver["mesh"]["elements"][0]["intervals"] = [[[0, 0, 0], [4, 4, 4]]]
    solver["mesh"]["elements"][1]["intervals"] = [[[1, 1, 1], [3, 3, 3]]]
    solver["materialAssociations"][:] = []

    solver.run()

    far_field_files = solver.getSolvedProbeFolders("farfield")
    assert len(far_field_files) == 1
    far_field_probe = Probe(far_field_files[0])
    assert far_field_probe.case_name == "sphere"
    assert far_field_probe.type == "farField"
    assert np.all(far_field_probe.cell_init == np.array([1, 1, 1]))

    movie_folders = solver.getSolvedProbeFolders("electric_field_movie")
    assert len(movie_folders) == 1
    movie_probe = Probe(movie_folders[0])
    assert movie_probe.getXDMFFile() is not None
    assert movie_probe.case_name == "sphere"
    assert movie_probe.type == "movie"
    assert np.all(movie_probe.cell_init == np.array([1, 1, 1]))


@pytest.mark.thinSlot
@pytest.mark.vtk
def test_map_vtk_includes_thin_slot_geometry(tmp_path):
    input_filename = CASES_FOLDER + "slotted_box/slotted_box.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )

    # Embedded straight slots retain one thin-slot edge and face per cell.
    assert line_media_dict.get(4.5, 0) == 10
    n_slot_faces = sum(count for mt, count in face_media_dict.items() if mt >= 400.0)
    assert n_slot_faces == 10


@pytest.mark.thinSlot
@pytest.mark.vtk
def test_map_vtk_discontinuous_thin_slot_rectangle_bounds(tmp_path):
    """Discontinuous Ex/Ez rectangle remains inside the designed footprint."""
    import pyvista as pv

    input_filename = CASES_FOLDER + "thin_slot_rectangle/thin_slot_rectangle.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    # In the corner neighbourhoods, thin E edges are exactly the boundaries
    # shared by two thin H faces.
    assert line_media_dict.get(4.5, 0) == 48
    n_slot_faces = sum(count for mt, count in face_media_dict.items() if mt >= 400.0)
    assert n_slot_faces == 48

    # Designed rectangle polyline on y=10: x,z in [14,26] (cell indices)
    origin = np.array(solver["mesh"]["grid"]["origin"], dtype=float)
    dx = float(solver["mesh"]["grid"]["steps"]["x"][0])
    designed_min = origin + np.array([14, 10, 14], dtype=float) * dx
    designed_max = origin + np.array([26, 10, 26], dtype=float) * dx
    # Element at index N spans to node N+1; last cell starts at 25 for a [14,26] side
    yee_tol = dx * 1.001
    f32_tol = 1e-5

    ugrid = pv.UnstructuredGrid(vtk_map_filename)
    mt = ugrid.cell_data["mediatype"]
    slot_line_idx = np.where((ugrid.celltypes == 3) & np.isclose(mt, 4.5))[0]
    assert len(slot_line_idx) == 48

    pts = np.vstack([ugrid.get_cell(int(ci)).points for ci in slot_line_idx])
    assert pts[:, 0].min() >= designed_min[0] - f32_tol
    assert pts[:, 0].max() <= designed_max[0] + yee_tol
    assert pts[:, 2].min() >= designed_min[2] - f32_tol
    assert pts[:, 2].max() <= designed_max[2] + yee_tol
    assert np.allclose(pts[:, 1], designed_min[1], atol=1e-6)

    slot_face_idx = np.where((ugrid.celltypes == 9) & (mt >= 400.0))[0]
    assert len(slot_face_idx) == 48

    def point(i, k):
        return origin + np.array([i, 10, k], dtype=float) * dx

    def node_index(node):
        return (
            int(np.rint((node[0] - origin[0]) / dx)),
            int(np.rint((node[2] - origin[2]) / dx)),
        )

    def edge_key(start, end):
        return tuple(sorted((start, end)))

    face_cells = {
        node_index(ugrid.get_cell(int(ci)).points.min(axis=0))
        for ci in slot_face_idx
    }
    shared_face_edges = set()
    for i, k in face_cells:
        if (i + 1, k) in face_cells:
            shared_face_edges.add(edge_key((i + 1, k), (i + 1, k + 1)))
        if (i, k + 1) in face_cells:
            shared_face_edges.add(edge_key((i, k + 1), (i + 1, k + 1)))

    thin_edge_cells = {
        edge_key(*(node_index(node) for node in ugrid.get_cell(int(ci)).points))
        for ci in slot_line_idx
    }
    assert thin_edge_cells == shared_face_edges

    def edge_media_type(start, end):
        expected = np.array([point(*start), point(*end)])
        matches = []
        for ci in np.where(ugrid.celltypes == 3)[0]:
            cell_points = ugrid.get_cell(int(ci)).points
            if all(any(np.allclose(actual, desired, atol=f32_tol) for actual in cell_points) for desired in expected):
                matches.append(ci)
        assert len(matches) == 1
        return mt[matches[0]]

    # Exposed local boundaries are PEC. The two +x/+z edges which meet the
    # corner face are intentionally absent: both are shared H-face edges.
    exterior_edges = [
        ((14, 14), (15, 14)),
        ((14, 14), (14, 15)),
        ((14, 26), (14, 27)),
        ((26, 14), (27, 14)),
        ((27, 26), (27, 27)),
        ((26, 27), (27, 27)),
    ]
    for start, end in exterior_edges:
        assert np.isclose(edge_media_type(start, end), 0.5)

    face_pts = np.vstack([ugrid.get_cell(int(ci)).points for ci in slot_face_idx])
    assert face_pts[:, 0].min() >= designed_min[0] - f32_tol
    assert face_pts[:, 0].max() <= designed_max[0] + yee_tol
    assert face_pts[:, 2].min() >= designed_min[2] - f32_tol
    assert face_pts[:, 2].max() <= designed_max[2] + yee_tol
    assert np.allclose(face_pts[:, 1], designed_min[1], atol=1e-6)

    def face_media_type(i, k):
        expected = np.array([point(i, k), point(i + 1, k), point(i + 1, k + 1), point(i, k + 1)])
        matches = []
        for ci in np.where(ugrid.celltypes == 9)[0]:
            cell_points = ugrid.get_cell(int(ci)).points
            if all(any(np.allclose(actual, desired, atol=f32_tol) for actual in cell_points) for desired in expected):
                matches.append(ci)
        assert len(matches) == 1
        return mt[matches[0]]

    # The established corner completion is the outer +x/+z H face, not the
    # inner diagonal face introduced by the directed-turn regression.
    assert face_media_type(26, 26) >= 400.0
    assert np.isclose(face_media_type(25, 25), 0.0)


@pytest.mark.thinSlot
@pytest.mark.vtk
def test_map_vtk_discontinuous_thin_slot_corners_are_uniform(tmp_path):
    """Every thin-slot H-face corner keeps the same media criteria whatever the
    signed traversal of the input linels: the edges shared with a neighbouring
    slot H face keep the thin-slot medium and the exposed edges are PEC."""
    import pyvista as pv

    case_folder = CASES_FOLDER + "thin_slot_rectangle_lumped"
    case = json.loads(
        Path(case_folder, "thin_slot_rectangle_lumped.fdtd.json").read_text()
    )
    # Canonical increasing linel order exposes the end-to-end and start-to-start
    # corners, which must complete exactly like the directed turns.
    for element in case["mesh"]["elements"]:
        if element.get("type") == "cell" and element.get("name", "").startswith(
            "DiscontinuousSlot"
        ):
            element["intervals"] = [
                sorted(interval) for interval in element["intervals"]
            ]
    case["general"]["numberOfSteps"] = 1

    case_dir = tmp_path / "case"
    case_dir.mkdir()
    shutil.copy(os.path.join(case_folder, "gauss_1ghz.exc"), case_dir)
    input_path = case_dir / "thin_slot_rectangle_lumped.fdtd.json"
    input_path.write_text(json.dumps(case, indent=2))

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    solver = FDTD(
        input_filename=input_path,
        path_to_exe=SEMBA_EXE,
        run_in_folder=run_dir,
        flags=["-dmma", "-mapvtk"],
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    ugrid = pv.UnstructuredGrid(vtk_map_filename)
    mt = ugrid.cell_data["mediatype"]

    origin = np.array(case["mesh"]["grid"]["origin"], dtype=float)
    dx = float(case["mesh"]["grid"]["steps"]["x"][0])
    f32_tol = 1e-5

    def point(i, k):
        return origin + np.array([i, 10, k], dtype=float) * dx

    def edge_media_type(start, end):
        expected = np.array([point(*start), point(*end)])
        matches = []
        for ci in np.where(ugrid.celltypes == 3)[0]:
            cell_points = ugrid.get_cell(int(ci)).points
            if all(
                any(np.allclose(actual, desired, atol=f32_tol) for actual in cell_points)
                for desired in expected
            ):
                matches.append(ci)
        assert len(matches) == 1
        return mt[matches[0]]

    def face_media_type(i, k):
        expected = np.array(
            [point(i, k), point(i + 1, k), point(i + 1, k + 1), point(i, k + 1)]
        )
        matches = []
        for ci in np.where(ugrid.celltypes == 9)[0]:
            cell_points = ugrid.get_cell(int(ci)).points
            if all(
                any(np.allclose(actual, desired, atol=f32_tol) for actual in cell_points)
                for desired in expected
            ):
                matches.append(ci)
        assert len(matches) == 1
        return mt[matches[0]]

    # Each entry is the corner H-face cell plus its internal (shared with the
    # neighbouring slot H faces) and exposed (PEC) E edges.
    corners = [
        (
            (68, 46),
            [((68, 46), (69, 46)), ((68, 46), (68, 47))],
            [((68, 47), (69, 47)), ((69, 46), (69, 47))],
        ),
        (
            (36, 26),
            [((36, 27), (37, 27)), ((37, 26), (37, 27))],
            [((36, 26), (37, 26)), ((36, 26), (36, 27))],
        ),
        (
            (36, 46),
            [((36, 46), (37, 46)), ((37, 46), (37, 47))],
            [((36, 47), (37, 47)), ((36, 46), (36, 47))],
        ),
        (
            (68, 26),
            [((68, 27), (69, 27)), ((68, 26), (68, 27))],
            [((68, 26), (69, 26)), ((69, 26), (69, 27))],
        ),
    ]
    for (i, k), internal, exposed in corners:
        assert face_media_type(i, k) >= 400.0
        for start, end in internal:
            assert np.isclose(edge_media_type(start, end), 4.5)
        for start, end in exposed:
            assert np.isclose(edge_media_type(start, end), 0.5)


@pytest.mark.lumped
@pytest.mark.vtk
def test_map_vtk_lumped_elements_get_distinct_media_type(tmp_path):
    """A single lumped association yields one lumped element per elementId."""
    input_filename = (
        CASES_FOLDER
        + "thin_slot_rectangle_lumped/thin_slot_rectangle_lumped.fdtd.json"
    )
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()
    assert solver.hasFinishedSuccessfully()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    # Six elements listed in one association produce six lumped line cells.
    assert line_media_dict.get(4.25, 0) == 6
    # No lumped edge may be misclassified as a plain dielectric.
    assert line_media_dict.get(2.5, 0) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    # Each element contributes one lumped and one PEC line (12 cells over the
    # six contiguous 64-wide tag blocks dedicated to the lumped elements).
    lumped_tag_cells = sum(
        count for tag, count in line_tag_dict.items() if 128.0 <= tag <= 511.0
    )
    assert lumped_tag_cells == 12


@pytest.mark.thinSlot
def test_thin_slot_without_pec_is_rejected(tmp_path):
    input_filename = CASES_FOLDER + "thin_slot_no_pec/thin_slot_no_pec.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path, flags=["-dmma"])

    with pytest.raises(AssertionError):
        solver.run()

    assert b"Thin Slot must be defined over a conductive or surface-impedance material" in solver.output.stdout


@pytest.mark.thinSlot
@pytest.mark.vtk
def test_thin_slot_terminal_on_pec_perimeter_adds_edge(tmp_path):
    import pyvista as pv

    input_filename = CASES_FOLDER + "thin_slot_perimeter_terminal/thin_slot_perimeter_terminal.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()

    line_media_dict = createPropertyDictionary(
        solver.getVTKMap(), celltype=3, property="mediatype"
    )
    # The 16 embedded linels retain their 16 edges; the endpoint on the PEC
    # perimeter adds only its one transverse continuity edge.
    assert line_media_dict.get(4.5, 0) == 17

    ugrid = pv.UnstructuredGrid(solver.getVTKMap())
    mt = ugrid.cell_data["mediatype"]
    slot_line_idx = np.where((ugrid.celltypes == 3) & np.isclose(mt, 4.5))[0]
    terminal = np.array([0.30, 0.10, 0.20])
    assert sum(
        np.any(np.linalg.norm(ugrid.get_cell(int(ci)).points - terminal, axis=1) <= 1e-5)
        for ci in slot_line_idx
    ) == 1


@pytest.mark.thinSlot
def test_thin_slot_along_pec_perimeter_is_rejected(tmp_path):
    input_filename = CASES_FOLDER + "thin_slot_along_pec_perimeter/thin_slot_along_pec_perimeter.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path, flags=["-dmma"])

    with pytest.raises(AssertionError):
        solver.run()

    assert b"Thin Slot cannot run along the perimeter of its conductive sheet" in solver.output.stdout


@pytest.mark.thinSlot
@pytest.mark.vtk
def test_thin_slot_on_conductive_surface_terminal_on_perimeter_adds_edge(tmp_path):
    import pyvista as pv

    input_filename = CASES_FOLDER + "thin_slot_conductive_perimeter_terminal/thin_slot_conductive_perimeter_terminal.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()

    line_media_dict = createPropertyDictionary(
        solver.getVTKMap(), celltype=3, property="mediatype"
    )
    # The 16 embedded linels retain their 16 edges; the endpoint on the
    # conductive perimeter adds only its one transverse continuity edge.
    assert line_media_dict.get(4.5, 0) == 17

    ugrid = pv.UnstructuredGrid(solver.getVTKMap())
    mt = ugrid.cell_data["mediatype"]
    slot_line_idx = np.where((ugrid.celltypes == 3) & np.isclose(mt, 4.5))[0]
    terminal = np.array([0.30, 0.10, 0.20])
    assert sum(
        np.any(np.linalg.norm(ugrid.get_cell(int(ci)).points - terminal, axis=1) <= 1e-5)
        for ci in slot_line_idx
    ) == 1


@pytest.mark.thinSlot
def test_thin_slot_along_conductive_perimeter_is_rejected(tmp_path):
    input_filename = CASES_FOLDER + "thin_slot_along_conductive_perimeter/thin_slot_along_conductive_perimeter.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path, flags=["-dmma"])

    with pytest.raises(AssertionError):
        solver.run()

    assert b"Thin Slot cannot run along the perimeter of its conductive sheet" in solver.output.stdout


@pytest.mark.thinSlot
@pytest.mark.sgbc
@pytest.mark.vtk
def test_thin_slot_on_surface_impedance_sheet_terminal_on_perimeter_adds_edge(tmp_path):
    input_filename = CASES_FOLDER + "thin_slot_surface_impedance/thin_slot_surface_impedance.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-dmma", "-mapvtk"],
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()

    line_media_dict = createPropertyDictionary(
        solver.getVTKMap(), celltype=3, property="mediatype"
    )
    # The 16 embedded linels retain their 16 edges; the endpoint on the
    # surface-impedance perimeter adds only its one transverse continuity edge.
    assert line_media_dict.get(4.5, 0) == 17


@pytest.mark.conformal
@pytest.mark.vtk
def test_fill_conformal_vtk_sphere(tmp_path):
    input_filename = CASES_FOLDER + "conformal/conformal_sphere_1mm_rcs_delta.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )

    assert line_media_dict
    assert face_media_dict
    assert line_media_dict[0.5] == 12  # PEC line
    assert line_media_dict[2004] == 24  # Conformal lines

    assert face_media_dict[0] == 6  # PEC surface
    assert face_media_dict[1005] == 24  # Conformal PEC surface
    assert face_media_dict[1006] == 24  # Conformal PEC surface



@pytest.mark.conformal
@pytest.mark.vtk
def test_fill_mixed_conformal_volume_and_surfaces(tmp_path):
    fn = CASES_FOLDER + 'conformal/conformal_sphere_1mm_rcs_delta.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path, flags=['-mapvtk'])
    solver['general']['numberOfSteps'] = 1

    solver['mesh']['elements'].extend([
        {
            "id": 5, "type": "conformal", "subtype": "surface", "intervals": [],
            "coordinates": [
                {"id": 1, "relativePosition": [5.5, 5, 5]},
                {"id": 2, "relativePosition": [5.5, 6, 5]},
                {"id": 3, "relativePosition": [5.5, 5, 6]},
            ],
            "triangles": [[1, 2, 3]],
        },
        {
            "id": 6, "type": "conformal", "subtype": "surface", "intervals": [],
            "coordinates": [
                {"id": 1, "relativePosition": [7.5, 5, 5]},
                {"id": 2, "relativePosition": [7.5, 6, 5]},
                {"id": 3, "relativePosition": [7.5, 5, 6]},
            ],
            "triangles": [[1, 2, 3]],
        },
    ])
    solver['materialAssociations'][0]['elementIds'].extend([5, 6])

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)
    assert createPropertyDictionary(vtk_map_filename, celltype=3, property='mediatype')
    assert createPropertyDictionary(vtk_map_filename, celltype=9, property='mediatype')


@pytest.mark.conformal
@pytest.mark.vtk
def test_partial_triangle_on_grid_face_is_conformal(tmp_path):
    fn = CASES_FOLDER + 'conformal_surface/conformal_surface_midcell.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path, flags=['-mapvtk'])
    solver['general']['numberOfSteps'] = 1

    positions = {
        1: [8, 0, 0],
        2: [8, 1, 0],
        4: [8, 0, 1],
    }
    for coordinate in solver['mesh']['elements'][0]['coordinates']:
        if coordinate['id'] in positions:
            coordinate['relativePosition'] = positions[coordinate['id']]
    solver['mesh']['elements'][0]['triangles'] = [[1, 2, 4]]

    solver.run()

    face_media = createPropertyDictionary(
        solver.getVTKMap(), celltype=9, property='mediatype')
    conformal_faces = {
        medium: count for medium, count in face_media.items()
        if 3000 < medium < 4000
    }
    assert sum(conformal_faces.values()) == 1


@pytest.mark.conformal
@pytest.mark.vtk
def test_fill_conformal_fL_0_005_vtk_large_sphere(tmp_path):
    fn = CASES_FOLDER + 'conformal/conformal_fL_sphere_rcs.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path, flags=['-mapvtk'])
    solver['general']['numberOfSteps'] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    assert line_media_dict
    assert -0.5 not in line_media_dict.keys()

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )

    assert face_media_dict
    assert -1 not in face_media_dict.keys()

@pytest.mark.conformal
def test_reject_conformal_fL_0_15_multiple_face_contours(tmp_path):
    fn = CASES_FOLDER + 'conformal/conformal_fL_0.15_sphere_rcs.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    result = subprocess.run(solver.run_command, cwd=solver.getFolder(), capture_output=True)
    output = result.stdout + result.stderr

    assert result.returncode != 0
    assert b'multiple disconnected contours' in output

@pytest.mark.conformal
@pytest.mark.vtk
def test_fill_slanted_vtk_large_sphere(tmp_path):
    input_filename = CASES_FOLDER + "conformal/slanted_sphere_rcs.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    assert line_media_dict
    assert -0.5 not in line_media_dict.keys()

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )

    assert face_media_dict
    assert -1 not in face_media_dict.keys()

@pytest.mark.conformal
def test_check_open_volume_fails(tmp_path):
    fn = CASES_FOLDER + 'conformal/conformal_open_volume.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path)
    solver['general']['numberOfSteps'] = 1
    with pytest.raises(Exception) as e_info:    
        solver.run()
   

@pytest.mark.conformal
@pytest.mark.vtk
def test_fill_conformal_vtk_corner(tmp_path):
#          /|
#        5  |
#      / |\ |
#    3___|_4|_______
#    |   | ||_______|______
#    |   | |        |      /
#    |    6|        |    /
#    |  / \|        |  /
#    1/____2________|/



    fn = CASES_FOLDER + 'conformal/conformal_corner.fdtd.json'
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE,
                  run_in_folder=tmp_path, flags=['-mapvtk'])
    solver['general']['numberOfSteps'] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property='mediatype')

    assert face_media_dict
    assert(0 not in face_media_dict.keys())
    assert face_media_dict[1005] == 2  # Conformal PEC surface #1
    assert face_media_dict[1006] == 2  # Conformal PEC surface #2

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property='mediatype')
    assert line_media_dict
    assert line_media_dict[0.5] == 1     # PEC line
    assert line_media_dict[2004] == 4    # Conformal lines

@pytest.mark.probes
@pytest.mark.movie
def test_movie_with_frequency_domain(tmp_path):
    input_filename = CASES_FOLDER + "observation/movieFrequency.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 100
    solver["general"]["timeStep"] = 2.0e-9
    solver["probes"][0]["domain"]["numberOfFrequencies"] = 100

    solver.run()

    movie_folders = solver.getSolvedProbeFolders("movie_electric")
    assert len(movie_folders) == 1
    movie_probe = Probe(movie_folders[0])
    assert movie_probe.getXDMFFile() is not None
    assert movie_probe.case_name == "movieFrequency"
    assert movie_probe.type == "movie"
    assert np.all(movie_probe.cell_init == np.array([1, 1, 1]))


@pytest.mark.probes
@pytest.mark.movie
def test_movie_with_time_domain(tmp_path):
    input_filename = CASES_FOLDER + "observation/movieTime.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1
    solver["probes"][0]["domain"]["samplingPeriod"] = 1e-9

    solver.run()

    movie_folders = solver.getSolvedProbeFolders("movie_electric")
    assert len(movie_folders) == 1
    movie_probe = Probe(movie_folders[0])
    assert movie_probe.getXDMFFile() is not None
    assert movie_probe.case_name == "movieTime"
    assert movie_probe.type == "movie"
    assert np.all(movie_probe.cell_init == np.array([1, 1, 1]))


@pytest.mark.sgbc
@pytest.mark.vtk
def test_three_surfaces(tmp_path):
    input_filename = CASES_FOLDER + "observation/three_surfaces.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert face_tag_dict[64] == 4
    assert face_tag_dict[128] == 4
    assert face_tag_dict[192] == 4

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 8
    assert line_tag_dict[128] == 6
    assert line_tag_dict[192] == 4

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert face_media_dict[0] == 4  # PEC surface
    assert face_media_dict[304] == 4  # SGBC surface
    assert face_media_dict[305] == 4  # SGBC surface

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 8  # PEC line
    assert line_media_dict[3.5] == 10  # SGBC line


@pytest.mark.sgbc
@pytest.mark.probes
def test_three_surfaces_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/three_surfaces_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    assert_current_movie_has_tag_number(
        solver,
        {
            (3, 3, 3): 64,
            (3, 5, 4): 64,
            (0, 0, 0): 0,
        },
    )
    tag_counts = current_movie_geometry_all_tag_counts(solver)
    assert tag_counts[64] == 12
    assert tag_counts[128] == 10
    assert tag_counts[192] == 8


@pytest.mark.sgbc
@pytest.mark.probes
def test_three_one_cell_surfaces_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/three_one_cell_surfaces_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    assert_current_movie_has_tag_number(
        solver,
        {
            (3, 3, 3): 64,
            (3, 4, 3): 64,
            (0, 0, 0): 0,
        },
    )
    tag_counts = current_movie_geometry_tag_counts(solver)
    assert tag_counts[64] == 4
    assert tag_counts[128] == 3
    assert tag_counts[192] == 2


@pytest.mark.probes
def test_one_cell_PEC_surface_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/one_cell_surface_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    solver["general"]["numberOfSteps"] = 1
    solver["materialAssociations"][0]["materialId"] = 1

    for probe_component in ["x", "y", "z"]:
        solver["probes"][0]["component"] = probe_component
        solver.cleanUp()
        solver.run()
        expected_tag = 0 if probe_component == "z" else 64
        assert_current_movie_has_tag_number(solver, {(3, 3, 3): expected_tag, (0, 0, 0): 0})
        assert current_movie_geometry_all_tag_counts(solver)[64] == 5


@pytest.mark.probes
def test_current_density_movie_without_component_defaults_to_magnitude(tmp_path):
    input_filename = CASES_FOLDER + "observation/one_cell_surface_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    solver["general"]["numberOfSteps"] = 1
    del solver["probes"][0]["component"]
    solver.run()

    assert Path(solver.getCurrentMovie()).is_file()
    assert current_movie_geometry_all_tag_counts(solver)[64] == 5


def test_one_cell_SGBC_surface_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/one_cell_surface_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)

    solver["general"]["numberOfSteps"] = 1
    solver["materialAssociations"][0]["materialId"] = 2

    for probe_component in ["x", "y", "z"]:
        solver["probes"][0]["component"] = probe_component
        solver.cleanUp()
        solver.run()
        assert_current_movie_has_tag_number(solver, {(3, 3, 3): 0, (0, 0, 0): 0})
        assert current_movie_geometry_all_tag_counts(solver)[64] == 5


def test_1_volume(tmp_path):
    input_filename = CASES_FOLDER + "observation/pec_volume.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert face_tag_dict[64] == 36

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert len(line_tag_dict) == 0

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert face_media_dict[0] == 36  # PEC surface

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert len(line_media_dict) == 0


def test_2_volumes(tmp_path):
    input_filename = CASES_FOLDER + "observation/pec_volumes.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert face_tag_dict[64] == 36
    assert face_tag_dict[128] == 36

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert len(line_tag_dict) == 0

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert face_media_dict[0] == 72  # PEC surface

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert len(line_media_dict) == 0


def test_1_line(tmp_path):
    input_filename = CASES_FOLDER + "observation/pec_line.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line


def test_volume_and_surfaces(tmp_path):
    input_filename = CASES_FOLDER + "observation/volume_and_surfaces.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert face_tag_dict[64] == 6
    assert face_tag_dict[128] == 1
    assert face_tag_dict[192] == 1

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 1
    assert line_tag_dict[128] == 4
    assert line_tag_dict[192] == 3

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert face_media_dict[16] == 1  # PMC surface
    assert face_media_dict[0] == 6  # PEC surface
    assert face_media_dict[305] == 1  # SGBC surface

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[16.5] == 4  # PMC line
    assert line_media_dict[0.5] == 1  # PEC line
    assert line_media_dict[3.5] == 3  # SGBC line


def test_count_bug(tmp_path):
    input_filename = CASES_FOLDER + "observation/count_bug.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1
    solver.run()

    solver["materialAssociations"][0]["materialId"] = 3
    solver["materialAssociations"][1]["materialId"] = 1
    solver["materialAssociations"][2]["materialId"] = 3
    solver.cleanUp()
    solver.run()
    assert solver.hasFinishedSuccessfully()
    
    solver["materialAssociations"][0]["materialId"] = 3
    solver["materialAssociations"][1]["materialId"] = 3
    solver["materialAssociations"][2]["materialId"] = 1
    solver.cleanUp()
    solver.run()
    assert solver.hasFinishedSuccessfully()


@mtln_skip
def test_wires(tmp_path):
    input_filename = CASES_FOLDER + "observation/wires.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 4
    assert line_tag_dict[128] == 6
    assert line_tag_dict[192] == 4

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property='mediatype')
    assert line_media_dict[7] == 7
    assert line_media_dict[10] == 6
    assert line_media_dict[21] == 1


@mtln_skip
def test_wires_collision_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/wires_collision_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    assert_current_movie_has_tag_number(solver, {(3, 3, 3): 0, (0, 0, 0): 0})
    tag_counts = current_movie_geometry_tag_counts(solver)
    assert tag_counts[64] == 2
    assert tag_counts[128] == 4
    assert tag_counts[192] == 6
    assert tag_counts[256] == 4


@mtln_skip
def test_wires_collision(tmp_path):
    input_filename = CASES_FOLDER + "observation/wires_collision.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2
    assert line_tag_dict[128] == 4
    assert line_tag_dict[192] == 6
    assert line_tag_dict[256] == 4

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[7] == 6
    assert line_media_dict[8] == 1
    assert line_media_dict[10] == 6
    assert line_media_dict[21] == 1
    assert line_media_dict[0.5] == 2  # PEC line


@mtln_skip
def test_wire_x_collision_y(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_x_collision_y.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@mtln_skip
def test_wire_x_collision_y_Jprobe(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_x_collision_y_Jprobe.fdtd.json"
    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    assert_current_movie_has_tag_number(solver, {(3, 3, 3): 128, (0, 0, 0): 0})
    tag_counts = current_movie_geometry_tag_counts(solver)
    assert tag_counts[64] == 2
    assert tag_counts[128] == 4


@mtln_skip
def test_wire_x_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_x_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@mtln_skip
def test_wire_x_long_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_x_long_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 8  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 3  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme
    assert line_media_dict[21] == 2  # Wire extreme


@mtln_skip
def test_wire_y_collision_x(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_y_collision_x.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@mtln_skip
def test_wire_y_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_y_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@mtln_skip
def test_wire_z_collision_x(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_z_collision_x.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@mtln_skip
def test_wire_z_collision_y(tmp_path):
    input_filename = CASES_FOLDER + "observation/wire_z_collision_y.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Wire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[7] == 1  # Wire w/o collision
    assert line_media_dict[8] == 1  # Wire touching non wire
    assert line_media_dict[10] == 2  # Wire extreme


@no_mtln_skip
def test_multiwire_z_collision_y(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_z_collision_y.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_z_collision_x(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_z_collision_x.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_y_collision_x(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_y_collision_x.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_y_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_y_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_x_collision_y(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_x_collision_y.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_x_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_x_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 4  # Multiwire

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 1  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme


@no_mtln_skip
def test_multiwire_x_long_collision_z(tmp_path):
    input_filename = CASES_FOLDER + "observation/multiwire_x_long_collision_z.fdtd.json"
    solver = FDTD(
        input_filename=input_filename,
        path_to_exe=SEMBA_EXE,
        run_in_folder=tmp_path,
        flags=["-mapvtk"],
    )
    solver["general"]["numberOfSteps"] = 1

    solver.run()

    vtk_map_filename = solver.getVTKMap()
    assert os.path.isfile(vtk_map_filename)

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )

    face_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="tagnumber"
    )
    assert len(face_tag_dict) == 0

    line_tag_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="tagnumber"
    )
    assert line_tag_dict[64] == 2  # PEC
    assert line_tag_dict[128] == 8  # Multiwire:
    # 3 segments w/o collision, 2 of them are also intermediate
    # 1 segment adjacent something not multiwire, 2 extremes,

    face_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=9, property="mediatype"
    )
    assert len(face_media_dict) == 0

    line_media_dict = createPropertyDictionary(
        vtk_map_filename, celltype=3, property="mediatype"
    )
    assert line_media_dict[0.5] == 2  # PEC line
    assert line_media_dict[12] == 3  # MultiWire w/o collision
    assert line_media_dict[13] == 1  # Multiwire touching non multiwire
    assert line_media_dict[14] == 2  # Multiwire extreme
    assert line_media_dict[61] == 2  # Intermediate multiwire segment


def test_can_assign_same_surface_impedance_to_multiple_geometries(tmp_path):
    input_filename = CASES_FOLDER + "multipleAssigments/multipleSurfaceImpedance.fdtd.json"

    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver.run()
    probe_files = solver.getSolvedProbeFolders("BulkProbeEntry")
    assert len(probe_files) == 1
    assert Probe(probe_files[0]) is not None


def test_can_assign_same_dielectric_material_to_multiple_geometries(tmp_path):
    input_filename = CASES_FOLDER + "multipleAssigments/multipleDielectricMaterial.fdtd.json"

    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver.run()
    probe_files = solver.getSolvedProbeFolders("BulkProbeEntry")
    assert len(probe_files) == 1
    assert Probe(probe_files[0]) is not None


def test_can_execute_fdtd_from_folder_with_spaces_and_can_process_additional_arguments(
    tmp_path,
):
    folder_with_spaces: str = os.path.join(tmp_path, "spaced bin")
    os.mkdir(folder_with_spaces)
    if platform == "win32":
        shutil.copy2(NGSPICE_DLL, folder_with_spaces)

    semba_executable = SEMBA_EXE.split(os.path.sep)[-1]
    executable_path: str = os.path.join(folder_with_spaces, semba_executable)
    shutil.copy2(SEMBA_EXE, executable_path)
    print(executable_path)

    input_filename = CASES_FOLDER + "dielectric/dielectricTransmission.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=executable_path, run_in_folder=tmp_path)
    solver.run()
    probe_files = solver.getSolvedProbeFolders("outside")
    assert len(probe_files) == 1
    assert Probe(probe_files[0]) is not None
    assert solver.getVTKMap()[0] is not None


def test_bulk_current_outputs(tmp_path):
    # This test uses bulk_probe_cases_over_nodal_source.fdtd from input_examples as input.
    # Verifies all kind of bulk probes are recognised and setted properly by checking outputFile format.
    input_filename = PROBES_INPUT_EXAMPLE + "bulk_probe_cases_over_nodal_source.fdtd.json"
    solver = FDTD(input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver.run()

    bulk_x_plane_filenames = solver.getSolvedProbeFolders("BulkXPlane")
    bulk_y_plane_filenames = solver.getSolvedProbeFolders("BulkYPlane")
    bulk_z_plane_filenames = solver.getSolvedProbeFolders("BulkZPlane")
    bulk_y_point_filenames = solver.getSolvedProbeFolders("BulkYPoint")
    bulk_z_volume_filenames = solver.getSolvedProbeFolders("BulkZVolume")

    assert len(bulk_x_plane_filenames) == 1
    assert len(bulk_y_plane_filenames) == 1
    assert len(bulk_z_plane_filenames) == 1
    assert len(bulk_y_point_filenames) == 1
    assert len(bulk_z_volume_filenames) == 10

    bulk_x_plane_probe = Probe(bulk_x_plane_filenames[0])
    bulk_y_plane_probe = Probe(bulk_y_plane_filenames[0])
    bulk_z_plane_probe = Probe(bulk_z_plane_filenames[0])
    bulk_y_point_probe = Probe(bulk_y_point_filenames[0])
    bulk_z_volume_probe = Probe(bulk_z_volume_filenames[0])

    assert bulk_x_plane_probe.direction == "x"
    assert bulk_y_plane_probe.direction == "y"
    assert bulk_z_plane_probe.direction == "z"
    assert bulk_y_point_probe.direction == "y"


def test_wires_vtk(tmp_path):
    input_filename = CASES_FOLDER + "wire_vtk/wire_vtk.fdtd.json"

    solver = FDTD(input_filename=input_filename, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver.run()

    vtk_map_filename = solver.getVTKMap()
    reader = pv.get_reader(vtk_map_filename)
    mesh = reader.read()
    assert mesh.n_cells != 0


_DISPERSIVE_EXAMPLE = os.path.join(TEST_DATA_FOLDER, "input_examples", "dispersive_materials.fdtd.json")


def _pole_residue(poles, residues, **extra):
    return {
        "type": "dispersive",
        "relativePermittivity": {"poles": poles, "residues": residues},
        **extra,
    }


@pytest.mark.dielectric
@pytest.mark.parametrize(
    "material, message",
    [
        ({"type": "debye", "deltaEps": 3.0, "tau": 0.0}, "Debye material 3: tau must be > 0."),
        ({"type": "debye", "tau": 1.0e-9}, "Debye material 3: deltaEps not found."),
        ({"type": "drude", "omegaP": 6.0e8, "gamma": 0.0}, "Drude material 3: gamma must be > 0."),
        (
            _pole_residue([[1.0e9, 0.0]], [[1.0e9, 0.0]]),
            "Dispersive material 3: relativePermittivity: poles must have a non-positive real part.",
        ),
        (
            _pole_residue([[-1.0e8, 1.0e9]], [[1.0e8, 0.0]]),
            "Dispersive material 3: relativePermittivity: complex poles must be listed with their "
            "conjugate pole and residue.",
        ),
        (
            _pole_residue([[-1.0e8, 1.0e9], [-1.0e8, -1.0e9]], [[1.0e8, 1.0e8], [1.0e8, 1.0e8]]),
            "Dispersive material 3: relativePermittivity: complex poles must be listed with their "
            "conjugate pole and residue.",
        ),
        (
            _pole_residue([[-1.0e9, 0.0]], [[1.0e9, 1.0e8]]),
            "Dispersive material 3: relativePermittivity: real poles must have real residues.",
        ),
        (
            _pole_residue([[-1.0e9, 0.0]], []),
            "Dispersive material 3: relativePermittivity: poles and residues must have the same length.",
        ),
        (
            {"type": "dispersive", "relativePermittivity": {"poles": [[-1.0e9, 0.0]]}},
            "Dispersive material 3: relativePermittivity: residues not found.",
        ),
        (
            _pole_residue([[-1.0e9, 0.0, 1.0]], [[1.0e9, 0.0]]),
            "Dispersive material 3: relativePermittivity: poles entries must be [re, im] pairs.",
        ),
        (
            {"type": "dispersive"},
            "Dispersive material 3: relativePermittivity or relativePermeability is required.",
        ),
        (
            {
                "type": "dispersive",
                "relativePermittivity": {"constant": 2.0},
                "relativePermeability": {"constant": 2.0},
            },
            "Dispersive material 3: at least one pole is required.",
        ),
        (
            {
                "type": "dispersive",
                "relativePermeability": {"poles": [[1.0e9, 0.0]], "residues": [[1.0e9, 0.0]]},
            },
            "Dispersive material 3: relativePermeability: poles must have a non-positive real part.",
        ),
        (
            {"type": "dispersive", "relativePermeability": {"constant": 0.5, "poles": [], "residues": []}},
            "Dispersive material 3: relativePermeability: constant must be >= 1.",
        ),
    ],
    ids=[
        "debye_tau_zero",
        "debye_missing_delta_eps",
        "drude_gamma_zero",
        "unstable_pole",
        "unpaired_complex_pole",
        "non_conjugate_residues",
        "real_pole_complex_residue",
        "length_mismatch",
        "missing_residues",
        "malformed_pair",
        "no_constitutive_parameter",
        "no_poles",
        "unstable_magnetic_pole",
        "magnetic_constant_below_one",
    ],
)
def test_invalid_dispersive_material_is_rejected(tmp_path, material, message):
    case = json.loads(Path(_DISPERSIVE_EXAMPLE).read_text())
    case["materials"] = [m for m in case["materials"] if m["id"] != 3]
    case["materials"].append({"id": 3, "name": "invalid", **material})
    input_path = tmp_path / "invalid_dispersive.fdtd.json"
    input_path.write_text(json.dumps(case, indent=2))

    solver = FDTD(input_filename=str(input_path), path_to_exe=SEMBA_EXE)
    with pytest.raises(AssertionError):
        solver.run()

    assert message.encode() in solver.output.stdout + solver.output.stderr


@pytest.mark.dielectric
def test_fitted_dispersive_material_is_accepted(tmp_path):
    """A material written by tools/dispersive_fit runs in the solver."""
    import importlib.util

    script = Path(__file__).resolve().parents[2] / "tools" / "dispersive_fit" / "dispersive_fit.py"
    spec = importlib.util.spec_from_file_location("dispersive_fit", script)
    dispersive_fit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dispersive_fit)

    permittivity = dispersive_fit.djordjevic_sarkar_pole_residue(4.3, 0.02, 1e9, f_min=1e7, f_max=1e10)
    material = dispersive_fit.material_json("fr4", 3, permittivity=permittivity)

    case = json.loads(Path(_DISPERSIVE_EXAMPLE).read_text())
    case["general"]["numberOfSteps"] = 200
    case["materials"] = [m for m in case["materials"] if m["id"] != 3] + [material]
    input_path = tmp_path / "fitted_dispersive.fdtd.json"
    input_path.write_text(json.dumps(case, indent=2))

    solver = FDTD(input_filename=str(input_path), path_to_exe=SEMBA_EXE)
    solver.run()
    assert solver.hasFinishedSuccessfully()
    assert len(material["relativePermittivity"]["poles"]) > 1
