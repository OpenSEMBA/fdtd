import copy
import re
from pathlib import Path

from test.utils.utils import *


def _get_solved_probe_folder(solver, probe_name, *, filename=None, contains=None) -> str:
    probe_files = solver.getSolvedProbeFolders(probe_name)
    if filename is not None:
        probe_files = [path for path in probe_files if Path(path).stem == Path(filename).stem]
    if contains is not None:
        probe_files = [path for path in probe_files if contains in Path(path).name]
    assert len(probe_files) == 1, (
        f"Expected one artifact for probe {probe_name!r}, found {probe_files}"
    )
    return probe_files[0]


@no_mtln_skip
@no_mpi_skip
@pytest.mark.mtln
@pytest.mark.mpi
@pytest.mark.wires
@pytest.mark.multiwire
def test_bundles_mpi_n_ranks(tmp_path):
    fn = CASES_FOLDER + "mpi/bundles_for_mpi.fdtd.json"
    solver = FDTD(
        input_filename=fn,
        path_to_exe=SEMBA_EXE,
        mpi_command="mpirun -np 2",
        run_in_folder=tmp_path,
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()


@no_mtln_skip
@no_mpi_skip
@pytest.mark.mtln
@pytest.mark.mpi
@pytest.mark.wires
@pytest.mark.multiwire
def test_bundles_mpi_n_ranks_2(tmp_path):
    fn = CASES_FOLDER + "mpi/bundles_for_mpi_2.fdtd.json"
    solver = FDTD(
        input_filename=fn,
        path_to_exe=SEMBA_EXE,
        mpi_command="mpirun -np 2",
        run_in_folder=tmp_path,
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()


@no_mtln_skip
@no_mpi_skip
@pytest.mark.mtln
@pytest.mark.mpi
@pytest.mark.wires
@pytest.mark.multiwire
@pytest.mark.probes
def test_shieldedPair_mpi(tmp_path):
    fn = CASES_FOLDER + "shieldedPair/shieldedPair.fdtd.json"
    solver = FDTD(
        input_filename=fn,
        path_to_exe=SEMBA_EXE,
        mpi_command="mpirun -np 2",
        run_in_folder=tmp_path,
    )
    solver.run()

    probe_files = [
        "shieldedPair.fdtd_wire_start_line_out_V_75_74_74.dat",
        "shieldedPair.fdtd_wire_start_line_out_I_75_74_74.dat",
        "shieldedPair.fdtd_wire_end_line_out_I_75_71_74.dat",
        "shieldedPair.fdtd_wire_end_line_out_V_75_71_74.dat",
    ]
    p_expected = [probe_from_fixture(tmp_path, filename) for filename in probe_files]
    p_solved = [
        Probe(
            _get_solved_probe_folder(
                solver,
                "wire_start" if "_wire_start_" in filename else "wire_end",
                filename=filename,
            )
        )
        for filename in probe_files
    ]

    for index in [0, 3]:
        # Full-wave voltage probes omit the inner cable shield.
        voltage_components = [
            column
            for column in p_solved[index].data.columns
            if column.startswith("voltage_")
        ]
        assert voltage_components == ["voltage_0", "voltage_1"]
        for component in range(2):
            solved = np.interp(
                p_expected[index]["time"].to_numpy(),
                p_solved[index]["time"].to_numpy(),
                p_solved[index][f"voltage_{component}"].to_numpy(),
            )
            assert np.corrcoef(solved, p_expected[index][f"voltage_{component}"])[0, 1] > 0.999
    for index in [1, 2]:
        for component in range(3):
            solved = np.interp(
                p_expected[index]["time"].to_numpy(),
                p_solved[index]["time"].to_numpy(),
                p_solved[index][f"current_{component}"].to_numpy(),
            )
            assert np.corrcoef(solved, p_expected[index][f"current_{component}"])[0, 1] > 0.999


@no_mtln_skip
@no_mpi_skip
@pytest.mark.mtln
@pytest.mark.mpi
@pytest.mark.wires
@pytest.mark.probes
def test_holland_mtln_mpi(tmp_path):
    fn = CASES_FOLDER + "holland/holland1981_unshielded.fdtd.json"
    solver = FDTD(input_filename=fn, path_to_exe=SEMBA_EXE, run_in_folder=tmp_path)
    solver.run()
    probe_mid_no_mpi = Probe(
        _get_solved_probe_folder(solver, "mid_point", contains="_I_")
    )

    solver = FDTD(
        input_filename=fn,
        path_to_exe=SEMBA_EXE,
        mpi_command="mpirun -np 1",
        run_in_folder=tmp_path,
    )
    solver.cleanUp()
    solver.run()
    probe_mid_mpi_1 = Probe(
        _get_solved_probe_folder(solver, "mid_point", contains="_I_")
    )

    solver = FDTD(
        input_filename=fn,
        path_to_exe=SEMBA_EXE,
        mpi_command="mpirun -np 2",
        run_in_folder=tmp_path,
    )
    solver.cleanUp()
    solver.run()
    probe_mid_mpi_2 = Probe(
        _get_solved_probe_folder(solver, "mid_point", contains="_I_")
    )

    expected_f = json.load(
        open(OUTPUTS_FOLDER + "holland1981_mid_point_expected_current.json")
    )
    expected_t, expected_i = np.array([]), np.array([])
    for data in expected_f["datasetColl"][0]["data"]:
        expected_t = np.append(expected_t, float(data["value"][0]))
        expected_i = np.append(expected_i, float(data["value"][1]))
    expected_i_interp = np.interp(
        probe_mid_no_mpi["time"] - 3.05 * 1e-9, expected_t, expected_i
    )

    for probe in [probe_mid_no_mpi, probe_mid_mpi_1, probe_mid_mpi_2]:
        assert np.allclose(
            expected_i_interp, probe["current_0"], rtol=1e-4, atol=5e-5
        )


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.wires
@pytest.mark.probes
@pytest.mark.codemodel
@pytest.mark.codemodel
def test_towelHanger_mpi(tmp_path):
    fn = CASES_FOLDER + "towelHanger/towelHanger_mpi.fdtd.json"
    setNgspice(tmp_path)
    print(SEMBA_EXE)
    for layers in [1, 2]:
        for direction_index, direction in enumerate(["x", "y", "z"]):
            solver = FDTD(
                input_filename=fn,
                path_to_exe=SEMBA_EXE,
                run_in_folder=tmp_path,
                flags=["-mpidir " + direction],
                mpi_command="mpirun -np " + str(layers),
            )
            for coordinate in solver["mesh"]["coordinates"]:
                position = coordinate["relativePosition"]
                coordinate["relativePosition"] = [
                    position[(axis - direction_index) % 3] for axis in range(3)
                ]

            element = solver["mesh"]["elements"][2]
            element["intervals"] = [
                [
                    [endpoint[(axis - direction_index) % 3] for axis in range(3)]
                    for endpoint in element["intervals"][0]
                ]
            ]
            solver.cleanUp()
            solver.run()

            p_solved = [
                Probe(_get_solved_probe_folder(solver, name))
                for name in ["wire_start", "wire_mid", "wire_end"]
            ]
            p_expected = [
                probe_from_fixture(tmp_path, filename)
                for filename in [
                    "towelHanger.fdtd_wire_start_Wz_27_25_30_s1.dat",
                    "towelHanger.fdtd_wire_mid_Wx_35_25_32_s5.dat",
                    "towelHanger.fdtd_wire_end_Wz_43_25_30_s4.dat",
                ]
            ]
            for solved_probe, expected_probe in zip(p_solved, p_expected):
                solved = np.interp(
                    expected_probe["time"].to_numpy(),
                    solved_probe["time"].to_numpy(),
                    solved_probe["current_0"].to_numpy(),
                )
                assert np.corrcoef(solved, expected_probe["current_0"])[0, 1] > 0.999


_POINT_PROBE_BASE_CASE = CASES_FOLDER + "output_e2e/common_geometry.fdtd.json"
_POINT_PROBE_CASE_NAME = "point_probe_interface.fdtd"
_POINT_PROBE_COMPONENTS = (
    ("electric", "x"),
    ("electric", "y"),
    ("electric", "z"),
    ("magnetic", "x"),
    ("magnetic", "y"),
    ("magnetic", "z"),
)


def _stage_point_probe_case(tmp_path: Path, planes) -> Path:
    """Copy the shared output case and add point probes at the given z planes."""
    case = copy.deepcopy(json.loads(Path(_POINT_PROBE_BASE_CASE).read_text()))
    for z in planes:
        coordinate_id = 100 + z
        element_id = 200 + z
        case["mesh"]["coordinates"].append(
            {"id": coordinate_id, "relativePosition": [5, 4, z]}
        )
        case["mesh"]["elements"].append(
            {"id": element_id, "type": "node", "coordinateIds": [coordinate_id]}
        )
        for field, direction in _POINT_PROBE_COMPONENTS:
            case["probes"].append(
                {
                    "name": f"p{z}{field[0]}{direction}",
                    "type": "point",
                    "field": field,
                    "elementIds": [element_id],
                    "directions": [direction],
                    "domain": {"type": "time"},
                }
            )

    case_dir = tmp_path / "case"
    case_dir.mkdir()
    shutil.copy(EXCITATIONS_FOLDER + "gauss.exc", case_dir)
    input_path = case_dir / (_POINT_PROBE_CASE_NAME + ".json")
    input_path.write_text(json.dumps(case, indent=2))
    return input_path


def _run_point_probe_case(input_path, run_dir, mpi_command=None, flags=None):
    run_dir.mkdir()
    solver = FDTD(
        input_path,
        path_to_exe=SEMBA_EXE,
        run_in_folder=run_dir,
        mpi_command=mpi_command,
        flags=flags or [],
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()
    return solver


def _read_point_probe_outputs(run_dir: Path):
    outputs = {}
    for path in sorted(run_dir.glob(f"{_POINT_PROBE_CASE_NAME}_*_tm.dat")):
        outputs[path.name] = np.atleast_2d(np.loadtxt(path, skiprows=1))
    return outputs


def _probe_field(name):
    """'E' or 'H', as encoded in a point probe file name such as case.fdtd_p2ey_Ey_2_2_2_tm.dat."""
    match = re.search(r"_([EH])[xyz]_\d+_\d+_\d+_tm\.dat$", name)
    assert match, f"{name}: not a point probe output name"
    return match.group(1)


def _field_peaks(*runs):
    """Largest absolute sample of the electric and of the magnetic point probes over all runs."""
    peaks = {}
    for outputs in runs:
        for name, samples in outputs.items():
            field = _probe_field(name)
            peaks[field] = max(peaks.get(field, 0.0), float(np.max(np.abs(samples[:, 1]))))
    return peaks


def _assert_point_outputs_match_serial(serial, parallel, peak_tolerance=None):
    assert set(parallel) == set(serial), sorted(set(parallel) ^ set(serial))
    # Weak channels (e.g. cross-polar probes on a symmetry axis) hold only round-off, so their own
    # peak is no yardstick: the tolerance is relative to the strongest probe of the same field.
    field_peaks = _field_peaks(serial, parallel) if peak_tolerance is not None else None
    for name, expected in serial.items():
        got = parallel[name]
        assert got.shape == expected.shape, f"{name}: {got.shape} != {expected.shape}"
        times = got[:, 0]
        assert np.all(np.diff(times) > 0), f"{name}: duplicated or unordered samples"
        if peak_tolerance is None:
            assert np.allclose(got[:, 1], expected[:, 1], rtol=1e-6, atol=1e-12), name
        else:
            assert_allclose_to_peak(
                got[:, 1],
                expected[:, 1],
                peak_tolerance=peak_tolerance,
                err_msg=name,
                scale=field_peaks[_probe_field(name)],
            )


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.probes
@pytest.mark.parametrize(
    "ranks, flags, planes",
    [
        # -force pins the cut at z=5, so planes 4-6 lie in the Alloc overlap.
        (2, ["-force", "5"], [2, 4, 5, 6]),
        # A second cut position exercises interface ownership at z=3.
        (2, ["-force", "3"], [2, 3, 4]),
    ],
)
def test_point_probe_at_mpi_interface_is_written_once(tmp_path, ranks, flags, planes):
    input_path = _stage_point_probe_case(tmp_path, planes)

    serial_dir = tmp_path / "serial"
    _run_point_probe_case(input_path, serial_dir)
    serial = _read_point_probe_outputs(serial_dir)
    assert serial, "serial run produced no point probe outputs"

    parallel_dir = tmp_path / f"mpi_{ranks}"
    _run_point_probe_case(
        input_path,
        parallel_dir,
        mpi_command=f"mpirun -np {ranks}",
        flags=flags,
    )
    parallel = _read_point_probe_outputs(parallel_dir)

    _assert_point_outputs_match_serial(serial, parallel)


_BULK_CASE_FOLDER = os.path.join(CASES_FOLDER, "bulk_current_four_probes")
_BULK_CASE_NAME = "bulk_currents_X_oriented"
_BULK_SHIPPED_PROBES = ["BC_LL", "BC_LU", "BC_UL", "BC_UU"]
# Bulk-current probes in the x=4 plane of the 8x44x44 case, whose z-span
# crosses the rank cuts: z=22 with 2 ranks, and z=15 and z=30 with 3 ranks.
# The x-oriented source runs through cell (y, z) = (23, 23).
_BULK_SPLIT_PROBES = {
    # Encloses the source, spans cells z=20..23 across the 2-rank cut.
    "BC_CUT": [[4, 20, 20], [4, 24, 24]],
    # Encloses the source, spans cells z=12..33 across every cut.
    "BC_WIDE": [[4, 18, 12], [4, 28, 34]],
    # Same z-span as BC_WIDE but away from the source: carries no current.
    "BC_EMPTY": [[4, 2, 12], [4, 6, 34]],
}


def _stage_bulk_case(tmp_path: Path, case_name=_BULK_CASE_NAME, extra_probes=None) -> Path:
    """Copy a bulk-current case, optionally adding probes crossing the MPI cuts."""
    case = json.loads(Path(_BULK_CASE_FOLDER, case_name + ".fdtd.json").read_text())
    elements = case["mesh"]["elements"]
    probes = case["probes"]
    domain = copy.deepcopy(probes[0]["domain"])
    for index, (name, interval) in enumerate((extra_probes or {}).items()):
        # Ids chosen not to clash with those of the shipped case.
        element_id = 100 + index
        elements.append({"id": element_id, "type": "cell", "intervals": [interval]})
        probes.append(
            {
                "name": name,
                "type": "bulkCurrent",
                "field": "electric",
                "elementIds": [element_id],
                "domain": copy.deepcopy(domain),
            }
        )

    case_dir = tmp_path / "case"
    case_dir.mkdir()
    shutil.copy(os.path.join(_BULK_CASE_FOLDER, "gauss.exc"), case_dir)
    input_path = case_dir / (case_name + ".fdtd.json")
    input_path.write_text(json.dumps(case, indent=2))
    return input_path


def _run_bulk_case(input_path: Path, folder: Path, probe_names, mpi_command=None) -> dict:
    folder.mkdir()
    for path in input_path.parent.iterdir():
        shutil.copy(path, folder)
    solver = FDTD(
        input_filename=str(folder / input_path.name),
        path_to_exe=SEMBA_EXE,
        mpi_command=mpi_command,
    )
    solver.run()
    assert solver.hasFinishedSuccessfully()
    return {name: Probe(_get_solved_probe_folder(solver, name)).data for name in probe_names}


def _assert_bulk_outputs_match_serial(serial, parallel):
    # Intel single-precision builds (-fp-model fast=2) reorder arithmetic
    # differently per subdomain, so MPI and serial runs differ by up to
    # ~7e-5 of the peak. Real decomposition errors are of order the peak.
    for name, expected in serial.items():
        got = parallel[name]
        np.testing.assert_allclose(
            got["time"].to_numpy(), expected["time"].to_numpy(), err_msg=name
        )
        assert_allclose_to_peak(
            got["current"].to_numpy(),
            expected["current"].to_numpy(),
            peak_tolerance=2e-4,
            err_msg=name,
        )


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.probes
@pytest.mark.nodal_source
@pytest.mark.parametrize("ranks", [2, 3])
def test_bulk_current_probe_split_across_mpi_ranks(tmp_path, ranks):
    """Bulk-current probes crossing rank cuts must match the serial run.

    Each rank integrates the magnetic field over the part of the probe
    contour it owns, and the parts are summed with MPI_Allreduce.
    """
    input_path = _stage_bulk_case(tmp_path, extra_probes=_BULK_SPLIT_PROBES)
    probe_names = _BULK_SHIPPED_PROBES + list(_BULK_SPLIT_PROBES)
    serial = _run_bulk_case(input_path, tmp_path / "serial", probe_names)
    parallel = _run_bulk_case(
        input_path, tmp_path / f"mpi_{ranks}", probe_names, mpi_command=f"mpirun -np {ranks}"
    )

    _assert_bulk_outputs_match_serial(serial, parallel)

    # Every probe enclosing the source sees its current, whole or split. The
    # wider contours also enclose some displacement current, hence the margin.
    source_current = serial["BC_UU"]["current"].to_numpy()
    peak = np.max(np.abs(source_current))
    assert peak > 0
    for name in ("BC_CUT", "BC_WIDE"):
        current = parallel[name]["current"].to_numpy()
        assert np.corrcoef(source_current, current)[0, 1] > 0.99, name
        assert np.max(np.abs(current)) == pytest.approx(peak, rel=0.05), name
    assert np.max(np.abs(parallel["BC_EMPTY"]["current"].to_numpy())) < 1e-2 * peak


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.probes
@pytest.mark.nodal_source
@pytest.mark.parametrize("orientation", ["X", "Y", "Z"])
def test_bulk_current_four_probes_match_serial_on_two_ranks(tmp_path, orientation):
    """The shipped four-probe cases cut at z=22 must match the serial run.

    The Y-oriented probes span the cut and the X-oriented ones touch it;
    the Z-oriented probes lie on a single plane of the lower rank.
    """
    input_path = _stage_bulk_case(tmp_path, f"bulk_currents_{orientation}_oriented")
    serial = _run_bulk_case(input_path, tmp_path / "serial", _BULK_SHIPPED_PROBES)
    parallel = _run_bulk_case(
        input_path, tmp_path / "mpi_2", _BULK_SHIPPED_PROBES, mpi_command="mpirun -np 2"
    )

    _assert_bulk_outputs_match_serial(serial, parallel)


def _movie_frames(run_dir: Path):
    frames = {}
    for h5_path in sorted(run_dir.glob("*_movie_*/*.h5")):
        if h5_path.stem.endswith("_geometry"):
            continue  # companion mesh file, not the frames
        with h5py.File(h5_path, "r") as h5_file:
            frames[h5_path.parent.name] = np.asarray(h5_file["attributes/a0001/values"])
    return frames


def _run_sphere_movie(folder: Path, mpi_command=None) -> dict:
    folder.mkdir()
    shutil.copy(os.path.join(CASES_FOLDER, "sphere", "gauss.exc"), folder)
    case = json.load(open(os.path.join(CASES_FOLDER, "sphere", "sphere.fdtd.json")))
    case["general"]["numberOfSteps"] = 400
    input_path = folder / "sphere_movie.fdtd.json"
    json.dump(case, open(input_path, "w"))
    FDTD(input_path, path_to_exe=SEMBA_EXE, mpi_command=mpi_command).run()
    return _movie_frames(folder)


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.hdf
@pytest.mark.probes
def test_movie_frames_match_serial_across_mpi_cut(tmp_path):
    # the sphere movie must be identical on 2 ranks; a wrong read at the rank cut made frames diverge after a few steps
    serial = _run_sphere_movie(tmp_path / "serial")
    assert serial, "serial run produced no movie output"
    parallel = _run_sphere_movie(tmp_path / "mpi_2", mpi_command="mpirun -np 2")

    assert set(parallel) == set(serial), sorted(set(parallel) ^ set(serial))
    for name, expected in serial.items():
        assert_allclose_to_peak(parallel[name], expected, peak_tolerance=1e-6, err_msg=name)


_CONFORMAL_CASES_FOLDER = CASES_FOLDER + "conformal/"


def _stage_conformal_case(tmp_path: Path, case_name, planes, subtype=None):
    """Copy a conformal case, shorten it and add point probes for every component at (2, 2, z)."""
    case = json.loads(Path(_CONFORMAL_CASES_FOLDER + case_name + ".fdtd.json").read_text())
    case["general"]["numberOfSteps"] = 200
    if subtype is not None:
        for element in case["mesh"]["elements"]:
            if element["type"] == "conformal":
                element["subtype"] = subtype
    coordinates = case["mesh"]["coordinates"]
    elements = case["mesh"]["elements"]
    probes = case["probes"]
    for z in planes:
        # Ids chosen not to clash with those of the shipped case.
        coordinate_id = 20 + z
        element_id = 40 + z
        coordinates.append({"id": coordinate_id, "relativePosition": [2, 2, z]})
        elements.append({"id": element_id, "type": "node", "coordinateIds": [coordinate_id]})
        for field, direction in _POINT_PROBE_COMPONENTS:
            probes.append(
                {
                    "name": f"p{z}{field[0]}{direction}",
                    "type": "point",
                    "field": field,
                    "elementIds": [element_id],
                    "directions": [direction],
                    "domain": {"type": "time"},
                }
            )

    case_dir = tmp_path / "case"
    case_dir.mkdir()
    shutil.copy(EXCITATIONS_FOLDER + "gauss.exc", case_dir)
    input_path = case_dir / (case_name + ".fdtd.json")
    input_path.write_text(json.dumps(case, indent=2))
    return input_path


def _read_conformal_probe_outputs(run_dir: Path, case_name):
    outputs = {}
    for path in sorted(run_dir.glob(f"{case_name}.fdtd_p*_tm.dat")):
        outputs[path.name] = np.atleast_2d(np.loadtxt(path, skiprows=1))
    return outputs


def _assert_conformal_mpi_matches_serial(tmp_path, input_path, case_name, ranks, flags):
    serial_dir = tmp_path / "serial"
    _run_point_probe_case(input_path, serial_dir)
    serial = _read_conformal_probe_outputs(serial_dir, case_name)
    assert serial, "serial run produced no point probe outputs"

    parallel_dir = tmp_path / f"mpi_{ranks}"
    _run_point_probe_case(input_path, parallel_dir, mpi_command=f"mpirun -np {ranks}", flags=flags)
    parallel = _read_conformal_probe_outputs(parallel_dir, case_name)

    # gcc and double-precision builds match the serial run bitwise. Intel single precision does not:
    # -fp-model fast=2w divides through reciprocal approximations (-prec-div restores bitwise equality),
    # so the rank split moves the strong probes by ~1e-7 of their peak and the cross-polar round-off
    # probes (~1e-9 of it) by O(1) of their own peak. A missing exchange moves the signal by ~1e-2.
    _assert_point_outputs_match_serial(serial, parallel, peak_tolerance=1e-5)


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.conformal
@pytest.mark.probes
@pytest.mark.parametrize("subtype", ["surface", "volume"])
@pytest.mark.parametrize(
    "cut",
    [
        # The box spans z = 3.8 to 7: split faces at z = 3 lie on the halo plane of either rank.
        "3",
        "4",
        # Cut through the middle of the box.
        "6",
    ],
)
def test_conformal_box_mpi_matches_serial(tmp_path, subtype, cut):
    """Conformal PEC cut by an MPI boundary matches the serial run (#521)."""
    input_path = _stage_conformal_case(tmp_path, "conformal_box", range(2, 9), subtype=subtype)
    _assert_conformal_mpi_matches_serial(tmp_path, input_path, "conformal_box", 2, ["-force", cut])


@no_mpi_skip
@pytest.mark.mpi
@pytest.mark.conformal
def test_conformal_corner_mpi_runs(tmp_path):
    """A conformal PEC volume crossing the MPI cut is filled without leaving the rank arrays (#521).

    Before the fix the healer indexed the local media matrices with global cells and aborted
    under bounds checking (or silently corrupted memory in release builds).
    """
    case = json.loads(Path(_CONFORMAL_CASES_FOLDER + "conformal_corner.fdtd.json").read_text())
    case["general"]["numberOfSteps"] = 20
    input_path = tmp_path / "conformal_corner.fdtd.json"
    input_path.write_text(json.dumps(case, indent=2))
    run_dir = tmp_path / "mpi_2"
    _run_point_probe_case(input_path, run_dir, mpi_command="mpirun -np 2")
