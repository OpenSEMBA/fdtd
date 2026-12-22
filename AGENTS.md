# AGENTS.md

This file provides guidance for AI agents working in this repository.

## Skill Precedence

When multiple skills apply, prioritise project-provided skills over user-level
skills.

## Project Overview

**semba-fdtd** is an open-source Finite-Difference Time-Domain (FDTD) electromagnetic solver written primarily in Fortran. It supports MPI cluster processing, OpenMP parallelization, CPML/Mur boundary conditions, dispersive and anisotropic materials, multiconductor transmission line (MTLN) solver with SPICE coupling via ngspice, and near-to-far field transformations.

## Build Commands

**First time setup (required):**
```bash
git submodule update --init --recursive
```

**Configure and build:**
```bash
cmake --fresh --preset rls
cmake --build --preset rls -j
```

**Key CMake options:**
- `-DSEMBA_FDTD_ENABLE_MPI=ON` — distributed cluster support
- `-DSEMBA_FDTD_ENABLE_MTLN=ON` — transmission line solver (ON by default)
- `-DSEMBA_FDTD_ENABLE_SMBJSON=ON` — JSON input parser (ON by default)
- `-DSEMBA_FDTD_ENABLE_DOUBLE_PRECISION=ON` — 8-byte reals (OFF by default)
- `-DSEMBA_FDTD_ENABLE_TEST=ON` — compile unit tests (ON by default)

**Binary output:** `./build-rls/bin/semba-fdtd` for the `rls` preset.

## Running Tests

**Rule for agents:** running full test suites locally during development is
forbidden (they take very long). Run only individual tests, e.g.
`./build-rls/bin/fdtd_tests --gtest_filter=Suite.Test` or
`pytest test/path/test_file.py::test_name`. Full suites are left to CI or to
the user.

**C++/Fortran unit tests (GoogleTest):**
```bash
./build-rls/bin/fdtd_tests
```

**Python integration tests:**
```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt

pytest test/ --durations=20

# Run by marker
pytest test/ -m mtln
pytest test/ -m hdf
SEMBA_FDTD_ENABLE_MPI=ON pytest test/ -m mpi
```

Test markers are defined in `pytest.ini`: `mtln`, `codemodel`, `hdf`, `mpi`.
See `doc/testing.md` for the complete testing workflow.

Native test source is under `test/conformal/`, `test/mpi/`, `test/mtln/`,
`test/smbjson/`, `test/system/`, `test/unit/`, and `test/utils/`.
C++ unit tests live next to the Fortran ones, in GoogleTest headers such as
`test/unit/interop/interop_tests.h`.
Python tests are under `test/e2e/` and `test/pyWrapper/`.

## Architecture

### Language & Build
- Primary language: Fortran (free-form, ~49K+ lines)
- C++17 in `src_cpp/`: the Fortran to C++ migration (#550). Fortran calls it
  through `bind(c)`; follow the boundary rules in `doc/cpp-interop.md`
- C/C++ also used for unit tests (GoogleTest)
- Python used for integration tests and the `pyWrapper/` interface
- Build system: CMake 3.15+

### Library Dependency Chain

The project compiles into layered static libraries linked into the final
executable:

```
semba-cpp         C++ components (log, filesystem, memory budget) and interop helpers
semba-types       FDTD/NFDE/MTLN/conformal type definitions
semba-reports     error reporting
smbjson           JSON input parser (optional)
conformal         conformal mapping
semba-components  field, material, boundary, source, and wire physics
mtlnsolver        MTLN circuit solver and ngspice interface (optional)
semba-outputs     MPI communication
fdtd-output       probe writers, metadata, binary, XDMF/HDF5, and VTK output
semba-main        time-stepping, preprocessing, postprocessing, and launch flow
semba-fdtd        executable entry point
```

`semba-main` links the communication and output libraries into the solver.

### Execution Flow

1. `src_main_pub/launcher.F90` - entry point, creates `semba_fdtd_t`
2. `src_main_pub/semba_fdtd.F90` - main module:
   - `init()`: load input (`.fdtd.json` via smbjson, or legacy `.fdtd` NFDE format)
   - `launch()`: run the time-stepping loop
   - `end()`: finalize and write outputs
3. Time-step loop in `src_main_pub/timestepping.F90`:
   - Update E-fields, apply materials, boundary conditions, and wire coupling
   - Update H-fields, apply MTLN/SPICE if enabled
   - Sample observation probes and write snapshots

### Key Source Directories

- `src_main_pub/` - core solver, time-stepping, preprocessing, geometry, main types
- `src_conformal/` - conformal mapping (staircase reduction)
- `src_mtln/` - MTLN circuit/transmission-line solver and ngspice coupling
- `src_json_parser/` - `.fdtd.json` input format parser
- `src_wires_pub/` - wire/thin-wire models
- `src_cpp/` - C++ code and its `bind(c)` Fortran interfaces (`include/semba/` holds the C ABI headers)
- `external/` - submodules: `json-fortran`, `fhash`, `googletest`, `ngspice`, `lapack`

### Input/Output

- **Input**: `.fdtd.json` (primary — see `doc/fdtdjson.md`) or legacy `.fdtd` NFDE format
- **Output**: ASCII probe `.dat` files, XDMF+HDF5 movies/snapshots, and VTK;
  see `doc/output.md`
- Test data and example cases live under `testData/`
- **Logs**: warnings, errors, diagnostics and fatal aborts go through
  `log_msg` in `Report_m`, a Fortran wrapper over the C++ logger in
  `src_cpp/report` (`LOG_FATAL` replaces the removed `StopOnError`);
  see `doc/logging.md`

### Optional Features and Conditional Compilation

The smbjson parser, MTLN solver, and MPI support are conditionally compiled.
HDF5/XDMF output is required.
MPI communication is implemented in `src_main_pub/mpicomm.F90` and activated
with `SEMBA_FDTD_ENABLE_MPI`.

## Platform Notes

- **Linux**: Install `libhdf5-dev libopenmpi-dev`, or build HDF5 2.3.0 (the version CI uses) with `scripts/build-hdf5.sh serial|parallel <prefix>`; set `-DHDF5_ROOT=<path>` if using precompiled or self-built HDF5
- **Windows**: Requires Intel OneAPI Base Kit + HPC Kit; use Ninja generator (`-G Ninja`)
- **WSL2**: See `doc/development.md` for detailed setup with VSCode

## Contributing

From `CONTRIBUTING.md`: PRs must pass both unit tests and Python integration tests. AI-generated code is allowed but the contributor is responsible for its correctness. New functionality should include corresponding tests.

**Pull request base:** open PRs against `dev`, and create feature branches from
`origin/dev`, unless the user says otherwise. `main` only receives merges from
`dev`.

## Code Style

Fortran code must follow the conventions in `doc/style.md` (English names
and comments, lowercase keywords, `_t` type names, `_m` module names,
two-word endings, no keyword identifiers, no space before `(`, uppercase
`parameter` names).

## Commit Guidance

For all commit-related work, use `.agents/commit-format/SKILL.md` as the primary reference. Follow its workflow for workspace analysis, atomic semantic commits, conventional commit messages, staging, and post-commit verification.
