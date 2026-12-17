# MTLN build forks

This page lists every place where the code, the build or the tests split on
the `CompileWithMTLN` macro or the `SEMBA_FDTD_ENABLE_MTLN` option. It is the
inventory for issue #552, which moves the choice of wire model from compile
time to run time, and for the later issue that removes the macro.

Line numbers are those of commit `ef2043b3`. They shift as the code changes.

## Background

The ON build (`SEMBA_FDTD_ENABLE_MTLN=ON`, the default) always ran MTLN wires.
Holland wires needed an OFF build. After #552, one ON binary runs either model,
chosen by `general.wireFlavor` in the input (`mtln` by default, or
`holland`). OFF builds are unsupported: the option stays, always ON, until the
macro is removed.

Each fork gets one of these actions:

| Action | Meaning |
| --- | --- |
| Done (step N) | Already changed in #552 step N |
| Step 3: change | The solver must choose by flavor at run time (all done in step 3) |
| Step 3: safe | Works unchanged with `holland`, because the MTLN data is empty |
| Keep | Only declares MTLN types or modules; removed with the macro |
| Step 4 / Step 5 | Changed by the test or CI step of #552 |

"Empty MTLN data" means: with `holland`, the parser leaves `mtln` with zero
cables (`n_sh = n_unsh = 0`), `InitWires_mtln` is never called, and the MTLN
solver's `bundles` are never allocated.

## Parser

| Location | What the fork does | Action |
| --- | --- | --- |
| `src_json_parser/smbjson.F90:5` | `use mtln_types_m` | Keep |
| `src_json_parser/smbjson.F90:45` | Declares `readMTLN` | Keep |
| `src_json_parser/smbjson.F90:203` | Reads MTLN data when the flavor is `mtln`; an OFF build stops with "binary compiled without MTLN" | Done (step 1) |
| `src_json_parser/smbjson.F90:3407` | `readMTLN` and its helpers | Keep |
| `src_json_parser/nfdetypes_extension.F90:156` | Allocates empty MTLN lists in a new problem | Keep |
| `src_json_parser/parser_tools.F90:9`, `:23` | MTLN terminal node type | Keep |

Before #552, the parser also had a fork that read either MTLN or Holland wires,
and two forks that hid the Holland wire-probe reader in ON builds. Step 1
removed them. Step 2 added `validateWireFlavor`, which has no fork.

## Types

| Location | What the fork does | Action |
| --- | --- | --- |
| `src_main_pub/nfde_types.F90:4` | `use mtln_types_m` | Keep |
| `src_main_pub/nfde_types.F90:793` | `mtln` field of `Parseador_t` | Keep |
| `src_main_pub/fdetypes.F90:388`, `:694` | `Multiwires_t` and the `Multiwire` field of a medium | Keep |

## Solver: `src_main_pub/timestepping.F90`

| Location | What the fork does | Action |
| --- | --- | --- |
| `:58`, `:80` | `use` of the MTLN wire modules | Keep |
| `:109` | `mtlnObservationInitialized` flag | Keep |
| `:123` | `mtln_parsed` field of the solver | Keep |
| `:162`, `:316` | `launch_mtln_simulation` (MTLN-only problem) | Keep |
| `:638` | Initializes MTLN observation if there are MTLN bundles | Step 3: safe (no bundles with `holland`) |
| `:1219` | Wire initialization: `InitWires_mtln` when ON, else Holland, Berenger or slanted | Done (step 3): `InitWires_mtln` only for `mtln`; the Holland, Berenger and slanted branches no longer sit in `#else` |
| `:1332` | Text of the unstable-dt message | Done (step 3): text chosen by flavor |
| `:2104` | Updates MTLN observation if it was initialized | Step 3: safe |
| `:3006` | `solver_advanceWiresE`: `AdvanceWiresE_mtln` when ON, else Holland, Berenger or slanted | Done (step 3): `AdvanceWiresE_mtln` only for `mtln` |
| `:3151` | Closes MTLN observation if it was initialized | Step 3: safe |

These Holland paths have no fork: they already test `wiresflavor` at run time.
They need no change in step 3.

- `solver_advanceWiresH` (`:3033`)
- MPI Holland wire initialization (`:1649`)
- `ReportWireJunctions` (`:1675`)
- MPI wire flushes (`:1704`, `:2160`)

Berenger and slanted wires sit behind `CompileWithBerengerWires` and
`CompileWithSlantedWires`. No CMake file defines them, so only the `holland`
and `transition` flavors are ever compiled.

## Main program: `src_main_pub/semba_fdtd.F90`

| Location | What the fork does | Action |
| --- | --- | --- |
| `:55` | `mtln_parsed` field | Keep |
| `:301` | Rejects `.nfde` input when ON (private builds only) | Done (step 3): fork removed; `.nfde` inputs have no flavor and always use Holland |
| `:341` | Launches an MTLN-only problem when `mtlnProblem` is true | Step 3: safe (step 2 rejects `mtlnProblem` with `holland`) |
| `:389`, `:405` | Copies the final time step into `mtln_parsed` | Step 3: safe |
| `:505` | Prints "Wire model: MTLN wires", or the Holland details when OFF | Done (step 3): chosen by flavor |
| `:729`, `:816` | Hands the parsed MTLN data to the solver | Step 3: safe (empty data) |
| `:863` | Rejects `.nfde` input when ON (MPI builds) | Done (step 3): fork removed, as `:301` |
| `:1119` | Copies `mtln_parsed` into the solver | Step 3: safe |

Step 3 also adds code with no fork. After `data_loader`, a `.json` input with
`wireFlavor` `mtln` sets `this%l%wiresflavor = 'mtln'`; with `holland` the
default `holland` of `default_flags` is kept. Only the JSON chooses MTLN or
Holland: `interpreta` stops with a fatal error when `-wiresflavor` is given
for an `mtln` input, and otherwise lets the switch pick the Holland variant.

## Output

| Location | What the fork does | Action |
| --- | --- | --- |
| `src_output/output.F90:29` | `use` of the MTLN solver | Keep |
| `src_output/output.F90:184` | `thereAreMtlnObservations` flag | Keep |
| `src_output/output.F90:218` | Looks for MTLN probes; warns "mtln solver has not bundles allocated" when there are none | Done (step 3): runs only for `mtln`, so Holland runs get no false warning |
| `src_output/output.F90:430` | Adds MTLN probes to the observation flag | Step 3: safe |
| `src_output/output.F90:967`, `:1090` | Counts memory of MTLN probe buffers | Step 3: safe (checks `allocated(bundles)`) |
| `src_output/output.F90:1257`, `:1273` | Deletes MTLN probe output files | Step 3: safe (checks `allocated(bundles)`) |
| `src_output/mapVTKOutput.F90:17` | `use` of the MTLN solver | Keep |
| `src_output/mapVTKOutput.F90:113`, `:151`, `:213` | Adds MTLN segments to the VTK map | Step 3: safe (checks `associated` and `allocated`) |

## Preprocessing and rotation

| Location | What the fork does | Action |
| --- | --- | --- |
| `src_main_pub/preprocess_geom.F90:16` | `use mtln_types_m` | Keep |
| `src_main_pub/preprocess_geom.F90:236` | Adds one medium per unshielded multiwire | Step 3: safe (`n_unsh = 0`) |
| `src_main_pub/preprocess_geom.F90:2551` | Creates the multiwire media | Step 3: safe (loop over `n_sh + n_unsh = 0`) |
| `src_main_pub/preprocess_geom.F90:8044` | Counts multiwire tags | Step 3: safe |
| `src_main_pub/nfde_rotate.F90:34`, `:41` | Rotates MTLN cables for `-mpidir` | Step 3: safe (no cables) |

## Other source files

| Location | What the fork does | Action |
| --- | --- | --- |
| `src_wires_pub/wires_mtln.F90:7` | The whole MTLN wire coupling module | Keep |
| `src_main_pub/interpret_switches.F90:1316` | Prints "Compiled WITH MTLN support" | Keep |

## Native tests

| Location | What the fork does | Action |
| --- | --- | --- |
| `test/fdtd_tests.cpp:7` | Includes the MTLN test suite | Keep |
| `test/smbjson/smbjson_tests.h:106` | MTLN parser tests when ON; `read_holland1981` only when OFF | Done (step 4): `read_holland1981` runs on ON with `holland1981_hollandFlavor.fdtd.json`; the `#else` is gone. Step 5 moved `read_wireFlavor_default_mtln` into the ON-only block, because an OFF build stops on an `mtln` input |
| `test/smbjson/smbjson_testingTools.F90:3`, `:66`, `:85` | Compares MTLN data and builds MTLN test cables | Keep |
| `test/smbjson/test_read_nodal_source_resistance.F90:26`, `:72` | Checks the parsed MTLN cable | Keep |
| `test/smbjson/test_read_wire_probe_defaults.F90:18` | Checks wire probes in MTLN when ON, in Holland when OFF | Done (step 4): both checked on ON, the classic probe with `wireProbeDefaults_hollandFlavor.fdtd.json`. Step 5 put back `#ifdef CompileWithMTLN` around the MTLN check only, so the deprecated OFF presets still build `fdtd_tests` |
| `test/unit/rotate/rotate_tests.h:21`, `:43` | MTLN rotation test | Keep |

## Build

| Location | What it does | Action |
| --- | --- | --- |
| `CMakeLists.txt:23` | `option(SEMBA_FDTD_ENABLE_MTLN ... ON)` | Keep (always ON) |
| `CMakeLists.txt:67`, `:248` | Defines `CompileWithMTLN`, builds `src_mtln` and ngspice | Keep |
| `CMakeLists.txt:291` | Makes the components depend on the MTLN solver | Keep |
| `external/CMakeLists.txt:2`, `:20` | Builds fhash and ngspice | Keep |
| `test/CMakeLists.txt:9` | Builds the MTLN tests | Keep |
| `test/smbjson/CMakeLists.txt:27` | Adds the MTLN parser tests | Keep |
| `test/unit/rotate/CMakeLists.txt:25` | Adds the MTLN rotation test | Keep |
| `CMakePresets.json` | `dbg-nomtln`, `rls-nomtln` and `intel-rls-nomtln` presets | Done (step 5): `displayName` says they are deprecated |

## Python tests

The markers are defined in `test/utils/utils.py`. They read the build option
through `test/utils/build_resolver.py`.

| Marker | Meaning | Uses | Action |
| --- | --- | --- | --- |
| `mtln_skip` | Skip when MTLN is ON (Holland-only tests) | 17: `test_integration.py` 12, `test_full_system.py` 4, `test_wire_probe_e2e.py` 1 | Done (step 4): the tests set `wireFlavor = "holland"`; the marker is deleted |
| `no_mtln_skip` | Skip when MTLN is OFF (MTLN-only tests) | 34 in 7 files | Keep (never skips on an ON build) |

`test/e2e/input/test_empty_excitation_files_e2e.py:20` defines its own
OFF-skip, and `test/pyWrapper/unit/test_pyWrapper.py:665` tests how the
wrapper finds an OFF build directory. Both keep working on an ON build.

## CI and editor

| Location | What it does | Action |
| --- | --- | --- |
| `.github/workflows/ubuntu.yml`, `windows.yml` | Build matrix `mtln: ["ON", "OFF"]` | Done (step 5): `mtln: ["ON"]` |
| `.github/workflows/automatic-release-*.yml` | Build matrix `mtln: ["ON"]` | Keep |
| `.vscode/tasks.json`, `.vscode/tasks.dev.json` | "CMake: configure/build Debug no-MTLN" tasks | Done (step 5): `detail` says they are deprecated |

## Summary

| Action | Count |
| --- | --- |
| Done in steps 1 and 2 | 1 remaining fork (`smbjson.F90:203`), 3 removed |
| Done in step 3 | 7 (`timestepping.F90` 1219, 1332, 3006; `semba_fdtd.F90` 301, 505, 863; `output.F90` 218); 2 of them removed |
| Step 3: safe | 22 |
| Done in step 4 | 2 native test forks, 17 Python marker uses (marker deleted) |
| Done in step 5 | CI matrices, presets, `.vscode` tasks; 1 native test fork put back, 1 test moved to the ON-only block |
| Keep until the macro is removed | the rest: type declarations, `use` statements, MTLN-only code and tests, CMake |
