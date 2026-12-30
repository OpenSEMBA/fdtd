"""End-to-end checks for general.wireFlavor and the -wiresflavor switch."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from test.utils.build_resolver import solver_executable
from test.utils.utils import run_solver


PROJECT_ROOT = Path(__file__).resolve().parents[3]
EXAMPLES = PROJECT_ROOT / "testData" / "input_examples"
SEMBA_EXE = solver_executable(PROJECT_ROOT)
VALID_HOLLAND = "wireFlavor_holland_valid.fdtd.json"


def _run_example(
    tmp_path: Path,
    filename: str,
    *flags: str,
    wire_flavor: str | None = None,
    additional_arguments: str | None = None,
) -> subprocess.CompletedProcess[str]:
    """Copy an input example, optionally change its general entries, and run it.

    An empty wire_flavor removes general.wireFlavor, so the default applies.
    """
    input_path = tmp_path / filename
    shutil.copy2(EXAMPLES / filename, input_path)
    if wire_flavor is not None or additional_arguments is not None:
        case = json.loads(input_path.read_text(encoding="utf-8"))
        if wire_flavor:
            case["general"]["wireFlavor"] = wire_flavor
        elif wire_flavor == "":
            del case["general"]["wireFlavor"]
        if additional_arguments is not None:
            case["general"]["additionalArguments"] = additional_arguments
        input_path.write_text(json.dumps(case), encoding="utf-8")
    return run_solver(input_path, *flags, cwd=tmp_path, exe=SEMBA_EXE)


def _output(process: subprocess.CompletedProcess[str]) -> str:
    return process.stdout + process.stderr


def test_holland_flavor_runs_holland_wires(tmp_path):
    """A plain wire case with the holland flavor runs the Holland wire model."""
    process = _run_example(tmp_path, VALID_HOLLAND)

    assert process.returncode == 0, _output(process)
    assert "Wire model: holland" in _output(process)


def test_unknown_wire_flavor_stops(tmp_path):
    """An unknown flavor stops the run before any wire is read."""
    process = _run_example(tmp_path, VALID_HOLLAND, wire_flavor="holand")

    assert process.returncode != 0, _output(process)
    assert 'Unknown wireFlavor "holand"' in _output(process)


def test_transition_flavor_runs_transition_wires(tmp_path):
    """general.wireFlavor can name any available wire method, not only holland."""
    process = _run_example(tmp_path, VALID_HOLLAND, wire_flavor="transition")

    assert process.returncode == 0, _output(process)
    assert "Wire model: transition" in _output(process)


@pytest.mark.parametrize(
    "input_flavor, switch_flavor",
    [("", "holland"), ("holland", "mtln"), ("holland", "transition")],
)
def test_wiresflavor_switch_overrides_the_input(tmp_path, input_flavor, switch_flavor):
    """The console -wiresflavor wins over general.wireFlavor, like any other flag."""
    process = _run_example(
        tmp_path, VALID_HOLLAND, "-wiresflavor", switch_flavor, wire_flavor=input_flavor
    )

    reported = "MTLN wires" if switch_flavor == "mtln" else switch_flavor
    assert process.returncode == 0, _output(process)
    assert f"Wire model: {reported}" in _output(process)


def test_additional_arguments_override_the_input(tmp_path):
    """-wiresflavor in additionalArguments wins over general.wireFlavor."""
    process = _run_example(
        tmp_path, VALID_HOLLAND, wire_flavor="", additional_arguments="-wiresflavor holland"
    )

    assert process.returncode == 0, _output(process)
    assert "Wire model: holland" in _output(process)


def test_console_overrides_additional_arguments(tmp_path):
    """The console -wiresflavor wins over the one in additionalArguments."""
    process = _run_example(
        tmp_path,
        VALID_HOLLAND,
        "-wiresflavor",
        "transition",
        additional_arguments="-wiresflavor holland",
    )

    assert process.returncode == 0, _output(process)
    assert "Wire model: transition" in _output(process)


def test_switch_flavor_is_checked_against_the_input(tmp_path):
    """MTLN-only features are rejected for the final flavor, also when a flag chose it."""
    process = _run_example(
        tmp_path,
        "wireFlavor_holland_shieldedMultiwire.fdtd.json",
        "-wiresflavor",
        "holland",
        wire_flavor="mtln",
    )

    assert process.returncode != 0, _output(process)
    assert 'Material 3: shieldedMultiwire material needs wireFlavor "mtln"' in _output(process)


@pytest.mark.parametrize("flavor", ["berenger", "slanted"])
def test_unavailable_flavor_in_the_input_stops(tmp_path, flavor):
    """Wire methods that are not in the public code yet stop the run."""
    process = _run_example(tmp_path, VALID_HOLLAND, wire_flavor=flavor)

    assert process.returncode != 0, _output(process)
    assert f'Wire flavor "{flavor}" is not available yet' in _output(process)


@pytest.mark.parametrize("switch_flavor, flavor", [("berenger", "berenger"), ("experimental", "slanted")])
def test_unavailable_flavor_from_the_switch_stops(tmp_path, switch_flavor, flavor):
    """The same check applies when -wiresflavor asks for an unavailable method."""
    process = _run_example(tmp_path, VALID_HOLLAND, "-wiresflavor", switch_flavor)

    assert process.returncode != 0, _output(process)
    assert f'Wire flavor "{flavor}" is not available yet' in _output(process)


@pytest.mark.parametrize(
    "filename, message",
    [
        ("wireFlavor_holland_mtlnProblem.fdtd.json", 'mtlnProblem needs wireFlavor "mtln"'),
        ("wireFlavor_holland_shieldedMultiwire.fdtd.json",
         'Material 3: shieldedMultiwire material needs wireFlavor "mtln"'),
        ("wireFlavor_holland_circuitTerminal.fdtd.json",
         'Material 3: circuit termination needs wireFlavor "mtln"'),
        ("wireFlavor_holland_connectorTransferImpedances.fdtd.json",
         'Material 3: transferImpedancesPerMeter needs wireFlavor "mtln"'),
        ("wireFlavor_holland_transferImpedancePerMeter.fdtd.json",
         'Material 3: transferImpedancePerMeter needs wireFlavor "mtln"'),
    ],
)
def test_holland_flavor_rejects_mtln_only_features(tmp_path, filename, message):
    """Each feature that only MTLN can model stops a holland run with a clear message."""
    process = _run_example(tmp_path, filename)

    assert process.returncode != 0, _output(process)
    assert message in _output(process)
