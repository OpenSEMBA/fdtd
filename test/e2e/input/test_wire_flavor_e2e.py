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
    tmp_path: Path, filename: str, *flags: str, wire_flavor: str | None = None
) -> subprocess.CompletedProcess[str]:
    """Copy an input example, optionally change its wire flavor, and run it."""
    input_path = tmp_path / filename
    shutil.copy2(EXAMPLES / filename, input_path)
    if wire_flavor is not None:
        case = json.loads(input_path.read_text(encoding="utf-8"))
        if wire_flavor:
            case["general"]["wireFlavor"] = wire_flavor
        else:
            del case["general"]["wireFlavor"]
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


def test_wiresflavor_switch_conflicts_with_mtln_input(tmp_path):
    """Only the input chooses MTLN or Holland: the switch cannot change an mtln input."""
    process = _run_example(tmp_path, VALID_HOLLAND, "-wiresflavor", "holland", wire_flavor="")

    assert process.returncode != 0, _output(process)
    assert '-wiresflavor holland needs general.wireFlavor "holland"' in _output(process)


def test_wiresflavor_switch_picks_holland_variant(tmp_path):
    """With a holland input, the switch picks the Holland variant."""
    process = _run_example(tmp_path, VALID_HOLLAND, "-wiresflavor", "transition")

    assert process.returncode == 0, _output(process)
    assert "Wire model: transition" in _output(process)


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
