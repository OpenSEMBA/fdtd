#%% Setup
"""Capacitance of a periodic parallel-plate capacitor from a known charge.

The nodal source carries a Gaussian current pulse from the bottom plate to the
top plate, so the charge left on the plates is Q = integral(I). Once the pulse
is over, the voltage between the plates gives C = Q / V.

The voltage is read in two ways:
- a line probe integrates E along a vertical edge;
- a point probe gives Ez, and V = Ez * dz, because the grid E of a conformal
  edge cut by the plate is the field averaged over the whole edge, not the
  field in the gap. Using V = Ez * 0.75 * dz underestimates C by 25 %.

The x and y boundaries are periodic, so there is no fringing field. In the
conformal case the top plate lies at 0.75 cells and rises to 1 cell around the
generator, so the reference is C = eps0 * integral(dA / h).
"""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.constants import epsilon_0

CASE_DIR = Path(__file__).resolve().parent
REPOSITORY_DIR = CASE_DIR.parents[2]
sys.path.insert(0, str(REPOSITORY_DIR / 'src_pyWrapper'))
from pyWrapper import FDTD, Probe  # noqa: E402

SEMBA_EXE = REPOSITORY_DIR / 'build-rls/bin/semba-fdtd'
RUN_DIR = CASE_DIR / 'run'


def inverse_gap_area(plate, dx, dy, dz):
    """Integral of dA/h over the top plate, in metres."""
    total = 0.0
    for start, end in plate.get('intervals', []):
        total += abs(end[0] - start[0]) * abs(end[1] - start[1]) / start[2]
    positions = {c['id']: np.array(c['relativePosition'], dtype=float)
                 for c in plate.get('coordinates', [])}
    nodes, weights = np.polynomial.legendre.leggauss(20)
    nodes, weights = 0.5 * (nodes + 1.0), 0.5 * weights
    u, v = np.meshgrid(nodes, nodes, indexing='ij')
    w = np.outer(weights, weights) * u
    for triangle in plate.get('triangles', []):
        p0, p1, p2 = (positions[index] for index in triangle)
        e1, e2 = p1 - p0, p2 - p0
        h = p0[2] + u * (1.0 - v) * e1[2] + u * v * e2[2]
        total += abs(e1[0] * e2[1] - e1[1] * e2[0]) * np.sum(w / h)
    return total * dx * dy / dz


def measure(case_name):
    run_dir = RUN_DIR / case_name
    run_dir.mkdir(parents=True, exist_ok=True)
    solver = FDTD(input_filename=str(CASE_DIR / f'{case_name}.fdtd.json'),
                  path_to_exe=str(SEMBA_EXE), run_in_folder=run_dir)
    solver.cleanUp()
    solver.run()

    pulse = np.loadtxt(run_dir / 'charge_pulse.exc')
    charge = np.trapezoid(pulse[:, 1], pulse[:, 0])
    steps = solver['mesh']['grid']['steps']
    dx, dy, dz = steps['x'][0], steps['y'][0], steps['z'][0]

    voltages = {}
    for name in ('GapEdge', 'PatchEdge'):
        probe = Probe(next(f for f in solver.getSolvedProbeFolders(name)))
        time, ez = probe['time'].to_numpy(), probe['field'].to_numpy()
        voltages[name] = abs(np.mean(ez[time > time[-1] - 3e-9])) * dz
    for name in ('GapLine', 'PatchLine'):
        data = np.loadtxt(next(run_dir.glob(f'*_{name}_LI_*.dat')), skiprows=1)
        time, line = data[:, 0], data[:, 1]
        voltages[name] = abs(np.mean(line[time > time[-1] - 3e-9]))

    plate = next(e for e in solver['mesh']['elements'] if e['name'] == 'PlaneTop')
    if plate['type'] == 'conformal':
        expected = epsilon_0 * inverse_gap_area(plate, dx, dy, dz)
    else:
        cells = solver['mesh']['grid']['numberOfCells']
        expected = epsilon_0 * cells[0] * dx * cells[1] * dy / dz
    return charge, voltages, expected


#%% Run and compare
results = {}
for case_name in ('capacitor_charge_staircased', 'capacitor_charge_conformal'):
    charge, voltages, expected = measure(case_name)
    print(f'{case_name}: Q = {charge:.6e} C, C_th = {expected:.6e} F')
    for name, voltage in voltages.items():
        capacitance = charge / voltage
        error = 100 * (capacitance - expected) / expected
        print(f'  {name:9s} V = {voltage:10.5f} V  C = {capacitance:.6e} F  ({error:+.2f} %)')
    results[case_name] = {'Q': charge, 'C_th': expected, 'V': voltages}

with open(RUN_DIR / 'results.json', 'w') as file:
    json.dump(results, file, indent=1)

# %%
