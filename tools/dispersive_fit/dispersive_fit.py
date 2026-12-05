#!/usr/bin/env python3
"""Dispersive material models and fitting for .fdtd.json.

The models follow doc/fdtdjson.md: engineering time convention e^{+jwt},
s = jw, and the pole-residue form

    x(w) = constant + sum_k residue_k / (jw - pole_k),

where x is a relative permittivity or permeability. Complex poles are kept
together with their conjugates, as the solver expects.

Commands:
  vector-fit           fit tabulated data (CSV: f, real, imag) with poles
  djordjevic-sarkar    wideband FR-4-like dielectric from one measurement

Both print a "dispersive" material ready for the "materials" list.
"""

import argparse
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


def _jw(f):
    return 2j * np.pi * np.asarray(f, dtype=float)


# ---------------------------------------------------------------------------
# Direct evaluation of the standard models
# ---------------------------------------------------------------------------


def debye(f, eps_inf, delta_eps, tau):
    """eps_inf + delta_eps / (1 + j*w*tau)."""
    return eps_inf + delta_eps / (1.0 + _jw(f) * tau)


def drude(f, eps_inf, omega_p, gamma):
    """eps_inf - omega_p^2 / (w^2 - j*gamma*w)."""
    s = _jw(f)
    return eps_inf + omega_p**2 / (s * (s + gamma))


def lorentz(f, eps_inf, omega_p, omega_1, gamma):
    """eps_inf + omega_p^2 / (omega_1^2 - w^2 + j*gamma*w)."""
    s = _jw(f)
    return eps_inf + omega_p**2 / (omega_1**2 + s**2 + gamma * s)


def djordjevic_sarkar(f, eps_inf, delta_eps, f1, f2):
    """Wideband Debye model of Djordjevic and Sarkar.

    eps_inf + delta_eps / (m2 - m1) * log10((w2 + jw) / (w1 + jw)), with
    w1 = 2*pi*f1, w2 = 2*pi*f2, m1 = log10(w1) and m2 = log10(w2).
    """
    w1, w2 = 2.0 * np.pi * f1, 2.0 * np.pi * f2
    s = _jw(f)
    span = np.log10(w2) - np.log10(w1)
    return eps_inf + delta_eps / span * np.log10((w2 + s) / (w1 + s))


def djordjevic_sarkar_from_measurement(eps_meas, tand_meas, f_meas, f1=1e3, f2=1e12):
    """Return (eps_inf, delta_eps) matching eps' and tan(delta) at f_meas."""
    if not f1 < f_meas < f2:
        raise ValueError("f_meas must lie between f1 and f2")
    if eps_meas <= 0.0 or tand_meas <= 0.0:
        raise ValueError("eps_meas and tand_meas must be positive")
    unit = djordjevic_sarkar(f_meas, 0.0, 1.0, f1, f2)
    # eps = eps' - j*eps'' with eps'' = eps' * tan(delta).
    delta_eps = -eps_meas * tand_meas / unit.imag
    eps_inf = eps_meas - delta_eps * unit.real
    return eps_inf, delta_eps


# ---------------------------------------------------------------------------
# Pole-residue representation
# ---------------------------------------------------------------------------


@dataclass
class PoleResidue:
    """constant + sum_k residues[k] / (jw - poles[k])."""

    constant: float = 1.0
    poles: np.ndarray = field(default_factory=lambda: np.zeros(0, complex))
    residues: np.ndarray = field(default_factory=lambda: np.zeros(0, complex))

    def __post_init__(self):
        self.poles = np.asarray(self.poles, dtype=complex)
        self.residues = np.asarray(self.residues, dtype=complex)
        if self.poles.shape != self.residues.shape:
            raise ValueError("poles and residues must have the same length")

    def evaluate(self, f):
        s = _jw(f)[:, None]
        return self.constant + np.sum(self.residues / (s - self.poles), axis=1)

    def __add__(self, other):
        """Sum of two models; the constants add as susceptibilities."""
        return PoleResidue(
            self.constant + other.constant - 1.0,
            np.concatenate([self.poles, other.poles]),
            np.concatenate([self.residues, other.residues]),
        )

    def validate(self, tolerance=1e-6):
        """Raise ValueError unless the model satisfies the .fdtd.json rules."""
        if self.constant < 1.0:
            raise ValueError(f"constant {self.constant} must be >= 1")
        for pole, residue in zip(self.poles, self.residues):
            if pole.real > 0.0:
                raise ValueError(f"pole {pole} is unstable")
            if abs(pole.imag) <= tolerance * abs(pole):
                if abs(residue.imag) > tolerance * abs(residue):
                    raise ValueError(f"real pole {pole} has a complex residue")
                continue
            partner = np.isclose(self.poles, np.conj(pole), rtol=tolerance, atol=0.0) & np.isclose(
                self.residues, np.conj(residue), rtol=tolerance, atol=0.0
            )
            if not partner.any():
                raise ValueError(f"complex pole {pole} has no conjugate partner")

    def to_json(self):
        self.validate()
        return {
            "constant": float(self.constant),
            "poles": [[float(p.real), float(p.imag)] for p in self.poles],
            "residues": [[float(r.real), float(r.imag)] for r in self.residues],
        }


def debye_pole_residue(eps_inf, delta_eps, tau):
    return PoleResidue(eps_inf, [-1.0 / tau], [delta_eps / tau])


def lorentz_pole_residue(eps_inf, omega_p, omega_1, gamma):
    poles = np.roots([1.0, gamma, omega_1**2]).astype(complex)
    if np.isclose(poles[0], poles[1]):
        raise ValueError("double pole (omega_1 = 0 and gamma = 0) is unsupported")
    residues = omega_p**2 / np.array([poles[0] - poles[1], poles[1] - poles[0]])
    return PoleResidue(eps_inf, poles, residues)


def drude_pole_residue(eps_inf, omega_p, gamma):
    return lorentz_pole_residue(eps_inf, omega_p, 0.0, gamma)


def material_json(name, material_id, permittivity=None, permeability=None):
    """A "dispersive" material entry for the "materials" list."""
    if permittivity is None and permeability is None:
        raise ValueError("give a permittivity, a permeability or both")
    material = {"name": name, "id": material_id, "type": "dispersive"}
    if permittivity is not None:
        material["relativePermittivity"] = permittivity.to_json()
    if permeability is not None:
        material["relativePermeability"] = permeability.to_json()
    return material


# ---------------------------------------------------------------------------
# Fitting
# ---------------------------------------------------------------------------


def vector_fit(f, values, n_real=1, n_complex=1, pole_spacing="log"):
    """Fit values(f) with n_real real poles and n_complex conjugate pairs.

    Uses the vector fitting of scikit-rf. The result lists every conjugate
    pair explicitly.
    """
    import skrf
    from skrf.vectorFitting import VectorFitting

    f = np.asarray(f, dtype=float)
    values = np.asarray(values, dtype=complex)
    network = skrf.Network(
        frequency=skrf.Frequency.from_f(f, unit="hz"), s=values.reshape(-1, 1, 1)
    )
    fitter = VectorFitting(network)
    fitter.vector_fit(
        n_poles_real=n_real,
        n_poles_cmplx=n_complex,
        init_pole_spacing=pole_spacing,
        fit_constant=True,
        fit_proportional=False,
    )
    poles, residues = [], []
    for pole, residue in zip(fitter.poles, fitter.residues[0]):
        if pole.imag == 0.0:
            poles.append(complex(pole.real, 0.0))
            residues.append(complex(residue.real, 0.0))
        else:
            poles += [pole, np.conj(pole)]
            residues += [residue, np.conj(residue)]
    return PoleResidue(float(np.real(fitter.constant_coeff[0])), poles, residues)


def _fit(model, f, values, x0, lower, upper):
    values = np.asarray(values, dtype=complex)
    scale = np.max(np.abs(values))
    x0 = np.asarray(x0, dtype=float)
    # Optimize on parameters relative to the initial guess, so all are O(1).
    magnitude = np.where(x0 != 0.0, np.abs(x0), 1.0)

    def residual(x):
        difference = (model(f, *(x * magnitude)) - values) / scale
        return np.concatenate([difference.real, difference.imag])

    solution = least_squares(
        residual, x0 / magnitude, bounds=(np.asarray(lower) / magnitude, np.asarray(upper) / magnitude),
        xtol=1e-14, ftol=1e-14, gtol=1e-14,
    )
    return solution.x * magnitude


def fit_debye(f, values, x0):
    """Least-squares Debye fit; x0 = (eps_inf, delta_eps, tau)."""
    eps_inf, delta_eps, tau = _fit(debye, f, values, x0, [1.0, 0.0, 0.0], [np.inf] * 3)
    return {"epsInf": eps_inf, "deltaEps": delta_eps, "tau": tau}


def fit_drude(f, values, x0):
    """Least-squares Drude fit; x0 = (eps_inf, omega_p, gamma)."""
    eps_inf, omega_p, gamma = _fit(drude, f, values, x0, [1.0, 0.0, 0.0], [np.inf] * 3)
    return {"epsInf": eps_inf, "omegaP": omega_p, "gamma": gamma}


def fit_lorentz(f, values, x0):
    """Least-squares Lorentz fit; x0 = (eps_inf, omega_p, omega_1, gamma)."""
    eps_inf, omega_p, omega_1, gamma = _fit(lorentz, f, values, x0, [1.0, 0.0, 0.0, 0.0], [np.inf] * 4)
    return {"epsInf": eps_inf, "omegaP": omega_p, "omega1": omega_1, "gamma": gamma}


def djordjevic_sarkar_pole_residue(eps_meas, tand_meas, f_meas, f_min, f_max, f1=1e3, f2=1e12,
                                   poles_per_decade=2):
    """Real-pole approximation of the Djordjevic-Sarkar model over [f_min, f_max]."""
    eps_inf, delta_eps = djordjevic_sarkar_from_measurement(eps_meas, tand_meas, f_meas, f1, f2)
    f = np.logspace(np.log10(f_min), np.log10(f_max), 200)
    decades = np.log10(f_max / f_min)
    n_real = max(1, int(np.ceil(poles_per_decade * decades)))
    return vector_fit(f, djordjevic_sarkar(f, eps_inf, delta_eps, f1, f2), n_real=n_real, n_complex=0)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


def _print_material(args, model):
    if args.permeability:
        material = material_json(args.name, args.id, permeability=model)
    else:
        material = material_json(args.name, args.id, permittivity=model)
    json.dump(material, sys.stdout, indent=4)
    sys.stdout.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--name", default="dispersive", help="material name")
    common.add_argument("--id", type=int, default=1, help="material id")
    common.add_argument("--permeability", action="store_true",
                        help="write the model as relativePermeability instead of relativePermittivity")

    fit = commands.add_parser("vector-fit", parents=[common],
                              help="fit a CSV file with columns f [Hz], real part, imaginary part")
    fit.add_argument("csv", type=Path)
    fit.add_argument("--real", type=int, default=1, help="number of real poles")
    fit.add_argument("--complex", type=int, default=1, help="number of conjugate pole pairs")

    ds = commands.add_parser("djordjevic-sarkar", parents=[common],
                             help="wideband dielectric from eps' and tan(delta) at one frequency")
    ds.add_argument("--eps", type=float, required=True, help="eps' at f_meas")
    ds.add_argument("--tand", type=float, required=True, help="loss tangent at f_meas")
    ds.add_argument("--f-meas", type=float, required=True, help="measurement frequency [Hz]")
    ds.add_argument("--f-min", type=float, required=True, help="lowest simulated frequency [Hz]")
    ds.add_argument("--f-max", type=float, required=True, help="highest simulated frequency [Hz]")
    ds.add_argument("--f1", type=float, default=1e3, help="lower model corner [Hz]")
    ds.add_argument("--f2", type=float, default=1e12, help="upper model corner [Hz]")
    ds.add_argument("--poles-per-decade", type=float, default=2)

    args = parser.parse_args(argv)
    if args.command == "vector-fit":
        data = np.loadtxt(args.csv, delimiter=",", comments="#", ndmin=2)
        model = vector_fit(data[:, 0], data[:, 1] + 1j * data[:, 2], args.real, args.complex)
    else:
        model = djordjevic_sarkar_pole_residue(
            args.eps, args.tand, args.f_meas, args.f_min, args.f_max, args.f1, args.f2, args.poles_per_decade
        )
    _print_material(args, model)


if __name__ == "__main__":
    main()
