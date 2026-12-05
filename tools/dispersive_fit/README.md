# Dispersive Material Fitting

`dispersive_fit.py` builds `dispersive` materials for `.fdtd.json` inputs. It
evaluates the standard dispersion models, fits them to data, and writes the
pole-residue form described in
[`doc/fdtdjson.md`](../../doc/fdtdjson.md#dispersive-materials).

Run it from the repository root with the packages from `requirements.txt`
installed. Vector fitting uses scikit-rf.

## Conventions

The tool uses the same conventions as the solver input: the time convention
$e^{+j\omega t}$, frequencies in Hz, and angular parameters ($\omega_p$,
$\omega_1$, $\gamma$) in rad/s. A model is

$$
x(\omega) = \text{constant} + \sum_k \frac{r_k}{j\omega - p_k},
$$

where $x$ is a relative permittivity or permeability. The output lists both
members of every complex conjugate pair, and is checked against the rules the
solver enforces: constant at least $1$, stable poles, conjugate pairs and
real residues on real poles.

## Command line

Fit tabulated data. The CSV columns are the frequency in Hz and the real and
imaginary parts of $\varepsilon_r$, or of $\mu_r$ with `--permeability`:

```bash
python3 tools/dispersive_fit/dispersive_fit.py vector-fit measured.csv \
  --real 2 --complex 1 --name measured --id 4
```

Approximate a wideband FR-4-like dielectric (Djordjevic-Sarkar model) from
$\varepsilon'$ and $\tan\delta$ measured at one frequency. The model is
expanded into real poles over the simulated band `--f-min`..`--f-max`, two per
decade by default:

```bash
python3 tools/dispersive_fit/dispersive_fit.py djordjevic-sarkar \
  --eps 4.3 --tand 0.02 --f-meas 1e9 --f-min 1e7 --f-max 1e10 --name fr4 --id 3
```

Both commands print one material entry, ready to paste into `materials`.

## Python

```python
import sys
sys.path.insert(0, "tools/dispersive_fit")
import dispersive_fit as df

# Direct evaluation of the standard models.
eps = df.debye(f, eps_inf=2.0, delta_eps=3.0, tau=1e-9)

# Least-squares fits of a single term, from an initial guess.
params = df.fit_lorentz(f, measured, x0=(1.5, 4e9, 5e9, 1e9))

# Pole-residue models: conversion, sums and vector fitting.
model = df.debye_pole_residue(2.0, 3.0, 1e-9) + df.lorentz_pole_residue(1.0, 5e9, 6e9, 5e8)
fitted = df.vector_fit(f, measured, n_real=1, n_complex=1)

material = df.material_json("fitted", 4, permittivity=fitted)
```

| Function | Model |
| --- | --- |
| `debye`, `fit_debye`, `debye_pole_residue` | $\varepsilon_\infty + \Delta\varepsilon / (1 + j\omega\tau)$ |
| `drude`, `fit_drude`, `drude_pole_residue` | $\varepsilon_\infty - \omega_p^2 / (\omega^2 - j\gamma\omega)$ |
| `lorentz`, `fit_lorentz`, `lorentz_pole_residue` | $\varepsilon_\infty + \omega_p^2 / (\omega_1^2 - \omega^2 + j\gamma\omega)$ |
| `djordjevic_sarkar`, `djordjevic_sarkar_from_measurement`, `djordjevic_sarkar_pole_residue` | $\varepsilon_\infty + \dfrac{\Delta\varepsilon}{m_2 - m_1}\log_{10}\dfrac{\omega_2 + j\omega}{\omega_1 + j\omega}$ |
| `vector_fit` | any data, as constant + poles |

The `debye`, `drude` and `lorentz` materials of `.fdtd.json` take the same
parameters directly, so a fitted single term can also be written with those
types.
