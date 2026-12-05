"""Unit tests for tools/dispersive_fit/dispersive_fit.py."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "tools" / "dispersive_fit" / "dispersive_fit.py"
FREQUENCIES = np.logspace(6, 10, 200)


@pytest.fixture(scope="module")
def fit():
    spec = importlib.util.spec_from_file_location("dispersive_fit", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_debye_conversion_matches_the_parser(fit):
    # Same values as smbjson.read_dispersive_materials: b = 1/tau, a/eps0 = deltaEps/tau.
    model = fit.debye_pole_residue(2.0, 3.0, 1e-9)
    np.testing.assert_allclose(model.poles, [-1e9])
    np.testing.assert_allclose(model.residues, [3e9])
    np.testing.assert_allclose(model.evaluate(FREQUENCIES), fit.debye(FREQUENCIES, 2.0, 3.0, 1e-9), rtol=1e-12)


def test_drude_conversion_matches_the_parser(fit):
    # Poles 0 and -gamma with residues +-omegaP^2/gamma, as the parser stores them.
    model = fit.drude_pole_residue(1.0, 6e8, 1.2e8)
    order = np.argsort(-model.poles.real)
    np.testing.assert_allclose(model.poles[order], [0.0, -1.2e8], atol=1e-6)
    np.testing.assert_allclose(model.residues[order], [3e9, -3e9])
    np.testing.assert_allclose(model.evaluate(FREQUENCIES), fit.drude(FREQUENCIES, 1.0, 6e8, 1.2e8), rtol=1e-12)


def test_lorentz_conversion_evaluates_like_the_model(fit):
    args = (2.0, 2 * np.pi * 0.8e9, 2 * np.pi * 1e9, 2 * np.pi * 0.1e9)
    model = fit.lorentz_pole_residue(*args)
    np.testing.assert_allclose(model.poles.real, [-np.pi * 0.1e9] * 2)
    np.testing.assert_allclose(model.poles[0], np.conj(model.poles[1]))
    np.testing.assert_allclose(model.evaluate(FREQUENCIES), fit.lorentz(FREQUENCIES, *args), rtol=1e-12)


def test_vector_fit_recovers_known_poles(fit):
    truth = fit.debye_pole_residue(2.5, 3.0, 1e-9) + fit.lorentz_pole_residue(
        1.0, 2 * np.pi * 0.8e9, 2 * np.pi * 1e9, 2 * np.pi * 0.1e9
    )
    model = fit.vector_fit(FREQUENCIES, truth.evaluate(FREQUENCIES), n_real=1, n_complex=1)

    assert model.constant == pytest.approx(2.5, rel=1e-6)
    order = np.lexsort((model.poles.imag, model.poles.real))
    expected = np.lexsort((truth.poles.imag, truth.poles.real))
    np.testing.assert_allclose(model.poles[order], truth.poles[expected], rtol=1e-6)
    np.testing.assert_allclose(model.residues[order], truth.residues[expected], rtol=1e-6)
    model.validate()


def test_material_json_lists_conjugate_pairs_explicitly(fit):
    model = fit.lorentz_pole_residue(2.0, 1e9, 3e9, 1e8)
    material = fit.material_json("resonant", 7, permittivity=model)

    assert (material["name"], material["id"], material["type"]) == ("resonant", 7, "dispersive")
    poles = np.array([complex(*p) for p in material["relativePermittivity"]["poles"]])
    residues = np.array([complex(*r) for r in material["relativePermittivity"]["residues"]])
    np.testing.assert_allclose(poles[0], np.conj(poles[1]))
    np.testing.assert_allclose(residues[0], np.conj(residues[1]))
    json.dumps(material)


@pytest.mark.parametrize(
    "model, message",
    [
        ({"constant": 0.5}, "constant"),
        ({"poles": [1e9], "residues": [1e9]}, "unstable"),
        ({"poles": [-1e9], "residues": [1e9 + 1e8j]}, "complex residue"),
        ({"poles": [-1e8 + 1e9j], "residues": [1e8]}, "conjugate"),
    ],
)
def test_validate_rejects_what_the_parser_rejects(fit, model, message):
    with pytest.raises(ValueError, match=message):
        fit.PoleResidue(**model).validate()


@pytest.mark.parametrize(
    "fitter, model, truth, guess",
    [
        ("fit_debye", "debye", (2.0, 3.0, 1e-9), (1.5, 2.0, 2e-9)),
        ("fit_drude", "drude", (1.5, 6e8, 1.2e8), (1.2, 4e8, 2e8)),
        ("fit_lorentz", "lorentz", (2.0, 5e9, 6e9, 5e8), (1.5, 4e9, 5e9, 1e9)),
    ],
)
def test_least_squares_fits_recover_parameters(fit, fitter, model, truth, guess):
    values = getattr(fit, model)(FREQUENCIES, *truth)
    result = getattr(fit, fitter)(FREQUENCIES, values, guess)
    np.testing.assert_allclose(list(result.values()), truth, rtol=1e-6)


def test_djordjevic_sarkar_reproduces_the_measurement(fit):
    eps_inf, delta_eps = fit.djordjevic_sarkar_from_measurement(4.3, 0.02, 1e9)
    value = fit.djordjevic_sarkar(1e9, eps_inf, delta_eps, 1e3, 1e12)

    assert value.real == pytest.approx(4.3, rel=1e-12)
    assert -value.imag / value.real == pytest.approx(0.02, rel=1e-12)


def test_djordjevic_sarkar_pole_residue_approximates_the_curve(fit):
    model = fit.djordjevic_sarkar_pole_residue(4.3, 0.02, 1e9, f_min=1e7, f_max=1e10)
    eps_inf, delta_eps = fit.djordjevic_sarkar_from_measurement(4.3, 0.02, 1e9)
    f = np.logspace(7, 10, 50)
    expected = fit.djordjevic_sarkar(f, eps_inf, delta_eps, 1e3, 1e12)
    got = model.evaluate(f)

    model.validate()
    assert np.all(np.abs(model.poles.imag) == 0.0)
    np.testing.assert_allclose(got.real, expected.real, rtol=1e-3)
    np.testing.assert_allclose(-got.imag / got.real, -expected.imag / expected.real, rtol=2e-2)


def test_command_line_vector_fit_prints_a_material(fit, tmp_path, capsys):
    truth = fit.debye_pole_residue(3.0, 2.0, 5e-10)
    values = truth.evaluate(FREQUENCIES)
    csv = tmp_path / "measured.csv"
    np.savetxt(csv, np.column_stack([FREQUENCIES, values.real, values.imag]), delimiter=",",
               header="f,real,imag")

    fit.main(["vector-fit", str(csv), "--real", "1", "--complex", "0", "--name", "measured", "--id", "4"])
    material = json.loads(capsys.readouterr().out)

    assert material["type"] == "dispersive"
    assert material["relativePermittivity"]["constant"] == pytest.approx(3.0, rel=1e-6)
    np.testing.assert_allclose(material["relativePermittivity"]["poles"], [[-2e9, 0.0]], rtol=1e-6)


def test_command_line_djordjevic_sarkar_writes_a_permeability(fit, capsys):
    fit.main([
        "djordjevic-sarkar", "--eps", "4.3", "--tand", "0.02", "--f-meas", "1e9",
        "--f-min", "1e7", "--f-max", "1e10", "--permeability",
    ])
    material = json.loads(capsys.readouterr().out)

    assert "relativePermeability" in material and "relativePermittivity" not in material
