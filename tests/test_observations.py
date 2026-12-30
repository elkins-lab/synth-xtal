"""Tests of simulated experimental data."""

import sys
from unittest.mock import patch

import gemmi
import numpy as np
import pytest
import reciprocalspaceship as rs

from synth_xtal import calculate_structure_factors, simulate_observations
from synth_xtal.cli import main

OBSERVED = ["IMEAN", "SIGIMEAN", "FP", "SIGFP"]


def make_structure():
    st = gemmi.Structure()
    st.cell = gemmi.UnitCell(40, 42, 44, 90, 90, 90)
    st.spacegroup_hm = "P 21 21 21"
    model = gemmi.Model(1)
    chain = gemmi.Chain("A")
    for i, position in enumerate(np.random.default_rng(0).uniform(2, 20, (150, 3))):
        residue = gemmi.Residue()
        residue.name = "ALA"
        residue.seqid = gemmi.SeqId(str(i + 1))
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(*position)
        atom.b_iso = 20.0
        residue.add_atom(atom)
        chain.add_residue(residue)
    model.add_chain(chain)
    st.add_model(model)
    return st


@pytest.fixture(scope="module")
def calculated():
    return calculate_structure_factors(make_structure(), d_min=2.0)


def values(ds, column):
    return ds[column].to_numpy(dtype=np.float64)


def outer_shell(ds):
    d = values(ds.compute_dHKL(), "dHKL")
    return d <= np.quantile(d, 0.1)


def test_columns(calculated):
    before = calculated.copy()
    ds = simulate_observations(calculated, seed=1)
    assert calculated.equals(before)  # The input is not modified
    assert ds[["FC", "PHIC"]].equals(calculated)
    assert list(ds.columns) == ["FC", "PHIC", *OBSERVED, "FreeR_flag"]
    mtz = ds.to_gemmi()
    assert "".join(column.type for column in mtz.columns) == "HHHFPJQFQI"
    assert ds.spacegroup.hm == calculated.spacegroup.hm


@pytest.mark.parametrize("i_over_sigma", [0.5, 2.0, 10.0])
@pytest.mark.parametrize("background, systematic_error", [(0.0, 0.0), (10.0, 0.03)])
def test_noise(calculated, i_over_sigma, background, systematic_error):
    ds = simulate_observations(
        calculated,
        i_over_sigma=i_over_sigma,
        background=background,
        systematic_error=systematic_error,
        seed=1,
    )
    true = values(ds, "FC") ** 2
    sigma = values(ds, "SIGIMEAN")
    outer = outer_shell(ds)
    assert np.mean(true[outer] / sigma[outer]) == pytest.approx(i_over_sigma, rel=1e-3)

    # The errors agree with the reported uncertainties, for weak and strong reflections
    z = (values(ds, "IMEAN") - true) / sigma
    for part in (z, z[true < np.median(true)], z[true >= np.median(true)]):
        n = len(part)
        assert abs(part.mean()) < 4 / np.sqrt(n)
        assert abs(part.std() - 1) < 4 / np.sqrt(2 * n)


def test_variance_has_three_parts(calculated):
    ds = simulate_observations(calculated, background=5.0, systematic_error=0.04, seed=1)
    true = values(ds, "FC") ** 2
    # In units of the true intensity: sigma^2 = I / scale + constant + (0.04 I)^2
    rest = values(ds, "SIGIMEAN") ** 2 - (0.04 * true) ** 2
    slope, constant = np.polyfit(true, rest, 1)
    np.testing.assert_allclose(rest, slope * true + constant, rtol=1e-3)
    assert constant == pytest.approx(5.0 * slope * true[outer_shell(ds)].mean(), rel=1e-2)


def test_amplitudes(calculated):
    ds = simulate_observations(calculated, seed=1)
    assert (values(ds, "IMEAN") < 0).any()
    assert (values(ds, "FP") > 0).all()
    assert (values(ds, "SIGFP") > 0).all()

    def r_factor(ds):
        fc = values(ds, "FC")
        return np.sum(np.abs(values(ds, "FP") - fc)) / np.sum(fc)

    # Amplitudes are on the scale of FC, and approach it if there is little noise
    precise = simulate_observations(calculated, i_over_sigma=200, systematic_error=0.0, seed=1)
    assert r_factor(precise) < 0.01 < r_factor(ds) < 0.2


def test_completeness(calculated):
    full = simulate_observations(calculated, seed=1)
    ds = simulate_observations(calculated, completeness=0.8, seed=1)
    measured = ds["IMEAN"].notna().to_numpy()
    assert measured.sum() == round(0.8 * len(ds))
    for column in OBSERVED:
        assert (ds[column].notna().to_numpy() == measured).all()
    for column in ("FC", "PHIC", "FreeR_flag"):
        assert ds[column].notna().all()
    # Missing reflections do not change the others, or the test set
    assert ds["IMEAN"][measured].equals(full["IMEAN"][measured])
    assert ds["FreeR_flag"].equals(full["FreeR_flag"])


@pytest.mark.parametrize("fraction", [0.0, 0.05, 0.2])
def test_free_flags(calculated, fraction):
    ds = simulate_observations(calculated, free_fraction=fraction, seed=1)
    flags = ds["FreeR_flag"].to_numpy()
    assert set(flags) <= {0, 1}
    assert np.mean(flags == 0) == pytest.approx(fraction, abs=0.02)


def test_seed(calculated):
    first = simulate_observations(calculated, seed=1)
    assert first.equals(simulate_observations(calculated, seed=1))
    assert not first.equals(simulate_observations(calculated, seed=2))
    assert not simulate_observations(calculated).equals(simulate_observations(calculated))


@pytest.mark.parametrize(
    "options, message",
    [
        ({"i_over_sigma": 0}, "i_over_sigma must be positive"),
        ({"i_over_sigma": 50}, "limits it to about 33.3"),
        ({"completeness": 0}, "completeness must be"),
        ({"completeness": 1.1}, "completeness must be"),
        ({"free_fraction": 1}, "free_fraction must be"),
        ({"background": -1}, "background can't be negative"),
        ({"systematic_error": -0.1}, "systematic_error can't be negative"),
    ],
)
def test_invalid_options(calculated, options, message):
    with pytest.raises(ValueError, match=message):
        simulate_observations(calculated, **options)


def test_command_line(tmp_path):
    pdb_path = tmp_path / "model.pdb"
    mtz_path = tmp_path / "out.mtz"
    make_structure().write_pdb(str(pdb_path))
    args = [str(pdb_path), "-o", str(mtz_path), "-d", "2.5", "--observations"]
    args += ["--i-over-sigma", "3", "--completeness", "0.9", "--free-fraction", "0.1"]
    with patch.object(sys, "argv", ["synth-xtal", *args, "--seed", "7"]):
        main()
    expected = simulate_observations(
        calculate_structure_factors(str(pdb_path), d_min=2.5),
        i_over_sigma=3,
        completeness=0.9,
        free_fraction=0.1,
        seed=7,
    )
    ds = rs.read_mtz(str(mtz_path))
    assert list(ds.columns) == list(expected.columns)
    for column in expected.columns:
        np.testing.assert_allclose(values(ds, column), values(expected, column), rtol=1e-5)


def test_command_line_options_need_observations(capsys):
    with patch.object(sys, "argv", ["synth-xtal", "in.pdb", "-o", "out.mtz", "--seed", "1"]):
        with pytest.raises(SystemExit) as e:
            main()
    assert e.value.code == 2
    assert "--seed needs --observations" in capsys.readouterr().err
