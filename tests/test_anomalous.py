"""Tests of anomalous scattering, including a comparison with direct summation over atoms."""

import sys
from unittest.mock import patch

import gemmi
import numpy as np
import pytest
import reciprocalspaceship as rs

from synth_xtal import calculate_structure_factors, simulate_observations
from synth_xtal.cli import main

CELL = (31, 35, 39)
FACTORS = {"Se": (-8.0, 4.5), "S": (0.3, 0.6)}
MATES = ["FC(+)", "PHIC(+)", "FC(-)", "PHIC(-)"]


def make_structure(spacegroup="P 21 21 21", num_models=1, aniso=False, b_iso=15.0, elements=None):
    """Atoms at random positions, displaced by a different amount in every model."""
    elements = elements or ["C", "N", "O", "S", "Se"] * 8
    positions = np.random.default_rng(0).uniform(0, CELL, (len(elements), 3))
    st = gemmi.Structure()
    st.cell = gemmi.UnitCell(*CELL, 90, 90, 90)
    st.spacegroup_hm = spacegroup
    for i in range(num_models):
        model = gemmi.Model(i + 1)
        chain = gemmi.Chain("A")
        for j, (element, position) in enumerate(zip(elements, positions, strict=True)):
            residue = gemmi.Residue()
            residue.name = "UNK"
            residue.seqid = gemmi.SeqId(str(j + 1))
            atom = gemmi.Atom()
            atom.name = element
            atom.element = gemmi.Element(element)
            atom.b_iso = b_iso
            atom.occ = 0.6 if j % 3 == 0 else 1.0
            if aniso and j % 2:
                atom.aniso = gemmi.SMat33f(0.10, 0.25, 0.40, 0.02, 0.03, -0.04)
            atom.pos = gemmi.Position(*(position + [0.3 * i * (j % 4), 0, 0]))
            residue.add_atom(atom)
            chain.add_residue(residue)
        model.add_chain(chain)
        st.add_model(model)
    return st


def direct_sum(st, hkl, factors):
    """Sum over all atoms and symmetry operations. No FFT, grid or gemmi calculator."""
    total = np.zeros(len(hkl), dtype=complex)
    for model in st:
        for cra in model.all():
            atom = cra.atom
            x = np.array(st.cell.fractionalize(atom.pos).tolist())
            for op in st.find_spacegroup().operations():
                rotation = np.array(op.rot) / op.DEN
                s = (hkl @ rotation) / np.array(CELL)
                stol2 = (s**2).sum(axis=1) / 4
                if atom.aniso.nonzero():
                    u = np.array(atom.aniso.as_mat33().tolist())
                    smear = np.exp(-2 * np.pi**2 * np.einsum("ni,ij,nj->n", s, u, s))
                else:
                    smear = np.exp(-atom.b_iso * stol2)
                f0 = np.array([atom.element.it92.calculate_sf(v) for v in stol2])
                f_prime, f_double_prime = factors.get(atom.element.name, (0, 0))
                phase = hkl @ (rotation @ x + np.array(op.tran) / op.DEN)
                f = f0 + f_prime + 1j * f_double_prime
                total += atom.occ * f * smear * np.exp(2j * np.pi * phase)
    return total / len(st)


def values(ds, column):
    return ds[column].to_numpy(dtype=np.float64)


def complex_f(ds, suffix=""):
    return values(ds, f"FC{suffix}") * np.exp(1j * np.radians(values(ds, f"PHIC{suffix}")))


def relative_error(actual, expected):
    return np.sum(np.abs(actual - expected)) / np.sum(np.abs(expected))


def centrics(ds):
    return ds.label_centrics()["CENTRIC"].to_numpy(dtype=bool)


@pytest.mark.parametrize("spacegroup", ["P 1", "P 21 21 21"])
@pytest.mark.parametrize("options", [{}, {"num_models": 3}, {"aniso": True}, {"b_iso": 3.0}])
def test_direct_sum(spacegroup, options):
    st = make_structure(spacegroup, **options)
    ds = calculate_structure_factors(st, d_min=2.5, anomalous_factors=FACTORS)
    hkl = ds.get_hkls()
    plus = direct_sum(st, hkl, FACTORS)
    minus = direct_sum(st, -hkl, FACTORS).conj()
    assert relative_error(complex_f(ds, "(+)"), plus) < 1e-3
    assert relative_error(complex_f(ds, "(-)"), minus) < 1e-3
    assert relative_error(complex_f(ds), (plus + minus) / 2) < 1e-3
    # The small difference between the mates is what matters for phasing
    difference = values(ds, "FC(+)") - values(ds, "FC(-)")
    assert relative_error(difference, np.abs(plus) - np.abs(minus)) < 5e-3


def test_wavelength_gives_cromer_liberman_factors():
    st = make_structure()
    ds = calculate_structure_factors(st, d_min=3.0, wavelength=0.9)
    factors = {
        name: gemmi.cromer_liberman(gemmi.Element(name).atomic_number, gemmi.hc / 0.9)
        for name in ("C", "N", "O", "S", "Se")
    }
    assert factors["Se"][1] > 3
    assert relative_error(complex_f(ds, "(+)"), direct_sum(st, ds.get_hkls(), factors)) < 1e-3
    # Given factors replace those of one element only
    ds = calculate_structure_factors(
        st, d_min=3.0, wavelength=0.9, anomalous_factors={"SE": (-5, 6)}
    )
    factors["Se"] = (-5, 6)
    assert relative_error(complex_f(ds, "(+)"), direct_sum(st, ds.get_hkls(), factors)) < 1e-3


def test_columns_and_mtz(tmp_path):
    ds = calculate_structure_factors(make_structure(), d_min=3.0, wavelength=0.9)
    assert list(ds.columns) == ["FC", "PHIC", *MATES]
    path = str(tmp_path / "out.mtz")
    ds.write_mtz(path)
    mtz = gemmi.read_mtz_file(path)
    assert "".join(column.type for column in mtz.columns) == "HHHFPGPGP"
    assert mtz.datasets[0].wavelength == pytest.approx(0.9)


def test_friedel_convention_matches_reciprocalspaceship():
    st = make_structure()
    ds = calculate_structure_factors(st, d_min=3.0, anomalous_factors=FACTORS)
    stacked = ds[MATES].stack_anomalous()
    f = values(stacked, "FC") * np.exp(1j * np.radians(values(stacked, "PHIC")))
    assert relative_error(f, direct_sum(st, stacked.get_hkls(), FACTORS)) < 1e-3


def test_centric_mates_are_equal():
    ds = calculate_structure_factors(make_structure(), d_min=2.5, anomalous_factors=FACTORS)
    centric = centrics(ds)
    assert 0 < centric.sum() < len(ds)
    difference = np.abs(values(ds, "FC(+)") - values(ds, "FC(-)"))
    assert difference[centric].max() == 0
    assert difference[~centric].mean() > 1


def test_no_anomalous_scattering_by_default():
    st = make_structure()
    normal = calculate_structure_factors(st, d_min=3.0)
    assert list(normal.columns) == ["FC", "PHIC"]
    # Without f'' the mates are equal, and without f' they equal the normal amplitudes
    ds = calculate_structure_factors(st, d_min=3.0, anomalous_factors={"Se": (0, 0)})
    assert ds[["FC", "PHIC"]].equals(normal)
    for column in ("FC(+)", "FC(-)"):
        np.testing.assert_array_equal(values(ds, column), values(ds, "FC"))


def test_bulk_solvent_is_not_anomalous():
    def f(suffix, **kwargs):
        return complex_f(
            calculate_structure_factors(
                make_structure(), d_min=3.0, anomalous_factors=FACTORS, **kwargs
            ),
            suffix,
        )

    solvent = f("(+)", use_bulk_solvent=True) - f("(+)")
    assert np.abs(solvent).max() > 1
    np.testing.assert_allclose(solvent, f("(-)", use_bulk_solvent=True) - f("(-)"), atol=0.05)


def test_input_is_not_modified():
    st = make_structure()
    before = st.make_pdb_string()
    calculate_structure_factors(st, d_min=3.0, wavelength=1.0)
    assert st.make_pdb_string() == before


@pytest.mark.parametrize("wavelength", [0, -1.0, float("nan"), float("inf")])
def test_invalid_wavelength(wavelength):
    with pytest.raises(ValueError, match="wavelength"):
        calculate_structure_factors(make_structure(), wavelength=wavelength)


@pytest.mark.parametrize(
    "factors", [{"Xx": (1, 1)}, {"": (1, 1)}, {"Se": (1,)}, {"Se": (1, float("nan"))}]
)
def test_invalid_factors(factors):
    with pytest.raises(ValueError, match="anomalous_factors"):
        calculate_structure_factors(make_structure(), anomalous_factors=factors)


def test_factors_of_absent_element():
    with pytest.warns(UserWarning, match="no Hg atoms"):
        calculate_structure_factors(make_structure(), d_min=4.0, anomalous_factors={"Hg": (-5, 8)})


@pytest.fixture(scope="module")
def calculated():
    return calculate_structure_factors(make_structure(), d_min=1.6, anomalous_factors=FACTORS)


def test_observed_columns(calculated):
    ds = simulate_observations(calculated, completeness=0.9, seed=1)
    types = "".join(column.type for column in ds.to_gemmi().columns)
    assert types == "HHHFPGPGP" + "JQFQ" + "KMKMGLGL" + "I"
    observed = [c for c in ds.columns if c not in calculated and c != "FreeR_flag"]
    missing = ds["IMEAN"].isna()
    assert missing.sum() == len(ds) - round(0.9 * len(ds))
    for column in observed:
        assert (ds[column].isna() == missing).all(), column
    centric = centrics(ds) & ~missing.to_numpy()
    for name in ("I", "SIGI", "F", "SIGF"):
        np.testing.assert_array_equal(ds[f"{name}(+)"][centric], ds[f"{name}(-)"][centric])
    np.testing.assert_array_equal(ds["F(+)"][centric], ds["FP"][centric])
    assert ds.equals(simulate_observations(calculated, completeness=0.9, seed=1))


def test_observed_noise(calculated):
    ds = simulate_observations(calculated, i_over_sigma=3.0, seed=1)
    acentric = ~centrics(ds)

    def z_scores(name, sign):
        observed, sigma = values(ds, f"I{sign}"), values(ds, f"SIGI{sign}")
        return ((observed - values(ds, f"FC{sign}") ** 2) / sigma)[acentric]

    plus, minus = z_scores("I", "(+)"), z_scores("I", "(-)")
    for z in (plus, minus):
        assert abs(z.mean()) < 0.1
        assert abs(z.std() - 1) < 0.1
    assert abs(np.corrcoef(plus, minus)[0, 1]) < 0.1  # Independent measurements

    mean = (values(ds, "I(+)") + values(ds, "I(-)")) / 2
    np.testing.assert_allclose(values(ds, "IMEAN"), mean, rtol=1e-4, atol=1)
    truth = (values(ds, "FC(+)") ** 2 + values(ds, "FC(-)") ** 2) / 2
    d = values(ds.compute_dHKL(), "dHKL")
    outer = d <= np.quantile(d, 0.1)
    assert np.mean((truth / values(ds, "SIGIMEAN"))[outer]) == pytest.approx(3.0, abs=0.05)


def test_anomalous_signal_is_observed(calculated):
    ds = simulate_observations(calculated, i_over_sigma=50, systematic_error=0.005, seed=1)
    acentric = ~centrics(ds)
    true = (values(ds, "FC(+)") - values(ds, "FC(-)"))[acentric]
    observed = (values(ds, "F(+)") - values(ds, "F(-)"))[acentric]
    assert np.corrcoef(true, observed)[0, 1] > 0.9


def test_free_flags_do_not_depend_on_anomalous(calculated):
    anomalous = simulate_observations(calculated, seed=1)
    normal = simulate_observations(calculated[["FC", "PHIC"]], seed=1)
    assert anomalous["FreeR_flag"].equals(normal["FreeR_flag"])


def run_cli(tmp_path, *options):
    pdb, mtz = str(tmp_path / "model.pdb"), str(tmp_path / "out.mtz")
    make_structure().write_pdb(pdb)
    with patch.object(sys, "argv", ["synth-xtal", pdb, "-o", mtz, "-d", "3", *options]):
        main()
    return rs.read_mtz(mtz)


def test_cli(tmp_path):
    ds = run_cli(tmp_path, "--wavelength", "0.9")
    assert list(ds.columns) == ["FC", "PHIC", *MATES]
    ds = run_cli(
        tmp_path,
        *["--anomalous-factors", "Se", "-8.0", "4.5", "--anomalous-factors", "S", "0.3", "0.6"],
        *["--observations", "--systematic-error", "0.01", "--seed", "1"],
    )
    assert "F(+)" in ds and "SIGI(-)" in ds
    pdb = str(tmp_path / "model.pdb")
    expected = calculate_structure_factors(pdb, d_min=3.0, anomalous_factors=FACTORS)
    np.testing.assert_allclose(values(ds, "FC(-)"), values(expected, "FC(-)"), rtol=1e-5)


def test_cli_invalid_factors(tmp_path, capsys):
    with pytest.raises(SystemExit) as error:
        run_cli(tmp_path, "--anomalous-factors", "Se", "a", "b")
    assert error.value.code == 2
    assert "two numbers" in capsys.readouterr().err
