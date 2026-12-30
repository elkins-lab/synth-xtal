"""Compare the FFT-based simulation with direct summation over atoms.

Direct summation is slow but has no grid, so it is an independent reference for the
amplitudes and phases written to the MTZ file.
"""

import gemmi
import numpy as np
import pytest

from synth_xtal.simulator import simulate_diffraction

ANISO = (0.10, 0.25, 0.40, 0.02, 0.03, -0.04)


def make_structure(num_models=1, b_iso=20.0, spacegroup="P 1", aniso=None):
    """Random carbon atoms, displaced by a different amount in every model."""
    positions = np.random.default_rng(0).uniform(8, 20, (8, 3))
    st = gemmi.Structure()
    st.cell = gemmi.UnitCell(30, 32, 34, 90, 90, 90)
    st.spacegroup_hm = spacegroup
    for i in range(num_models):
        model = gemmi.Model(i + 1)
        chain = gemmi.Chain("A")
        for j, position in enumerate(positions):
            residue = gemmi.Residue()
            residue.name = "ALA"
            residue.seqid = gemmi.SeqId(str(j + 1))
            atom = gemmi.Atom()
            atom.name = "CA"
            atom.element = gemmi.Element("C")
            atom.b_iso = b_iso
            if aniso:
                atom.aniso = gemmi.SMat33f(*aniso)
            atom.pos = gemmi.Position(*(position + [0.4 * i * (j + 1), 0, 0]))
            residue.add_atom(atom)
            chain.add_residue(residue)
        model.add_chain(chain)
        st.add_model(model)
    return st


def simulate(st, tmp_path, **kwargs):
    """Return the structure as read back from disk, Miller indices and complex F."""
    pdb_path = str(tmp_path / "model.pdb")
    mtz_path = str(tmp_path / "model.mtz")
    st.write_pdb(pdb_path)
    simulate_diffraction(pdb_path, mtz_path, **kwargs)
    mtz = gemmi.read_mtz_file(mtz_path)
    fc = np.array(mtz.column_with_label("FC"))
    phic = np.array(mtz.column_with_label("PHIC"))
    return (
        gemmi.read_structure(pdb_path),
        mtz.make_miller_array(),
        fc * np.exp(1j * np.radians(phic)),
    )


def direct_sum(st, model, hkl):
    calc = gemmi.StructureFactorCalculatorX(st.cell)
    return np.array([calc.calculate_sf_from_model(model, [int(i) for i in h]) for h in hkl])


def relative_error(actual, expected):
    return np.sum(np.abs(actual - expected)) / np.sum(np.abs(expected))


@pytest.mark.parametrize("b_iso", [2.0, 5.0, 20.0, 80.0])
@pytest.mark.parametrize("spacegroup", ["P 1", "P 21 21 21"])
def test_single_model(tmp_path, b_iso, spacegroup):
    st, hkl, f = simulate(make_structure(b_iso=b_iso, spacegroup=spacegroup), tmp_path)
    assert relative_error(f, direct_sum(st, st[0], hkl)) < 1e-3


@pytest.mark.parametrize("num_models", [2, 3])
@pytest.mark.parametrize("spacegroup", ["P 1", "P 21 21 21"])
def test_ensemble_is_mean_of_models(tmp_path, num_models, spacegroup):
    st, hkl, f = simulate(make_structure(num_models, spacegroup=spacegroup), tmp_path)
    assert len(st) == num_models
    per_model = [direct_sum(st, model, hkl) for model in st]
    assert relative_error(f, np.mean(per_model, axis=0)) < 1e-3
    # The models must differ enough for the comparison above to mean something
    assert relative_error(per_model[-1], np.mean(per_model, axis=0)) > 0.1


def test_valid_anisou_is_used(tmp_path):
    st, hkl, f = simulate(make_structure(aniso=ANISO), tmp_path)
    assert st[0][0][0][0].aniso.nonzero()
    assert relative_error(f, direct_sum(st, st[0], hkl)) < 1e-3


def test_ignore_anisou_uses_isotropic_b(tmp_path):
    _, _, f = simulate(make_structure(aniso=ANISO), tmp_path, ignore_anisou=True)
    iso, hkl, _ = simulate(make_structure(), tmp_path)
    assert relative_error(f, direct_sum(iso, iso[0], hkl)) < 1e-3
