"""Tests of the Python API that works with data in memory."""

import logging
import subprocess
import sys
from pathlib import Path

import gemmi
import numpy as np
import pytest
import reciprocalspaceship as rs

from synth_xtal import (
    calculate_structure_factors,
    place_in_unit_cell,
    simulate_diffraction,
)


def make_structure(cell=True, aniso=None):
    st = gemmi.Structure()
    st.name = "demo"
    if cell:
        st.cell = gemmi.UnitCell(20, 22, 24, 90, 90, 90)
        st.spacegroup_hm = "P 21 21 21"
    model = gemmi.Model(1)
    chain = gemmi.Chain("A")
    for i, (x, y, z) in enumerate([(3, 4, 5), (6, 5, 9), (8, 9, 7)]):
        residue = gemmi.Residue()
        residue.name = "ALA"
        residue.seqid = gemmi.SeqId(str(i + 1))
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(x, y, z)
        atom.b_iso = 20.0
        if aniso:
            atom.aniso = gemmi.SMat33f(*aniso)
        residue.add_atom(atom)
        chain.add_residue(residue)
    model.add_chain(chain)
    st.add_model(model)
    return st


def test_returns_dataset():
    ds = calculate_structure_factors(make_structure(), d_min=2.5)
    assert isinstance(ds, rs.DataSet)
    assert ds.index.names == ["H", "K", "L"]
    assert list(ds.columns) == ["FC", "PHIC"]
    assert [str(dtype) for dtype in ds.dtypes] == ["SFAmplitude", "Phase"]
    assert ds.spacegroup.hm == "P 21 21 21"
    assert ds.cell.parameters == (20, 22, 24, 90, 90, 90)
    assert len(ds) > 100
    assert ds.compute_dHKL()["dHKL"].min() >= 2.5


@pytest.mark.parametrize("options", [{}, {"use_bulk_solvent": True, "k_sol": 0.4, "b_sol": 60.0}])
@pytest.mark.parametrize("cell", [True, False])
def test_same_result_for_all_inputs_and_mtz(tmp_path, options, cell):
    pdb_path = tmp_path / "model.pdb"
    mtz_path = tmp_path / "model.mtz"
    make_structure(cell).write_pdb(str(pdb_path))

    expected = calculate_structure_factors(make_structure(cell), d_min=2.5, **options)
    simulate_diffraction(str(pdb_path), str(mtz_path), d_min=2.5, **options)
    others = [
        calculate_structure_factors(str(pdb_path), d_min=2.5, **options),
        calculate_structure_factors(Path(pdb_path), d_min=2.5, **options),
        rs.read_mtz(str(mtz_path)),
    ]
    for ds in others:
        assert ds.index.equals(expected.index)
        assert ds.cell.approx(expected.cell, 1e-3)
        for column in ("FC", "PHIC"):
            np.testing.assert_allclose(ds[column].to_numpy(float), expected[column].to_numpy(float))


@pytest.mark.parametrize("cell", [True, False])
def test_input_structure_is_not_modified(cell):
    # Generating a cell shifts atoms, and invalid ANISOU tensors are reset
    st = make_structure(cell, aniso=(1.0, 2.0, 3.0, 4.0, 5.0, 6.0))
    before = st.make_mmcif_document().as_string()
    with pytest.warns(UserWarning, match="3 atom"):
        calculate_structure_factors(st, d_min=3.0)
    assert st.make_mmcif_document().as_string() == before
    assert st[0][0][0][0].aniso.nonzero()


def test_library_logs_instead_of_printing(tmp_path, capsys, caplog):
    path = tmp_path / "model.pdb"
    make_structure(cell=False).write_pdb(str(path))
    with caplog.at_level(logging.INFO, logger="synth_xtal"):
        simulate_diffraction(str(path), str(tmp_path / "out.mtz"), d_min=3.0)
    assert capsys.readouterr().out == ""
    assert "No unit cell found" in caplog.text
    assert "MTZ written to" in caplog.text


def test_command_line_shows_progress(tmp_path):
    path = tmp_path / "model.pdb"
    make_structure().write_pdb(str(path))
    result = subprocess.run(
        [sys.executable, "-m", "synth_xtal.cli", str(path), "-o", str(tmp_path / "out.mtz")],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = result.stdout.splitlines()
    assert lines[0].startswith("Spacegroup: P 21 21 21")
    assert lines[-1].startswith("Simulation successful")


@pytest.mark.parametrize("d_min", [0, -1.0, float("nan")])
def test_invalid_resolution(d_min):
    with pytest.raises(ValueError, match="d_min must be positive"):
        calculate_structure_factors(make_structure(), d_min=d_min)


def test_no_atoms():
    with pytest.raises(ValueError, match="No atoms found in the structure"):
        calculate_structure_factors(gemmi.Structure())


def test_invalid_spacegroup_names_the_structure():
    st = make_structure()
    st.spacegroup_hm = "P 99 Z"
    with pytest.raises(ValueError, match="Unknown space group 'P 99 Z' in structure 'demo'"):
        calculate_structure_factors(st)


def atom_positions(st):
    return np.array([cra.atom.pos.tolist() for cra in st[0].all()])


def test_place_in_unit_cell(tmp_path):
    st = make_structure(cell=False)
    path = tmp_path / "model.pdb"
    st.write_pdb(str(path))
    for source in (st, str(path), path):
        placed = place_in_unit_cell(source, margin=6.0)
        positions = atom_positions(placed)
        # The atoms span 5 x 5 x 4 A
        assert placed.cell.parameters == pytest.approx((17, 17, 16, 90, 90, 90))
        assert placed.spacegroup_hm == "P 1"
        assert positions.min(axis=0) == pytest.approx([6, 6, 6])
        shifts = positions - atom_positions(st)
        np.testing.assert_allclose(shifts, np.tile(shifts[0], (len(shifts), 1)))
    assert st.cell.a == 1.0  # The input is not modified


def test_place_in_unit_cell_keeps_existing_cell():
    st = make_structure()
    placed = place_in_unit_cell(st)
    assert placed is not st
    assert placed.make_mmcif_document().as_string() == st.make_mmcif_document().as_string()


def test_placed_model_gives_same_structure_factors_and_overlays_on_map():
    st = make_structure(cell=False)
    ds = calculate_structure_factors(st, d_min=1.5, margin=6.0)
    placed = place_in_unit_cell(st, margin=6.0)
    assert ds.equals(calculate_structure_factors(placed, d_min=1.5))

    density = ds.to_gemmi().transform_f_phi_to_map("FC", "PHIC", sample_rate=3.0)
    peak = np.array(density, copy=False).max()
    at_placed = [density.interpolate_value(gemmi.Position(*p)) for p in atom_positions(placed)]
    at_original = [density.interpolate_value(gemmi.Position(*p)) for p in atom_positions(st)]
    assert min(at_placed) > 0.8 * peak
    assert max(at_original) < 0.5 * peak
