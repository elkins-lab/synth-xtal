from __future__ import annotations

import logging
import os
import warnings
from collections.abc import Mapping
from typing import TYPE_CHECKING

import gemmi
import numpy as np

if TYPE_CHECKING:
    import reciprocalspaceship as rs

logger = logging.getLogger(__name__)


def calculate_bounding_box(structure: gemmi.Structure) -> tuple:
    """Calculate the bounding box of a gemmi Structure."""
    min_pos = np.array([float("inf"), float("inf"), float("inf")])
    max_pos = np.array([-float("inf"), -float("inf"), -float("inf")])

    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    pos = atom.pos
                    arr = np.array([pos.x, pos.y, pos.z])
                    min_pos = np.minimum(min_pos, arr)
                    max_pos = np.maximum(max_pos, arr)

    return min_pos, max_pos


def _reset_anisou(structure: gemmi.Structure, only_invalid: bool) -> int:
    """Make atoms isotropic by zeroing their ANISOU tensors; return how many were reset.

    With only_invalid, tensors that are positive definite are kept. The others have no
    physical meaning and would turn the whole density map into NaNs.
    """
    count = 0
    for model in structure:
        for cra in model.all():
            aniso = cra.atom.aniso
            if not aniso.nonzero():
                continue
            if only_invalid and min(aniso.calculate_eigenvalues()) > 0:
                continue
            cra.atom.aniso = gemmi.SMat33f(0, 0, 0, 0, 0, 0)
            count += 1
    return count


def _load_structure(
    structure: str | os.PathLike[str] | gemmi.Structure,
) -> tuple[gemmi.Structure, str]:
    """Return a structure that is safe to modify, and a description of it for messages."""
    if isinstance(structure, gemmi.Structure):
        st = structure.clone()
        source = f"structure '{st.name}'" if st.name else "the structure"
    else:
        source = os.fspath(structure)
        st = gemmi.read_structure(source)

    if not any(model.count_atom_sites() for model in st):
        raise ValueError(f"No atoms found in {source}")
    return st, source


def _add_missing_unit_cell(st: gemmi.Structure, margin: float, source: str) -> None:
    """Shift a structure without a unit cell into a new P 1 cell, in place."""
    # gemmi uses a 1x1x1 cell if there is none
    if not (st.cell.a == 1.0 and st.cell.b == 1.0 and st.cell.c == 1.0):
        return

    logger.info(f"No unit cell found in {source}. Creating a default P 1 unit cell.")
    st.spacegroup_hm = "P 1"

    min_pos, max_pos = calculate_bounding_box(st)
    dimensions = max_pos - min_pos + (2 * margin)

    # Move min_pos to (margin, margin, margin), which centers the structure in the cell
    shift = gemmi.Position(*(margin - min_pos))
    for model in st:
        for cra in model.all():
            cra.atom.pos += shift

    st.cell = gemmi.UnitCell(dimensions[0], dimensions[1], dimensions[2], 90.0, 90.0, 90.0)
    logger.info(f"New unit cell: {st.cell.a:.2f}, {st.cell.b:.2f}, {st.cell.c:.2f}, 90, 90, 90")


def place_in_unit_cell(
    structure: str | os.PathLike[str] | gemmi.Structure, margin: float = 10.0
) -> gemmi.Structure:
    """
    Return a copy of a model, shifted into a new P 1 unit cell if it has none.

    calculate_structure_factors() does the same with models that have no unit cell. Use
    this function to get the shifted model, which overlays on maps calculated from the
    structure factors. A model that already has a unit cell is returned unchanged.

    Args:
        structure: A gemmi Structure, which is not modified, or the path to a PDB or
            mmCIF file.
        margin: Padding in Angstroms around the model.

    Returns:
        The model in its unit cell.

    Raises:
        ValueError: If the structure has no atoms.
    """
    st, source = _load_structure(structure)
    _add_missing_unit_cell(st, margin, source)
    return st


def _anomalous_factors(
    structure: gemmi.Structure,
    wavelength: float | None,
    overrides: Mapping[str, tuple[float, float]] | None,
) -> dict[gemmi.Element, tuple[float, float]]:
    """Return f' and f'' of the elements in the structure, leaving out those that are zero."""
    if wavelength is not None and not 0 < wavelength < float("inf"):
        raise ValueError(f"wavelength must be positive, not {wavelength}")

    given = {}
    for symbol, factors in (overrides or {}).items():
        element = gemmi.Element(symbol)
        if element.name.upper() != symbol.strip().upper() or element.atomic_number == 0:
            raise ValueError(f"Unknown element '{symbol}' in anomalous_factors")
        if len(factors) != 2 or not np.all(np.isfinite(factors)):
            raise ValueError(f"anomalous_factors of {symbol} must be two numbers, f' and f''")
        given[element.name] = (float(factors[0]), float(factors[1]))

    names = {cra.atom.element.name for model in structure for cra in model.all()}
    for name in given.keys() - names:
        warnings.warn(f"anomalous_factors: the model has no {name} atoms", stacklevel=3)

    result = {}
    for name in sorted(names):
        element = gemmi.Element(name)
        factors = (0.0, 0.0)
        if name in given:
            factors = given[name]
        elif wavelength is not None:
            factors = gemmi.cromer_liberman(element.atomic_number, gemmi.hc / wavelength)
        if factors != (0.0, 0.0):
            result[element] = factors
            logger.info(
                f"Anomalous scattering of {name}: f' = {factors[0]:.3f}, f'' = {factors[1]:.3f}"
            )
    return result


def calculate_structure_factors(
    structure: str | os.PathLike[str] | gemmi.Structure,
    d_min: float = 2.0,
    margin: float = 10.0,
    use_bulk_solvent: bool = False,
    k_sol: float = 0.35,
    b_sol: float = 45.0,
    ignore_anisou: bool = False,
    wavelength: float | None = None,
    anomalous_factors: Mapping[str, tuple[float, float]] | None = None,
) -> rs.DataSet:
    """
    Calculate structure factors from an atomic model.

    If the model has no unit cell, a P 1 cell is generated with the specified margin,
    and the structure factors are those of the model shifted into that cell. Use
    place_in_unit_cell() to get the shifted model.

    With a wavelength or anomalous_factors, anomalous scattering is included, and the
    result has separate values for the Friedel mates F(h) and F(-h).

    Multi-model structures are treated as an ensemble: the structure factors are those
    of the density averaged over all models.

    Args:
        structure: A gemmi Structure, which is not modified, or the path to a PDB or
            mmCIF file.
        d_min: High resolution limit in Angstroms.
        margin: Padding in Angstroms around the model when a unit cell is generated.
        use_bulk_solvent: Add a flat bulk solvent contribution.
        k_sol: Bulk solvent scale factor.
        b_sol: Bulk solvent B-factor.
        ignore_anisou: Use isotropic B-factors for every atom. By default, only
            tensors that are not positive definite are replaced, with a warning.
        wavelength: X-ray wavelength in Angstroms. The anomalous scattering factors f' and
            f'' of all elements are calculated for it with the Cromer-Liberman method. By
            default, there is no anomalous scattering.
        anomalous_factors: Values of (f', f'') in electrons by element, for example
            {"Se": (-8.0, 4.5)}. They replace the calculated values, which are not accurate
            close to an absorption edge. Without a wavelength, all other elements have no
            anomalous scattering.

    Returns:
        A DataSet indexed by H, K and L, with amplitudes in the column FC and phases in
        degrees in the column PHIC. It also holds the unit cell and space group.

        With anomalous scattering, FC and PHIC include f' but not f''. The columns FC(+),
        PHIC(+), FC(-) and PHIC(-) include both, for the reflections h and -h. PHIC(-) is
        the phase of the complex conjugate of F(-h), the convention of reciprocalspaceship,
        so that it is close to PHIC(+).

    Raises:
        ValueError: If d_min or wavelength is not positive, if anomalous_factors is not
            valid, or if the structure has no atoms or no valid space group.
    """
    if not d_min > 0:
        raise ValueError(f"d_min must be positive, not {d_min}")

    st, source = _load_structure(structure)

    num_reset = _reset_anisou(st, only_invalid=not ignore_anisou)
    if num_reset and not ignore_anisou:
        warnings.warn(
            f"{num_reset} atom(s) have ANISOU tensors that are not positive definite; "
            "using their isotropic B-factors instead.",
            stacklevel=2,
        )

    _add_missing_unit_cell(st, margin, source)

    sg = st.find_spacegroup()
    if sg is None:
        name = st.spacegroup_hm.strip()
        problem = f"Unknown space group '{name}'" if name else "No space group"
        raise ValueError(
            f"{problem} in {source}. A unit cell is defined, so a valid space group is needed "
            "too, such as 'P 1' or 'P 21 21 21' (CRYST1 record in PDB files, "
            "_symmetry.space_group_name_H-M in mmCIF files)."
        )

    anomalous = wavelength is not None or bool(anomalous_factors)
    factors = _anomalous_factors(st, wavelength, anomalous_factors)

    # We will use gemmi's DensityCalculatorX and reciprocalspaceship
    # to calculate and write structure factors.
    dc = gemmi.DensityCalculatorX()
    dc.d_min = d_min

    # Apply cell and spacegroup to density calculator
    dc.set_grid_cell_and_spacegroup(st)

    # Sharp atoms (low B-factors) are poorly sampled by the grid. Blur them while they are
    # in real space; prepare_asu_data() removes the blur again in reciprocal space.
    # The most demanding model determines the blur for the whole ensemble.
    blur = 0.0
    for model in st:
        dc.set_refmac_compatible_blur(model)
        blur = max(blur, dc.blur)
    dc.blur = blur

    # f' is a real number that is added to the normal scattering factor
    for element, (f_prime, _) in factors.items():
        dc.addends.set(element, f_prime)

    # Sum the density of all models. put_model_density_on_grid() can't be used here,
    # because it clears the grid on every call.
    dc.initialize_grid()
    for model in st:
        dc.add_model_density_to_grid(model)
    dc.grid.symmetrize_sum()

    num_models = len(st)
    if num_models > 1:
        # Scale grid by 1 / num_models to get the average density
        grid_array = np.array(dc.grid, copy=False)
        grid_array *= 1.0 / num_models

    # Perform FFT to reciprocal space
    f_phi = gemmi.transform_map_to_f_phi(dc.grid)

    # Get the asymmetric unit data
    asu_data = f_phi.prepare_asu_data(d_min, unblur=dc.blur)

    import reciprocalspaceship as rs

    # Extract Miller indices and complex structure factors
    hkl = np.array(asu_data.miller_array)
    values_p = np.array(asu_data.value_array, copy=False)

    # f'' is imaginary, so its contribution is calculated from a second density map, which
    # reuses the grid. F(h) = A + iB, and the complex conjugate of F(-h) is A - iB.
    values_b = np.zeros_like(values_p)
    if any(f_double_prime for _, f_double_prime in factors.values()):
        values_p = values_p.copy()
        f_double_primes = {element.name: value for element, (_, value) in factors.items()}
        dc.initialize_grid()
        for model in st:
            for cra in model.all():
                value = f_double_primes.get(cra.atom.element.name, 0.0)
                if value:
                    dc.add_c_contribution_to_grid(cra.atom, value)
        dc.grid.symmetrize_sum()
        f_phi_b = gemmi.transform_map_to_f_phi(dc.grid)
        values_b = f_phi_b.prepare_asu_data(d_min, unblur=dc.blur).value_array / num_models

    if use_bulk_solvent:
        # Calculate bulk solvent mask. The Refmac radii agree better with experimental data
        # at low resolution than plain van der Waals radii (see docs/validation.md).
        masker = gemmi.SolventMasker(gemmi.AtomicRadiiSet.Refmac)
        mask_grid = gemmi.FloatGrid(dc.grid.nu, dc.grid.nv, dc.grid.nw)
        mask_grid.set_unit_cell(dc.grid.unit_cell)
        mask_grid.spacegroup = dc.grid.spacegroup

        mask_array_total = np.zeros_like(np.array(mask_grid, copy=False))

        for model in st:
            masker.put_mask_on_float_grid(mask_grid, model)
            mask_array_total += np.array(mask_grid, copy=False)

        if num_models > 1:
            mask_array_total *= 1.0 / num_models

        np.copyto(np.array(mask_grid, copy=False), mask_array_total)

        f_phi_m = gemmi.transform_map_to_f_phi(mask_grid)
        asu_data_m = f_phi_m.prepare_asu_data(d_min)
        values_m = np.array(asu_data_m.value_array, copy=False)
    else:
        values_m = np.zeros_like(values_p)

    logger.info(f"Spacegroup: {sg.hm}, Cell: {st.cell.a}, {st.cell.b}, {st.cell.c}")
    logger.info(f"Generated {len(hkl)} reflections")

    if use_bulk_solvent:
        # Compute dHKL using a temporary DataSet
        ds_temp = rs.DataSet(
            {"H": hkl[:, 0], "K": hkl[:, 1], "L": hkl[:, 2]}, spacegroup=sg, cell=st.cell
        )
        ds_temp.compute_dHKL(inplace=True)
        d_star_sq = 1.0 / (ds_temp["dHKL"].to_numpy() ** 2)
        solvent_scale = k_sol * np.exp(-b_sol / 4.0 * d_star_sq)
        values_total = values_p + solvent_scale * values_m
    else:
        values_total = values_p

    # Create the final reciprocalspaceship DataSet
    ds = rs.DataSet(
        {
            "H": hkl[:, 0],
            "K": hkl[:, 1],
            "L": hkl[:, 2],
            "FC": np.abs(values_total),
            "PHIC": np.angle(values_total, deg=True),
        },
        spacegroup=sg,
        cell=st.cell,
        merged=True,
    )

    if anomalous:
        for sign, values in (
            ("(+)", values_total + 1j * values_b),
            ("(-)", values_total - 1j * values_b),
        ):
            ds[f"FC{sign}"] = np.abs(values)
            ds[f"PHIC{sign}"] = np.angle(values, deg=True)
        ds.wavelength = wavelength

    # Assign appropriate MTZ datatypes (e.g. 'F' for amplitudes, 'P' for phases)
    ds.infer_mtz_dtypes(inplace=True)

    # Set the dataset as the index (H, K, L)
    ds.set_index(["H", "K", "L"], inplace=True)

    if anomalous:
        # Centric Friedel mates are equivalent by symmetry. Remove rounding differences.
        centric = ds.label_centrics()["CENTRIC"].to_numpy(dtype=bool)
        ds.loc[centric, "FC(-)"] = ds.loc[centric, "FC(+)"].to_numpy()

    return ds


def simulate_diffraction(
    input_pdb: str,
    output_mtz: str,
    d_min: float = 2.0,
    margin: float = 10.0,
    use_bulk_solvent: bool = False,
    k_sol: float = 0.35,
    b_sol: float = 45.0,
    ignore_anisou: bool = False,
    wavelength: float | None = None,
    anomalous_factors: Mapping[str, tuple[float, float]] | None = None,
) -> None:
    """
    Simulate an MTZ file containing structure factors from a PDB model.

    This writes the result of calculate_structure_factors() to a file. See there for
    details of the calculation.

    Args:
        input_pdb: Path to the input PDB or mmCIF file.
        output_mtz: Path of the MTZ file to write (columns FC and PHIC, and those of the
            Friedel mates with anomalous scattering).
        d_min: High resolution limit in Angstroms.
        margin: Padding in Angstroms around the model when a unit cell is generated.
        use_bulk_solvent: Add a flat bulk solvent contribution.
        k_sol: Bulk solvent scale factor.
        b_sol: Bulk solvent B-factor.
        ignore_anisou: Use isotropic B-factors for every atom. By default, only
            tensors that are not positive definite are replaced, with a warning.
        wavelength: X-ray wavelength in Angstroms, to include anomalous scattering.
        anomalous_factors: Values of (f', f'') by element that replace calculated ones.
    """
    ds = calculate_structure_factors(
        input_pdb,
        d_min=d_min,
        margin=margin,
        use_bulk_solvent=use_bulk_solvent,
        k_sol=k_sol,
        b_sol=b_sol,
        ignore_anisou=ignore_anisou,
        wavelength=wavelength,
        anomalous_factors=anomalous_factors,
    )
    ds.write_mtz(output_mtz)
    logger.info(f"Simulation successful. MTZ written to {output_mtz}")
