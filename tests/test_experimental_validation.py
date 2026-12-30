import os
import tempfile
import urllib.request
import gemmi
import pytest
import numpy as np
import reciprocalspaceship as rs
from scipy.stats import pearsonr
from synth_xtal.simulator import calculate_structure_factors, simulate_diffraction


def test_experimental_validation():
    """
    Validate synthetic structure factors against peer-reviewed experimental data.
    Uses 4LZT (Lysozyme, 0.95 Å resolution).
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        pdb_path = os.path.join(tmpdir, "4LZT.pdb")
        sf_path = os.path.join(tmpdir, "4LZT-sf.cif")
        mtz_path = os.path.join(tmpdir, "4LZT_calc.mtz")

        # 1. Download peer-reviewed experimental data
        try:
            urllib.request.urlretrieve("https://files.rcsb.org/download/4LZT.pdb", pdb_path)
            urllib.request.urlretrieve("https://files.rcsb.org/download/4LZT-sf.cif", sf_path)
        except Exception as e:
            pytest.skip(f"Failed to download test data from RCSB: {e}")

        # 2. Simulate structure factors at 1.5A resolution
        # One of the 1183 ANISOU tensors in 4LZT is not positive definite
        with pytest.warns(UserWarning, match="1 atom"):
            simulate_diffraction(pdb_path, mtz_path, d_min=1.5, use_bulk_solvent=True)

        # 3. Read the calculated and experimental data
        calc_ds = rs.read_mtz(mtz_path)
        exp_ds = rs.read_cif(sf_path)

        # In our simulation, columns are 'FC' and 'PHIC'
        # In experimental data for 4LZT, we have 'IMEAN'
        # Let's filter out negative intensities and approximate F_obs = sqrt(I)
        exp_ds = exp_ds[exp_ds["IMEAN"] > 0]
        exp_ds["F_obs"] = np.sqrt(exp_ds["IMEAN"])

        # Rename calculated FC so it doesn't clash with experimental FC if present
        calc_ds.rename(columns={"FC": "F_calc"}, inplace=True)

        # Merge datasets on Miller indices
        merged = exp_ds.merge(calc_ds, left_index=True, right_index=True, how="inner")
        assert len(merged) > 1000, "Should have many overlapping reflections"

        # Calculate Pearson correlation between simulated F_calc and experimental F_obs
        f_calc = merged["F_calc"].to_numpy(dtype=np.float64)
        f_obs = merged["F_obs"].to_numpy(dtype=np.float64)

        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            mask = ~np.isnan(f_calc) & ~np.isnan(f_obs)
            corr, _ = pearsonr(f_calc[mask], f_obs[mask])

        assert corr > 0.95, f"Correlation with experimental data is too low: {corr:.3f}"

        # R-factor after applying a single overall scale (no refinement of any kind)
        scale = np.sum(f_calc[mask] * f_obs[mask]) / np.sum(f_calc[mask] ** 2)
        r_factor = np.sum(np.abs(f_obs[mask] - scale * f_calc[mask])) / np.sum(f_obs[mask])
        print(f"4LZT: n={mask.sum()} CC={corr:.3f} R={r_factor:.3f}")
        assert r_factor < 0.15, f"R-factor against experimental data is too high: {r_factor:.3f}"

        # Bulk solvent matters most at low resolution. Without it, this R-factor is 0.26.
        low = mask & (merged.compute_dHKL()["dHKL"].to_numpy(dtype=np.float64) > 5)
        scale = np.sum(f_calc[low] * f_obs[low]) / np.sum(f_calc[low] ** 2)
        r_low = np.sum(np.abs(f_obs[low] - scale * f_calc[low])) / np.sum(f_obs[low])
        assert r_low < 0.20, f"R-factor for d > 5 A is too high: {r_low:.3f}"

        # Also check correlation with deposited FC (should be even higher, ~0.99)
        if "FC" in merged.columns:
            fc_deposited = merged["FC"].to_numpy(dtype=np.float64)
            mask_fc = ~np.isnan(f_calc) & ~np.isnan(fc_deposited)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                corr_fc, _ = pearsonr(f_calc[mask_fc], fc_deposited[mask_fc])
            assert corr_fc > 0.90, f"Correlation with deposited FC is too low: {corr_fc:.3f}"


def test_anomalous_differences(tmp_path):
    """
    Compare anomalous differences with those measured for lysozyme at a wavelength of 2.0 Å.
    Uses 2G4P. The signal comes from sulfur and chlorine. A wrong sign gives a negative CC.
    """
    pdb_path = str(tmp_path / "2G4P.pdb")
    sf_path = str(tmp_path / "2G4P-sf.cif")
    try:
        urllib.request.urlretrieve("https://files.rcsb.org/download/2G4P.pdb", pdb_path)
        urllib.request.urlretrieve("https://files.rcsb.org/download/2G4P-sf.cif", sf_path)
    except Exception as e:
        pytest.skip(f"Failed to download test data from RCSB: {e}")

    ds = calculate_structure_factors(pdb_path, d_min=2.0, use_bulk_solvent=True, wavelength=2.0)
    acentric = ds[~ds.label_centrics()["CENTRIC"].to_numpy(dtype=bool)]
    calculated = {
        tuple(hkl): difference
        for hkl, difference in zip(
            acentric.get_hkls().tolist(),
            (acentric["FC(+)"] - acentric["FC(-)"]).to_numpy(dtype=np.float64),
            strict=True,
        )
    }

    block = gemmi.as_refln_blocks(gemmi.cif.read(sf_path))[0]
    asu = gemmi.ReciprocalAsu(block.spacegroup)
    operations = block.spacegroup.operations()
    pairs = []
    for hkl, measured in zip(
        block.make_miller_array().tolist(),
        block.make_float_array("pdbx_anom_difference"),
        strict=True,
    ):
        hkl_asu, isym = asu.to_asu(hkl, operations)
        if np.isfinite(measured) and measured != 0 and tuple(hkl_asu) in calculated:
            # Even symmetry numbers mean that h was mapped to the Friedel mate
            pairs.append((calculated[tuple(hkl_asu)], measured if isym % 2 else -measured))

    assert len(pairs) > 5000
    corr, _ = pearsonr(*np.array(pairs).T)
    print(f"2G4P: n={len(pairs)} CC of anomalous differences={corr:.3f}")
    assert corr > 0.7, f"Correlation of anomalous differences is too low: {corr:.3f}"
