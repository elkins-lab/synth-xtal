# Scientific Validation Report

**synth-xtal** is validated in two ways: against an exact calculation, which tests the numerics, and against measured diffraction data, which tests the physical model. Both are part of the test suite.

!!! warning "Correction"
    Before version 0.2.3, this page reported correlations with small-angle scattering (SASBDB) data. Those results did not come from synth-xtal and have been removed.

## 1. Comparison with direct summation

The FFT calculation is compared with a direct sum over atoms, which has no grid and no sampling error. The error is measured on complex structure factors, so it covers both amplitudes and phases:

$$\frac{\sum |F - F_{direct}|}{\sum |F_{direct}|}$$

The tests in `tests/test_numerical_accuracy.py` require an error below 0.1% to 2.0 Å resolution for:

- isotropic B-factors from 2 to 80 Å²
- anisotropic displacement parameters
- ensembles of 2 and 3 models, compared with the mean of the individual models
- space groups $P\,1$ and $P\,2_1 2_1 2_1$

With anomalous scattering, `tests/test_anomalous.py` requires the same accuracy for both Friedel mates to 2.5 Å, and an error below 0.5% for the difference between their amplitudes.

## 2. Comparison with experimental data

- **Structure:** triclinic hen egg-white lysozyme, [4LZT](https://www.rcsb.org/structure/4LZT), determined at 0.95 Å resolution (Walsh *et al.*, 1998).
- **Data:** the deposited intensities, converted to amplitudes with $F_{obs} = \sqrt{I}$. Reflections with $I \le 0$ are left out.
- **Simulation:** to 1.5 Å resolution from the deposited model, with default parameters.
- **Scaling:** one overall scale factor $k$. Nothing else is fitted.

The table gives the Pearson correlation (CC) between $F_{calc}$ and $F_{obs}$, and the R-factor $R = \sum |F_{obs} - k F_{calc}| / \sum F_{obs}$. The scale is determined separately for each resolution range.

| Bulk solvent | Displacement | CC, all | R, all | CC, d > 5 Å | R, d > 5 Å |
|---|---|---|---|---|---|
| No | Isotropic only | 0.936 | 0.184 | 0.752 | 0.258 |
| No | Anisotropic (default) | 0.950 | 0.143 | 0.752 | 0.259 |
| Yes | Isotropic only | 0.945 | 0.176 | 0.875 | 0.187 |
| Yes | Anisotropic (default) | **0.959** | **0.135** | **0.879** | **0.185** |

There are 15,122 reflections in total and 352 with d > 5 Å.

### Interpretation

- Anisotropic displacement parameters improve the overall agreement.
- The bulk solvent model improves the agreement at low resolution, as expected.

### Choice of solvent radii

The bulk solvent mask depends on the atomic radii. Three sets available in gemmi were compared on 11 structures: 1AKI, 193L, 1DPX, 1GWD, 1IEP, 2LZM, 3K0N, 3PTB, 4E3Y, 4LZT and 5E1N. Structure factors were calculated to 1.8 Å, or to the resolution of the structure if lower. The table gives the mean R-factor for reflections with d > 5 Å.

| Radii | Mean R, d > 5 Å |
|---|---|
| No bulk solvent | 0.368 |
| Van der Waals (used before 0.2.4) | 0.212 |
| cctbx | 0.198 |
| Refmac (default) | **0.192** |

The Refmac radii gave a lower R-factor than the van der Waals radii for every structure. This comparison is not part of the test suite.

### Limitations

- The models were refined against the same data. The comparison shows that the calculation is realistic, not that it can predict unseen data.
- Refinement programs reach lower R-factors because they also fit the solvent parameters and an anisotropic scale.

## 3. Comparison with measured anomalous differences

Calculated anomalous differences, $\Delta F = |F(\mathbf{h})| - |F(-\mathbf{h})|$, were compared with deposited ones for 10 structures. The wavelength is that of the experiment, $f'$ and $f''$ are the calculated values, and nothing is fitted. The table gives the correlation for acentric reflections to the resolution shown, and for the 10% of them with the largest calculated differences.

| PDB | Wavelength (Å) | Resolution (Å) | Reflections | CC, all | CC, largest 10% |
|---|---|---|---|---|---|
| 5E1N | 0.9785 | 1.70 | 16,029 | 0.85 | 0.91 |
| 2G4P | 2.0 | 1.84 | 8,661 | 0.76 | 0.89 |
| 2G4H | 2.0 | 2.00 | 14,907 | 0.72 | 0.87 |
| 2G4Q | 2.0 | 1.84 | 8,301 | 0.67 | 0.87 |
| 3K9G | 1.5418 | 2.25 | 12,744 | 0.50 | 0.82 |
| 2G4S | 2.0 | 2.15 | 5,787 | 0.46 | 0.67 |
| 4TNO | 2.066 | 2.13 | 4,086 | 0.42 | 0.73 |
| 2G4W | 2.0 | 1.84 | 18,165 | 0.42 | 0.63 |
| 2G4L | 2.0 | 1.84 | 25,307 | 0.38 | 0.66 |
| 2G4J | 2.0 | 1.85 | 36,717 | 0.15 | 0.36 |

The correlation is positive for every structure, which confirms the sign of the differences. It is limited by the noise in the measurements, which is of similar size to the signal in many of these datasets. The size of the differences does not agree everywhere: for 2G4J the measured ones are about four times larger than calculated, and for 2G4H about half as large. The reason is not known. Only 2G4P is part of the test suite.

## References

- Walsh, M. A., Schneider, T. R., Sieker, L. C., Dauter, Z., Lamzin, V. S. & Wilson, K. S. (1998). Refinement of triclinic hen egg-white lysozyme at atomic resolution. *Acta Cryst.* D54, 522-546. [doi:10.1107/S0907444997013656](https://doi.org/10.1107/S0907444997013656)
