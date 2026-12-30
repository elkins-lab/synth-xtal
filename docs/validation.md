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
| Yes | Isotropic only | 0.943 | 0.178 | 0.834 | 0.217 |
| Yes | Anisotropic (default) | **0.957** | **0.137** | **0.838** | **0.216** |

There are 15,122 reflections in total and 352 with d > 5 Å.

### Interpretation

- Anisotropic displacement parameters improve the overall agreement.
- The bulk solvent model improves the agreement at low resolution, as expected.

### Limitations

- This is a single structure, and the model was refined against the same data. The comparison shows that the calculation is realistic, not that it can predict unseen data.
- Refinement programs reach lower R-factors because they also fit the solvent parameters and an anisotropic scale.

## References

- Walsh, M. A., Schneider, T. R., Sieker, L. C., Dauter, Z., Lamzin, V. S. & Wilson, K. S. (1998). Refinement of triclinic hen egg-white lysozyme at atomic resolution. *Acta Cryst.* D54, 522-546. [doi:10.1107/S0907444997013656](https://doi.org/10.1107/S0907444997013656)
