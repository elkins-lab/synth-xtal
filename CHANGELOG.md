# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.0] - 2026-12-30

### Added
- Anomalous scattering, for SAD and MAD data. With `wavelength=`, `calculate_structure_factors()` and `simulate_diffraction()` calculate f' and f'' of every element, and add separate amplitudes and phases for the Friedel mates: `FC(+)`, `PHIC(+)`, `FC(-)` and `PHIC(-)`. Measured values can be given with `anomalous_factors=`, for example `{"Se": (-8.0, 4.5)}`.
- `simulate_observations()` adds noisy intensities and amplitudes of both Friedel mates if the input has them: `I(+)`, `I(-)`, `F(+)`, `F(-)` and their uncertainties.
- `--wavelength`, `--anomalous-factors` and `--systematic-error` on the command line.

### Changed
- The returned `DataSet` is now marked as merged, so methods such as `stack_anomalous()` accept it. Results without anomalous scattering are unchanged.

## [0.4.0] - 2026-12-30

### Added
- `simulate_observations()`, which adds simulated experimental data to calculated structure factors: noisy intensities and amplitudes with uncertainties, missing reflections and R-free flags. A seed makes the result reproducible.
- The same on the command line, with `--observations`, `--i-over-sigma`, `--completeness`, `--free-fraction` and `--seed`.

### Changed
- On Python 3.14, NumPy 2.3.2 or later is now required. Older versions don't support Python 3.14 and can silently give wrong results there.

## [0.3.0] - 2026-12-30

### Added
- `calculate_structure_factors()`, which returns a `reciprocalspaceship.DataSet` instead of writing a file. It accepts a `gemmi.Structure`, which is not modified, or the path to a PDB or mmCIF file.
- `place_in_unit_cell()`, which returns a model without a unit cell shifted into a new one. Maps calculated from the structure factors overlay on this model.
- All of these functions, and `simulate_diffraction()`, can be imported directly from `synth_xtal`.

### Changed
- The library reports progress through `logging` instead of printing it, so scripts and notebooks are silent by default. The README shows how to turn the messages on. The command line still shows them.
- A resolution limit that is not positive, or a structure without atoms, now gives a clear error.

## [0.2.4] - 2026-12-30

### Added
- `--version` command-line option.
- `CITATION.cff` and a citation section in the README.
- The tutorials are now readable pages on the documentation site, including the Virtual Crystallography Lab. They show results and plots. Previously the links downloaded raw notebook files.

### Changed
- The bulk solvent mask now uses Refmac atomic radii instead of van der Waals radii. For reflections with d > 5 Å, the mean R-factor against experimental data for 11 structures improved from 0.212 to 0.192. **This changes results calculated with bulk solvent.**
- A missing or unknown space group now gives an error that names the space group and explains how to fix it.
- The Experimental Validation tutorial no longer removes `ANISOU` records, which has been unnecessary since 0.2.3.
- The Virtual Crystallography Lab tutorial now uses fixed random seeds, so its results are reproducible.

### Removed
- The OpenSSF Best Practices badge in the README, which belonged to `synth-saxs`.

## [0.2.3] - 2026-12-30

**If you simulated multi-model files with any version before 0.2.3, please recalculate them.** The structure factors were wrong (see below).

### Fixed
- Multi-model ensembles are now averaged correctly. Previously only the last model contributed to the atomic density, and its density was divided by the number of models.
- Atoms with low B-factors are now simulated accurately. Sampling errors reached 17% at 2 Å resolution for B = 2 Å² and 5.5% for B = 5 Å². They were negligible at B = 20 Å².
- Replaced the Science and Validation pages, which described small-angle scattering (SAXS) and reported results that did not come from `synth-xtal`.
- Equations are now rendered on the documentation site.
- Added the missing `LICENSE` file (MIT), and replaced the placeholder addresses in the security policy and code of conduct.
- Removed the nonexistent `viz` extra from the CI and contributing guide, and added `scipy` to the `test` extra.

### Changed
- `ANISOU` records are now used by default (`ignore_anisou=False`). Only tensors that are not positive definite are replaced by isotropic B-factors, with a warning. **This changes the results for models with `ANISOU` records.** Pass `ignore_anisou=True` for the previous behavior.

### Added
- `--ignore-anisou` command-line option.
- Tests that compare structure factors with direct summation over atoms.
- Project links, keywords and more classifiers on PyPI. Python 3.10 is now tested in CI.

## [0.2.2] - 2026-07-02

### Fixed
- Fixed `gemmi.DensityCalculatorX` simulating `NaN` structure factors for PDBs containing invalid or extreme anisotropic B-factor (`ANISOU`) records by adding an `ignore_anisou=True` flag to `simulate_diffraction`.

## [0.2.1] - 2026-07-02

### Fixed
- Untracked `synth_xtal.egg-info` to fix PyPI release failures caused by `setuptools_scm` identifying the build as dirty.

## [0.2.0] - 2026-07-02

### Added
- Bulk solvent modeling for more accurate low-resolution $F_{calc}$ simulation.
- Multi-model ensemble averaging for structure factors (NMR ensembles, MD trajectories).
- Virtual crystallography lab interactive tutorial.
- PyPI Trove classifiers in `pyproject.toml` to support the Python version badge.
- Added `FUTURE_ENHANCEMENTS.md` for local planning of future features (noise injection, missing wedges, anomalous scattering).

### Fixed
- Fixed a bug where bulk solvent masking for multiple models would overwrite instead of accumulate, applying only the final model's mask.
- Fixed `mypy` typing errors related to `gemmi.Model` string initialization and missing return type hints.
- Fixed `synth-pdb` syntax in tutorials and updated installation instructions.
- Suppressed `scipy` pearson correlation overflow warnings during experimental validation tests.

## [0.1.0] - 2026-06-18

### Added
- Initial release of `synth-xtal` (extracted from the `synth-pdb` ecosystem).
- Direct generation of complex structure factors from atomic coordinates using `gemmi.DensityCalculatorX`.
- Automated $P 1$ unit cell generation for missing periodic symmetries.
- Experimental validation suite against peer-reviewed data (4LZT, 0.95 Å resolution).
- Google Colab integration and interactive tutorials (Crystallography Basics, Experimental Validation).
- Pythonic data outputs via `reciprocalspaceship.DataSet` objects.
