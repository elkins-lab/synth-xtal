# synth-xtal

[![PyPI version](https://img.shields.io/pypi/v/synth-xtal.svg)](https://pypi.org/project/synth-xtal/)
[![Python](https://img.shields.io/pypi/pyversions/synth-xtal.svg)](https://pypi.org/project/synth-xtal/)
[![Tests](https://github.com/elkins-lab/synth-xtal/actions/workflows/test.yml/badge.svg)](https://github.com/elkins-lab/synth-xtal/actions/workflows/test.yml)
[![codecov](https://codecov.io/gh/elkins-lab/synth-xtal/branch/main/graph/badge.svg)](https://codecov.io/gh/elkins-lab/synth-xtal)
[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://elkins-lab.github.io/synth-xtal/)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.21133937-blue)](https://doi.org/10.5281/zenodo.21133937)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/elkins-lab/synth-xtal/blob/main/LICENSE)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/01_crystallography_basics.ipynb)

**synth-xtal** is a lightweight Python library for simulating X-ray Crystallography diffraction data (structure factors and MTZ files) from input atomic models (PDB/mmCIF files).

Extracted from the [synth-pdb](https://github.com/elkins-lab/synth-pdb) ecosystem, it provides a physically grounded, education-focused engine for reciprocal space simulation.

---

### 🧪 For Structural Biologists
*   **Virtual Crystallography:** Generate ideal $F_{calc}$ and $\phi_{calc}$ structure factors from structural models.
*   **Automated Cell Generation:** Transparently computes optimal bounding unit cells in $P 1$ for standalone peptides/proteins lacking periodic symmetry constraints.

### 🤖 For Machine Learning Researchers
*   **Standard Integrations:** Built directly on top of `gemmi` and `reciprocalspaceship` for native FFT acceleration and robust MTZ writing.
*   **Multi-Model Support:** Seamlessly handles NMR ensembles or MD trajectories by accurately averaging grid densities to simulate alternative conformations.
*   **Educational Clarity:** Simple, well-commented implementation of crystallographic density mapping — easy to audit and extend.

---

## Features
- **Diffraction Simulation:** Direct generation of complex structure factors from atomic coordinates using `gemmi.DensityCalculatorX`.
- **Realistic Observations:** Adds noise with matching uncertainties, missing reflections and R-free flags.
- **Anomalous Scattering:** Calculates separate structure factors for Friedel mates at any wavelength, for SAD and MAD phasing.
- **Ensemble Averaging:** Calculates structure factors from the average density of an ensemble of structural models.
- **Pythonic Data Structures:** Outputs are formatted to `reciprocalspaceship.DataSet` objects for seamless downstream integration with standard ML/data-science tools (Pandas).

## Installation
```bash
# Basic installation
pip install synth-xtal

# Installation for contributors/developers
pip install "synth-xtal[dev,test,docs]"
```

## Command-Line Interface (CLI)

`synth-xtal` provides a simple CLI for rapid simulation:

```bash
# Basic simulation (outputs to MTZ format)
synth-xtal input.pdb -o simulated.mtz

# Simulation at a specific high-resolution limit (e.g., 1.5 Å)
synth-xtal input.pdb -o simulated.mtz --resolution 1.5

# Simulation with a custom padding margin for automatically generated unit cells
synth-xtal input.pdb -o simulated.mtz --margin 15.0

# Simulated experimental data, with noise and R-free flags
synth-xtal input.pdb -o observed.mtz --bulk-solvent --observations --i-over-sigma 2 --seed 1

# Anomalous data at the selenium peak, with measured f' and f''
synth-xtal input.pdb -o sad.mtz --wavelength 0.9792 --anomalous-factors Se -8.0 4.5
```

### CLI Arguments
- `--version`: Show the installed version.
- `input`: Path to PDB or mmCIF file.
- `-o`, `--output`: Save structure factor data to an `.mtz` file (Required).
- `-d`, `--resolution`: High resolution limit in Ångströms (default: 2.0).
- `--margin`: Margin in Ångströms for the unit cell bounding box if the input lacks a defined unit cell (default: 10.0).
- `--bulk-solvent`: Enable flat bulk solvent modeling. Adjust it with `--k-sol` (default: 0.35) and `--b-sol` (default: 45.0).
- `--ignore-anisou`: Ignore all `ANISOU` records and use isotropic B-factors. By default, only invalid records are ignored.
- `--wavelength`: X-ray wavelength in Ångströms. Adds anomalous scattering, with separate columns for Friedel mates.
- `--anomalous-factors ELEMENT F_PRIME F_DOUBLE_PRIME`: Set f' and f'' of an element instead of calculating them. Can be repeated.
- `--observations`: Add noisy intensities and amplitudes, and R-free flags. Adjust them with `--i-over-sigma` (outer shell, default: 2.0), `--completeness` (default: 1.0), `--free-fraction` (default: 0.05), `--systematic-error` (default: 0.03) and `--seed`.

## Quick Start

### Python API
`calculate_structure_factors` returns a `reciprocalspaceship.DataSet`, which works like a Pandas DataFrame:

```python
from synth_xtal import calculate_structure_factors

# Accepts a PDB or mmCIF file, or a gemmi.Structure
ds = calculate_structure_factors("protein.cif", d_min=2.0, use_bulk_solvent=True)

print(ds.head())  # Indexed by H, K, L, with amplitudes (FC) and phases in degrees (PHIC)
ds.write_mtz("simulated_data.mtz")
```

To get data like those from an experiment, add noise, missing reflections and R-free flags:

```python
from synth_xtal import calculate_structure_factors, simulate_observations

ds = calculate_structure_factors("protein.cif", d_min=2.0, use_bulk_solvent=True)
ds = simulate_observations(ds, i_over_sigma=2.0, completeness=0.95, seed=1)
ds.write_mtz("observed_data.mtz")  # Adds IMEAN, SIGIMEAN, FP, SIGFP and FreeR_flag
```

For SAD or MAD data, give the wavelength. This adds separate values for the Friedel mates:

```python
from synth_xtal import calculate_structure_factors, simulate_observations

ds = calculate_structure_factors(
    "protein.cif",
    wavelength=0.9792,
    anomalous_factors={"Se": (-8.0, 4.5)},  # Optional: measured f' and f''
)
ds = simulate_observations(ds, i_over_sigma=20, seed=1)  # Weak signals need precise data
ds.write_mtz("sad_data.mtz")  # Includes FC(+), FC(-), I(+), I(-), F(+) and F(-)
```

Models without a unit cell, such as NMR structures, are shifted into a new one. To get a model that overlays on the calculated maps, shift it first:

```python
from synth_xtal import calculate_structure_factors, place_in_unit_cell

model = place_in_unit_cell("nmr_model.pdb", margin=10.0)
model.write_pdb("shifted_model.pdb")
ds = calculate_structure_factors(model)
```

To go straight from file to file, use `simulate_diffraction`:

```python
from synth_xtal import simulate_diffraction

# Calculate MTZ from a PDB or mmCIF file
simulate_diffraction(
    input_pdb="protein.cif",
    output_mtz="simulated_data.mtz",
    d_min=2.0
)
```

The library reports progress through Python's `logging` module. To see it, run:

```python
import logging

logging.basicConfig(format="%(message)s")
logging.getLogger("synth_xtal").setLevel(logging.INFO)
```

## Tutorials

Try out `synth-xtal` interactively in Google Colab:

- **01. Crystallography Basics:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/01_crystallography_basics.ipynb)
- **02. Experimental Validation (4LZT):** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/02_experimental_validation.ipynb)
- **03. Virtual Crystallography Lab:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/03_virtual_crystallography_lab.ipynb)
- **04. Simulated Experimental Data:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/04_simulated_experimental_data.ipynb)
- **05. Solving a Structure with SAD Phasing:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/05_sad_phasing.ipynb)
- **06. The Same Protein in Solution and in a Crystal:** [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/elkins-lab/synth-xtal/blob/main/examples/interactive_tutorials/06_solution_and_crystal.ipynb) with [synth-saxs](https://github.com/elkins-lab/synth-saxs)

## Citation
If you use `synth-xtal` in your work, please cite it with the DOI [10.5281/zenodo.21133937](https://doi.org/10.5281/zenodo.21133937), which always leads to the latest version. Each release also has its own DOI on Zenodo.

## Acknowledgements
`synth-xtal` was heavily inspired by the educational goals of the larger [synth-pdb](https://github.com/elkins-lab/synth-pdb) ecosystem and relies critically on:
- [gemmi](https://gemmi.readthedocs.io/) - for core density calculations and FFT operations.
- [reciprocalspaceship](https://rs-station.github.io/reciprocalspaceship/) - for MTZ manipulation and Pandas integration.
