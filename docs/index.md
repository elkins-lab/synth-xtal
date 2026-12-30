# synth-xtal

**synth-xtal** is a lightweight Python library for simulating X-ray crystallography structure factors from atomic models.

Extracted from the [synth-pdb](https://github.com/elkins-lab/synth-pdb) ecosystem, it provides a physically grounded, education-focused engine for reciprocal space simulation.

---

## 🧪 Key Features

*   **Diffraction Simulation:** Direct generation of Structure Factors ($F_{calc}$ and $\phi_{calc}$) from atomic coordinates.
*   **Anomalous Scattering:** Separate structure factors for Friedel mates at any wavelength, for SAD and MAD phasing.
*   **Gemmi & Reciprocalspaceship:** Leverages standard crystallographic libraries for native FFT integration and MTZ writing.
*   **Automated Unit Cells:** Transparently computes optimal bounding unit cells for standalone peptides/proteins lacking periodic symmetry constraints.

## 🚀 Quick Start

### Installation
```bash
pip install synth-xtal
```

### Basic Usage
```python
from synth_xtal import calculate_structure_factors

# Accepts a PDB or mmCIF file, or a gemmi.Structure
ds = calculate_structure_factors("protein.cif", d_min=2.0, use_bulk_solvent=True)

print(ds.head())  # Indexed by H, K, L, with amplitudes (FC) and phases in degrees (PHIC)
ds.write_mtz("simulated_data.mtz")
```

## 📚 Documentation Sections
*   [API Reference](api.md): Detailed function and class signatures.
*   [Scientific Rationale](science.md): The physics and mathematics behind the engine.
*   [Validation Report](validation.md): Comparison against experimental datasets.
