# Future Improvements

Ideas for future versions of synth-xtal. Nothing here is implemented yet.

- **Python API that returns data:** accept a `gemmi.Structure` and return a `reciprocalspaceship.DataSet` without writing a file.
- **Realistic observations:** noise with matching uncertainties, incomplete data and R-free flags.
- **Anomalous scattering:** $f'$ and $f''$ for heavy atoms, to generate SAD/MAD datasets for phasing tutorials.
- **Symmetry:** a `--spacegroup` option to place a model in a crystal form of choice.
- **Overall anisotropic scaling:** an anisotropic B-factor for the whole crystal.
- **Batch processing:** simulate many structures in parallel, with a summary file.
