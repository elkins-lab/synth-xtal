# Scientific Background

**synth-xtal** calculates the structure factors that a crystal of a given atomic model would produce. This page describes the model behind the numbers and where it stops being valid.

## 1. Structure factors

A crystal diffracts X-rays only in discrete directions, labelled by the Miller indices $\mathbf{h} = (h, k, l)$. Each reflection has a complex structure factor, which is a sum over all atoms $j$ in the unit cell:

$$F(\mathbf{h}) = \sum_j o_j \, f_j(s) \, T_j(\mathbf{h}) \, e^{2\pi i \, \mathbf{h} \cdot \mathbf{x}_j}$$

Where:

- $\mathbf{x}_j$ is the position of the atom in fractional coordinates, and $o_j$ its occupancy.
- $f_j$ is the atomic scattering factor, which depends on $s = \sin\theta / \lambda = 1/(2d)$.
- $T_j$ describes the smearing of the atom by thermal motion and disorder.

The output file contains the amplitude $|F|$ (column `FC`) and the phase in degrees (column `PHIC`). An experiment measures intensities, which are proportional to $|F|^2$. The phases are lost, which is the *phase problem* of crystallography.

### Atomic scattering factors

Scattering factors are approximated by a sum of Gaussians and a constant:

$$f(s) = c + \sum_{k=1}^{4} a_k \, e^{-b_k s^2}$$

The coefficients are the X-ray form factors from the *International Tables for Crystallography*, as provided by [gemmi](https://gemmi.readthedocs.io/).

### Atomic displacement

For an isotropic B-factor:

$$T(s) = e^{-B s^2}$$

If the model contains anisotropic displacement parameters (`ANISOU` records), they are used instead. A displacement tensor must be positive definite to be physically meaningful. Tensors that are not are replaced by the isotropic B-factor of the same atom, and a warning is given. Use `ignore_anisou=True` (`--ignore-anisou`) to treat all atoms as isotropic.

## 2. Calculation with the fast Fourier transform

Summing over all atoms for every reflection is slow. Like most crystallographic software, synth-xtal takes a detour through real space:

1. The electron density of each atom is added to a grid covering the unit cell.
2. The space group symmetry is applied.
3. A fast Fourier transform (FFT) of the grid gives all structure factors at once.

Atoms with low B-factors have density peaks too sharp for the grid. To avoid the resulting errors, all atoms are *blurred* by an extra B-factor in real space, and the blur is divided out after the FFT. The test suite checks the result against the direct sum above.

## 3. Ensembles

If the input file has several models, such as an NMR ensemble, the density is averaged over the $N$ models before the FFT. This is equivalent to averaging complex structure factors:

$$F(\mathbf{h}) = \frac{1}{N} \sum_{m=1}^{N} F_m(\mathbf{h})$$

This describes Bragg diffraction from a crystal whose unit cells contain the different models at random. Diffuse scattering, which arises from the differences between unit cells, is not simulated.

## 4. Bulk solvent

Protein crystals typically contain about 50% disordered solvent, which mainly affects reflections at low resolution (roughly $d > 5$ Å). With `use_bulk_solvent=True` (`--bulk-solvent`), synth-xtal adds a flat solvent model:

$$F_{total} = F_{protein} + k_{sol} \, e^{-B_{sol} s^2} \, F_{mask}$$

$F_{mask}$ is the Fourier transform of a mask that is 1 in the solvent region and 0 elsewhere. The solvent region is found with the atomic radii used by the refinement program Refmac, as provided by gemmi. The defaults, $k_{sol} = 0.35$ e/Å³ and $B_{sol} = 45$ Å², are typical values for protein crystals. They are not fitted to data.

## 5. Models without a unit cell

If the input has no unit cell, a $P\,1$ box is created around the model with a margin on each side (10 Å by default). The coordinates are shifted to fit in the box, without changing the input. Maps calculated from the output will therefore *not* overlay on the input model. They overlay on the shifted model, which `place_in_unit_cell()` returns. A larger margin gives a larger cell and more reflections.

## 6. Limits of validity

- **Perfect data.** Amplitudes have no noise, no measurement uncertainties and no missing reflections.
- **No anomalous scattering.** Friedel pairs, $F(\mathbf{h})$ and $F(-\mathbf{h})$, have equal amplitudes.
- **Kinematic scattering.** Absorption, extinction, multiple scattering and radiation damage are ignored.
- **Spherical atoms.** Bonding electrons and lone pairs are not described, which matters only at subatomic resolution.
- **Input is used as is.** Missing hydrogens, side chains or ordered waters are missing from the structure factors too.

## References

- *International Tables for Crystallography*, Volume C, section 6.1.1.
- Ten Eyck, L. F. (1977). Efficient structure-factor calculation for large molecules by the fast Fourier transform. *Acta Cryst.* A33, 486-492.
- Jiang, J.-S. & Brünger, A. T. (1994). Protein hydration observed by X-ray diffraction. *J. Mol. Biol.* 243, 100-115.
- Wojdyr, M. (2022). GEMMI: A library for structural biology. *J. Open Source Softw.* 7(73), 4200.
