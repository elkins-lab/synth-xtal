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

## 6. Simulated observations

`simulate_observations()` (`--observations`) turns calculated structure factors into data like those from an experiment. The true intensity is $I = F^2$. In units of counts $n$, its variance has three parts:

$$\sigma^2 = n + b + (p \, n)^2$$

- $n$ is the counting statistics of the signal (Poisson noise, approximated by a normal distribution).
- $b$ is the counting statistics of the background, which is the same for all reflections. It is set relative to the mean signal in the outer shell (`background`, 10 by default).
- $p$ is a systematic error proportional to the intensity (`systematic_error`, 3% by default). It limits $I/\sigma(I)$ of strong reflections to $1/p$.

The number of counts per unit of intensity is chosen to give the requested mean $I/\sigma(I)$ in the outer shell, the 10% of reflections with the highest resolution (`i_over_sigma`, 2 by default). With these defaults, the signal-to-noise ratio falls with resolution in a similar way to real data, but at low resolution real data are often stronger.

Weak intensities can be negative. Amplitudes are therefore not square roots, but are estimated with the method of French & Wilson (1978), as implemented in [reciprocalspaceship](https://rs-station.github.io/reciprocalspaceship/).

This model is simplified. The background does not depend on resolution, the reported uncertainties are exactly right, and missing reflections are spread at random instead of in wedges. There are no outliers, ice rings, twinning or radiation damage.

## 7. Anomalous scattering

Close to an absorption edge, the scattering factor of an atom depends on the wavelength and becomes complex:

$$f(s, \lambda) = f_0(s) + f'(\lambda) + i f''(\lambda)$$

The structure factor then has two parts, $A$ from the real terms $f_0 + f'$ and $B$ from $f''$. Both follow from the sum in section 1, and are calculated from separate density maps:

$$F(\mathbf{h}) = A(\mathbf{h}) + i B(\mathbf{h}) \qquad F(-\mathbf{h})^* = A(\mathbf{h}) - i B(\mathbf{h})$$

The Friedel mates $F(\mathbf{h})$ and $F(-\mathbf{h})$ therefore have different amplitudes. The difference reveals the positions of the anomalous scatterers, and is the basis of SAD and MAD phasing. For centric reflections, the amplitudes stay equal.

With a `wavelength` (`--wavelength`), the output has these columns in addition:

| Column | Content |
|---|---|
| `FC`, `PHIC` | $A$, which includes $f'$ but not $f''$ |
| `FC(+)`, `PHIC(+)` | $F(\mathbf{h})$ |
| `FC(-)`, `PHIC(-)` | $F(-\mathbf{h})^*$, so the phase has the opposite sign to that of $F(-\mathbf{h})$ |

**Values of $f'$ and $f''$** are calculated for every element with the Cromer-Liberman method, as provided by gemmi. It treats atoms as isolated, so it is not accurate within a few eV of an absorption edge, where the chemical environment matters. For data at a peak or inflection point, give values from a fluorescence scan with `anomalous_factors` (`--anomalous-factors`). Both are taken as independent of resolution, and the bulk solvent has no anomalous scattering.

**Simulated observations** include both mates as independent measurements, each with twice the variance of their mean. Anomalous differences are small, typically 1-5% of the amplitude, so noise hides them easily. The table shows the correlation between true and observed differences to 2 Å, for sulfur and chlorine in lysozyme at 2.0 Å wavelength (2G4P) and for 5E1N at 0.9785 Å:

| `i_over_sigma` | `systematic_error` | 2G4P | 5E1N |
|---|---|---|---|
| 2 (default) | 0.03 (default) | 0.19 | 0.27 |
| 10 | 0.03 | 0.51 | 0.69 |
| 30 | 0.01 | 0.86 | 0.93 |

For phasing, use an `i_over_sigma` well above the default. In an experiment, this corresponds to measuring every reflection many times.

## 8. Limits of validity

- **Perfect data.** `FC` has no noise, no measurement uncertainties and no missing reflections. See section 6 for simulated observations.
- **No anomalous scattering by default.** Friedel mates have equal amplitudes unless a wavelength or anomalous scattering factors are given. See section 7.
- **Kinematic scattering.** Absorption, extinction, multiple scattering and radiation damage are ignored.
- **Spherical atoms.** Bonding electrons and lone pairs are not described, which matters only at subatomic resolution.
- **Input is used as is.** Missing hydrogens, side chains or ordered waters are missing from the structure factors too.

## References

- *International Tables for Crystallography*, Volume C, section 6.1.1.
- Ten Eyck, L. F. (1977). Efficient structure-factor calculation for large molecules by the fast Fourier transform. *Acta Cryst.* A33, 486-492.
- Cromer, D. T. & Liberman, D. A. (1981). Anomalous dispersion calculations near to and on the long-wavelength side of an absorption edge. *Acta Cryst.* A37, 267-268.
- French, S. & Wilson, K. (1978). On the treatment of negative intensity observations. *Acta Cryst.* A34, 517-525.
- Jiang, J.-S. & Brünger, A. T. (1994). Protein hydration observed by X-ray diffraction. *J. Mol. Biol.* 243, 100-115.
- Wojdyr, M. (2022). GEMMI: A library for structural biology. *J. Open Source Softw.* 7(73), 4200.
