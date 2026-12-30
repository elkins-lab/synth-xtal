from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import reciprocalspaceship as rs

# Fraction of the reflections, those with the highest resolution, that form the outer shell
OUTER_SHELL = 0.1

# Suffixes of the columns with the Friedel mates F(h) and F(-h)
SIGNS = ("(+)", "(-)")


def _count_scale(
    intensity: np.ndarray,
    outer: np.ndarray,
    i_over_sigma: float,
    background: float,
    systematic_error: float,
) -> float:
    """Find the counts per unit of intensity that give the requested outer shell I/sigma."""
    signal = intensity[outer] / intensity[outer].mean()

    def mean_ratio(counts: float) -> float:
        # counts is the mean number of counts of a reflection in the outer shell
        n = counts * signal
        return float(
            np.mean(n / np.sqrt(n + background * counts + (systematic_error * n) ** 2 + 1e-12))
        )

    # The ratio increases with the counts, so bisection on a log scale finds the solution
    low, high = -6.0, 15.0
    if mean_ratio(10**high) < i_over_sigma:
        raise ValueError(
            f"i_over_sigma={i_over_sigma} can't be reached with "
            f"systematic_error={systematic_error}, which limits it to about "
            f"{mean_ratio(10**high):.1f}"
        )
    for _ in range(60):
        middle = (low + high) / 2
        if mean_ratio(10**middle) < i_over_sigma:
            low = middle
        else:
            high = middle
    return 10**high / float(intensity[outer].mean())


def _french_wilson(
    data: rs.DataSet, intensity: np.ndarray, sigma: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Estimate amplitudes from intensities, which have a row for each set of measurements.

    All sets are treated together, so that they share the estimate of the mean intensity.
    Intensities that are NaN give amplitudes that are NaN.
    """
    import reciprocalspaceship as rs

    hkl = np.tile(data.get_hkls(), (len(intensity), 1))
    measured = np.isfinite(intensity.ravel())
    table = rs.DataSet(
        {
            "H": hkl[measured, 0],
            "K": hkl[measured, 1],
            "L": hkl[measured, 2],
            "I": rs.DataSeries(intensity.ravel()[measured], dtype="J"),
            "SIGI": rs.DataSeries(sigma.ravel()[measured], dtype="Q"),
        },
        cell=data.cell,
        spacegroup=data.spacegroup,
        merged=True,
    ).set_index(["H", "K", "L"])
    estimates = rs.algorithms.scale_merged_intensities(
        table,
        "I",
        "SIGI",
        output_columns=["FW-I", "FW-SIGI", "FW-F", "FW-SIGF"],
        # The mean intensity is estimated per bin, which needs enough reflections
        bins=int(np.clip(measured.sum() // len(intensity) // 100, 1, 100)),
    )
    amplitude, amplitude_sigma = np.full((2, intensity.size), np.nan)
    amplitude[measured] = estimates["FW-F"].to_numpy(dtype=np.float64)
    amplitude_sigma[measured] = estimates["FW-SIGF"].to_numpy(dtype=np.float64)
    return amplitude.reshape(intensity.shape), amplitude_sigma.reshape(intensity.shape)


def simulate_observations(
    data: rs.DataSet,
    i_over_sigma: float = 2.0,
    completeness: float = 1.0,
    free_fraction: float = 0.05,
    background: float = 10.0,
    systematic_error: float = 0.03,
    seed: int | None = None,
) -> rs.DataSet:
    """
    Simulate merged experimental data from calculated structure factors.

    The true intensity of each reflection is FC squared. Its variance has three parts:
    counting statistics of the signal, counting statistics of a constant background, and a
    systematic error proportional to the intensity. The number of counts is chosen to give
    the requested signal-to-noise ratio in the outer shell, which is the 10% of reflections
    with the highest resolution. Weak intensities can be negative, as in real data.
    Amplitudes are estimated from the noisy intensities with the French-Wilson method.

    If the data have the columns FC(+) and FC(-), from a calculation with anomalous
    scattering, the Friedel mates are simulated as separate measurements. Each has twice
    the variance of their mean, so i_over_sigma describes the mean, as without them.

    Args:
        data: Structure factors from calculate_structure_factors(). Not modified.
        i_over_sigma: Mean of I/sigma(I) in the outer shell, before noise is added.
        completeness: Fraction of the reflections that are measured. The others are chosen
            at random, and have NaN (missing) values in the observed columns.
        free_fraction: Fraction of the reflections in the R-free test set.
        background: Background counts, relative to the mean signal in the outer shell.
        systematic_error: Error proportional to the intensity. It limits I/sigma(I) for
            strong reflections to 1 / systematic_error.
        seed: Seed for the random numbers. The same seed gives the same result. The noise,
            missing reflections and test set are drawn independently, so changing one of
            them does not affect the others.

    Returns:
        A copy of the data with additional columns:

        - IMEAN and SIGIMEAN: observed intensity and its standard uncertainty
        - FP and SIGFP: observed amplitude and its standard uncertainty
        - FreeR_flag: 0 for the test set and 1 for the working set (CCP4 convention)

        and with anomalous scattering, for both Friedel mates:

        - I(+), SIGI(+), I(-) and SIGI(-): observed intensities
        - F(+), SIGF(+), F(-) and SIGF(-): observed amplitudes

        Centric reflections have the same values for both mates.
        The observed values are on the same absolute scale as FC.

    Raises:
        ValueError: If a parameter is out of range, or i_over_sigma can't be reached.
    """
    import reciprocalspaceship as rs

    if not i_over_sigma > 0:
        raise ValueError(f"i_over_sigma must be positive, not {i_over_sigma}")
    if not 0 < completeness <= 1:
        raise ValueError(f"completeness must be above 0 and at most 1, not {completeness}")
    if not 0 <= free_fraction < 1:
        raise ValueError(f"free_fraction must be at least 0 and below 1, not {free_fraction}")
    if not background >= 0:
        raise ValueError(f"background can't be negative: {background}")
    if not systematic_error >= 0:
        raise ValueError(f"systematic_error can't be negative: {systematic_error}")

    noise_seed, missing_seed, free_seed = np.random.SeedSequence(seed).spawn(3)

    anomalous = "FC(+)" in data and "FC(-)" in data
    if anomalous:
        mates = np.array([data[f"FC{sign}"].to_numpy(dtype=np.float64) ** 2 for sign in SIGNS])
        intensity = mates.mean(axis=0)
    else:
        intensity = data["FC"].to_numpy(dtype=np.float64) ** 2
    d_spacing = data.compute_dHKL()["dHKL"].to_numpy(dtype=np.float64)
    outer = d_spacing <= np.quantile(d_spacing, OUTER_SHELL)

    # Work in counts, then return to the scale of the input
    scale = _count_scale(intensity, outer, i_over_sigma, background, systematic_error)
    background_counts = background * scale * intensity[outer].mean()

    def standard_error(true: np.ndarray) -> np.ndarray:
        counts = scale * true
        return np.sqrt(counts + background_counts + (systematic_error * counts) ** 2) / scale

    rng = np.random.default_rng(noise_seed)
    if anomalous:
        # The mean of two measurements with twice the variance has the requested error.
        # Centric mates are equivalent, so they share a single measurement.
        centric = data.label_centrics()["CENTRIC"].to_numpy(dtype=bool)
        mate_sigma = standard_error(mates) * np.where(centric, 1, np.sqrt(2))
        noise: np.ndarray = np.asarray(rng.standard_normal(mates.shape))
        noise[1, centric] = noise[0, centric]
        mate_observed = mates + mate_sigma * noise
        observed = mate_observed.mean(axis=0)
        sigma = np.where(centric, mate_sigma[0], np.sqrt((mate_sigma**2).sum(axis=0)) / 2)
    else:
        sigma = standard_error(intensity)
        observed = intensity + sigma * rng.standard_normal(len(data))

    # Rank random numbers, so that the completeness is exact
    order = np.random.default_rng(missing_seed).permutation(len(data))
    missing = order >= max(1, round(completeness * len(data)))
    observed[missing] = np.nan
    sigma[missing] = np.nan

    result = data.copy()

    def add_columns(columns: dict[str, np.ndarray], dtypes: str) -> None:
        for (name, column), dtype in zip(columns.items(), dtypes, strict=True):
            result[name] = rs.DataSeries(column, index=data.index, dtype=dtype)

    amplitude, amplitude_sigma = _french_wilson(data, observed[None], sigma[None])
    add_columns({"IMEAN": observed, "SIGIMEAN": sigma}, "JQ")
    add_columns({"FP": amplitude[0], "SIGFP": amplitude_sigma[0]}, "FQ")

    if anomalous:
        mate_observed[:, missing] = np.nan
        mate_sigma[:, missing] = np.nan
        mate_amplitude, mate_amplitude_sigma = _french_wilson(data, mate_observed, mate_sigma)
        mate_amplitude[:, centric] = amplitude[0, centric]
        mate_amplitude_sigma[:, centric] = amplitude_sigma[0, centric]
        for i, sign in enumerate(SIGNS):
            add_columns({f"I{sign}": mate_observed[i], f"SIGI{sign}": mate_sigma[i]}, "KM")
        for i, sign in enumerate(SIGNS):
            add_columns(
                {f"F{sign}": mate_amplitude[i], f"SIGF{sign}": mate_amplitude_sigma[i]}, "GL"
            )

    return rs.utils.add_rfree(
        result,
        fraction=free_fraction,
        ccp4_convention=True,
        seed=free_seed,  # type: ignore[arg-type]
    )
