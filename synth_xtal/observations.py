from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import reciprocalspaceship as rs

# Fraction of the reflections, those with the highest resolution, that form the outer shell
OUTER_SHELL = 0.1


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

    intensity = data["FC"].to_numpy(dtype=np.float64) ** 2
    d_spacing = data.compute_dHKL()["dHKL"].to_numpy(dtype=np.float64)
    outer = d_spacing <= np.quantile(d_spacing, OUTER_SHELL)

    # Work in counts, then return to the scale of the input
    scale = _count_scale(intensity, outer, i_over_sigma, background, systematic_error)
    counts = scale * intensity
    background_counts = background * counts[outer].mean()
    sigma = np.sqrt(counts + background_counts + (systematic_error * counts) ** 2) / scale
    observed = intensity + sigma * np.random.default_rng(noise_seed).standard_normal(len(data))

    # Rank random numbers, so that the completeness is exact
    order = np.random.default_rng(missing_seed).permutation(len(data))
    missing = order >= max(1, round(completeness * len(data)))
    observed[missing] = np.nan
    sigma[missing] = np.nan

    result = data.copy()
    result["IMEAN"] = rs.DataSeries(observed, index=data.index, dtype="J")
    result["SIGIMEAN"] = rs.DataSeries(sigma, index=data.index, dtype="Q")

    measured = result.loc[~missing, ["IMEAN", "SIGIMEAN"]]
    amplitudes = rs.algorithms.scale_merged_intensities(
        measured,
        "IMEAN",
        "SIGIMEAN",
        output_columns=["FW-I", "FW-SIGI", "FP", "SIGFP"],
        # The mean intensity is estimated per bin, which needs enough reflections
        bins=int(np.clip(len(measured) // 100, 1, 100)),
    )
    for column, dtype in (("FP", "F"), ("SIGFP", "Q")):
        values = np.full(len(data), np.nan)
        values[~missing] = amplitudes[column].to_numpy(dtype=np.float64)
        result[column] = rs.DataSeries(values, index=data.index, dtype=dtype)

    return rs.utils.add_rfree(
        result,
        fraction=free_fraction,
        ccp4_convention=True,
        seed=free_seed,  # type: ignore[arg-type]
    )
