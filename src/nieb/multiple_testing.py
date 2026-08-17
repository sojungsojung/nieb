"""Multiple-testing and posterior-FDR helper functions."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

BoolArray = NDArray[np.bool_]
FloatArray = NDArray[np.float64]


def benjamini_hochberg(p_values: ArrayLike, alpha: float = 0.05) -> tuple[BoolArray, FloatArray]:
    """Apply the Benjamini--Hochberg step-up procedure.

    Returns a Boolean rejection mask and monotone BH adjusted P values in the
    original order.
    """

    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1 or p.size == 0:
        raise ValueError("p_values must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("p_values must be finite and lie in [0, 1]")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie strictly between 0 and 1")

    n = p.size
    order = np.argsort(p, kind="stable")
    ranked = p[order]
    thresholds = alpha * np.arange(1, n + 1) / n
    passing = np.flatnonzero(ranked <= thresholds)
    reject_sorted = np.zeros(n, dtype=bool)
    if passing.size:
        reject_sorted[: int(passing[-1]) + 1] = True

    adjusted_sorted = ranked * n / np.arange(1, n + 1)
    adjusted_sorted = np.minimum.accumulate(adjusted_sorted[::-1])[::-1]
    adjusted_sorted = np.clip(adjusted_sorted, 0.0, 1.0)

    reject = np.zeros(n, dtype=bool)
    adjusted = np.empty(n, dtype=float)
    reject[order] = reject_sorted
    adjusted[order] = adjusted_sorted
    return reject, adjusted.astype(np.float64)


def posterior_fdr_step_up(
    local_fdr: ArrayLike,
    threshold: float = 0.05,
) -> tuple[BoolArray, int, float]:
    """Select the largest top-K set with mean local FDR at most ``threshold``."""

    lfdr = np.asarray(local_fdr, dtype=float)
    if lfdr.ndim != 1 or lfdr.size == 0:
        raise ValueError("local_fdr must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(lfdr)) or np.any((lfdr < 0) | (lfdr > 1)):
        raise ValueError("local_fdr must be finite and lie in [0, 1]")
    if not 0 < threshold < 1:
        raise ValueError("threshold must lie strictly between 0 and 1")

    order = np.argsort(lfdr, kind="stable")
    ranked = lfdr[order]
    cumulative_mean = np.cumsum(ranked) / np.arange(1, ranked.size + 1)
    passing = np.flatnonzero(cumulative_mean <= threshold)
    selected = np.zeros(lfdr.size, dtype=bool)
    if passing.size == 0:
        return selected, 0, float("nan")
    k = int(passing[-1]) + 1
    selected[order[:k]] = True
    return selected, k, float(cumulative_mean[k - 1])
