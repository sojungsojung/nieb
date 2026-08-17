"""One-sided normal-score Bayes factors and posterior calculations."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import expit, log_ndtr
from scipy.stats import norm

FloatArray = NDArray[np.float64]


def validate_p_values(p_values: ArrayLike) -> FloatArray:
    """Return validated one-dimensional floating-point P values.

    P values must be finite and lie in [0, 1]. Exact zeros are permitted as
    input and are clipped later by :func:`p_to_z` to avoid infinite normal
    scores caused by numerical underflow in upstream software.
    """

    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1:
        raise ValueError("p_values must be one-dimensional")
    if p.size == 0:
        raise ValueError("p_values must not be empty")
    if not np.all(np.isfinite(p)):
        raise ValueError("p_values contain non-finite values")
    if np.any((p < 0) | (p > 1)):
        raise ValueError("p_values must lie in [0, 1]")
    return p.astype(np.float64, copy=False)


def p_to_z(
    p_values: ArrayLike, *, floor: float = 1e-300, ceiling: float = 1.0 - 1e-15
) -> FloatArray:
    """Transform unsigned P values to ordered one-sided normal scores.

    The manuscript defines ``z_i = Phi^{-1}(1 - p_i)``. ``scipy.stats.norm.isf``
    evaluates the same expression more stably in the upper tail.

    Both tails are clipped. The ceiling is not cosmetic. Genes that the upstream
    test did not report for a phenotype enter the reference gene set with
    ``p = 1``, so the ceiling sets the smallest attainable log Bayes factor and
    therefore shifts the network baseline ``mu0``. The primary analysis used
    ``1 - 1e-15``, which is the default here.
    """

    if not 0 < floor < 1:
        raise ValueError("floor must lie strictly between 0 and 1")
    if not floor < ceiling < 1:
        raise ValueError("ceiling must lie strictly between floor and 1")
    p = validate_p_values(p_values)
    clipped = np.clip(p, floor, ceiling)
    return norm.isf(clipped).astype(np.float64)


def log_bayes_factor(z_scores: ArrayLike, *, tau: float = 2.0) -> FloatArray:
    r"""Compute the log Bayes factor under the half-normal alternative.

    The implemented closed form is

    .. math::

       BF_i = 2(1+v)^{-1/2}\exp(z_i^2 r/2)\Phi(z_i\sqrt{r}),

    where ``v = tau^2`` and ``r = v / (1 + v)``.
    """

    if tau <= 0:
        raise ValueError("tau must be positive")
    z = np.asarray(z_scores, dtype=float)
    if not np.all(np.isfinite(z)):
        raise ValueError("z_scores contain non-finite values")
    v = float(tau) ** 2
    r = v / (1.0 + v)
    return (
        np.log(2.0)
        - 0.5 * np.log1p(v)
        + 0.5 * r * np.square(z)
        + log_ndtr(np.sqrt(r) * z)
    ).astype(np.float64)


def bayes_factor(z_scores: ArrayLike, *, tau: float = 2.0) -> FloatArray:
    """Compute Bayes factors, saturating only beyond floating-point range."""

    log_bf = log_bayes_factor(z_scores, tau=tau)
    max_log = np.log(np.finfo(float).max)
    return np.exp(np.minimum(log_bf, max_log)).astype(np.float64)


def base_prior_from_threshold(
    n_genes: int,
    *,
    familywise_alpha: float = 0.05,
    lfdr_threshold: float = 0.05,
    tau: float = 2.0,
    p_value_floor: float = 1e-300,
) -> tuple[float, float, float, float]:
    """Calibrate the uniform prior to the Bonferroni decision threshold.

    Returns ``(pi_base, p_bonf, z_bonf, log_bf_bonf)``. The general form allows
    the family-wise threshold and local-FDR cutoff to differ, although the
    primary manuscript analysis sets both to 0.05.
    """

    if n_genes < 1:
        raise ValueError("n_genes must be positive")
    if not 0 < familywise_alpha < 1:
        raise ValueError("familywise_alpha must lie strictly between 0 and 1")
    if not 0 < lfdr_threshold < 1:
        raise ValueError("lfdr_threshold must lie strictly between 0 and 1")

    p_bonf = familywise_alpha / n_genes
    z_bonf = float(p_to_z([p_bonf], floor=p_value_floor)[0])
    log_bf_bonf = float(log_bayes_factor([z_bonf], tau=tau)[0])

    target_nonnull = 1.0 - lfdr_threshold
    # Stable algebra for pi = t / [t + (1-t) BF].
    log_numerator = np.log(target_nonnull)
    log_denominator = np.logaddexp(
        log_numerator,
        np.log(lfdr_threshold) + log_bf_bonf,
    )
    pi_base = float(np.exp(log_numerator - log_denominator))
    return pi_base, p_bonf, z_bonf, log_bf_bonf


def posterior_nonnull(prior: ArrayLike, log_bf: ArrayLike) -> FloatArray:
    """Return fitted posterior non-null probabilities."""

    pi = np.asarray(prior, dtype=float)
    lbf = np.asarray(log_bf, dtype=float)
    if pi.shape != lbf.shape:
        raise ValueError("prior and log_bf must have the same shape")
    if np.any((pi <= 0) | (pi >= 1)):
        raise ValueError("prior probabilities must lie strictly between 0 and 1")
    log_odds = np.log(pi) - np.log1p(-pi) + lbf
    return expit(log_odds).astype(np.float64)


def local_fdr(prior: ArrayLike, log_bf: ArrayLike) -> FloatArray:
    """Return fitted local false discovery rates."""

    pi = np.asarray(prior, dtype=float)
    lbf = np.asarray(log_bf, dtype=float)
    if pi.shape != lbf.shape:
        raise ValueError("prior and log_bf must have the same shape")
    if np.any((pi <= 0) | (pi >= 1)):
        raise ValueError("prior probabilities must lie strictly between 0 and 1")
    log_odds = np.log(pi) - np.log1p(-pi) + lbf
    return expit(-log_odds).astype(np.float64)
