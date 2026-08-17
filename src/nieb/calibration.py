"""Fixed-sum prior calibration and BIC-like network-term selection."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.special import expit, logit

from .config import NIEBConfig

FloatArray = NDArray[np.float64]


@dataclass(slots=True)
class PriorFitResult:
    """Phenotype-specific fitted prior and selection diagnostics."""

    prior: FloatArray
    alpha: float
    beta: float
    beta_coarse: float
    network_selected: bool
    objective_beta0: float
    objective_best: float
    objective_improvement: float
    bic_penalty: float
    pi_base: float
    calibrated_total: float
    coarse_grid_size: int
    refined_grid_size: int


def clipped_sigmoid_prior(
    alpha: float,
    beta: float,
    centered_score: FloatArray,
    *,
    prior_min: float,
    prior_max: float,
) -> FloatArray:
    """Evaluate the clipped logistic gene-specific prior."""

    raw = expit(alpha + beta * centered_score)
    return np.clip(raw, prior_min, prior_max).astype(np.float64)


def _prior_sum_residual(
    alpha: float,
    beta: float,
    centered_score: FloatArray,
    target_total: float,
    prior_min: float,
    prior_max: float,
) -> float:
    prior = clipped_sigmoid_prior(
        alpha,
        beta,
        centered_score,
        prior_min=prior_min,
        prior_max=prior_max,
    )
    return float(np.sum(prior) - target_total)


def solve_alpha(
    beta: float,
    centered_score: FloatArray,
    target_total: float,
    *,
    prior_min: float,
    prior_max: float,
    bracket_start: float = 8.0,
    bracket_max: float = 256.0,
    xtol: float = 1e-11,
    rtol: float = 1e-12,
    center_hint: float | None = None,
) -> float:
    """Solve the fixed-sum constraint for ``alpha`` using Brent's method."""

    n = centered_score.size
    lower_total = n * prior_min
    upper_total = n * prior_max
    tolerance = max(1e-12, 1e-12 * abs(target_total))
    if target_total < lower_total - tolerance or target_total > upper_total + tolerance:
        raise ValueError(
            "fixed-sum target is infeasible under prior clipping: "
            f"target={target_total:.8g}, feasible=[{lower_total:.8g}, {upper_total:.8g}]"
        )

    # At beta=0 the solution is available analytically when the target mean is
    # inside the clipping interval. Returning it avoids unnecessary root calls.
    target_mean = target_total / n
    if beta == 0.0 and prior_min <= target_mean <= prior_max:
        return float(logit(target_mean))

    center = 0.0 if center_hint is None or not np.isfinite(center_hint) else center_hint
    width = float(bracket_start)
    while width <= bracket_max:
        lo = center - width
        hi = center + width
        f_lo = _prior_sum_residual(
            lo, beta, centered_score, target_total, prior_min, prior_max
        )
        f_hi = _prior_sum_residual(
            hi, beta, centered_score, target_total, prior_min, prior_max
        )
        if f_lo == 0.0:
            return float(lo)
        if f_hi == 0.0:
            return float(hi)
        if f_lo < 0.0 < f_hi:
            return float(
                brentq(
                    _prior_sum_residual,
                    lo,
                    hi,
                    args=(
                        beta,
                        centered_score,
                        target_total,
                        prior_min,
                        prior_max,
                    ),
                    xtol=xtol,
                    rtol=rtol,
                    maxiter=200,
                )
            )
        width *= 2.0

    # Fall back to a global bracket independent of the hint.
    lo, hi = -bracket_max, bracket_max
    f_lo = _prior_sum_residual(
        lo, beta, centered_score, target_total, prior_min, prior_max
    )
    f_hi = _prior_sum_residual(
        hi, beta, centered_score, target_total, prior_min, prior_max
    )
    if not (f_lo <= 0.0 <= f_hi):
        raise RuntimeError(
            "could not bracket alpha for the fixed-sum constraint; "
            f"residuals at [{lo}, {hi}] are [{f_lo}, {f_hi}]"
        )
    return float(
        brentq(
            _prior_sum_residual,
            lo,
            hi,
            args=(beta, centered_score, target_total, prior_min, prior_max),
            xtol=xtol,
            rtol=rtol,
            maxiter=200,
        )
    )


def working_objective(prior: FloatArray, log_bf: FloatArray) -> float:
    r"""Evaluate the working objective ``sum log(1-pi + pi*BF)`` stably."""

    if prior.shape != log_bf.shape:
        raise ValueError("prior and log_bf must have the same shape")
    if np.any((prior <= 0) | (prior >= 1)):
        raise ValueError("prior probabilities must lie strictly between 0 and 1")
    terms = np.logaddexp(np.log1p(-prior), np.log(prior) + log_bf)
    return float(np.sum(terms))


def manuscript_beta_grid(config: NIEBConfig) -> FloatArray:
    """Return the two-part coarse beta grid stated in the manuscript."""

    low = np.arange(0.0, config.beta_low_stop, config.beta_low_step, dtype=float)
    high_steps = int(round((config.beta_high_stop - config.beta_low_stop) / config.beta_high_step))
    high = config.beta_low_stop + config.beta_high_step * np.arange(
        high_steps + 1, dtype=float
    )
    high[-1] = config.beta_high_stop
    grid = np.unique(np.concatenate([low, high]))
    grid = grid[(grid >= 0.0) & (grid <= config.beta_high_stop)]
    return grid.astype(np.float64)


def _refined_grid(best_beta: float, config: NIEBConfig) -> FloatArray:
    """Return 81 equally spaced local beta values around the coarse optimum.

    The manuscript specifies 81 values "around the best grid point" but does
    not state the half-width. This implementation uses one local coarse-grid
    step on each side: 0.002 below 1 and 0.05 at or above 1. The choice is
    exposed through the grid constants and documented in
    ``docs/IMPLEMENTATION_NOTES.md``.
    """

    step = (
        config.beta_low_step
        if best_beta < config.beta_low_stop
        else config.beta_high_step
    )
    lo = max(0.0, best_beta - step)
    hi = min(config.beta_high_stop, best_beta + step)
    return np.linspace(lo, hi, config.beta_refine_points, dtype=float)


def _evaluate_grid(
    beta_grid: FloatArray,
    centered_score: FloatArray,
    log_bf: FloatArray,
    target_total: float,
    config: NIEBConfig,
) -> tuple[FloatArray, FloatArray]:
    alphas = np.empty(beta_grid.size, dtype=float)
    objectives = np.empty(beta_grid.size, dtype=float)
    alpha_hint: float | None = None

    for index, beta in enumerate(beta_grid):
        alpha = solve_alpha(
            float(beta),
            centered_score,
            target_total,
            prior_min=config.prior_min,
            prior_max=config.prior_max,
            bracket_start=config.alpha_bracket_start,
            bracket_max=config.alpha_bracket_max,
            xtol=config.root_xtol,
            rtol=config.root_rtol,
            center_hint=alpha_hint,
        )
        prior = clipped_sigmoid_prior(
            alpha,
            float(beta),
            centered_score,
            prior_min=config.prior_min,
            prior_max=config.prior_max,
        )
        alphas[index] = alpha
        objectives[index] = working_objective(prior, log_bf)
        alpha_hint = alpha
    return alphas, objectives


def fit_network_informed_prior(
    centered_score: FloatArray,
    log_bf: FloatArray,
    *,
    pi_base: float,
    config: NIEBConfig,
) -> PriorFitResult:
    """Fit the network-informed prior and apply the BIC-like selection rule."""

    config.validate()
    x = np.asarray(centered_score, dtype=float)
    lbf = np.asarray(log_bf, dtype=float)
    if x.ndim != 1 or lbf.ndim != 1 or x.size != lbf.size:
        raise ValueError("centered_score and log_bf must be matched vectors")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(lbf)):
        raise ValueError("centered_score and log_bf must be finite")
    if not config.prior_min <= pi_base <= config.prior_max:
        raise ValueError(
            f"pi_base={pi_base:.8g} lies outside the configured prior bounds "
            f"[{config.prior_min}, {config.prior_max}]"
        )

    n = x.size
    target_total = float(n * pi_base)
    beta_grid = manuscript_beta_grid(config)
    coarse_alphas, coarse_objectives = _evaluate_grid(
        beta_grid, x, lbf, target_total, config
    )
    coarse_best_index = int(np.argmax(coarse_objectives))
    coarse_best_beta = float(beta_grid[coarse_best_index])

    refine_grid = _refined_grid(coarse_best_beta, config)
    refine_alphas, refine_objectives = _evaluate_grid(
        refine_grid, x, lbf, target_total, config
    )
    refine_best_index = int(np.argmax(refine_objectives))
    candidate_beta = float(refine_grid[refine_best_index])
    candidate_alpha = float(refine_alphas[refine_best_index])
    candidate_objective = float(refine_objectives[refine_best_index])

    # Use the exactly evaluated beta=0 objective from the coarse grid.
    zero_indices = np.flatnonzero(np.isclose(beta_grid, 0.0, atol=0.0, rtol=0.0))
    if zero_indices.size != 1:
        raise RuntimeError("coarse beta grid must contain beta=0 exactly once")
    zero_index = int(zero_indices[0])
    objective_beta0 = float(coarse_objectives[zero_index])
    alpha_beta0 = float(coarse_alphas[zero_index])

    penalty = 0.5 * config.bic_parameter_count * float(np.log(n))
    improvement = candidate_objective - objective_beta0
    selected = bool(candidate_beta > 0.0 and improvement > penalty)

    if selected:
        final_alpha = candidate_alpha
        final_beta = candidate_beta
        final_objective = candidate_objective
        prior = clipped_sigmoid_prior(
            final_alpha,
            final_beta,
            x,
            prior_min=config.prior_min,
            prior_max=config.prior_max,
        )
    else:
        final_alpha = alpha_beta0
        final_beta = 0.0
        final_objective = objective_beta0
        prior = np.full(n, pi_base, dtype=float)

    return PriorFitResult(
        prior=prior.astype(np.float64),
        alpha=float(final_alpha),
        beta=float(final_beta),
        beta_coarse=coarse_best_beta,
        network_selected=selected,
        objective_beta0=objective_beta0,
        objective_best=float(final_objective),
        objective_improvement=float(final_objective - objective_beta0),
        bic_penalty=penalty,
        pi_base=float(pi_base),
        calibrated_total=target_total,
        coarse_grid_size=int(beta_grid.size),
        refined_grid_size=int(refine_grid.size),
    )
