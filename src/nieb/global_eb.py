"""No-network global empirical-Bayes comparator."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .bayes import bayes_factor, local_fdr, log_bayes_factor, p_to_z
from .multiple_testing import posterior_fdr_step_up


@dataclass(slots=True)
class GlobalEBResult:
    """Result of the scalar-prior empirical-Bayes comparator."""

    table: pd.DataFrame
    prior_nonnull: float
    objective: float


def _objective_scalar(pi: float, log_bf: np.ndarray) -> float:
    terms = np.logaddexp(np.log1p(-pi), np.log(pi) + log_bf)
    return float(np.sum(terms))


def fit_global_eb(
    pvalues: pd.DataFrame,
    *,
    tau: float = 2.0,
    lfdr_threshold: float = 0.05,
    posterior_fdr_threshold: float = 0.05,
    prior_min: float = 1e-5,
    prior_max: float = 0.5,
    p_value_floor: float = 1e-300,
) -> GlobalEBResult:
    """Fit one shared non-null prior probability across all genes.

    The manuscript describes Global pi0 EB as a no-network comparison using the
    same gene-wise Bayes factors and one shared prior. The scalar prior is fit by
    maximizing the same working mixture objective used by NIEB.
    """

    if not {"gene", "p_value"}.issubset(pvalues.columns):
        raise ValueError("pvalues must contain gene and p_value columns")
    data = pvalues.copy().reset_index(drop=True)
    data["gene"] = data["gene"].astype(str).str.strip()
    if data["gene"].duplicated().any():
        raise ValueError("pvalues contain duplicate genes")
    p = pd.to_numeric(data["p_value"], errors="raise").to_numpy(float)
    if not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("p_value must be finite and lie in [0, 1]")
    if not 0 < prior_min < prior_max < 1:
        raise ValueError("invalid prior bounds")

    z = p_to_z(p, floor=p_value_floor)
    log_bf = log_bayes_factor(z, tau=tau)
    bf = bayes_factor(z, tau=tau)
    opt = minimize_scalar(
        lambda value: -_objective_scalar(float(value), log_bf),
        bounds=(prior_min, prior_max),
        method="bounded",
        options={"xatol": 1e-12},
    )
    if not opt.success:
        raise RuntimeError(f"global EB optimization failed: {opt.message}")
    pi = float(opt.x)
    lfdr = local_fdr(np.full(len(data), pi), log_bf)
    post_mask, _, _ = posterior_fdr_step_up(
        lfdr, threshold=posterior_fdr_threshold
    )

    data["z_score"] = z
    data["log_bayes_factor"] = log_bf
    data["bayes_factor"] = bf
    data["prior_nonnull"] = pi
    data["lfdr"] = lfdr
    data["prioritized_lfdr"] = lfdr < lfdr_threshold
    data["prioritized_posterior_fdr"] = post_mask
    return GlobalEBResult(
        table=data,
        prior_nonnull=pi,
        objective=_objective_scalar(pi, log_bf),
    )
