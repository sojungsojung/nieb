from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.stats import halfnorm, norm

from nieb.bayes import (
    base_prior_from_threshold,
    bayes_factor,
    local_fdr,
    log_bayes_factor,
    p_to_z,
)


def test_p_to_z_matches_definition() -> None:
    p = np.array([0.5, 0.05, 1e-6])
    assert np.allclose(p_to_z(p), norm.ppf(1 - p))


def test_closed_form_bayes_factor_matches_numerical_integration() -> None:
    tau = 2.0
    for z in [-1.0, 0.0, 1.5, 4.0]:
        marginal, _ = quad(
            lambda delta, z=z: norm.pdf(z, loc=delta, scale=1.0)
            * halfnorm.pdf(delta, scale=tau),
            0,
            np.inf,
        )
        numerical = marginal / norm.pdf(z)
        closed = float(bayes_factor([z], tau=tau)[0])
        assert np.isclose(closed, numerical, rtol=1e-9, atol=1e-12)


def test_base_prior_reproduces_local_fdr_threshold() -> None:
    pi, _, z, log_bf = base_prior_from_threshold(
        18_092, familywise_alpha=0.05, lfdr_threshold=0.05, tau=2.0
    )
    lfdr = float(local_fdr(np.array([pi]), np.array([log_bf]))[0])
    assert np.isclose(lfdr, 0.05, atol=1e-12)
    assert np.isclose(log_bayes_factor([z], tau=2.0)[0], log_bf)
