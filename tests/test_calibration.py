from __future__ import annotations

import numpy as np

from nieb.calibration import (
    fit_network_informed_prior,
    manuscript_beta_grid,
    solve_alpha,
)
from nieb.config import NIEBConfig


def test_manuscript_grid_contains_expected_segments() -> None:
    config = NIEBConfig()
    grid = manuscript_beta_grid(config)
    assert grid[0] == 0.0
    assert np.isclose(grid[1] - grid[0], 0.002)
    assert 0.998 in grid
    assert 1.0 in grid
    assert 20.0 in grid


def test_solve_alpha_satisfies_fixed_sum() -> None:
    x = np.linspace(-2, 2, 100)
    target = 5.0
    alpha = solve_alpha(
        1.0,
        x,
        target,
        prior_min=1e-5,
        prior_max=0.5,
    )
    prior = np.clip(1 / (1 + np.exp(-(alpha + x))), 1e-5, 0.5)
    assert np.isclose(prior.sum(), target, atol=1e-8)


def test_uninformative_scores_revert_to_beta_zero(small_config: NIEBConfig) -> None:
    x = np.zeros(50)
    log_bf = np.zeros(50)
    result = fit_network_informed_prior(
        x,
        log_bf,
        pi_base=0.1,
        config=small_config,
    )
    assert result.beta == 0.0
    assert not result.network_selected
    assert np.allclose(result.prior, 0.1)
