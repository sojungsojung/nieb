from __future__ import annotations

import numpy as np

from nieb.multiple_testing import benjamini_hochberg, posterior_fdr_step_up


def test_bh() -> None:
    reject, adjusted = benjamini_hochberg([0.001, 0.01, 0.2, 0.8], alpha=0.05)
    assert reject.tolist() == [True, True, False, False]
    assert np.all((adjusted >= 0) & (adjusted <= 1))


def test_posterior_fdr_step_up() -> None:
    selected, k, mean = posterior_fdr_step_up([0.01, 0.03, 0.07, 0.5], 0.05)
    assert k == 3
    assert selected.tolist() == [True, True, True, False]
    assert np.isclose(mean, (0.01 + 0.03 + 0.07) / 3)
