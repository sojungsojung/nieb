from __future__ import annotations

import numpy as np

from nieb import NIEBConfig, fit_nieb


def test_fit_nieb_smoke(synthetic_inputs, small_config: NIEBConfig) -> None:
    pvalues, edges, chromosomes, correlations = synthetic_inputs
    result = fit_nieb(
        pvalues,
        edges,
        chromosomes,
        correlations,
        config=small_config,
        phenotype="synthetic",
        return_all_contributions=True,
    )
    assert len(result.table) == len(pvalues)
    assert result.table["lfdr"].between(0, 1).all()
    assert result.table["prior_nonnull"].between(
        small_config.prior_min, small_config.prior_max
    ).all()
    assert np.isclose(
        result.table["prior_nonnull"].sum(),
        result.fit_summary["calibrated_total_prior"],
        atol=1e-7,
    )
    assert result.neighbor_contributions is not None
    assert result.fit_summary["phenotype"] == "synthetic"
