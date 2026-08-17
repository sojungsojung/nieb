from __future__ import annotations

import pandas as pd

from nieb.summaries import phenotype_addition_summary, pooled_top_k_support


def test_pooled_top_k_support() -> None:
    data = pd.DataFrame(
        {
            "p_value": [0.001, 0.002, 0.1, 0.2],
            "lfdr": [0.2, 0.01, 0.02, 0.3],
            "supported": [False, True, True, False],
        }
    )
    result = pooled_top_k_support(data, k_values=[2])
    assert result.loc[0, "meta_saige_supported"] == 1
    assert result.loc[0, "nieb_supported"] == 2


def test_phenotype_addition_summary() -> None:
    data = pd.DataFrame(
        {
            "phenotype": ["P", "P"],
            "gene": ["A", "B"],
            "bonferroni_significant": [True, False],
            "nieb_addition": [False, True],
            "supported": [False, True],
        }
    )
    result = phenotype_addition_summary(data)
    assert result.loc[0, "nieb_additions"] == 1
    assert result.loc[0, "additions_with_external_support"] == 1
