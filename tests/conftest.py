from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from nieb import NIEBConfig


@pytest.fixture
def small_config() -> NIEBConfig:
    return NIEBConfig(
        beta_low_stop=0.1,
        beta_low_step=0.05,
        beta_high_stop=0.2,
        beta_high_step=0.1,
        beta_refine_points=5,
    )


@pytest.fixture
def synthetic_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    genes = [f"G{i:03d}" for i in range(1, 51)]
    p = np.full(50, 0.5)
    p[0] = 1e-8
    p[1] = 1e-3
    p[2] = 8e-3
    p[3] = 0.02
    pvalues = pd.DataFrame({"gene": genes, "p_value": p})
    edge_pairs = [
        ("G001", "G002", 950),
        ("G001", "G003", 900),
        ("G002", "G003", 850),
        ("G004", "G005", 800),
        ("G006", "G007", 750),
    ]
    edges = pd.DataFrame(edge_pairs, columns=["gene_a", "gene_b", "combined_score"])
    chromosomes = pd.DataFrame(
        {"gene": genes, "chromosome": [str((i % 22) + 1) for i in range(50)]}
    )
    correlations = edges[["gene_a", "gene_b"]].copy()
    correlations["correlation"] = 0.0
    return pvalues, edges, chromosomes, correlations
