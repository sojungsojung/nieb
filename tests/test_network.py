from __future__ import annotations

import numpy as np
import pandas as pd

from nieb.network import compute_network_scores


def test_same_chromosome_neighbor_is_baseline_but_kept_in_degree() -> None:
    genes = ["A", "B"]
    log_bf = np.array([0.0, 10.0])
    edges = pd.DataFrame({"gene_a": ["A"], "gene_b": ["B"], "combined_score": [900]})
    chromosomes = pd.DataFrame({"gene": genes, "chromosome": ["1", "1"]})
    correlations = pd.DataFrame(
        {"gene_a": ["A"], "gene_b": ["B"], "correlation": [0.0]}
    )
    result = compute_network_scores(
        genes,
        log_bf,
        edges,
        chromosomes,
        correlations,
        return_all_contributions=True,
    )
    assert np.allclose(result.scores, 0.0)
    assert np.array_equal(result.degree, [1, 1])
    assert result.contributions is not None
    assert result.contributions["same_chromosome"].all()


def test_positive_null_correlation_attenuates_edge_weight() -> None:
    genes = ["A", "B"]
    log_bf = np.array([0.0, 10.0])
    edges = pd.DataFrame({"gene_a": ["A"], "gene_b": ["B"], "combined_score": [1000]})
    chromosomes = pd.DataFrame({"gene": genes, "chromosome": ["1", "2"]})
    corr0 = pd.DataFrame({"gene_a": ["A"], "gene_b": ["B"], "correlation": [0.0]})
    corr8 = pd.DataFrame({"gene_a": ["A"], "gene_b": ["B"], "correlation": [0.8]})
    score0 = compute_network_scores(genes, log_bf, edges, chromosomes, corr0).scores[0]
    score8 = compute_network_scores(genes, log_bf, edges, chromosomes, corr8).scores[0]
    assert score8 < score0
