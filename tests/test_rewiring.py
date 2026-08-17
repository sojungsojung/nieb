from __future__ import annotations

import pandas as pd

from nieb.rewiring import degree_table, empirical_randomization_p_value, rewire_edge_table


def test_rewiring_preserves_degree_and_score_multiset() -> None:
    edges = pd.DataFrame(
        {
            "gene_a": ["A", "A", "B", "B", "C", "D"],
            "gene_b": ["B", "C", "C", "D", "E", "E"],
            "combined_score": [710, 720, 730, 740, 750, 760],
        }
    )
    rewired = rewire_edge_table(edges, nswap=5, max_tries=500, seed=4)
    assert degree_table(edges).equals(degree_table(rewired))
    assert sorted(edges["combined_score"]) == sorted(rewired["combined_score"])


def test_add_one_randomization_p_value() -> None:
    assert empirical_randomization_p_value(10, [1, 2, 10, 12]) == 3 / 5
