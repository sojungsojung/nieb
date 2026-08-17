"""Degree-preserving network randomization."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import networkx as nx
import numpy as np
import pandas as pd

from .network import canonical_pair, prepare_edges


@dataclass(slots=True)
class RewiringSummary:
    """Summary of a set of network randomizations."""

    observed_count: int
    randomized_counts: list[int]
    empirical_p_value: float


def rewire_edge_table(
    edges: pd.DataFrame,
    *,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
    nswap: int | None = None,
    max_tries: int | None = None,
    seed: int | None = None,
) -> pd.DataFrame:
    """Degree-preserving double-edge-swap randomization.

    Every node retains its degree. The multiset of edge confidence scores is
    then randomly permuted over the rewired edge set, matching the manuscript's
    randomization design. The primary analysis requested five accepted swaps per
    retained edge with a try budget of twenty attempts per requested swap, which
    are the defaults here.
    """

    prepared = prepare_edges(
        edges,
        score_threshold=score_threshold,
        score_scale=score_scale,
    )
    graph = nx.Graph()
    graph.add_edges_from(
        prepared[["gene_a", "gene_b"]].itertuples(index=False, name=None)
    )
    edge_count = graph.number_of_edges()
    if edge_count < 2:
        raise ValueError("at least two edges are required for rewiring")
    swaps = int(5 * edge_count if nswap is None else nswap)
    tries = int(max(20 * swaps, swaps + 1) if max_tries is None else max_tries)
    if swaps < 1:
        raise ValueError("nswap must be positive")
    if tries <= swaps:
        raise ValueError("max_tries must exceed nswap")

    rng = np.random.default_rng(seed)
    # NetworkX accepts Python's random-state representations; an integer drawn
    # from NumPy keeps each call deterministic from the requested seed.
    nx_seed = int(rng.integers(0, np.iinfo(np.int32).max))
    nx.double_edge_swap(graph, nswap=swaps, max_tries=tries, seed=nx_seed)

    rewired_pairs = sorted(canonical_pair(a, b) for a, b in graph.edges())
    scores = prepared["combined_score"].to_numpy(float).copy()
    rng.shuffle(scores)
    out = pd.DataFrame(
        {
            "gene_a": [pair[0] for pair in rewired_pairs],
            "gene_b": [pair[1] for pair in rewired_pairs],
            "combined_score": scores,
        }
    )
    out["A_ij"] = out["combined_score"] / float(score_scale)
    return out


def degree_table(edges: pd.DataFrame) -> pd.Series:
    """Return sorted undirected node degrees for an edge table."""

    graph = nx.Graph()
    graph.add_edges_from(edges[["gene_a", "gene_b"]].itertuples(index=False, name=None))
    return pd.Series(dict(graph.degree()), dtype=int).sort_index()


def empirical_randomization_p_value(observed: int, randomized: Iterable[int]) -> float:
    """Add-one empirical P value ``(b+1)/(B+1)``."""

    values = np.asarray(list(randomized), dtype=int)
    if values.size == 0:
        raise ValueError("at least one randomization is required")
    b = int(np.sum(values >= int(observed)))
    return float((b + 1) / (values.size + 1))
