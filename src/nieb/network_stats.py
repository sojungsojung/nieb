"""Descriptive network-topology summaries used in the manuscript."""

from __future__ import annotations

from dataclasses import dataclass

import networkx as nx
import numpy as np
import pandas as pd

from .network import prepare_edges


@dataclass(slots=True)
class NetworkTopologySummary:
    """Gene-level topology table and sampled shortest paths."""

    gene_table: pd.DataFrame
    shortest_paths: pd.DataFrame
    summary: dict[str, float | int]


def summarize_network_topology(
    genes: list[str],
    edges: pd.DataFrame,
    *,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
    n_shortest_path_pairs: int = 100_000,
    seed: int = 1,
) -> NetworkTopologySummary:
    """Calculate degree, clustering, and sampled shortest-path distributions."""

    prepared = prepare_edges(
        edges,
        genes=genes,
        score_threshold=score_threshold,
        score_scale=score_scale,
    )
    graph = nx.Graph()
    graph.add_nodes_from(genes)
    graph.add_edges_from(
        prepared[["gene_a", "gene_b"]].itertuples(index=False, name=None)
    )
    degree = dict(graph.degree())
    clustering = nx.clustering(graph)
    gene_table = pd.DataFrame(
        {
            "gene": genes,
            "degree": [degree[g] for g in genes],
            "local_clustering_coefficient": [clustering[g] for g in genes],
        }
    )
    gene_table["isolated"] = gene_table["degree"] == 0

    components = sorted(nx.connected_components(graph), key=len, reverse=True)
    largest = graph.subgraph(components[0]).copy() if components else nx.Graph()
    nodes = np.asarray(list(largest.nodes()), dtype=object)
    rng = np.random.default_rng(seed)
    path_rows: list[dict[str, object]] = []
    if nodes.size >= 2 and n_shortest_path_pairs > 0:
        # Cache single-source lengths only for sampled source nodes.
        source_cache: dict[str, dict[str, int]] = {}
        attempts = 0
        while len(path_rows) < n_shortest_path_pairs and attempts < n_shortest_path_pairs * 3:
            attempts += 1
            source, target = rng.choice(nodes, size=2, replace=False)
            source = str(source)
            target = str(target)
            if source not in source_cache:
                source_cache[source] = dict(nx.single_source_shortest_path_length(largest, source))
            distance = source_cache[source].get(target)
            if distance is not None:
                path_rows.append(
                    {"gene_a": source, "gene_b": target, "shortest_path_length": distance}
                )
    shortest_paths = pd.DataFrame(path_rows)

    nonisolated = gene_table.loc[~gene_table["isolated"]]
    summary: dict[str, float | int] = {
        "n_genes": len(genes),
        "n_edges": prepared.shape[0],
        "n_isolated": int(gene_table["isolated"].sum()),
        "isolated_fraction": float(gene_table["isolated"].mean()),
        "median_degree": float(gene_table["degree"].median()),
        "mean_nonisolated_clustering": float(
            nonisolated["local_clustering_coefficient"].mean()
        ) if not nonisolated.empty else float("nan"),
        "largest_component_size": int(largest.number_of_nodes()),
        "sampled_mean_shortest_path": float(
            shortest_paths["shortest_path_length"].mean()
        ) if not shortest_paths.empty else float("nan"),
    }
    return NetworkTopologySummary(
        gene_table=gene_table,
        shortest_paths=shortest_paths,
        summary=summary,
    )
