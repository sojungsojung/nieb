"""Edge-correlation estimation utilities."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .bayes import p_to_z
from .network import prepare_edges


def pvalue_long_to_z_wide(
    pvalues: pd.DataFrame,
    *,
    unit_column: str = "replicate",
    gene_column: str = "gene",
    p_column: str = "p_value",
    p_value_floor: float = 1e-300,
) -> pd.DataFrame:
    """Convert a long P-value table to a unit-by-gene normal-score matrix."""

    required = {unit_column, gene_column, p_column}
    missing = required - set(pvalues.columns)
    if missing:
        raise ValueError(f"missing columns: {sorted(missing)}")
    data = pvalues.loc[:, [unit_column, gene_column, p_column]].copy()
    data[gene_column] = data[gene_column].astype(str).str.strip()
    data[p_column] = pd.to_numeric(data[p_column], errors="raise")
    if data.duplicated([unit_column, gene_column]).any():
        raise ValueError("duplicate unit/gene P values")
    data["z_score"] = p_to_z(data[p_column].to_numpy(float), floor=p_value_floor)
    wide = data.pivot(index=unit_column, columns=gene_column, values="z_score")
    return wide.sort_index(axis=0).sort_index(axis=1)


def estimate_edge_correlations(
    z_wide: pd.DataFrame,
    edges: pd.DataFrame,
    *,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
    min_complete_units: int = 10,
) -> pd.DataFrame:
    """Estimate Pearson correlation for every retained edge.

    Rows of ``z_wide`` are null replicates and columns are genes. Pairwise
    complete observations are used. Edges with fewer than ``min_complete_units``
    complete pairs, and edges whose correlation is not finite, are assigned zero,
    which leaves the edge weight at its STRING value. The primary analysis used
    80 null replicates, 79 in each leave-one-out fit, and required at least 10
    complete pairs.

    The same null replicates are used for the degree-preserving randomization
    analysis. Correlations there are re-estimated on the rewired pairs from these
    replicate profiles, not from the real-data phenotypes.
    """

    if min_complete_units < 3:
        raise ValueError("min_complete_units must be at least 3")
    if z_wide.index.duplicated().any() or z_wide.columns.duplicated().any():
        raise ValueError("z_wide row and column labels must be unique")
    matrix = z_wide.apply(pd.to_numeric, errors="raise")
    edge_table = prepare_edges(
        edges,
        genes=matrix.columns.astype(str),
        score_threshold=score_threshold,
        score_scale=score_scale,
    )

    rows: list[dict[str, object]] = []
    for gene_a, gene_b in edge_table[["gene_a", "gene_b"]].itertuples(
        index=False, name=None
    ):
        a = matrix[gene_a].to_numpy(float)
        b = matrix[gene_b].to_numpy(float)
        keep = np.isfinite(a) & np.isfinite(b)
        count = int(np.sum(keep))
        if count < min_complete_units:
            corr = 0.0
        else:
            a_kept = a[keep]
            b_kept = b[keep]
            if np.std(a_kept, ddof=1) == 0 or np.std(b_kept, ddof=1) == 0:
                corr = 0.0
            else:
                corr = float(np.corrcoef(a_kept, b_kept)[0, 1])
                if not np.isfinite(corr):
                    corr = 0.0
        rows.append(
            {
                "gene_a": gene_a,
                "gene_b": gene_b,
                "correlation": corr,
                "n_complete_units": count,
            }
        )
    return pd.DataFrame(rows)


def leave_one_out_edge_correlations(
    z_wide: pd.DataFrame,
    edges: pd.DataFrame,
    *,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
    min_complete_units: int = 10,
) -> dict[object, pd.DataFrame]:
    """Estimate edge correlations after omitting each row in turn."""

    results: dict[object, pd.DataFrame] = {}
    for unit in z_wide.index:
        results[unit] = estimate_edge_correlations(
            z_wide.drop(index=unit),
            edges,
            score_threshold=score_threshold,
            score_scale=score_scale,
            min_complete_units=min_complete_units,
        )
    return results
