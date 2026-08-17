"""STRING-network preparation and softmax-weighted neighborhood scores."""

from __future__ import annotations

import contextlib
from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np
import pandas as pd
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]


_REQUIRED_EDGE_COLUMNS = {"gene_a", "gene_b", "combined_score"}
_REQUIRED_CORR_COLUMNS = {"gene_a", "gene_b", "correlation"}
_REQUIRED_CHR_COLUMNS = {"gene", "chromosome"}


def _clean_gene(value: object) -> str:
    text = str(value).strip()
    if not text or text.lower() == "nan":
        raise ValueError("gene identifiers must be non-empty")
    return text


def normalize_chromosome(value: object) -> str:
    """Normalize common chromosome labels without changing nonstandard contigs."""

    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    if text.endswith(".0"):
        with contextlib.suppress(ValueError):
            text = str(int(float(text)))
    return text.upper()


def canonical_pair(gene_a: str, gene_b: str) -> tuple[str, str]:
    """Return a deterministic undirected gene-pair key."""

    return (gene_a, gene_b) if gene_a <= gene_b else (gene_b, gene_a)


def prepare_edges(
    edges: pd.DataFrame,
    *,
    genes: Iterable[str] | None = None,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
) -> pd.DataFrame:
    """Validate, filter, deduplicate, and rescale an undirected STRING edge list.

    Duplicate gene pairs are collapsed by retaining the largest combined score.
    Self-links and pairs outside ``genes`` are removed.
    """

    missing = _REQUIRED_EDGE_COLUMNS - set(edges.columns)
    if missing:
        raise ValueError(f"edge table is missing required columns: {sorted(missing)}")
    if score_scale <= 0:
        raise ValueError("score_scale must be positive")

    out = edges.loc[:, ["gene_a", "gene_b", "combined_score"]].copy()
    out["gene_a"] = out["gene_a"].map(_clean_gene)
    out["gene_b"] = out["gene_b"].map(_clean_gene)
    out["combined_score"] = pd.to_numeric(out["combined_score"], errors="raise")
    if not np.all(np.isfinite(out["combined_score"].to_numpy(float))):
        raise ValueError("combined_score contains non-finite values")

    out = out.loc[out["gene_a"] != out["gene_b"]].copy()
    out = out.loc[out["combined_score"] >= score_threshold].copy()
    if genes is not None:
        gene_set = {str(g).strip() for g in genes}
        out = out.loc[out["gene_a"].isin(gene_set) & out["gene_b"].isin(gene_set)].copy()

    pairs = [canonical_pair(a, b) for a, b in zip(out["gene_a"], out["gene_b"], strict=True)]
    out["gene_a"] = [p[0] for p in pairs]
    out["gene_b"] = [p[1] for p in pairs]
    out = (
        out.groupby(["gene_a", "gene_b"], as_index=False, sort=True)["combined_score"]
        .max()
        .sort_values(["gene_a", "gene_b"], kind="stable")
        .reset_index(drop=True)
    )
    out["A_ij"] = out["combined_score"] / float(score_scale)
    return out


def prepare_correlations(correlations: pd.DataFrame) -> pd.DataFrame:
    """Validate and canonicalize an undirected edge-correlation table."""

    missing = _REQUIRED_CORR_COLUMNS - set(correlations.columns)
    if missing:
        raise ValueError(
            f"correlation table is missing required columns: {sorted(missing)}"
        )
    out = correlations.loc[:, ["gene_a", "gene_b", "correlation"]].copy()
    out["gene_a"] = out["gene_a"].map(_clean_gene)
    out["gene_b"] = out["gene_b"].map(_clean_gene)
    out["correlation"] = pd.to_numeric(out["correlation"], errors="raise")
    if not np.all(np.isfinite(out["correlation"].to_numpy(float))):
        raise ValueError("correlation contains non-finite values")
    out["correlation"] = out["correlation"].clip(-1.0, 1.0)
    pairs = [canonical_pair(a, b) for a, b in zip(out["gene_a"], out["gene_b"], strict=True)]
    out["gene_a"] = [p[0] for p in pairs]
    out["gene_b"] = [p[1] for p in pairs]
    # Duplicate correlations should agree. Averaging makes harmless rounding
    # duplicates deterministic while preserving the source value otherwise.
    return (
        out.groupby(["gene_a", "gene_b"], as_index=False, sort=True)["correlation"]
        .mean()
        .sort_values(["gene_a", "gene_b"], kind="stable")
        .reset_index(drop=True)
    )


def prepare_chromosomes(chromosomes: pd.DataFrame) -> dict[str, str]:
    """Validate a gene-to-chromosome table and return a mapping."""

    missing = _REQUIRED_CHR_COLUMNS - set(chromosomes.columns)
    if missing:
        raise ValueError(
            f"chromosome table is missing required columns: {sorted(missing)}"
        )
    out = chromosomes.loc[:, ["gene", "chromosome"]].copy()
    out["gene"] = out["gene"].map(_clean_gene)
    out["chromosome"] = out["chromosome"].map(normalize_chromosome)
    duplicated = out.loc[out["gene"].duplicated(keep=False)].copy()
    if not duplicated.empty:
        inconsistent = (
            duplicated.groupby("gene")["chromosome"].nunique().loc[lambda x: x > 1]
        )
        if not inconsistent.empty:
            raise ValueError(
                "genes map to multiple chromosomes: "
                + ", ".join(inconsistent.index.astype(str).tolist()[:10])
            )
        out = out.drop_duplicates("gene", keep="first")
    return dict(zip(out["gene"], out["chromosome"], strict=True))


@dataclass(slots=True)
class NetworkScoreResult:
    """Outputs of the softmax-weighted neighborhood-score calculation."""

    scores: FloatArray
    degree: NDArray[np.int64]
    dominant_neighbor: list[str | None]
    dominant_contribution: FloatArray
    contributions: pd.DataFrame | None
    prepared_edges: pd.DataFrame
    missing_correlation_count: int
    missing_chromosome_count: int


def compute_network_scores(
    genes: Iterable[str],
    log_bf: NDArray[np.float64],
    edges: pd.DataFrame,
    chromosomes: pd.DataFrame,
    correlations: pd.DataFrame,
    *,
    score_threshold: float = 700.0,
    score_scale: float = 1000.0,
    same_chromosome_baseline: bool = True,
    strict_correlations: bool = True,
    missing_correlation_value: float = 0.0,
    strict_chromosomes: bool = True,
    return_all_contributions: bool = False,
) -> NetworkScoreResult:
    r"""Compute the softmax-weighted one-hop network score.

    For each directed target--neighbor pair, the implementation calculates

    ``w_ij = A_ij * (1 - max(r_ij, 0))``

    and

    ``tilde_b_ij = mu0 + w_ij * (b_j - mu0)``

    for trans-chromosomal pairs. Same-chromosome pairs are set to ``mu0`` but
    remain in the softmax denominator. The per-neighbor contribution reported
    here is ``a_ij * (tilde_b_ij - mu0)``; these contributions sum exactly to
    ``s_i``.
    """

    gene_list = [_clean_gene(g) for g in genes]
    if len(set(gene_list)) != len(gene_list):
        raise ValueError("genes must be unique")
    b = np.asarray(log_bf, dtype=float)
    if b.ndim != 1 or b.size != len(gene_list):
        raise ValueError("log_bf must be one-dimensional and match genes")
    if not np.all(np.isfinite(b)):
        raise ValueError("log_bf contains non-finite values")

    gene_to_idx = {g: i for i, g in enumerate(gene_list)}
    chr_map = prepare_chromosomes(chromosomes)
    missing_chr_genes = [g for g in gene_list if g not in chr_map]
    if missing_chr_genes and strict_chromosomes:
        preview = ", ".join(missing_chr_genes[:10])
        raise ValueError(
            f"chromosome map is missing {len(missing_chr_genes)} genes; examples: {preview}"
        )

    edge_table = prepare_edges(
        edges,
        genes=gene_list,
        score_threshold=score_threshold,
        score_scale=score_scale,
    )
    corr_table = prepare_correlations(correlations)
    merged = edge_table.merge(
        corr_table,
        on=["gene_a", "gene_b"],
        how="left",
        validate="one_to_one",
    )
    missing_corr = int(merged["correlation"].isna().sum())
    if missing_corr and strict_correlations:
        examples = merged.loc[
            merged["correlation"].isna(), ["gene_a", "gene_b"]
        ].head(10)
        pairs = ", ".join(
            f"{a}--{b}" for a, b in examples.itertuples(index=False, name=None)
        )
        raise ValueError(
            f"correlation table is missing {missing_corr} retained edges; examples: {pairs}"
        )
    merged["correlation"] = merged["correlation"].fillna(
        float(missing_correlation_value)
    )
    merged["w_ij"] = merged["A_ij"] * (
        1.0 - np.maximum(merged["correlation"].to_numpy(float), 0.0)
    )

    # Expand every undirected edge into two directed target <- neighbor rows.
    left = pd.DataFrame(
        {
            "target": merged["gene_a"],
            "neighbor": merged["gene_b"],
            "combined_score": merged["combined_score"],
            "A_ij": merged["A_ij"],
            "correlation": merged["correlation"],
            "w_ij": merged["w_ij"],
        }
    )
    right = pd.DataFrame(
        {
            "target": merged["gene_b"],
            "neighbor": merged["gene_a"],
            "combined_score": merged["combined_score"],
            "A_ij": merged["A_ij"],
            "correlation": merged["correlation"],
            "w_ij": merged["w_ij"],
        }
    )
    directed = pd.concat([left, right], ignore_index=True)
    directed["target_index"] = directed["target"].map(gene_to_idx).astype(int)
    directed["neighbor_index"] = directed["neighbor"].map(gene_to_idx).astype(int)

    mu0 = float(np.mean(b))
    neighbor_b = b[directed["neighbor_index"].to_numpy(int)]
    trans_chr = np.ones(len(directed), dtype=bool)
    if same_chromosome_baseline:
        target_chr = directed["target"].map(chr_map)
        neighbor_chr = directed["neighbor"].map(chr_map)
        known = target_chr.notna() & neighbor_chr.notna()
        trans_chr = (~known | (target_chr != neighbor_chr)).to_numpy(bool)

    tilde = mu0 + directed["w_ij"].to_numpy(float) * (neighbor_b - mu0)
    if same_chromosome_baseline:
        tilde = np.where(trans_chr, tilde, mu0)
    directed["same_chromosome"] = ~trans_chr
    directed["tilde_log_bf"] = tilde

    scores = np.zeros(len(gene_list), dtype=float)
    degree = np.zeros(len(gene_list), dtype=np.int64)
    dominant_neighbor: list[str | None] = [None] * len(gene_list)
    dominant_contribution = np.zeros(len(gene_list), dtype=float)

    # Sorting makes group traversal deterministic and efficient.
    directed = directed.sort_values(
        ["target_index", "neighbor"], kind="stable"
    ).reset_index(drop=True)
    directed["softmax_weight"] = 0.0
    directed["score_contribution"] = 0.0

    grouped_indices = directed.groupby("target_index", sort=True).indices
    for target_index, row_indices in grouped_indices.items():
        idx = np.asarray(row_indices, dtype=int)
        values = directed.loc[idx, "tilde_log_bf"].to_numpy(float)
        shifted = values - np.max(values)
        weights = np.exp(shifted)
        weights /= np.sum(weights)
        contributions = weights * (values - mu0)

        scores[int(target_index)] = float(np.sum(contributions))
        degree[int(target_index)] = int(len(idx))
        best_local = int(np.argmax(contributions))
        best_row = int(idx[best_local])
        dominant_neighbor[int(target_index)] = str(
            directed.at[best_row, "neighbor"]
        )
        dominant_contribution[int(target_index)] = float(
            contributions[best_local]
        )
        directed.loc[idx, "softmax_weight"] = weights
        directed.loc[idx, "score_contribution"] = contributions

    contribution_table: pd.DataFrame | None
    if return_all_contributions:
        contribution_table = directed.loc[
            :,
            [
                "target",
                "neighbor",
                "combined_score",
                "A_ij",
                "correlation",
                "w_ij",
                "same_chromosome",
                "tilde_log_bf",
                "softmax_weight",
                "score_contribution",
            ],
        ].copy()
    else:
        contribution_table = None

    return NetworkScoreResult(
        scores=scores.astype(np.float64),
        degree=degree,
        dominant_neighbor=dominant_neighbor,
        dominant_contribution=dominant_contribution.astype(np.float64),
        contributions=contribution_table,
        prepared_edges=merged,
        missing_correlation_count=missing_corr,
        missing_chromosome_count=len(missing_chr_genes),
    )
