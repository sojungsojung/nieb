"""Aggregate summaries used in the manuscript real-data application."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import pandas as pd


def pooled_top_k_support(
    data: pd.DataFrame,
    *,
    k_values: Iterable[int],
    p_column: str = "p_value",
    lfdr_column: str = "lfdr",
    support_column: str = "supported",
) -> pd.DataFrame:
    """Compare support in pooled top-K P-value and NIEB-lfdr rankings."""

    required = {p_column, lfdr_column, support_column}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"data is missing columns: {sorted(missing)}")
    table = data.copy()
    table[p_column] = pd.to_numeric(table[p_column], errors="raise")
    table[lfdr_column] = pd.to_numeric(table[lfdr_column], errors="raise")
    table[support_column] = table[support_column].fillna(False).astype(bool)
    background = float(table[support_column].mean())
    p_ranked = table.sort_values(p_column, kind="stable")
    lfdr_ranked = table.sort_values(lfdr_column, kind="stable")

    rows = []
    for k in k_values:
        k = int(k)
        if k < 1 or k > len(table):
            raise ValueError(f"top-K value {k} is outside 1..{len(table)}")
        p_supported = int(p_ranked.head(k)[support_column].sum())
        n_supported = int(lfdr_ranked.head(k)[support_column].sum())
        p_fraction = p_supported / k
        n_fraction = n_supported / k
        rows.append(
            {
                "top_K": k,
                "meta_saige_supported": p_supported,
                "meta_saige_support_fraction": p_fraction,
                "meta_saige_fold_enrichment": p_fraction / background if background else np.nan,
                "nieb_supported": n_supported,
                "nieb_support_fraction": n_fraction,
                "nieb_fold_enrichment": n_fraction / background if background else np.nan,
                "nieb_minus_meta_saige_support_fraction": n_fraction - p_fraction,
            }
        )
    return pd.DataFrame(rows)


def phenotype_addition_summary(
    gene_results: pd.DataFrame,
    *,
    phenotype_column: str = "phenotype",
    support_column: str = "supported",
) -> pd.DataFrame:
    """Summarize exome-wide pairs, additions, and supported additions."""

    required = {
        phenotype_column,
        "gene",
        "bonferroni_significant",
        "nieb_addition",
        support_column,
    }
    missing = required - set(gene_results.columns)
    if missing:
        raise ValueError(f"gene_results is missing columns: {sorted(missing)}")
    data = gene_results.copy()
    data[support_column] = data[support_column].fillna(False).astype(bool)
    rows = []
    for phenotype, group in data.groupby(phenotype_column, sort=False):
        additions = group["nieb_addition"].astype(bool)
        supported_additions = additions & group[support_column]
        addition_genes = "; ".join(group.loc[additions, "gene"].astype(str))
        n_additions = int(additions.sum())
        n_supported = int(supported_additions.sum())
        rows.append(
            {
                phenotype_column: phenotype,
                "meta_saige_pairs_at_exome_wide_threshold": int(
                    group["bonferroni_significant"].sum()
                ),
                "nieb_additions": n_additions,
                "additions_with_external_support": n_supported,
                "external_support_fraction": n_supported / n_additions if n_additions else np.nan,
                "nieb_addition_genes": addition_genes,
            }
        )
    return pd.DataFrame(rows)


def recurrent_dominant_neighbors(
    gene_results: pd.DataFrame,
    *,
    phenotype_column: str = "phenotype",
    minimum_phenotypes: int = 2,
) -> pd.DataFrame:
    """List dominant contributing neighbors recurring across phenotypes."""

    additions = gene_results.loc[gene_results["nieb_addition"].astype(bool)].copy()
    additions = additions.dropna(subset=["dominant_neighbor"])
    grouped = (
        additions.groupby("dominant_neighbor", as_index=False)
        .agg(
            addition_pairs=("gene", "size"),
            unique_added_genes=("gene", "nunique"),
            unique_phenotypes=(phenotype_column, "nunique"),
            added_genes=("gene", lambda x: "; ".join(sorted(set(map(str, x))))),
            phenotypes=(
                phenotype_column,
                lambda x: "; ".join(sorted(set(map(str, x)))),
            ),
        )
        .sort_values(["unique_phenotypes", "addition_pairs"], ascending=False)
    )
    return grouped.loc[grouped["unique_phenotypes"] >= minimum_phenotypes].reset_index(drop=True)
