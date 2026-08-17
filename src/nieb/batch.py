"""Batch fitting across phenotypes."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from .config import NIEBConfig
from .core import NIEBResult, fit_nieb


@dataclass(slots=True)
class NIEBBatchResult:
    """Combined gene-level results and phenotype-level summaries."""

    gene_results: pd.DataFrame
    phenotype_summary: pd.DataFrame
    contributions: pd.DataFrame | None

    def write(self, output_dir: str | Path, *, prefix: str = "nieb_batch") -> None:
        path = Path(output_dir)
        path.mkdir(parents=True, exist_ok=True)
        self.gene_results.to_csv(
            path / f"{prefix}_gene_results.tsv", sep="\t", index=False
        )
        self.phenotype_summary.to_csv(
            path / f"{prefix}_phenotype_summary.tsv", sep="\t", index=False
        )
        if self.contributions is not None:
            self.contributions.to_csv(
                path / f"{prefix}_neighbor_contributions.tsv",
                sep="\t",
                index=False,
            )


def fit_nieb_batch(
    pvalues_long: pd.DataFrame,
    edges: pd.DataFrame,
    chromosomes: pd.DataFrame,
    correlations: pd.DataFrame,
    *,
    phenotype_column: str = "phenotype",
    config: NIEBConfig | None = None,
    phenotype_order: Iterable[object] | None = None,
    return_all_contributions: bool = False,
) -> NIEBBatchResult:
    """Fit NIEB independently to every phenotype in a long P-value table."""

    required = {phenotype_column, "gene", "p_value"}
    missing = required - set(pvalues_long.columns)
    if missing:
        raise ValueError(f"p-value table is missing required columns: {sorted(missing)}")
    if pvalues_long.duplicated([phenotype_column, "gene"]).any():
        raise ValueError("p-value table contains duplicate phenotype/gene rows")

    if phenotype_order is None:
        phenotypes = list(pd.unique(pvalues_long[phenotype_column]))
    else:
        phenotypes = list(phenotype_order)
        present = set(pd.unique(pvalues_long[phenotype_column]))
        absent = [value for value in phenotypes if value not in present]
        if absent:
            raise ValueError(f"phenotype_order includes absent values: {absent[:10]}")

    gene_tables: list[pd.DataFrame] = []
    summary_rows: list[dict[str, Any]] = []
    contribution_tables: list[pd.DataFrame] = []
    cfg = config or NIEBConfig()

    for phenotype in phenotypes:
        subset = pvalues_long.loc[
            pvalues_long[phenotype_column] == phenotype
        ].copy()
        # Avoid passing the grouping column twice; all other metadata are kept.
        subset = subset.drop(columns=[phenotype_column])
        result: NIEBResult = fit_nieb(
            subset,
            edges,
            chromosomes,
            correlations,
            config=cfg,
            phenotype=str(phenotype),
            return_all_contributions=return_all_contributions,
        )
        table = result.table.copy()
        if phenotype_column != "phenotype":
            table = table.rename(columns={"phenotype": phenotype_column})
        gene_tables.append(table)
        summary = dict(result.fit_summary)
        summary[phenotype_column] = phenotype
        summary.pop("phenotype", None)
        summary_rows.append(summary)
        if result.neighbor_contributions is not None:
            contrib = result.neighbor_contributions.copy()
            contrib.insert(0, phenotype_column, phenotype)
            contribution_tables.append(contrib)

    gene_results = pd.concat(gene_tables, ignore_index=True) if gene_tables else pd.DataFrame()
    phenotype_summary = pd.DataFrame(summary_rows)
    contributions = (
        pd.concat(contribution_tables, ignore_index=True)
        if contribution_tables
        else None
    )
    return NIEBBatchResult(
        gene_results=gene_results,
        phenotype_summary=phenotype_summary,
        contributions=contributions,
    )
