"""Phenotype-label permutation for external-support enrichment."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass(slots=True)
class PhenotypePermutationResult:
    """Observed and permuted external-support fractions."""

    observed_fraction: float
    permuted_fractions: np.ndarray
    permuted_mean: float
    fold_enrichment: float
    empirical_p_value: float


def phenotype_label_permutation(
    additions: pd.DataFrame,
    support_lookup: pd.DataFrame,
    *,
    gene_column: str = "gene",
    phenotype_column: str = "phenotype",
    support_column: str = "supported",
    n_permutations: int = 10_000,
    seed: int | None = None,
) -> PhenotypePermutationResult:
    """Permute phenotype labels while holding gene entries fixed.

    Because the phenotype labels are shuffled across the existing rows, the
    phenotype-count multiset and each gene's multiplicity are preserved.
    ``support_lookup`` must contain a binary support value for every gene--
    phenotype combination that can arise under the permutations.
    """

    required_add = {gene_column, phenotype_column}
    required_lookup = {gene_column, phenotype_column, support_column}
    if not required_add.issubset(additions.columns):
        raise ValueError("additions table lacks required gene/phenotype columns")
    if not required_lookup.issubset(support_lookup.columns):
        raise ValueError("support_lookup lacks required columns")
    if n_permutations < 1:
        raise ValueError("n_permutations must be positive")

    add = additions.loc[:, [gene_column, phenotype_column]].copy()
    lookup = support_lookup.loc[:, list(required_lookup)].copy()
    if lookup.duplicated([gene_column, phenotype_column]).any():
        raise ValueError("support_lookup contains duplicate gene/phenotype pairs")
    lookup[support_column] = lookup[support_column].astype(bool)
    support_map = {
        (str(g), str(p)): bool(s)
        for g, p, s in lookup[[gene_column, phenotype_column, support_column]].itertuples(
            index=False, name=None
        )
    }

    genes = add[gene_column].astype(str).to_numpy()
    phenotypes = add[phenotype_column].astype(str).to_numpy()

    def fraction(labels: np.ndarray) -> float:
        values: list[bool] = []
        missing: list[tuple[str, str]] = []
        for gene, phenotype in zip(genes, labels, strict=True):
            key = (str(gene), str(phenotype))
            if key not in support_map:
                missing.append(key)
            else:
                values.append(support_map[key])
        if missing:
            preview = ", ".join(f"{g}--{p}" for g, p in missing[:10])
            raise ValueError(
                f"support_lookup is missing {len(missing)} required combinations; {preview}"
            )
        return float(np.mean(values))

    observed = fraction(phenotypes)
    rng = np.random.default_rng(seed)
    permuted = np.empty(n_permutations, dtype=float)
    for index in range(n_permutations):
        permuted[index] = fraction(rng.permutation(phenotypes))
    mean = float(np.mean(permuted))
    fold = float(observed / mean) if mean > 0 else float("inf")
    b = int(np.sum(permuted >= observed))
    p_value = float((b + 1) / (n_permutations + 1))
    return PhenotypePermutationResult(
        observed_fraction=observed,
        permuted_fractions=permuted,
        permuted_mean=mean,
        fold_enrichment=fold,
        empirical_p_value=p_value,
    )
