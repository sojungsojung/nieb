#!/usr/bin/env python3
"""Run phenotype-label permutation of NIEB additions."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.io import read_table
from nieb.permutation import phenotype_label_permutation


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--additions", required=True)
    parser.add_argument("--support-lookup", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--gene-column", default="gene")
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument("--support-column", default="supported")
    parser.add_argument("--permutations", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=20260816)
    args = parser.parse_args()

    result = phenotype_label_permutation(
        read_table(args.additions),
        read_table(args.support_lookup),
        gene_column=args.gene_column,
        phenotype_column=args.phenotype_column,
        support_column=args.support_column,
        n_permutations=args.permutations,
        seed=args.seed,
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "permutation": range(1, args.permutations + 1),
            "support_fraction": result.permuted_fractions,
        }
    ).to_csv(output_dir / "permuted_support_fractions.tsv", sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "observed_support_fraction": result.observed_fraction,
                "permuted_mean_support_fraction": result.permuted_mean,
                "fold_enrichment": result.fold_enrichment,
                "add_one_empirical_p": result.empirical_p_value,
            }
        ]
    ).to_csv(output_dir / "phenotype_permutation_summary.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
