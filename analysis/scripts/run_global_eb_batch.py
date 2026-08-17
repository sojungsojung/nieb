#!/usr/bin/env python3
"""Fit the shared-prior Global pi0 EB comparator across phenotypes."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.global_eb import fit_global_eb
from nieb.io import read_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument("--tau", type=float, default=2.0)
    args = parser.parse_args()

    data = read_table(args.pvalues)
    gene_tables = []
    summaries = []
    for phenotype, group in data.groupby(args.phenotype_column, sort=False):
        fit = fit_global_eb(
            group.drop(columns=[args.phenotype_column]),
            tau=args.tau,
        )
        table = fit.table.copy()
        table.insert(0, args.phenotype_column, phenotype)
        gene_tables.append(table)
        summaries.append(
            {
                args.phenotype_column: phenotype,
                "prior_nonnull": fit.prior_nonnull,
                "objective": fit.objective,
                "prioritized_count": int(table["prioritized_lfdr"].sum()),
            }
        )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.concat(gene_tables, ignore_index=True).to_csv(
        output_dir / "global_eb_gene_results.tsv", sep="\t", index=False
    )
    pd.DataFrame(summaries).to_csv(
        output_dir / "global_eb_phenotype_summary.tsv", sep="\t", index=False
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
