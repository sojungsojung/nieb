#!/usr/bin/env python3
"""Create phenotype, top-K, and recurrent-neighbor summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

from nieb.io import read_table
from nieb.summaries import (
    phenotype_addition_summary,
    pooled_top_k_support,
    recurrent_dominant_neighbors,
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene-results", required=True)
    parser.add_argument("--support", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument(
        "--top-k",
        default="50,100,200,300,500,1000,231,277",
        help="comma-separated pooled K values",
    )
    args = parser.parse_args()

    results = read_table(args.gene_results)
    support = read_table(args.support)[
        [args.phenotype_column, "gene", "supported"]
    ]
    results = results.merge(
        support,
        on=[args.phenotype_column, "gene"],
        how="left",
        validate="one_to_one",
    )
    results["supported"] = results["supported"].fillna(False)
    k_values = [int(value) for value in args.top_k.split(",") if value.strip()]

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    phenotype_addition_summary(
        results, phenotype_column=args.phenotype_column
    ).to_csv(output_dir / "phenotype_addition_summary.tsv", sep="\t", index=False)
    pooled_top_k_support(results, k_values=k_values).to_csv(
        output_dir / "pooled_topk_support.tsv", sep="\t", index=False
    )
    recurrent_dominant_neighbors(
        results, phenotype_column=args.phenotype_column
    ).to_csv(output_dir / "recurrent_neighbors.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
