#!/usr/bin/env python3
"""Apply the six prespecified external-support criteria."""

from __future__ import annotations

import argparse
from pathlib import Path

from nieb.external_support import summarize_external_support
from nieb.io import read_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--evidence", required=True, help="harmonized long evidence table")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--gene-column", default="gene")
    parser.add_argument("--phenotype-column", default="phenotype")
    args = parser.parse_args()

    result = summarize_external_support(
        read_table(args.evidence),
        gene_column=args.gene_column,
        phenotype_column=args.phenotype_column,
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result.evaluated_evidence.to_csv(
        output_dir / "evaluated_external_evidence.tsv", sep="\t", index=False
    )
    result.pair_summary.to_csv(
        output_dir / "pair_external_support.tsv", sep="\t", index=False
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
