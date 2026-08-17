#!/usr/bin/env python3
"""Fit NIEB across a long multi-phenotype P-value table."""

from __future__ import annotations

import argparse

from nieb.batch import fit_nieb_batch
from nieb.config import NIEBConfig
from nieb.io import read_table, read_yaml


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--correlations", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument("--all-contributions", action="store_true")
    args = parser.parse_args()

    values = read_yaml(args.config)
    values = values.get("nieb", values)
    config = NIEBConfig.from_dict(values)
    result = fit_nieb_batch(
        read_table(args.pvalues),
        read_table(args.edges),
        read_table(args.chromosomes),
        read_table(args.correlations),
        phenotype_column=args.phenotype_column,
        config=config,
        return_all_contributions=args.all_contributions,
    )
    result.write(args.output_dir)
    print(f"fit {len(result.phenotype_summary):,} phenotypes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
