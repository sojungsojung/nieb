#!/usr/bin/env python3
"""Estimate retained-edge correlations from null replicates or phenotypes."""

from __future__ import annotations

import argparse
from pathlib import Path

from nieb.config import NIEBConfig
from nieb.correlations import estimate_edge_correlations, pvalue_long_to_z_wide
from nieb.io import read_table, read_yaml


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--unit-column", default="replicate")
    parser.add_argument("--gene-column", default="gene")
    parser.add_argument("--p-column", default="p_value")
    parser.add_argument("--config")
    parser.add_argument("--min-complete-units", type=int, default=3)
    args = parser.parse_args()

    values = read_yaml(args.config) if args.config else {}
    if "nieb" in values:
        values = values["nieb"]
    config = NIEBConfig.from_dict(values) if values else NIEBConfig()
    wide = pvalue_long_to_z_wide(
        read_table(args.pvalues),
        unit_column=args.unit_column,
        gene_column=args.gene_column,
        p_column=args.p_column,
        p_value_floor=config.p_value_floor,
    )
    correlations = estimate_edge_correlations(
        wide,
        read_table(args.edges),
        score_threshold=config.string_score_threshold,
        score_scale=config.string_score_scale,
        min_complete_units=args.min_complete_units,
    )
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    correlations.to_csv(destination, sep="\t", index=False)
    print(f"wrote {len(correlations):,} correlations to {destination}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
