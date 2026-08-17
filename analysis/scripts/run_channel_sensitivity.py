#!/usr/bin/env python3
"""Repeat NIEB with combined, physical, experimental, or co-expression edges."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.batch import fit_nieb_batch
from nieb.config import NIEBConfig
from nieb.correlations import estimate_edge_correlations, pvalue_long_to_z_wide
from nieb.io import read_table, read_yaml


def parse_channel(value: str) -> tuple[str, str]:
    if "=" not in value:
        raise argparse.ArgumentTypeError("--channel must be NAME=PATH")
    name, path = value.split("=", 1)
    return name.strip(), path.strip()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True)
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--null-pvalues", required=True, help="long null-replicate P values")
    parser.add_argument("--null-unit-column", default="replicate")
    parser.add_argument("--channel", action="append", type=parse_channel, required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    args = parser.parse_args()

    values = read_yaml(args.config)
    config = NIEBConfig.from_dict(values.get("nieb", values))
    pvalues = read_table(args.pvalues)
    chromosomes = read_table(args.chromosomes)
    z_null = pvalue_long_to_z_wide(
        read_table(args.null_pvalues),
        unit_column=args.null_unit_column,
        p_value_floor=config.p_value_floor,
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    summaries: list[pd.DataFrame] = []
    for name, path in args.channel:
        edges = read_table(path)
        correlations = estimate_edge_correlations(
            z_null,
            edges,
            score_threshold=config.string_score_threshold,
            score_scale=config.string_score_scale,
        )
        fit = fit_nieb_batch(
            pvalues,
            edges,
            chromosomes,
            correlations,
            phenotype_column=args.phenotype_column,
            config=config,
        )
        channel_dir = output_dir / name
        fit.write(channel_dir, prefix=f"nieb_{name}")
        summary = fit.phenotype_summary.copy()
        summary.insert(0, "channel", name)
        summaries.append(summary)
    pd.concat(summaries, ignore_index=True).to_csv(
        output_dir / "channel_phenotype_summary.tsv", sep="\t", index=False
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
