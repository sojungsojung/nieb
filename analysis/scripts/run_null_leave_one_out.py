#!/usr/bin/env python3
"""Run the manuscript leave-one-out null-replicate analysis."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.config import NIEBConfig
from nieb.core import fit_nieb
from nieb.correlations import estimate_edge_correlations, pvalue_long_to_z_wide
from nieb.io import read_table, read_yaml


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True, help="long table of null replicates")
    parser.add_argument("--edges", required=True)
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--replicate-column", default="replicate")
    args = parser.parse_args()

    values = read_yaml(args.config)
    config = NIEBConfig.from_dict(values.get("nieb", values))
    pvalues = read_table(args.pvalues)
    edges = read_table(args.edges)
    chromosomes = read_table(args.chromosomes)
    z_wide = pvalue_long_to_z_wide(
        pvalues,
        unit_column=args.replicate_column,
        p_value_floor=config.p_value_floor,
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    gene_tables: list[pd.DataFrame] = []
    summaries: list[dict[str, object]] = []
    for replicate in z_wide.index:
        corr = estimate_edge_correlations(
            z_wide.drop(index=replicate),
            edges,
            score_threshold=config.string_score_threshold,
            score_scale=config.string_score_scale,
        )
        current = pvalues.loc[pvalues[args.replicate_column] == replicate].drop(
            columns=[args.replicate_column]
        )
        result = fit_nieb(
            current,
            edges,
            chromosomes,
            corr,
            config=config,
            phenotype=str(replicate),
        )
        table = result.table.copy()
        table.insert(0, args.replicate_column, replicate)
        gene_tables.append(table)
        summary = dict(result.fit_summary)
        summary[args.replicate_column] = replicate
        summaries.append(summary)

    all_genes = pd.concat(gene_tables, ignore_index=True)
    all_summaries = pd.DataFrame(summaries)
    all_genes.to_csv(output_dir / "null_gene_results.tsv", sep="\t", index=False)
    all_summaries.to_csv(output_dir / "null_replicate_summary.tsv", sep="\t", index=False)
    print(f"completed {len(all_summaries):,} leave-one-out null fits")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
