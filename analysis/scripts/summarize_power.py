#!/usr/bin/env python3
"""Summarize causal-gene recovery and paired bootstrap differences."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from nieb.io import read_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--decisions", required=True)
    parser.add_argument("--causal-genes", required=True, help="table with a gene column")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--replicate-column", default="replicate")
    parser.add_argument("--method-column", default="method")
    parser.add_argument("--gene-column", default="gene")
    parser.add_argument("--selected-column", default="selected")
    parser.add_argument("--baseline-method", default="SAIGE-GENE+")
    parser.add_argument("--bootstrap", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=20260816)
    args = parser.parse_args()

    decisions = read_table(args.decisions)
    causal = set(read_table(args.causal_genes)[args.gene_column].astype(str))
    data = decisions.loc[decisions[args.gene_column].astype(str).isin(causal)].copy()
    data[args.selected_column] = data[args.selected_column].astype(bool)
    expected = {
        args.replicate_column,
        args.method_column,
        args.gene_column,
        args.selected_column,
    }
    if not expected.issubset(data.columns):
        raise ValueError(f"decisions lacks required columns: {sorted(expected - set(data.columns))}")

    per_gene = (
        data.groupby([args.method_column, args.gene_column], as_index=False)[
            args.selected_column
        ]
        .mean()
        .rename(columns={args.selected_column: "recovery"})
    )
    per_rep = (
        data.groupby([args.replicate_column, args.method_column], as_index=False)[
            args.selected_column
        ]
        .sum()
        .rename(columns={args.selected_column: "causal_genes_recovered"})
    )
    summary = (
        per_rep.groupby(args.method_column, as_index=False)["causal_genes_recovered"]
        .agg(["mean", "std"])
        .reset_index()
    )
    summary["mean_power"] = summary["mean"] / len(causal)

    wide = per_rep.pivot(
        index=args.replicate_column,
        columns=args.method_column,
        values="causal_genes_recovered",
    )
    if args.baseline_method not in wide.columns:
        raise ValueError(f"baseline method {args.baseline_method!r} is absent")
    rng = np.random.default_rng(args.seed)
    paired_rows = []
    for method in wide.columns:
        if method == args.baseline_method:
            continue
        diff = (wide[method] - wide[args.baseline_method]).dropna().to_numpy(float)
        boot = np.empty(args.bootstrap, dtype=float)
        for index in range(args.bootstrap):
            boot[index] = np.mean(rng.choice(diff, size=diff.size, replace=True))
        paired_rows.append(
            {
                "method": method,
                "baseline": args.baseline_method,
                "mean_paired_difference": float(np.mean(diff)),
                "ci_2.5": float(np.quantile(boot, 0.025)),
                "ci_97.5": float(np.quantile(boot, 0.975)),
            }
        )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    per_gene.to_csv(output_dir / "per_gene_recovery.tsv", sep="\t", index=False)
    per_rep.to_csv(output_dir / "per_replicate_recovery.tsv", sep="\t", index=False)
    summary.to_csv(output_dir / "power_summary.tsv", sep="\t", index=False)
    pd.DataFrame(paired_rows).to_csv(
        output_dir / "paired_bootstrap_differences.tsv", sep="\t", index=False
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
