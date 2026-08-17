#!/usr/bin/env python3
"""Degree-preserving STRING randomization analysis from the manuscript."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.batch import fit_nieb_batch
from nieb.config import NIEBConfig
from nieb.correlations import estimate_edge_correlations, pvalue_long_to_z_wide
from nieb.io import read_table, read_yaml
from nieb.rewiring import empirical_randomization_p_value, rewire_edge_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pvalues", required=True, help="83-phenotype long P-value table")
    parser.add_argument("--edges", required=True, help="observed STRING edge table")
    parser.add_argument("--observed-correlations", required=True)
    parser.add_argument(
        "--null-pvalues",
        required=True,
        help="long P-value table over the null replicates, used to re-estimate "
        "edge correlations on each rewired network",
    )
    parser.add_argument("--null-unit-column", default="replicate")
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument("--randomizations", type=int, default=99)
    parser.add_argument("--nswap", type=int)
    parser.add_argument("--max-tries", type=int)
    parser.add_argument("--seed", type=int, default=20260816)
    args = parser.parse_args()

    values = read_yaml(args.config)
    config = NIEBConfig.from_dict(values.get("nieb", values))
    pvalues = read_table(args.pvalues)
    edges = read_table(args.edges)
    chromosomes = read_table(args.chromosomes)
    observed_correlations = read_table(args.observed_correlations)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    observed = fit_nieb_batch(
        pvalues,
        edges,
        chromosomes,
        observed_correlations,
        phenotype_column=args.phenotype_column,
        config=config,
    )
    observed_count = int(observed.gene_results["nieb_addition"].sum())
    observed.phenotype_summary.to_csv(
        output_dir / "observed_phenotype_summary.tsv", sep="\t", index=False
    )

    # Rewiring creates gene pairs that have no observed correlation, so the
    # correlations are re-estimated on every randomized network. They come from
    # the same null replicate profiles that produced the observed correlations.
    # Using the real-data phenotypes here would let phenotype signal enter the
    # edge weights and would not match the observed-network analysis.
    null_pvalues = read_table(args.null_pvalues)
    z_wide = pvalue_long_to_z_wide(
        null_pvalues,
        unit_column=args.null_unit_column,
        p_value_floor=config.p_value_floor,
    )

    rows: list[dict[str, object]] = []
    for index in range(args.randomizations):
        seed = args.seed + index
        rewired = rewire_edge_table(
            edges,
            score_threshold=config.string_score_threshold,
            score_scale=config.string_score_scale,
            nswap=args.nswap,
            max_tries=args.max_tries,
            seed=seed,
        )
        correlations = estimate_edge_correlations(
            z_wide,
            rewired,
            score_threshold=config.string_score_threshold,
            score_scale=config.string_score_scale,
        )
        fit = fit_nieb_batch(
            pvalues,
            rewired,
            chromosomes,
            correlations,
            phenotype_column=args.phenotype_column,
            config=config,
        )
        additions = int(fit.gene_results["nieb_addition"].sum())
        rows.append(
            {
                "randomization": index + 1,
                "seed": seed,
                "additions": additions,
                "network_selected_phenotypes": int(
                    fit.phenotype_summary["network_selected"].sum()
                ),
            }
        )
        pd.DataFrame(rows).to_csv(
            output_dir / "rewiring_counts.partial.tsv", sep="\t", index=False
        )

    counts = pd.DataFrame(rows)
    counts.to_csv(output_dir / "rewiring_counts.tsv", sep="\t", index=False)
    partial = output_dir / "rewiring_counts.partial.tsv"
    if partial.exists():
        partial.unlink()
    p_value = empirical_randomization_p_value(observed_count, counts["additions"])
    summary = pd.DataFrame(
        [
            {
                "observed_additions": observed_count,
                "n_randomizations": args.randomizations,
                "randomized_mean_additions": counts["additions"].mean(),
                "randomized_max_additions": counts["additions"].max(),
                "randomizations_at_least_observed": int(
                    (counts["additions"] >= observed_count).sum()
                ),
                "add_one_empirical_p": p_value,
            }
        ]
    )
    summary.to_csv(output_dir / "rewiring_summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
