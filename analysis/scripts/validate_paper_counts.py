#!/usr/bin/env python3
"""Compare generated primary counts with the manuscript reference targets."""

from __future__ import annotations

import argparse
import sys

import pandas as pd
import yaml

from nieb.io import read_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene-results", required=True)
    parser.add_argument("--phenotype-summary", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--rewiring-summary")
    args = parser.parse_args()

    genes = read_table(args.gene_results)
    phenotypes = read_table(args.phenotype_summary)
    with open(args.targets, encoding="utf-8") as handle:
        targets = yaml.safe_load(handle)

    observed = {
        "meta_saige_exome_wide_pairs": int(genes["bonferroni_significant"].sum()),
        "nieb_prioritized_pairs": int(genes["prioritized_lfdr"].sum()),
        "shared_pairs": int(
            (genes["bonferroni_significant"] & genes["prioritized_lfdr"]).sum()
        ),
        "nieb_additions": int(genes["nieb_addition"].sum()),
        "nieb_losses": int(genes["nieb_loss"].sum()),
        "network_retained_phenotypes": int(phenotypes["network_selected"].sum()),
        "phenotypes_with_additions": int((phenotypes["addition_count"] > 0).sum()),
    }
    if args.rewiring_summary:
        rewire = read_table(args.rewiring_summary).iloc[0]
        observed.update(
            {
                "rewiring_mean_additions": float(rewire["randomized_mean_additions"]),
                "rewiring_max_additions": int(rewire["randomized_max_additions"]),
                "rewiring_p_value": float(rewire["add_one_empirical_p"]),
            }
        )

    failures = []
    for key, expected in targets.get("primary_counts", {}).items():
        if key not in observed:
            continue
        actual = observed[key]
        tolerance = 5e-3 if isinstance(expected, float) else 0
        if isinstance(expected, float):
            passed = abs(float(actual) - expected) <= tolerance
        else:
            passed = actual == expected
        print(f"{key}: observed={actual}, expected={expected}, pass={passed}")
        if not passed:
            failures.append(key)
    if failures:
        print("failed targets: " + ", ".join(failures), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
