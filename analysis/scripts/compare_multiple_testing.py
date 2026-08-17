#!/usr/bin/env python3
"""Compare phenotype-wise Bonferroni, BH, IHW, and NIEB selections."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from nieb.io import read_table
from nieb.multiple_testing import benjamini_hochberg, posterior_fdr_step_up


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene-results", required=True, help="NIEB batch gene results")
    parser.add_argument("--support", required=True, help="gene/phenotype/supported lookup")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--phenotype-column", default="phenotype")
    parser.add_argument("--ihw-results", help="optional phenotype/gene/ihw_selected table")
    parser.add_argument("--alpha", type=float, default=0.05)
    args = parser.parse_args()

    data = read_table(args.gene_results)
    support = read_table(args.support)[
        [args.phenotype_column, "gene", "supported"]
    ].copy()
    support["supported"] = support["supported"].astype(bool)
    data = data.merge(
        support,
        on=[args.phenotype_column, "gene"],
        how="left",
        validate="one_to_one",
    )
    data["supported"] = data["supported"].fillna(False).astype(bool)

    ihw = None
    if args.ihw_results:
        ihw = read_table(args.ihw_results)[
            [args.phenotype_column, "gene", "ihw_selected"]
        ].copy()
        ihw["ihw_selected"] = ihw["ihw_selected"].astype(bool)
        data = data.merge(
            ihw,
            on=[args.phenotype_column, "gene"],
            how="left",
            validate="one_to_one",
        )
        data["ihw_selected"] = data["ihw_selected"].fillna(False)

    detailed: list[pd.DataFrame] = []
    for phenotype, group in data.groupby(args.phenotype_column, sort=False):
        current = group.copy()
        n = len(current)
        current["meta_saige_bonferroni"] = current["p_value"] <= args.alpha / n
        current["bh_selected"], current["bh_adjusted_p"] = benjamini_hochberg(
            current["p_value"].to_numpy(float), alpha=args.alpha
        )
        current["nieb_local_fdr_selected"] = current["lfdr"] < args.alpha
        post, _, _ = posterior_fdr_step_up(current["lfdr"], threshold=args.alpha)
        current["nieb_posterior_fdr_selected"] = post
        current[args.phenotype_column] = phenotype
        detailed.append(current)
    detail = pd.concat(detailed, ignore_index=True)

    rules = {
        "Meta-SAIGE at exome-wide threshold": "meta_saige_bonferroni",
        "Benjamini-Hochberg FDR 0.05": "bh_selected",
        "NIEB local FDR < 0.05": "nieb_local_fdr_selected",
        "NIEB posterior-FDR step-up": "nieb_posterior_fdr_selected",
    }
    if ihw is not None:
        rules["Nominal IHW 0.05"] = "ihw_selected"

    rows = []
    for label, column in rules.items():
        selected = detail[column].astype(bool)
        count = int(selected.sum())
        supported = int((selected & detail["supported"]).sum())
        rows.append(
            {
                "phenotype_wise_rule": label,
                "total_prioritized_pairs": count,
                "pairs_with_external_support": supported,
                "external_support_fraction": supported / count if count else np.nan,
            }
        )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    detail.to_csv(output_dir / "multiple_testing_pair_results.tsv", sep="\t", index=False)
    pd.DataFrame(rows).to_csv(
        output_dir / "multiple_testing_summary.tsv", sep="\t", index=False
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
