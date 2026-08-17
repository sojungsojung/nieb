#!/usr/bin/env python3
"""Generate manuscript-style null or power phenotypes from controlled data."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from nieb.io import read_table
from nieb.simulation import (
    assign_effects_to_variance_targets,
    sample_causal_variants,
    simulate_null_phenotype,
    simulate_power_phenotype,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)

    null = sub.add_parser("null")
    null.add_argument("--covariates", required=True)
    null.add_argument("--output-dir", required=True)
    null.add_argument("--prevalence", type=float, required=True)
    null.add_argument("--replicates", type=int, default=1)
    null.add_argument("--seed", type=int, default=1)
    null.add_argument("--participant-column", default="participant_id")
    null.add_argument("--x1-column", default="X1")
    null.add_argument("--x2-column", default="X2")
    null.add_argument("--phi-column", default="phi")

    power = sub.add_parser("power")
    power.add_argument("--covariates", required=True)
    power.add_argument("--genotypes", required=True, help="participant-by-variant table")
    power.add_argument("--variants", required=True, help="variant/gene/annotation/maf table")
    power.add_argument("--variance-targets", required=True, help="gene/V_g table")
    power.add_argument("--output-dir", required=True)
    power.add_argument("--prevalence", type=float, default=0.10)
    power.add_argument("--replicates", type=int, default=100)
    power.add_argument("--sample-seed", type=int, default=1)
    power.add_argument("--phenotype-seed", type=int, default=10_000)
    power.add_argument("--participant-column", default="participant_id")
    power.add_argument("--x1-column", default="X1")
    power.add_argument("--x2-column", default="X2")
    power.add_argument("--phi-column", default="phi")
    return parser


def _covariates(args: argparse.Namespace) -> pd.DataFrame:
    covariates = read_table(args.covariates)
    required = {
        args.participant_column,
        args.x1_column,
        args.x2_column,
        args.phi_column,
    }
    missing = required - set(covariates.columns)
    if missing:
        raise ValueError(f"covariate table is missing columns: {sorted(missing)}")
    return covariates


def run_null(args: argparse.Namespace) -> int:
    covariates = _covariates(args)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    frames = []
    for replicate in range(1, args.replicates + 1):
        sim = simulate_null_phenotype(
            covariates[args.x1_column],
            covariates[args.x2_column],
            covariates[args.phi_column],
            args.prevalence,
            seed=args.seed + replicate - 1,
        )
        frames.append(
            pd.DataFrame(
                {
                    "replicate": replicate,
                    args.participant_column: covariates[args.participant_column],
                    "phenotype": sim.phenotype,
                    "probability": sim.probability,
                    "intercept": sim.intercept,
                }
            )
        )
    pd.concat(frames, ignore_index=True).to_csv(
        output_dir / "null_phenotypes.tsv", sep="\t", index=False
    )
    return 0


def run_power(args: argparse.Namespace) -> int:
    covariates = _covariates(args)
    genotypes = read_table(args.genotypes)
    if args.participant_column not in genotypes.columns:
        raise ValueError("genotype table lacks participant column")
    if not covariates[args.participant_column].equals(genotypes[args.participant_column]):
        raise ValueError("covariate and genotype participant order differs")
    genotype_matrix = genotypes.drop(columns=[args.participant_column])

    causal = sample_causal_variants(
        read_table(args.variants), seed=args.sample_seed
    )
    effects = assign_effects_to_variance_targets(
        causal, read_table(args.variance_targets)
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    effects.to_csv(output_dir / "causal_variant_effects.tsv", sep="\t", index=False)

    frames = []
    for replicate in range(1, args.replicates + 1):
        sim = simulate_power_phenotype(
            genotype_matrix,
            effects,
            covariates[args.x1_column],
            covariates[args.x2_column],
            covariates[args.phi_column],
            prevalence=args.prevalence,
            seed=args.phenotype_seed + replicate - 1,
        )
        frames.append(
            pd.DataFrame(
                {
                    "replicate": replicate,
                    args.participant_column: covariates[args.participant_column],
                    "phenotype": sim.phenotype,
                    "probability": sim.probability,
                    "rare_variant_score": sim.rare_variant_score,
                    "intercept": sim.intercept,
                }
            )
        )
    pd.concat(frames, ignore_index=True).to_csv(
        output_dir / "power_phenotypes.tsv", sep="\t", index=False
    )
    return 0


def main() -> int:
    args = build_parser().parse_args()
    if args.mode == "null":
        return run_null(args)
    return run_power(args)


if __name__ == "__main__":
    raise SystemExit(main())
