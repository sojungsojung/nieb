"""Command-line interface for the NIEB package."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .batch import fit_nieb_batch
from .config import NIEBConfig
from .core import fit_nieb
from .correlations import estimate_edge_correlations, pvalue_long_to_z_wide
from .io import read_table, read_yaml
from .network_stats import summarize_network_topology
from .version import __version__


def _load_config(path: str | None) -> NIEBConfig:
    if path is None:
        config = NIEBConfig()
        config.validate()
        return config
    values = read_yaml(path)
    # Permit either a root NIEBConfig mapping or an analysis file with a
    # top-level "nieb" section.
    if "nieb" in values:
        section = values["nieb"]
        if not isinstance(section, dict):
            raise ValueError("the YAML 'nieb' section must be a mapping")
        values = section
    return NIEBConfig.from_dict(values)


def _add_shared_fit_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--pvalues", required=True, help="TSV/CSV/Parquet P-value table")
    parser.add_argument("--edges", required=True, help="STRING edge table")
    parser.add_argument("--chromosomes", required=True, help="gene-to-chromosome table")
    parser.add_argument("--correlations", required=True, help="edge-correlation table")
    parser.add_argument("--config", help="YAML configuration")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--all-contributions",
        action="store_true",
        help="write the full directed neighbor-contribution table",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="nieb",
        description="Network-informed empirical Bayes prioritization",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    fit_parser = subparsers.add_parser("fit", help="fit one phenotype")
    _add_shared_fit_arguments(fit_parser)
    fit_parser.add_argument("--phenotype", help="optional phenotype label")
    fit_parser.add_argument("--prefix", default="nieb")

    batch_parser = subparsers.add_parser("batch", help="fit a long multi-phenotype table")
    _add_shared_fit_arguments(batch_parser)
    batch_parser.add_argument("--phenotype-column", default="phenotype")
    batch_parser.add_argument("--prefix", default="nieb_batch")

    corr_parser = subparsers.add_parser(
        "estimate-correlations",
        help="estimate edge correlations from a long P-value table",
    )
    corr_parser.add_argument("--pvalues", required=True)
    corr_parser.add_argument("--edges", required=True)
    corr_parser.add_argument("--unit-column", default="replicate")
    corr_parser.add_argument("--gene-column", default="gene")
    corr_parser.add_argument("--p-column", default="p_value")
    corr_parser.add_argument("--config")
    corr_parser.add_argument("--output", required=True)

    topology_parser = subparsers.add_parser(
        "network-summary", help="calculate descriptive network topology"
    )
    topology_parser.add_argument("--genes", required=True, help="table with a gene column")
    topology_parser.add_argument("--edges", required=True)
    topology_parser.add_argument("--config")
    topology_parser.add_argument("--output-dir", required=True)
    topology_parser.add_argument("--sample-pairs", type=int, default=100_000)
    topology_parser.add_argument("--seed", type=int, default=1)
    return parser


def _run_fit(args: argparse.Namespace) -> int:
    config = _load_config(args.config)
    result = fit_nieb(
        read_table(args.pvalues),
        read_table(args.edges),
        read_table(args.chromosomes),
        read_table(args.correlations),
        config=config,
        phenotype=args.phenotype,
        return_all_contributions=args.all_contributions,
    )
    result.write(args.output_dir, prefix=args.prefix)
    return 0


def _run_batch(args: argparse.Namespace) -> int:
    config = _load_config(args.config)
    result = fit_nieb_batch(
        read_table(args.pvalues),
        read_table(args.edges),
        read_table(args.chromosomes),
        read_table(args.correlations),
        phenotype_column=args.phenotype_column,
        config=config,
        return_all_contributions=args.all_contributions,
    )
    result.write(args.output_dir, prefix=args.prefix)
    return 0


def _run_correlations(args: argparse.Namespace) -> int:
    config = _load_config(args.config)
    long = read_table(args.pvalues)
    wide = pvalue_long_to_z_wide(
        long,
        unit_column=args.unit_column,
        gene_column=args.gene_column,
        p_column=args.p_column,
        p_value_floor=config.p_value_floor,
    )
    output = estimate_edge_correlations(
        wide,
        read_table(args.edges),
        score_threshold=config.string_score_threshold,
        score_scale=config.string_score_scale,
    )
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(destination, sep="\t", index=False)
    return 0


def _run_network_summary(args: argparse.Namespace) -> int:
    import json

    config = _load_config(args.config)
    genes = read_table(args.genes)["gene"].astype(str).tolist()
    result = summarize_network_topology(
        genes,
        read_table(args.edges),
        score_threshold=config.string_score_threshold,
        score_scale=config.string_score_scale,
        n_shortest_path_pairs=args.sample_pairs,
        seed=args.seed,
    )
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result.gene_table.to_csv(output_dir / "network_gene_metrics.tsv", sep="\t", index=False)
    result.shortest_paths.to_csv(
        output_dir / "sampled_shortest_paths.tsv", sep="\t", index=False
    )
    with (output_dir / "network_summary.json").open("w", encoding="utf-8") as handle:
        json.dump(result.summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "fit":
            return _run_fit(args)
        if args.command == "batch":
            return _run_batch(args)
        if args.command == "estimate-correlations":
            return _run_correlations(args)
        if args.command == "network-summary":
            return _run_network_summary(args)
        parser.error(f"unknown command: {args.command}")
    except (ValueError, RuntimeError, OSError, pd.errors.ParserError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
