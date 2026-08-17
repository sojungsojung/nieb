#!/usr/bin/env python3
"""Prepare a gene-symbol STRING edge list from STRING v12 text files."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--links", required=True, help="STRING protein links file")
    parser.add_argument("--output", required=True)
    parser.add_argument("--aliases", help="STRING protein aliases file")
    parser.add_argument("--protein1-column", default="protein1")
    parser.add_argument("--protein2-column", default="protein2")
    parser.add_argument("--score-column", default="combined_score")
    parser.add_argument(
        "--alias-source-regex",
        default=r"Ensembl_HGNC_symbol|HGNC",
        help="preferred alias-source regex",
    )
    parser.add_argument("--score-threshold", type=float, default=0.0)
    parser.add_argument("--chunksize", type=int, default=1_000_000)
    return parser


def load_alias_mapping(path: str, source_regex: str) -> dict[str, str]:
    aliases = pd.read_csv(path, sep="\t", compression="infer", dtype=str)
    id_col = next((name for name in aliases.columns if "string_protein_id" in name), None)
    if id_col is None or not {"alias", "source"}.issubset(aliases.columns):
        raise ValueError("aliases file must contain protein id, alias, and source")
    preferred = aliases.loc[
        aliases["source"].str.contains(source_regex, regex=True, na=False)
    ].copy()
    if preferred.empty:
        raise ValueError("no aliases matched --alias-source-regex")
    preferred["source_rank"] = preferred["source"].map(
        lambda value: 0 if re.search(r"Ensembl_HGNC_symbol", value) else 1
    )
    preferred = preferred.sort_values(
        [id_col, "source_rank", "alias"], kind="stable"
    ).drop_duplicates(id_col, keep="first")
    return dict(zip(preferred[id_col], preferred["alias"], strict=True))


def process_chunk(
    chunk: pd.DataFrame,
    *,
    args: argparse.Namespace,
    mapping: dict[str, str] | None,
) -> pd.DataFrame:
    required = {args.protein1_column, args.protein2_column, args.score_column}
    missing = required - set(chunk.columns)
    if missing:
        raise ValueError(f"links file is missing columns: {sorted(missing)}")
    if mapping is None:
        gene_a = chunk[args.protein1_column].astype(str)
        gene_b = chunk[args.protein2_column].astype(str)
    else:
        gene_a = chunk[args.protein1_column].map(mapping)
        gene_b = chunk[args.protein2_column].map(mapping)
    output = pd.DataFrame(
        {
            "gene_a": gene_a,
            "gene_b": gene_b,
            "combined_score": pd.to_numeric(chunk[args.score_column], errors="raise"),
        }
    ).dropna()
    output = output.loc[
        (output["gene_a"] != output["gene_b"])
        & (output["combined_score"] >= args.score_threshold)
    ].copy()
    a = output["gene_a"].astype(str).to_numpy()
    b = output["gene_b"].astype(str).to_numpy()
    forward = a <= b
    output["gene_a"] = np.where(forward, a, b)
    output["gene_b"] = np.where(forward, b, a)
    return output.groupby(["gene_a", "gene_b"], as_index=False)["combined_score"].max()


def main() -> int:
    args = build_parser().parse_args()
    if args.chunksize < 1:
        raise ValueError("chunksize must be positive")
    mapping = load_alias_mapping(args.aliases, args.alias_source_regex) if args.aliases else None

    processed: list[pd.DataFrame] = []
    reader = pd.read_csv(
        args.links,
        sep=r"\s+",
        compression="infer",
        chunksize=args.chunksize,
    )
    for index, chunk in enumerate(reader, start=1):
        part = process_chunk(chunk, args=args, mapping=mapping)
        processed.append(part)
        print(f"processed chunk {index}: {len(part):,} retained unique pairs")

    if not processed:
        raise ValueError("links file contained no data rows")
    output = (
        pd.concat(processed, ignore_index=True)
        .groupby(["gene_a", "gene_b"], as_index=False)["combined_score"]
        .max()
        .sort_values(["gene_a", "gene_b"], kind="stable")
    )
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(destination, sep="\t", index=False)
    print(f"wrote {len(output):,} gene-level STRING edges to {destination}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
