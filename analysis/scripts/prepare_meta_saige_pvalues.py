#!/usr/bin/env python3
"""Combine per-phenotype Meta-SAIGE gene-level files into a long table."""

from __future__ import annotations

import argparse
import glob
from pathlib import Path

import pandas as pd


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--glob", required=True, dest="pattern")
    parser.add_argument("--output", required=True)
    parser.add_argument("--gene-column", default="GENE")
    parser.add_argument("--p-column", default="Pvalue")
    parser.add_argument("--phenotype-metadata", help="TSV with file, phenotype, and optional phecode")
    parser.add_argument("--sep", default="\t")
    args = parser.parse_args()

    files = sorted(glob.glob(args.pattern))
    if not files:
        raise ValueError(f"no files matched {args.pattern!r}")
    metadata: dict[str, dict[str, object]] = {}
    if args.phenotype_metadata:
        meta = pd.read_csv(args.phenotype_metadata, sep="\t")
        if not {"file", "phenotype"}.issubset(meta.columns):
            raise ValueError("metadata must contain file and phenotype columns")
        metadata = {
            Path(row["file"]).name: row.to_dict() for _, row in meta.iterrows()
        }

    frames: list[pd.DataFrame] = []
    for file in files:
        source = pd.read_csv(file, sep=args.sep, compression="infer")
        if not {args.gene_column, args.p_column}.issubset(source.columns):
            raise ValueError(f"{file} lacks {args.gene_column}/{args.p_column}")
        info = metadata.get(Path(file).name, {})
        phenotype = str(info.get("phenotype", Path(file).name.split(".")[0]))
        frame = pd.DataFrame(
            {
                "phenotype": phenotype,
                "gene": source[args.gene_column].astype(str),
                "p_value": pd.to_numeric(source[args.p_column], errors="raise"),
            }
        )
        if "phecode" in info and pd.notna(info["phecode"]):
            frame.insert(1, "phecode", str(info["phecode"]))
        frames.append(frame)
    output = pd.concat(frames, ignore_index=True)
    if output.duplicated(["phenotype", "gene"]).any():
        raise ValueError("combined table contains duplicate phenotype/gene pairs")
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(destination, sep="\t", index=False)
    print(f"wrote {len(output):,} phenotype-gene rows to {destination}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
