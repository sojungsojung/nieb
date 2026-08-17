#!/usr/bin/env python3
"""Extract a unique gene-to-chromosome map from a GTF file."""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")


def parse_attributes(text: str) -> dict[str, str]:
    values: dict[str, str] = {}
    for key, quoted, bare in re.findall(r"(\S+)\s+(?:\"([^\"]*)\"|([^;]+));?", text):
        values[key] = quoted or bare.strip()
    return values


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--gene-attribute", default="gene_name")
    parser.add_argument("--feature", default="gene")
    parser.add_argument("--autosomes-only", action="store_true")
    args = parser.parse_args()

    rows: list[tuple[str, str]] = []
    with open_text(args.gtf) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != args.feature:
                continue
            chromosome = fields[0]
            if chromosome.lower().startswith("chr"):
                chromosome = chromosome[3:]
            if args.autosomes_only and chromosome not in {str(i) for i in range(1, 23)}:
                continue
            attributes = parse_attributes(fields[8])
            gene = attributes.get(args.gene_attribute)
            if gene:
                rows.append((gene, chromosome))
    table = pd.DataFrame(rows, columns=["gene", "chromosome"]).drop_duplicates()
    inconsistent = table.groupby("gene")["chromosome"].nunique().loc[lambda x: x > 1]
    if not inconsistent.empty:
        raise ValueError(
            "genes map to multiple chromosomes: "
            + ", ".join(inconsistent.index.tolist()[:10])
        )
    table = table.drop_duplicates("gene").sort_values("gene")
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(destination, sep="\t", index=False)
    print(f"wrote {len(table):,} genes to {destination}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
