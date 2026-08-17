#!/usr/bin/env python3
"""Generate X1 ~ Bernoulli(0.5) and X2 ~ N(0,1) beside a supplied phi term."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from nieb.io import read_table


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--background", required=True, help="table with participant_id and phi")
    parser.add_argument("--output", required=True)
    parser.add_argument("--participant-column", default="participant_id")
    parser.add_argument("--phi-column", default="phi")
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    data = read_table(args.background)
    required = {args.participant_column, args.phi_column}
    missing = required - set(data.columns)
    if missing:
        raise ValueError(f"background table is missing columns: {sorted(missing)}")
    rng = np.random.default_rng(args.seed)
    output = data.loc[:, [args.participant_column, args.phi_column]].copy()
    output["X1"] = rng.binomial(1, 0.5, size=len(output))
    output["X2"] = rng.normal(0.0, 1.0, size=len(output))
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(destination, sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
