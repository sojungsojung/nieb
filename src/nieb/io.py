"""Small file-I/O helpers used by command-line tools."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import yaml


def read_table(path: str | Path) -> pd.DataFrame:
    """Read TSV, CSV, or Parquet according to the filename suffix."""

    file_path = Path(path)
    suffix = file_path.suffix.lower()
    if suffix in {".tsv", ".txt"}:
        return pd.read_csv(file_path, sep="\t")
    if suffix == ".csv":
        return pd.read_csv(file_path)
    if suffix in {".parquet", ".pq"}:
        return pd.read_parquet(file_path)
    raise ValueError(f"unsupported table format: {file_path}")


def write_json(values: dict[str, Any], path: str | Path) -> None:
    file_path = Path(path)
    file_path.parent.mkdir(parents=True, exist_ok=True)
    with file_path.open("w", encoding="utf-8") as handle:
        json.dump(values, handle, indent=2, sort_keys=True)
        handle.write("\n")


def read_yaml(path: str | Path) -> dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as handle:
        values = yaml.safe_load(handle)
    if values is None:
        return {}
    if not isinstance(values, dict):
        raise ValueError("YAML root must be a mapping")
    return values
