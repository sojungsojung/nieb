"""Apply the six prespecified external gene--disease support criteria.

This module intentionally starts from a harmonized long evidence table. The
manuscript used manual phenotype-to-disease-concept mapping; automatic concept
mapping and source-specific downloads are therefore outside the core package.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


CLINGEN_ACCEPT = {"limited", "moderate", "strong", "definitive"}
GENCC_ACCEPT = {"moderate", "strong", "definitive"}


def _norm_source(value: object) -> str:
    text = str(value).strip().lower().replace("_", " ").replace("-", " ")
    aliases = {
        "clingen": "clingen",
        "clingen gene disease validity": "clingen",
        "open targets": "open_targets",
        "opentargets": "open_targets",
        "diseases": "diseases",
        "diseases jensen lab": "diseases",
        "gencc": "gencc",
        "panelapp": "panelapp",
        "panel app": "panelapp",
        "hpo": "hpo",
        "hpo genes to disease": "hpo",
        "hpo genes_to_disease": "hpo",
    }
    return aliases.get(text, text.replace(" ", "_"))


def _text(value: object) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return str(value).strip()


def evidence_row_supported(row: pd.Series) -> tuple[bool, str]:
    """Evaluate one harmonized evidence row against the manuscript criteria."""

    source = _norm_source(row.get("source", ""))
    classification = _text(row.get("classification", "")).lower()
    score_value = row.get("score", np.nan)
    try:
        score = float(score_value)
    except (TypeError, ValueError):
        score = float("nan")
    color = _text(row.get("color", "")).lower()
    listed_value = row.get("listed", False)
    if isinstance(listed_value, str):
        listed = listed_value.strip().lower() in {"1", "true", "yes", "y"}
    else:
        listed = bool(listed_value)

    if source == "clingen":
        supported = classification in CLINGEN_ACCEPT
        reason = f"ClinGen {classification.title()}" if supported else ""
    elif source == "open_targets":
        supported = np.isfinite(score) and score >= 0.5
        reason = f"Open Targets score {score:g}" if supported else ""
    elif source == "diseases":
        supported = np.isfinite(score) and score >= 3.0
        reason = f"DISEASES score {score:g}" if supported else ""
    elif source == "gencc":
        supported = classification in GENCC_ACCEPT
        reason = f"GenCC {classification.title()}" if supported else ""
    elif source == "panelapp":
        supported = color == "green" or classification == "green"
        reason = "PanelApp Green" if supported else ""
    elif source == "hpo":
        supported = listed
        database = _text(row.get("database", ""))
        reason = f"HPO-{database}" if supported and database else "HPO listed"
    else:
        raise ValueError(f"unrecognized evidence source: {row.get('source')!r}")
    return bool(supported), reason


@dataclass(slots=True)
class ExternalSupportResult:
    """Row-level evaluation and pair-level support summary."""

    evaluated_evidence: pd.DataFrame
    pair_summary: pd.DataFrame


def summarize_external_support(
    evidence: pd.DataFrame,
    *,
    gene_column: str = "gene",
    phenotype_column: str = "phenotype",
) -> ExternalSupportResult:
    """Apply source-specific rules and collapse to a binary pair-level label."""

    required = {gene_column, phenotype_column, "source"}
    missing = required - set(evidence.columns)
    if missing:
        raise ValueError(f"evidence table is missing columns: {sorted(missing)}")
    data = evidence.copy()
    data[gene_column] = data[gene_column].astype(str).str.strip()
    data[phenotype_column] = data[phenotype_column].astype(str).str.strip()
    evaluations = data.apply(evidence_row_supported, axis=1)
    data["supported_row"] = [item[0] for item in evaluations]
    data["support_reason"] = [item[1] for item in evaluations]

    def join_reasons(values: pd.Series) -> str:
        unique = sorted({value for value in values if value})
        return "; ".join(unique)

    summary = (
        data.groupby([gene_column, phenotype_column], as_index=False, sort=True)
        .agg(
            supported=("supported_row", "max"),
            external_evidence=("support_reason", join_reasons),
        )
        .reset_index(drop=True)
    )
    summary["supported"] = summary["supported"].astype(bool)
    return ExternalSupportResult(evaluated_evidence=data, pair_summary=summary)
