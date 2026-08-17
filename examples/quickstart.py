"""Minimal programmatic NIEB example."""

from pathlib import Path

import pandas as pd

from nieb import NIEBConfig, fit_nieb

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "input"
OUTPUT = ROOT / "output_python"

config = NIEBConfig(
    beta_low_stop=0.1,
    beta_low_step=0.05,
    beta_high_stop=0.2,
    beta_high_step=0.1,
    beta_refine_points=5,
)

result = fit_nieb(
    pd.read_csv(INPUT / "gene_pvalues.tsv", sep="\t"),
    pd.read_csv(INPUT / "string_edges.tsv", sep="\t"),
    pd.read_csv(INPUT / "gene_chromosomes.tsv", sep="\t"),
    pd.read_csv(INPUT / "edge_correlations.tsv", sep="\t"),
    config=config,
    phenotype="synthetic_example",
    return_all_contributions=True,
)
result.write(OUTPUT, prefix="synthetic")
print(result.fit_summary)
print(result.table.nsmallest(10, "lfdr")[["gene", "p_value", "network_score", "lfdr"]])
