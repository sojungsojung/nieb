# Input and output formats

All text tables may be TSV, CSV, or Parquet unless a script states otherwise.
Gene identifiers must be harmonized across every file.

## Single-phenotype P values

Required columns:

| column | type | meaning |
|---|---|---|
| `gene` | string | unique gene symbol or identifier |
| `p_value` | float | unsigned gene-level P value in `[0,1]` |

Additional columns are preserved in the output.

## Multi-phenotype P values

Required columns: `phenotype`, `gene`, and `p_value`. One row is allowed for
each phenotype/gene pair. An optional `phecode` column is retained.

## STRING edge table

| column | type | meaning |
|---|---|---|
| `gene_a` | string | first endpoint |
| `gene_b` | string | second endpoint |
| `combined_score` | numeric | STRING confidence on the 0--1000 scale |

Edges below 700 are removed by the manuscript default. Self-links are removed;
duplicate undirected pairs are collapsed by maximum score.

## Chromosome table

Required columns: `gene`, `chromosome`. `chr1` and `1` are treated as the same
label. Each gene must map to one chromosome.

## Edge-correlation table

Required columns: `gene_a`, `gene_b`, and `correlation`. Correlations are
canonicalized as undirected pairs and clipped to `[-1,1]`. Core analyses error
on missing retained-edge correlations by default.

## Null-replicate or phenotype P values for correlation estimation

Long format columns: `replicate` (or another unit label), `gene`, `p_value`.
The `nieb estimate-correlations` command converts each P value to `z_i` and
calculates pairwise Pearson correlations only for retained edges.

## Main gene-level output

Important columns include:

- input `gene`, `p_value`, and retained metadata;
- `z_score`, `log_bayes_factor`, `bayes_factor`;
- `network_degree`, `network_score`, `centered_network_score`;
- `dominant_neighbor`, `dominant_neighbor_contribution`;
- `prior_nonnull`, `posterior_nonnull`, `lfdr`;
- `prioritized_lfdr`, `prioritized_posterior_fdr`;
- `bonferroni_significant`, `nieb_addition`, `nieb_loss`;
- phenotype-wide `alpha`, `beta`, and `network_selected`.

## External evidence table

The harmonized long table must contain `gene`, `phenotype`, and `source`, plus
source-specific fields as applicable:

- `classification` for ClinGen or GenCC;
- `score` for Open Targets or DISEASES;
- `color` for PanelApp;
- `listed` and optional `database` for HPO/OMIM/Orphanet.

The source-specific thresholds are listed in
`analysis/reference/external_support_criteria.tsv`.
