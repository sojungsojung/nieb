# NIEB

**Network-informed empirical Bayes prioritization of gene-based rare-variant
associations**

NIEB is a post hoc framework that combines gene-level P values from any
single-gene association test with phenotype-specific evidence from direct
high-confidence STRING neighbors. It leaves every gene's original P value and
Bayes factor unchanged and uses the network only to redistribute a fixed total
prior probability across genes. A BIC-like rule retains the network term only
when the phenotype-specific working objective improves enough to justify one
additional parameter.

## What NIEB does

For each phenotype, NIEB:

1. transforms unsigned gene-level P values to one-sided normal scores;
2. computes a Bayes factor under a half-normal positive-shift alternative;
3. summarizes direct STRING-neighbor evidence with a correlation-adjusted,
   softmax-weighted score;
4. maps the centered network score to a clipped gene-specific prior;
5. solves an intercept so the total prior equals the calibrated fixed sum;
6. searches the beta grid and applies the BIC-like selection rule;
7. reports model-based local false discovery rates and prioritized genes.

The primary decision rule is `lfdr < 0.05`. These local FDR values are posterior
quantities under a working model. They are not claimed to provide formal
frequentist FDR or FWER control.

## Installation

Python 3.10 or later is required.

```bash
git clone https://github.com/sojungsojung/nieb.git
cd nieb
python -m pip install -e .
```

For tests and development tools:

```bash
python -m pip install -e '.[dev]'
```

A Conda environment is also provided:

```bash
conda env create -f environment.yml
conda activate nieb
```

## Five-minute example

```bash
bash examples/run_quickstart.sh
```

The example uses 50 synthetic genes and a deliberately shortened beta grid so it
runs immediately. It verifies the interface only.

Programmatic use:

```python
import pandas as pd
from nieb import NIEBConfig, fit_nieb

result = fit_nieb(
    pvalues=pd.read_csv("examples/input/gene_pvalues.tsv", sep="\t"),
    edges=pd.read_csv("examples/input/string_edges.tsv", sep="\t"),
    chromosomes=pd.read_csv("examples/input/gene_chromosomes.tsv", sep="\t"),
    correlations=pd.read_csv("examples/input/edge_correlations.tsv", sep="\t"),
    config=NIEBConfig(),
    phenotype="example",
)

print(result.fit_summary)
print(result.table.nsmallest(10, "lfdr"))
```

Command-line use:

```bash
nieb fit \
  --pvalues gene_pvalues.tsv \
  --edges string_edges.tsv \
  --chromosomes gene_chromosomes.tsv \
  --correlations edge_correlations.tsv \
  --phenotype "type 2 diabetes" \
  --output-dir results/type2_diabetes
```

Other subcommands are `batch` for a long multi-phenotype table,
`estimate-correlations` to build the correlation input, and `network-summary`
for descriptive topology of a prepared network.

## Required inputs

### Gene-level P values

```text
gene    p_value
GCK     1.2e-20
HNF4A   4.1e-04
...
```

For batch analysis, add a `phenotype` column. P values may come from
SAIGE-GENE+, Meta-SAIGE, or any other gene-based test.

### STRING edges

```text
gene_a    gene_b    combined_score
GCK       HNF4A     930
...
```

Scores of at least 700 are retained and rescaled by 1000.

### Gene chromosomes

```text
gene    chromosome
GCK     7
HNF4A   20
```

Neighbors on the same chromosome as the target gene contribute the baseline
value instead of their own evidence, which keeps linkage from entering the
network score. Genes with no row here are treated as having an unknown
chromosome and are never masked, so supply the table whenever you have it.

### Edge correlations

```text
gene_a    gene_b    correlation
GCK       HNF4A     0.03
```

These are the null correlations between the two genes' test statistics, which
downweight edges whose statistics move together for reasons unrelated to the
phenotype. Estimate them from null replicates of your own pipeline with
`nieb estimate-correlations`. Only positive correlations attenuate an edge.

Detailed schemas are in [`docs/INPUT_FORMATS.md`](docs/INPUT_FORMATS.md).

## Default parameters

| parameter | value |
|---|---:|
| half-normal scale `tau` | 2 |
| phenotype-wise family-wise level | 0.05 |
| local-FDR threshold | 0.05 |
| STRING combined-score threshold | 700 |
| prior lower bound | 1e-5 |
| prior upper bound | 0.5 |
| beta grid below 1 | step 0.002 |
| beta grid from 1 to 20 | step 0.05 |
| local beta refinement | 81 points |
| BIC-like penalty | 0.5 log(n) |

These are the defaults of `NIEBConfig`. Every field can be overridden in Python
or through a YAML file passed to `--config`.

## Outputs

`nieb fit` writes:

- `*_gene_results.tsv`: P values, normal scores, Bayes factors, network scores,
  priors, local FDRs, primary and posterior-FDR selections, additions, and
  losses;
- `*_fit_summary.json`: alpha, beta, objective improvement, BIC penalty,
  calibration values, and counts;
- `*_prepared_edges.tsv`: retained and correlation-adjusted edges;
- optional `*_neighbor_contributions.tsv`: directed softmax weights and
  additive contributions.

## Testing

```bash
pytest
```

The test suite checks the Bayes-factor formula against numerical integration,
Bonferroni and local-FDR calibration, same-chromosome handling, correlation
attenuation, beta-zero fallback, and posterior-FDR selection.

## Documentation

- [`docs/METHODS_MAPPING.md`](docs/METHODS_MAPPING.md): equation-to-code map
- [`docs/IMPLEMENTATION_NOTES.md`](docs/IMPLEMENTATION_NOTES.md): numerical details
- [`docs/INPUT_FORMATS.md`](docs/INPUT_FORMATS.md): input schemas
- [`docs/API.md`](docs/API.md): Python API

## Data access

This repository contains only code and synthetic examples. UK Biobank and All of
Us individual-level data are controlled access and are never included here.

## Citation

Citation metadata are in [`CITATION.cff`](CITATION.cff).

## License

MIT.
