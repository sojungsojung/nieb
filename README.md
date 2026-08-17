# NIEB

**Network-informed empirical Bayes prioritization of gene-based rare-variant associations**

NIEB is a post hoc framework that combines gene-level P values from an
upstream rare-variant association test with phenotype-specific evidence from
direct high-confidence STRING neighbors. It leaves every gene's original P
value and Bayes factor unchanged and uses the network only to redistribute a
fixed total prior probability across genes. A BIC-like rule retains the network
term only when the phenotype-specific working objective improves enough to
justify one additional parameter.

This repository accompanies the manuscript:

> Kim S, Lee S. *NIEB: Network-informed empirical Bayes prioritization of
> gene-based rare-variant associations.* Submitted to **The American Journal of
> Human Genetics**.

## Repository status

Version `0.1.0` implements the submitted equations, primary parameter values,
batch analysis, null-correlation estimation, network randomization,
phenotype-label permutation, simulation helpers, and external-support rules.

## What NIEB does

For each phenotype, NIEB:

1. transforms unsigned gene-level P values to one-sided normal scores;
2. computes a Bayes factor under a half-normal positive-shift alternative;
3. summarizes direct STRING-neighbor evidence with a correlation-adjusted,
   softmax-weighted score;
4. maps the centered network score to a clipped gene-specific prior;
5. solves an intercept so the total prior equals the calibrated fixed sum;
6. searches the manuscript beta grid and applies the BIC-like selection rule;
7. reports model-based local false discovery rates and prioritized genes.

The primary decision rule is `lfdr < 0.05`. These local FDR values are posterior
quantities under a working model; they are not claimed to provide formal
frequentist FDR or FWER control.

## Installation

Python 3.10 or later is required.

```bash
git clone https://github.com/sojungsojung/nieb.git
cd nieb
python -m pip install -e .
```

For tests and analysis tools:

```bash
python -m pip install -e '.[dev,analysis]'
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

The example uses 50 synthetic genes and a deliberately shortened beta grid so
it runs immediately. It verifies the interface only; it is not a manuscript
reproduction.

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
  --config analysis/config/analysis.example.yaml \
  --phenotype "type 2 diabetes" \
  --output-dir results/type2_diabetes
```

## Required inputs

### Gene-level P values

```text
gene    p_value
GCK     1.2e-20
HNF4A   4.1e-04
...
```

For batch analysis, add a `phenotype` column. P values may come from
SAIGE-GENE+, Meta-SAIGE, or another gene-based test.

### STRING edges

```text
gene_a    gene_b    combined_score
GCK       HNF4A     930
...
```

The primary analysis retains scores at least 700 and rescales by 1000.

### Gene chromosomes

```text
gene    chromosome
GCK     7
HNF4A   20
```

### Edge correlations

```text
gene_a    gene_b    correlation
GCK       HNF4A     0.03
```

The primary analyses estimate these correlations from the 80 null replicate
normal-score profiles. During leave-one-out null evaluation, each replicate's
correlations are estimated from the other 79 replicates.

Detailed schemas are in [`docs/INPUT_FORMATS.md`](docs/INPUT_FORMATS.md).

## Primary manuscript parameters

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

The complete configuration is
[`analysis/config/analysis.example.yaml`](analysis/config/analysis.example.yaml).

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

## Manuscript analysis scripts

The `analysis/scripts/` directory contains reviewable command-line programs for:

- preparing STRING and chromosome inputs;
- combining Meta-SAIGE summary files;
- estimating edge correlations;
- fitting all 83 phenotypes;
- leave-one-out analysis of 80 null replicates;
- 99 degree-preserving network randomizations;
- STRING evidence-channel sensitivity analyses;
- 10,000 phenotype-label permutations;
- the six external-support criteria;
- BH, nominal IHW, NIEB local-FDR, and posterior-FDR comparisons;
- null and power phenotype generation from approved genotype data;
- per-gene power and paired-bootstrap summaries;
- checking aggregate outputs against the submitted supplemental values.

See [`analysis/README.md`](analysis/README.md) and
[`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md).

## Reference data included

`analysis/reference/` contains aggregate TSV exports from Supplemental Tables
S1--S8 and a YAML file of headline regression targets. It does **not** contain
individual-level data or the 1,501,636 Meta-SAIGE gene--phenotype input pairs.

## Data access and privacy

UK Biobank and All of Us individual-level data are controlled access and are not
included. The public repository should contain only code, synthetic examples,
and aggregate reference tables. See
[`docs/CONTROLLED_DATA.md`](docs/CONTROLLED_DATA.md).

## Testing

```bash
pytest
```

The test suite checks the Bayes-factor formula against numerical integration,
Bonferroni/local-FDR calibration, same-chromosome handling, correlation
attenuation, beta-zero fallback, posterior-FDR selection, external-support
rules, and degree-preserving rewiring.

## Method documentation

- [`docs/METHODS_MAPPING.md`](docs/METHODS_MAPPING.md): equation-to-code map
- [`docs/IMPLEMENTATION_NOTES.md`](docs/IMPLEMENTATION_NOTES.md): numerical details
- [`docs/API.md`](docs/API.md): Python API

## Citation

Citation metadata are provided in [`CITATION.cff`](CITATION.cff). Until the
article has a DOI, please cite the manuscript title and this repository version.

## License

MIT. The authors should confirm the final institutional licensing choice before
public release.
