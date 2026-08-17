# Reproducibility guide

## Tier 1: software verification without controlled data

```bash
python -m pip install -e '.[dev]'
pytest
bash examples/run_quickstart.sh
```

This checks the closed-form Bayes factor, fixed-sum calibration, network-score
rules, BIC fallback, multiple-testing helpers, and degree preservation.

## Tier 2: core analysis from approved summary statistics

1. Prepare the 83-phenotype long P-value table.
2. Prepare harmonized STRING gene edges and a chromosome table.
3. Estimate retained-edge correlations from the 80 null replicate outputs.
4. Run `analysis/scripts/run_nieb_batch.py` with the primary config.
5. Compare headline counts with `validate_paper_counts.py`.

## Tier 3: complete simulation and sensitivity analyses

Approved users additionally need the UK Biobank 200k WES genotypes, covariates,
polygenic background term, variant annotations, and the exact SAIGE-GENE+
workflow. Generate phenotypes using `generate_binary_phenotypes.py`, run the
upstream test externally, then apply the null leave-one-out and power summary
scripts.

For the network-randomization analysis, the included script keeps Meta-SAIGE P
values fixed, rewires the edge set by degree-preserving swaps, permutes the
confidence-score multiset, recomputes new-pair correlations across the 83
phenotypes as stated in the submitted manuscript, and refits NIEB.

## Expected headline values

The aggregate targets are stored in `analysis/reference/paper_targets.yaml`.
They include 277 NIEB-prioritized pairs, 52 additions, six losses, 47 externally
supported additions, and the 99-network randomization summary. These values are
regression targets, not hard-coded outputs of the method.
