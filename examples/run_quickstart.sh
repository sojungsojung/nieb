#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
rm -rf examples/output
nieb fit \
  --pvalues examples/input/gene_pvalues.tsv \
  --edges examples/input/string_edges.tsv \
  --chromosomes examples/input/gene_chromosomes.tsv \
  --correlations examples/input/edge_correlations.tsv \
  --config examples/config.quickstart.yaml \
  --phenotype synthetic_example \
  --all-contributions \
  --output-dir examples/output \
  --prefix synthetic
printf 'Wrote example outputs to %s\n' "$ROOT/examples/output"
