# Quickstart example

The example contains 50 synthetic genes, a small high-confidence edge list,
a chromosome map, and precomputed edge correlations. It is intended only to
exercise the software interface; it is not designed to reproduce a manuscript
result.

```bash
python -m pip install -e .
bash examples/run_quickstart.sh
```

The demonstration configuration uses a deliberately shortened beta grid so it
finishes immediately. Scientific analyses should use the manuscript defaults in
`analysis/config/analysis.example.yaml`.
