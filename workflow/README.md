# Snakemake workflow

Run from this directory after copying the example config to a local file and
updating its paths:

```bash
snakemake --snakefile Snakefile --cores 1
```

The default target estimates null edge correlations and runs the primary
83-phenotype NIEB batch. Controlled inputs are deliberately absent.

The supplied Snakefile is a transparent starting point rather than a cluster-
specific production profile. Add local resource declarations, containers, and
scheduler settings outside the public repository.
