# Controlled data and repository boundaries

This repository must not contain UK Biobank or All of Us individual-level data,
credentials, participant identifiers, or derived files that violate the
respective data-use agreements.

The public code is divided into three layers:

1. **Core NIEB:** consumes gene-level P values, a harmonized network, chromosome
   labels, and edge correlations. This layer is fully public and testable with
   synthetic data.
2. **Analysis wrappers:** reproduce the submitted analyses after approved users
   supply the controlled inputs and upstream SAIGE-GENE+ outputs.
3. **Reference summaries:** public, aggregate tables from the submitted
   supplemental workbook. They do not contain individual-level data.

Use `data/private/` and `data/raw/` only as local ignored directories. Never
remove those paths from `.gitignore` for convenience. Before pushing, run:

```bash
git status --ignored
find . -type f -size +10M
```

and inspect every untracked file.
