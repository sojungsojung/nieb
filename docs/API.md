# Python API

```python
import pandas as pd
from nieb import NIEBConfig, fit_nieb

result = fit_nieb(
    pvalues=pd.read_csv("pvalues.tsv", sep="\t"),
    edges=pd.read_csv("string_edges.tsv", sep="\t"),
    chromosomes=pd.read_csv("gene_chromosomes.tsv", sep="\t"),
    correlations=pd.read_csv("edge_correlations.tsv", sep="\t"),
    config=NIEBConfig(),
    phenotype="type 2 diabetes",
    return_all_contributions=True,
)

result.table.to_csv("gene_results.tsv", sep="\t", index=False)
print(result.fit_summary)
```

Main public functions:

- `nieb.fit_nieb`: one phenotype;
- `nieb.batch.fit_nieb_batch`: multiple phenotypes;
- `nieb.fit_global_eb`: no-network shared-prior comparator;
- `nieb.correlations.estimate_edge_correlations`;
- `nieb.rewiring.rewire_edge_table`;
- `nieb.permutation.phenotype_label_permutation`;
- `nieb.external_support.summarize_external_support`;
- `nieb.simulation`: phenotype-generation helpers.

Command-line help:

```bash
nieb --help
nieb fit --help
nieb batch --help
nieb estimate-correlations --help
```
