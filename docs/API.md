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
- `nieb.correlations.estimate_edge_correlations`: edge correlations from null
  replicates;
- `nieb.network_stats.summarize_network_topology`: descriptive topology.

Command-line help:

```bash
nieb --help
nieb fit --help
nieb batch --help
nieb estimate-correlations --help
```
