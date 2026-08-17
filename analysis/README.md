# Analysis layer

The core package is independent of the manuscript-specific file layout. This
directory contains wrappers for the submitted analyses.

## Recommended order

1. `prepare_string_network.py`
2. `prepare_gene_chromosomes.py`
3. `prepare_meta_saige_pvalues.py`
4. `estimate_edge_correlations.py` using the 80 null replicate P values
5. `run_nieb_batch.py` for the 83 phenotypes
6. `validate_paper_counts.py`
7. sensitivity analyses:
   - `run_network_rewiring.py`
   - `run_channel_sensitivity.py`
   - `run_phenotype_permutation.py`
   - `compare_multiple_testing.py`

## Controlled-data simulations

`generate_binary_phenotypes.py` implements the null and power phenotype
equations after approved genotype, covariate, background, and annotation files
are supplied. It does not invoke SAIGE-GENE+; the upstream command template
explicitly leaves cohort-specific SAIGE configuration to the validated local
workflow.

## External support

`summarize_external_support.py` applies the six stated thresholds to a
harmonized long evidence table. The phenotype-to-disease mapping was manually
reviewed in the study and is not replaced by an automatic ontology mapper.

## Configuration

Copy `config/analysis.example.yaml` to a local ignored config and replace paths.
Never commit controlled data, tokens, cloud workspace identifiers, or participant
information.
