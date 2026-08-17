#!/usr/bin/env bash
set -euo pipefail

# TEMPLATE ONLY. NIEB begins from gene-level P values and does not replace the
# upstream SAIGE-GENE+ analysis. Fill in paths and options appropriate to the
# approved UK Biobank environment and the SAIGE-GENE+ release used in the study.
# Do not commit controlled data or credentials to GitHub.

: "${SAIGE_DIR:?Set SAIGE_DIR}"
: "${PLINK_PREFIX:?Set PLINK_PREFIX}"
: "${PHENO_FILE:?Set PHENO_FILE}"
: "${SAMPLE_ID_COL:?Set SAMPLE_ID_COL}"
: "${PHENO_COL:?Set PHENO_COL}"
: "${COVAR_COLS:?Set COVAR_COLS}"
: "${OUTPUT_PREFIX:?Set OUTPUT_PREFIX}"

cat <<EOF
This template intentionally does not hard-code Step 1/Step 2 commands because
input formats, sparse-GRM construction, masks, annotation groups, and cluster
resources are cohort-specific. Run the validated SAIGE-GENE+ workflow used by
your group, then convert its gene-level output to columns:

  phenotype    gene    p_value

Use analysis/scripts/prepare_meta_saige_pvalues.py or a project-specific
converter before running NIEB.
EOF
