#!/usr/bin/env Rscript

# Descriptive nominal IHW comparator used in the manuscript. The covariate is
# phenotype-specific and data-derived, so this output should not be described as
# formal independent-hypothesis-weighting FDR control.

suppressPackageStartupMessages({
  library(IHW)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("usage: run_ihw.R INPUT.tsv OUTPUT.tsv")
}

input <- fread(args[[1]])
required <- c("phenotype", "gene", "p_value", "network_score")
missing <- setdiff(required, names(input))
if (length(missing) > 0) {
  stop(paste("missing columns:", paste(missing, collapse = ", ")))
}

result <- input[, {
  fit <- ihw(p_value ~ network_score, alpha = 0.05)
  data.table(
    gene = gene,
    ihw_adjusted_p = adj_pvalues(fit),
    ihw_weight = weights(fit),
    ihw_selected = adj_pvalues(fit) <= 0.05
  )
}, by = phenotype]

fwrite(result, args[[2]], sep = "\t")
