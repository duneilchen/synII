#!/usr/bin/env Rscript
# 19_RNA_sensitivity_analysis.R
#
# Purpose: Summarize normalization/TPM sensitivities and retain or refit
#   negative-binomial models.
# Inputs: Modules 15-18; archived full negative-binomial fits unless --recompute is set.
# Outputs: results/rnaseq/tables/RNA_*sensitivity*.csv; negative-binomial diagnostics.
# Requires: 15; 16; 17; 18
# Run: Rscript 19_RNA_sensitivity_analysis.R [package_directory] [--recompute] [--smoke]

script_dir <- local(
  {
    file <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(file))
      dirname(normalizePath(sub("^--file=", "", file[1]))) else getwd()
  }
)
source(file.path(script_dir, "utils.R"))

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) ||
    all(grepl("^--", args)))
    args <- c(script_dir, args)
  context <- initialize_stage("19_RNA_sensitivity_analysis", args)

  source(
    file.path(context$root, "R/negative_binomial.R"),
    local = TRUE
  )
  if (context$smoke) {
    fit_negative_binomial(
      context, unname(context$config$candidate_genes),
      "_smoke"
    )
  } else if (context$recompute) {
    fit_negative_binomial(context)
  } else {
    for (file in c("RNA_negative_binomial_count_sensitivity.csv", "RNA_negative_binomial_summary.csv")) {
      data <- read_reference(context, paste0("rnaseq/tables/", file))
      write_result(context, data, paste0("rnaseq/tables/", file))
    }
  }
  interaction <- read_result(context, "rnaseq/tables/RNA_genotype_interaction_all_genes.csv")
  normalization <- interaction[retained == TRUE, .(
    n_genes = .N, sign_agreement = mean(
      sign(beta_R_minus_B) ==
        sign(beta_median_ratio)
    )
  ),
    by = contrast]
  write_result(context, normalization, "rnaseq/tables/RNA_normalization_sensitivity_summary.csv")
  finish_stage(
    context, if (context$smoke)
      "new candidate-gene NB smoke fits; full fits not replaced" else if (context$recompute)
      "new complete gene-wise NB fits" else "normalization/TPM results computed; existing full NB fits retained"
  )

}

if (sys.nframe() == 0L) main()
