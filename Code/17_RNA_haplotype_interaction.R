#!/usr/bin/env Rscript
# 17_RNA_haplotype_interaction.R
#
# Purpose: Fit B/R expression interactions, all 924 exact allocations and environment
#   differences.
# Inputs: Module 15 paired expression matrices and gene models.
# Outputs: results/rnaseq/tables/RNA_genotype_interaction_all_genes.csv; summaries and
#   candidates.
# Requires: 15
# Run: Rscript 17_RNA_haplotype_interaction.R [package_directory]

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
  context <- initialize_stage("17_RNA_haplotype_interaction", args)

  RNA <- load_RNA_cache(context)
  results <- list()
  for (contrast in c("YPD", "MgCl2", "environment_difference")) {
    matrix <- if (contrast == "environment_difference")
      RNA$delta$MgCl2 - RNA$delta$YPD else RNA$delta[[contrast]]
    median <- if (contrast == "environment_difference")
      RNA$delta_median$MgCl2 - RNA$delta_median$YPD else RNA$delta_median[[contrast]]
    table <- fit_expression_matrix(matrix, RNA$G)
    table[, `:=`(
      contrast = contrast, retained = RNA$keep, q_BH_retained = NA_real_, q_exact_BH_retained = NA_real_
    )]
    table[retained == TRUE, `:=`(
      q_BH_retained = p.adjust(P_OLS, "BH"),
      q_exact_BH_retained = p.adjust(P_exact_label, "BH")
    )]
    table[, `:=`(beta_median_ratio, fit_expression_matrix(median, RNA$G)$beta_R_minus_B)]
    results[[contrast]] <- table
  }
  results <- rbindlist(results)
  results[, `:=`(q_BH_three_contrasts, NA_real_)]
  results[retained == TRUE, `:=`(q_BH_three_contrasts, p.adjust(P_OLS, "BH"))]
  results <- merge(results, RNA$gene_models, by = "gene", all.x = TRUE, sort = FALSE)
  results[, `:=`(
    local_chrXV_200kb, chromosome == "chr15" & start <= context$config$local_window[2] &
      end >= context$config$local_window[1]
  )]
  results[, `:=`(q_BH_local_200kb, NA_real_)]
  results[retained == TRUE & local_chrXV_200kb == TRUE, `:=`(q_BH_local_200kb, p.adjust(P_OLS, "BH")),
    by = contrast]
  summary <- results[, list(
    n_genes = .N, n_filtered = sum(retained),
    nominal_hits = sum(P_OLS[retained] < 0.05, na.rm = TRUE),
    OLS_BH_hits = sum(q_BH_retained < 0.05, na.rm = TRUE),
    exact_BH_hits = sum(q_exact_BH_retained < 0.05, na.rm = TRUE),
    minimum_q = min(q_BH_retained, na.rm = TRUE),
    normalization_sign_agreement = mean(
      sign(beta_R_minus_B[retained]) ==
        sign(beta_median_ratio[retained])
    )
  ),
    by = contrast]
  candidate <- results[gene %in% context$config$candidate_genes]
  candidate[, `:=`(
    symbol, names(context$config$candidate_genes)[match(gene, context$config$candidate_genes)]
  )]
  write_result(context, results, "rnaseq/tables/RNA_genotype_interaction_all_genes.csv")
  write_result(context, summary, "rnaseq/tables/RNA_interaction_summary.csv")
  write_result(context, candidate, "rnaseq/tables/candidate_haplotype_expression_interaction.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
