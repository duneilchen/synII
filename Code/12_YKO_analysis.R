#!/usr/bin/env Rscript
# 12_YKO_analysis.R
#
# Purpose: Reconstruct deletion-cross wells, merge ORFs and test direct BY-control
#   contrasts.
# Inputs: 75 raw colony TSVs; two source-map workbooks; selected backgrounds; module 03.
# Outputs: results/secondary/data/yko_ORF_by_background_contrasts.csv; direct contrasts
#   and families.
# Requires: 03
# Run: Rscript 12_YKO_analysis.R [package_directory]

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
  context <- initialize_stage("12_YKO_analysis", args)

  suppressPackageStartupMessages(library(readxl))
  source(
    file.path(context$root, "R/yko_reconstruction.R"),
    local = TRUE
  )
  reconstruction <- reconstruct_yko(context)
  genotype <- load_genotype_cache(context)
  yko <- copy(reconstruction$yko)
  yko[, `:=`(haplotype, ifelse(genotype$G[segregant_id, genotype$focal] == 1, "R", "B"))]
  selected <- copy(reconstruction$seg)
  selected[, `:=`(haplotype, ifelse(genotype$G[segregant_id, genotype$focal] == 1, "R", "B"))]
  contrasts <- yko[, .(
    effect = mean(effect_vs_BY4741, na.rm = TRUE),
    effect_vs_synII = mean(effect_vs_synII, na.rm = TRUE),
    n_wells = .N
  ),
    by = .(condition, segregant_mate, orf, segregant_id, haplotype)]
  effects <- contrasts[is.finite(effect),
    mean_interval(effect),
    by = .(condition, segregant_mate, orf)]
  effects[, `:=`(eligible = n >= context$config$minimum_YKO_backgrounds, q = NA_real_)]
  effects[eligible == TRUE, `:=`(q, p.adjust(p, "BH")),
    by = .(condition, segregant_mate)]
  families <- effects[, .(
    n_observed_ORFs = .N, n_tests = sum(eligible),
    n_FDR05 = sum(q < 0.05, na.rm = TRUE),
    minimum_n = min(n),
    maximum_n = max(n),
    median_effect = median(mean)
  ),
    by = .(condition, segregant_mate)]
  saveRDS(reconstruction, result_path(context, "secondary/data/YKO_reconstruction.rds"))
  write_result(context, selected, "secondary/tables/yko_selected_backgrounds_chrXV.csv")
  write_result(context, contrasts, "secondary/data/yko_ORF_by_background_contrasts.csv")
  write_result(context, effects, "secondary/tables/yko_direct_BY_contrast_all_ORFs.csv")
  write_result(context, families, "secondary/tables/yko_direct_contrast_test_families.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
