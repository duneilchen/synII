#!/usr/bin/env Rscript
# 08_conditional_QTL.R
#
# Purpose: Scan MgCl2 while conditioning jointly on source coordinates and the focal
#   marker.
# Inputs: Modules 01, 03; archived matching conditional null maxima.
# Outputs: results/tables/secondary_conditional_MgCl2_scan.csv; summary and null maxima.
# Requires: 01; 03
# Run: Rscript 08_conditional_QTL.R [package_directory] [--recompute]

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
  context <- initialize_stage("08_conditional_QTL", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  genotype <- load_genotype_cache(context)
  fit <- prepare_qtl_model(
    pairs[environment == "Magnesium_Chloride" & complete_pair == TRUE], genotype, genotype$focal
  )
  if (context$recompute) {
    maxima <- permutation_maxima(fit, context$config$permutations, context$config$seed + 200L)
    null <- data.table(
      permutation = seq_along(maxima),
      maxLOD = maxima
    )
  } else {
    null <- read_reference(context, "primary_tables/secondary_conditional_permutation_maxima.csv")
    maxima <- null$maxLOD
    stopifnot(
      length(maxima) ==
        1000L
    )
  }
  selected <- which.max(fit$LOD)
  scan <- cbind(
    data.table(environment = "Magnesium_Chloride"),
    genotype$markers[, .(marker, chr, pos)],
    conditional_LOD = fit$LOD
  )
  summary <- data.table(
    environment = "Magnesium_Chloride", n = length(fit$response),
    nuisance_marker = genotype$focal, lead = genotype$markers$marker[selected], LOD = fit$LOD[selected],
    threshold95 = unname(quantile(maxima, 0.95)),
    empirical_p = empirical_p(fit$LOD[selected], maxima),
    B = length(maxima)
  )
  write_result(context, scan, "tables/secondary_conditional_MgCl2_scan.csv")
  write_result(context, summary, "tables/secondary_conditional_MgCl2_summary.csv")
  write_result(context, null, "tables/secondary_conditional_permutation_maxima.csv")
  finish_stage(
    context, if (context$recompute)
      "new matching-model residual-permutation run" else "conditional scan refitted; existing matching-model null reused"
  )

}

if (sys.nframe() == 0L) main()
