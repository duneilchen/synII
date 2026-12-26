#!/usr/bin/env Rscript
# 05_QTL_permutation.R
#
# Purpose: Calibrate each environment using 1,000 Freedman-Lane residual permutations.
# Inputs: Modules 01, 03, 04; archived full-sample null maxima in
#   reference/primary_tables/.
# Outputs: results/tables/qtl_full_sample_peaks.csv;
#   qtl_full_sample_permutation_maxima.csv.
# Requires: 01; 03; 04
# Run: Rscript 05_QTL_permutation.R [package_directory] [--recompute]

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
  context <- initialize_stage("05_QTL_permutation", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  scan <- read_result(context, "tables/qtl_full_sample_all_markers.csv")
  genotype <- load_genotype_cache(context)
  if (!context$recompute) {
    null <- read_reference(context, "primary_tables/qtl_full_sample_permutation_maxima.csv")
    stopifnot(all(null[, .N, by = environment]$N == 1000L))
  } else null <- data.table()
  peaks <- list()
  for (i in seq_along(context$config$environments)) {
    env_name <- context$config$environments[i]
    seed <- context$config$seed + i
    if (context$recompute) {
      fit <- prepare_qtl_model(pairs[pairs$environment == env_name & pairs$complete_pair], genotype)
      values <- permutation_maxima(fit, context$config$permutations, seed)
      null <- rbind(
        null, data.table(
          environment = env_name, replicate = seq_along(values),
          maxLOD = values
        )
      )
      rm(fit)
      gc(FALSE)
    } else values <- null[null$environment == env_name, maxLOD]
    selected <- scan[scan$environment == env_name][which.max(LOD)]
    peaks[[env_name]] <- data.table(
      environment = env_name, n = selected$n, lead = selected$marker, chr = selected$chr,
      pos = selected$pos, LOD = selected$LOD, threshold95 = unname(quantile(values, 0.95)),
      threshold99 = unname(quantile(values, 0.99)),
      empirical_p = empirical_p(selected$LOD, values),
      B = length(values),
      seed = seed
    )
  }
  write_result(
    context, rbindlist(peaks),
    "tables/qtl_full_sample_peaks.csv"
  )
  write_result(context, null, "tables/qtl_full_sample_permutation_maxima.csv")
  finish_stage(
    context, if (context$recompute)
      "new residual-permutation run" else "observed scans refitted; existing null maxima reused"
  )

}

if (sys.nframe() == 0L) main()
