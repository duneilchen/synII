#!/usr/bin/env Rscript
# 06_QTL_common_cohort.R
#
# Purpose: Scan the common 912 backgrounds and synchronize permutations across
#   environments.
# Inputs: Modules 01, 03; archived common-cohort null maxima.
# Outputs: results/tables/qtl_common_cohort_all_markers.csv; studywide peaks and null
#   maxima.
# Requires: 01; 03
# Run: Rscript 06_QTL_common_cohort.R [package_directory] [--recompute]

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
  context <- initialize_stage("06_QTL_common_cohort", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  genotype <- load_genotype_cache(context)
  common <- Reduce(
    intersect, lapply(
      context$config$environments, function(env_name) {
        pairs[pairs$environment == env_name & pairs$complete_pair, segregant_id]
      }
    )
  )
  common <- genotype$ids[genotype$ids %in% common]
  stopifnot(
    length(common) ==
      912L
  )
  if (context$recompute) {
    set.seed(context$config$seed + 100L)
    permutation_index <- replicate(context$config$permutations, sample.int(length(common)))
    null_by_environment <- list()
  } else {
    saved_null <- read_reference(context, "primary_tables/qtl_common_cohort_permutation_maxima.csv")
    stopifnot(
      nrow(saved_null) ==
        1000L
    )
  }
  scans <- list()
  peaks <- list()
  for (env_name in context$config$environments) {
    fit <- prepare_qtl_model(pairs[pairs$environment == env_name & pairs$segregant_id %in% common], genotype)
    selected <- which.max(fit$LOD)
    scans[[env_name]] <- cbind(
      data.table(environment = env_name),
      genotype$markers[, .(marker, chr, pos)],
      LOD = fit$LOD, n = length(common)
    )
    peaks[[env_name]] <- data.table(
      environment = env_name, n = length(common),
      lead = genotype$markers$marker[selected], chr = genotype$markers$chr[selected],
      pos = genotype$markers$pos[selected], LOD = fit$LOD[selected]
    )
    if (context$recompute) {
      null_by_environment[[env_name]] <- permutation_maxima(fit, context$config$permutations, context$config$seed + 100L, permutation_index)
    }
    rm(fit)
    gc(FALSE)
  }
  if (context$recompute) {
    joint <- do.call(pmax, null_by_environment)
    null <- data.table(
      permutation = seq_along(joint),
      studywide_maxLOD = joint, as.data.table(null_by_environment)
    )
  } else {
    null <- saved_null
    joint <- null$studywide_maxLOD
  }
  peaks <- rbindlist(peaks)
  peaks[, `:=`(studywide_threshold95, unname(quantile(joint, 0.95)))]
  peaks[, `:=`(
    studywide_p, vapply(
      LOD, empirical_p, numeric(1),
      maxima = joint
    )
  )]
  peaks[, `:=`(significant_studywide, LOD > studywide_threshold95)]
  write_result(
    context, rbindlist(scans),
    "tables/qtl_common_cohort_all_markers.csv"
  )
  write_result(context, peaks, "tables/qtl_common_cohort_studywide_peaks.csv")
  write_result(context, peaks, "tables/S3_common_cohort_studywide_QTL.csv")
  write_result(context, null, "tables/qtl_common_cohort_permutation_maxima.csv")
  finish_stage(
    context, if (context$recompute)
      "new synchronized residual-permutation run" else "common-cohort scans refitted; existing synchronized null reused"
  )

}

if (sys.nframe() == 0L) main()
