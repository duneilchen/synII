#!/usr/bin/env Rscript
# 04_QTL_scan.R
#
# Purpose: Fit marker regression jointly with categorical source plate, row and column.
# Inputs: Module 01 paired growth; module 03 genotype cache.
# Outputs: results/tables/qtl_full_sample_all_markers.csv; coordinate-residualized
#   paired values.
# Requires: 01; 03
# Run: Rscript 04_QTL_scan.R [package_directory]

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
  context <- initialize_stage("04_QTL_scan", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  genotype <- load_genotype_cache(context)
  scans <- list()
  residuals <- list()
  for (env_name in context$config$environments) {
    data <- pairs[pairs$environment == env_name & pairs$complete_pair]
    fit <- prepare_qtl_model(data, genotype)
    scans[[env_name]] <- cbind(
      data.table(environment = env_name),
      genotype$markers[, .(marker, chr, pos)],
      LOD = fit$LOD, n = nrow(data)
    )
    adjusted <- copy(fit$data)
    by <- adjusted$mean_mm2_BY4741
    syn <- adjusted$mean_mm2_synII
    adjusted[, `:=`(delta_coordinate_residual_mm2, fit$residuals)]
    adjusted[, `:=`(
      delta_corrected_sameX_difference_mm2, syn - as.vector(fit$Q %*% crossprod(fit$Q, syn)) -
        (by - as.vector(fit$Q %*% crossprod(fit$Q, by)))
    )]
    stopifnot(
      max(
        abs(adjusted$delta_coordinate_residual_mm2 - adjusted$delta_corrected_sameX_difference_mm2)
      ) <
        1e-10
    )
    residuals[[env_name]] <- adjusted
    message(
      env_name, ": n=", nrow(data),
      "; maximum LOD=", max(fit$LOD)
    )
    rm(fit)
    gc(FALSE)
  }
  write_result(
    context, rbindlist(scans),
    "tables/qtl_full_sample_all_markers.csv"
  )
  write_result(
    context, rbindlist(residuals),
    "data/primary_paired_adjusted_48h.csv"
  )
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
