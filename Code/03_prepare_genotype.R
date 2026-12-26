#!/usr/bin/env Rscript
# 03_prepare_genotype.R
#
# Purpose: Match background IDs, encode B/R calls and check the complete genotype
#   matrix.
# Inputs: inputs/genotype/BYxRM_GenoData.txt; module 01 background metadata.
# Outputs: results/data/genotype_matrix.rds; results/tables/genotype_marker_qc.csv.
# Requires: 01
# Run: Rscript 03_prepare_genotype.R [package_directory]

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
  context <- initialize_stage("03_prepare_genotype", args)

  matrix <- fread(
    input_path(context, "genotype"),
    check.names = FALSE
  )
  markers <- matrix[[1]]
  genotype_ids <- names(matrix)[-1]
  by <- load_RData_object(
    input_path(context, "growth_BY"),
    "pheno_raw_BY4741"
  )
  ids <- names(by[[1]])
  stopifnot(
    !anyDuplicated(markers),
    !anyDuplicated(genotype_ids),
    setequal(ids, genotype_ids),
    context$config$focal_marker %in% markers
  )
  calls <- t(as.matrix(matrix[, -1, with = FALSE]))
  rownames(calls) <- genotype_ids
  calls <- calls[ids, , drop = FALSE]
  stopifnot(all(calls %in% c("B", "R")))
  G <- matrix(
    as.numeric(calls == "R"),
    nrow = length(ids),
    dimnames = list(ids, markers)
  )
  marker_info <- data.table(
    marker = markers, chr = as.integer(sub(".*_chr([0-9]+)_.*", "\\1", markers)),
    pos = as.numeric(sub(".*_chr[0-9]+_([0-9]+)_.*", "\\1", markers))
  )
  genotype <- list(G = G, ids = ids, markers = marker_info, focal = context$config$focal_marker)
  saveRDS(genotype, result_path(context, "data/genotype_matrix.rds"))
  metadata <- read_result(context, "data/primary_background_metadata.csv")
  stopifnot(
    identical(
      metadata$haplotype, unname(ifelse(G[metadata$segregant_id, genotype$focal] == 1, "R", "B"))
    )
  )
  marker_info[, `:=`(n_B, colSums(G == 0))]
  marker_info[, `:=`(n_R, colSums(G == 1))]
  write_result(context, marker_info, "tables/genotype_marker_qc.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
