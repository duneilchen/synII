#!/usr/bin/env Rscript
# XAEM input manifest
# Purpose: Create the sample manifest without inventing a 96-record to 48-library merge.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(
  length(args) ==
    2L
)
samples <- read.csv(args[1], stringsAsFactors = FALSE, check.names = FALSE)
required <- c("id", "group", "fq1", "fq2")
stopifnot(
  all(required %in% names(samples)),
  !anyDuplicated(samples$id),
  all(samples$group %in% c("BY", "synII"))
)
manifest <- samples[, required]
write.table(manifest, args[2], sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(
  "Prepared ", nrow(manifest),
  " source sequencing records"
)
