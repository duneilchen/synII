#!/usr/bin/env Rscript
# 15_RNA_preprocessing.R
#
# Purpose: Prepare the 6,654-gene count matrix, expression filter, logCPM and
#   median-ratio layers.
# Inputs: Supplied 48-library count matrix; module 03 focal calls; gene annotation.
# Outputs: results/rnaseq/data/: cache, library metadata, filter flags, paired contrasts
#   and PCA.
# Requires: 03
# Run: Rscript 15_RNA_preprocessing.R [package_directory]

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
  context <- initialize_stage("15_RNA_preprocessing", args)

  counts <- as.matrix(
    read.table(
      input_path(context, "counts"),
      header = TRUE, check.names = FALSE
    )
  )
  storage.mode(counts) <- "double"
  stopifnot(
    nrow(counts) ==
      6654L, ncol(counts) ==
      48L, !anyDuplicated(rownames(counts)),
    all(is.finite(counts)),
    all(counts >= 0)
  )
  alleles <- read_focal_genotypes(context)
  metadata <- data.frame(
    sample = colnames(counts),
    environment = sub("_.*", "", colnames(counts)),
    tester_state = ifelse(
      grepl("_BYx", colnames(counts)),
      "BY4741-derived", "synII-derived"
    ),
    segregant_id = sub(".*x", "", colnames(counts))
  )
  metadata$haplotype <- unname(alleles[metadata$segregant_id])
  metadata$library_reads <- colSums(counts)
  ids <- sort(unique(metadata$segregant_id))
  G <- as.numeric(alleles[ids] == "R")
  stopifnot(
    length(ids) ==
      12L, sum(G) ==
      6L, !anyNA(metadata$haplotype),
    !anyDuplicated(metadata[c("environment", "tester_state", "segregant_id")])
  )
  CPM <- sweep(
    counts, 2, colSums(counts),
    "/"
  ) *
    1e+06
  retained <- rowSums(CPM >= 1) >=
    12
  logCPM <- log2(
    sweep(
      counts + 0.5, 2, colSums(counts) +
        1, "/"
    ) *
      1e+06
  )
  positive <- rowSums(counts > 0) ==
    ncol(counts)
  geometric <- exp(rowMeans(log(counts[positive, , drop = FALSE])))
  factors <- apply(
    sweep(counts[positive, , drop = FALSE], 1, geometric, "/"),
    2, median
  )
  factors <- factors/exp(mean(log(factors)))
  median_log <- log2(sweep(counts + 0.5, 2, factors, "/"))
  metadata$median_ratio_size_factor <- factors
  gene_models <- read_gene_models(input_path(context, "gene_models"))
  delta <- delta_median <- list()
  for (environment in c("YPD", "MgCl2")) {
    delta[[environment]] <- paired_expression(logCPM, metadata, ids, environment)
    delta_median[[environment]] <- paired_expression(median_log, metadata, ids, environment)
  }
  prepared <- list(
    counts = counts, metadata = metadata, ids = ids, G = G, CPM = CPM, logCPM = logCPM,
    median_log = median_log, keep = retained, delta = delta, delta_median = delta_median,
    gene_models = gene_models
  )
  saveRDS(prepared, result_path(context, "rnaseq/data/RNA_prepared.rds"))
  write_result(context, metadata, "rnaseq/data/RNA_library_metadata.csv")
  write_result(
    context, data.table(
      gene = rownames(counts),
      CPM_ge1_libraries = rowSums(CPM >= 1),
      retained = retained
    ),
    "rnaseq/tables/RNA_expression_filter.csv"
  )
  long <- rbindlist(
    lapply(
      names(delta),
      function(environment) {
        matrix <- as.data.table(delta[[environment]])
        setnames(matrix, ids)
        matrix[, `:=`(gene, rownames(delta[[environment]]))]
        data <- melt(
          matrix, id.vars = "gene", variable.name = "segregant_id", value.name = "expression_delta_logCPM"
        )
        data[, `:=`(environment, environment)]
        data[, `:=`(haplotype, unname(alleles[as.character(segregant_id)]))]
        data
      }
    )
  )
  write_result(context, long, "rnaseq/data/RNA_paired_logCPM_contrasts.csv")
  principal <- prcomp(
    t(logCPM[retained, , drop = FALSE]),
    center = TRUE, scale. = FALSE
  )
  PCA <- cbind(metadata, PC1 = principal$x[, 1], PC2 = principal$x[, 2])
  write_result(context, PCA, "rnaseq/data/RNA_PCA_source_data.csv")
  stopifnot(
    sum(retained) ==
      6278L
  )
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
