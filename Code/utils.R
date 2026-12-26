#!/usr/bin/env Rscript
# Shared analysis utilities
# Purpose: File handling, model projections, calibration and statistical helpers.

suppressPackageStartupMessages(library(data.table))
options(stringsAsFactors = FALSE, warn = 1)

# Stage setup and reproducible execution records -----------------------------
initialize_stage <- function(stage, args = commandArgs(trailingOnly = TRUE)) {
  positional <- args[!grepl("^--", args)]
  root <- if (length(positional))
    positional[1] else getwd()
  root <- normalizePath(root, mustWork = TRUE)
  config <- source(
    file.path(root, "config.R"),
    local = new.env()
  )$value
  override <- grep("^--permutations=", args, value = TRUE)
  if (length(override)) {
    config$permutations <- as.integer(sub("^--permutations=", "", override[1]))
  }
  stopifnot(
    is.finite(config$permutations),
    config$permutations > 0
  )
  context <- list(
    root = root, config = config, stage = stage, recompute = "--recompute" %in% args,
    smoke = "--smoke" %in% args, args = args, started = Sys.time()
  )
  for (folder in c(
    "data", "tables", "logs", "secondary/data", "secondary/tables", "rnaseq/data", "rnaseq/tables"
  )) {
    dir.create(
      file.path(root, "results", folder),
      recursive = TRUE, showWarnings = FALSE
    )
  }
  message("Starting ", stage, "; root: ", root)
  context
}

# Package-relative input/output paths ----------------------------------------
input_path <- function(context, key) {
  file.path(context$root, context$config$files[[key]])
}

result_path <- function(context, file) {
  file.path(context$root, "results", file)
}

read_result <- function(context, file) {
  path <- result_path(context, file)
  if (!file.exists(path))
    stop("Required preceding-stage output is absent: ", file)
  fread(path, check.names = FALSE, showProgress = FALSE)
}

write_result <- function(context, data, file) {
  path <- result_path(context, file)
  dir.create(
    dirname(path),
    recursive = TRUE, showWarnings = FALSE
  )
  fwrite(
    as.data.table(data),
    path, na = "NA"
  )
  invisible(path)
}

# Record elapsed time, result status and actual session information -----------
finish_stage <- function(context, mode = "deterministic computation") {
  status <- data.table(
    stage = context$stage, mode = mode, started = format(context$started, tz = "UTC", usetz = TRUE),
    elapsed_seconds = as.numeric(difftime(Sys.time(), context$started, units = "secs"))
  )
  write_result(context, status, paste0("logs/", context$stage, "_status.csv"))
  writeLines(
    capture.output(sessionInfo()),
    file.path(context$root, "sessionInfo.txt")
  )
  writeLines(
    capture.output(sessionInfo()),
    result_path(context, paste0("logs/", context$stage, "_sessionInfo.txt"))
  )
  message("Completed ", context$stage, " (", mode, ")")
}


# Raw objects and marker metadata --------------------------------------------
load_RData_object <- function(file, object) {
  environment <- new.env(parent = emptyenv())
  load(file, envir = environment)
  if (!exists(object, envir = environment, inherits = FALSE)) {
    stop("Object ", object, " is absent from ", basename(file))
  }
  get(object, envir = environment, inherits = FALSE)
}

read_focal_genotypes <- function(context) {
  row <- fread(
    input_path(context, "focal_genotype"),
    check.names = FALSE
  )
  stopifnot(
    nrow(row) ==
      1L, row[[1]] == context$config$focal_marker
  )
  setNames(
    as.character(unlist(row[, -1, with = FALSE])),
    names(row)[-1]
  )
}

load_genotype_cache <- function(context) {
  path <- result_path(context, "data/genotype_matrix.rds")
  if (!file.exists(path))
    stop("Run 03_prepare_genotype.R first")
  readRDS(path)
}

coordinate_design <- function(data) {
  model.matrix(
    ~factor(source_plate) +
      factor(source_row) +
      factor(source_col),
    data = data
  )
}


# Summary statistics ---------------------------------------------------------
mean_available <- function(x) {
  x <- x[is.finite(x)]
  if (length(x))
    mean(x) else NA_real_
}

mean_interval <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3L) {
    return(
      list(
        n = n, mean = if (n) mean(x) else NA_real_,
        se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_
      )
    )
  }
  estimate <- mean(x)
  se <- sd(x)/sqrt(n)
  critical <- qt(0.975, n - 1L)
  list(
    n = n, mean = estimate, se = se, lo = estimate - critical * se, hi = estimate + critical *
      se, p = if (se > 0) 2 * pt(
      -abs(estimate/se),
      n - 1L
    ) else NA_real_
  )
}


# Joint-covariate QTL regression and Freedman-Lane calibration -----------------
prepare_qtl_model <- function(data, genotype, nuisance_marker = NULL) {
  data <- copy(data[order(match(segregant_id, genotype$ids))])
  markers <- genotype$G[data$segregant_id, , drop = FALSE]
  design <- coordinate_design(data)
  if (!is.null(nuisance_marker)) {
    design <- cbind(design, markers[, nuisance_marker, drop = FALSE])
  }
  decomposition <- qr(design)
  basis <- qr.Q(decomposition)[,
    seq_len(decomposition$rank),
    drop = FALSE]
  marker_residuals <- markers - basis %*% crossprod(basis, markers)
  marker_ss <- colSums(marker_residuals^2)
  marker_ss[marker_ss < 1e-12] <- NA_real_
  response <- data$delta_mm2
  residuals <- response - as.vector(basis %*% crossprod(basis, response))
  partial_r2 <- as.vector(crossprod(marker_residuals, residuals))^2/(marker_ss *
    sum(residuals^2))
  lod <- length(response)/2 *
    log10(1/pmax(1 - partial_r2, 1e-14))
  list(
    data = data, design = design, Q = basis, M = marker_residuals, marker_ss = marker_ss,
    response = response, residuals = residuals, LOD = lod
  )
}

permutation_maxima <- function(fit, number, seed, shared_index = NULL, batch_size = 100L) {
  set.seed(seed)
  n <- length(fit$response)
  if (is.null(shared_index))
    shared_index <- replicate(number, sample.int(n))
  stopifnot(
    identical(
      dim(shared_index),
      c(n, as.integer(number))
    )
  )
  maxima <- numeric(number)
  for (first in seq.int(1L, number, by = batch_size)) {
    columns <- first:min(first + batch_size - 1L, number)
    residuals <- matrix(fit$residuals[shared_index[, columns]], nrow = n)
    residuals <- residuals - fit$Q %*% crossprod(fit$Q, residuals)
    r2 <- crossprod(fit$M, residuals)^2/(fit$marker_ss %o%
      colSums(residuals^2))
    lod <- n/2 * log10(1/pmax(1 - r2, 1e-14))
    maxima[columns] <- apply(lod, 2, max, na.rm = TRUE)
  }
  maxima
}


# Fixed-marker coefficient and uncertainty estimates --------------------------
fit_focal_effect <- function(data, genotype, response = "delta_mm2", marker = genotype$focal) {
  design <- cbind(
    coordinate_design(data),
    R = genotype$G[data$segregant_id, marker]
  )
  observed <- is.finite(data[[response]])
  design <- design[observed, , drop = FALSE]
  y <- data[[response]][observed]
  fit <- lm.fit(design, y)
  parameter <- ncol(design)
  df <- nrow(design) -
    fit$rank
  stopifnot(fit$rank == parameter, df > 0)
  inverse <- chol2inv(qr.R(fit$qr))
  beta <- unname(fit$coefficients[parameter])
  se <- sqrt(inverse[parameter, parameter] * sum(fit$residuals^2)/df)
  leverage <- rowSums((design %*% inverse) * design)
  adjusted <- fit$residuals/pmax(1 - leverage, 1e-05)
  hc3 <- inverse %*% crossprod(design, design * adjusted^2) %*%
    inverse
  robust_se <- sqrt(hc3[parameter, parameter])
  critical <- qt(0.975, df)
  data.table(
    n = length(y),
    n_B = sum(design[, parameter] == 0),
    n_R = sum(design[, parameter] == 1),
    beta = beta, se = se, ci_low = beta - critical * se, ci_high = beta + critical *
      se, p = 2 * pt(
      -abs(beta/se),
      df
    ),
    hc3_se = robust_se, hc3_low = beta - critical * robust_se, hc3_high = beta + critical *
      robust_se, hc3_p = 2 * pt(
      -abs(beta/robust_se),
      df
    ),
    df = df
  )
}

reference_path <- function(context, relative) {
  map <- c(
    "primary_tables/qtl_full_sample_permutation_maxima.csv" = "../03_QTL_scan_statistics/full_sample/qtl_full_sample_permutation_maxima.csv",
    "primary_tables/qtl_common_cohort_permutation_maxima.csv" = "../03_QTL_scan_statistics/common_cohort/qtl_common_cohort_permutation_maxima.csv",
    "primary_tables/secondary_conditional_permutation_maxima.csv" = "../03_QTL_scan_statistics/conditional_MgCl2/secondary_conditional_permutation_maxima.csv",
    "primary_tables/qtl_full_sample_all_markers.csv" = "../03_QTL_scan_statistics/full_sample/qtl_full_sample_all_markers.csv",
    "primary_tables/qtl_common_cohort_all_markers.csv" = "../03_QTL_scan_statistics/common_cohort/qtl_common_cohort_all_markers.csv",
    "primary_tables/secondary_conditional_MgCl2_scan.csv" = "../03_QTL_scan_statistics/conditional_MgCl2/secondary_conditional_MgCl2_scan.csv",
    "metadata/candidate_gene_evidence.csv" = "../04_Metadata/candidate_gene_evidence.csv"
  )
  path <- if (relative %in% names(map)) unname(map[relative]) else if (startsWith(relative, "rnaseq/")) file.path("private_inputs/reference", relative) else file.path("reference", relative)
  file.path(context$root, path)
}

read_reference <- function(context, relative) {
  path <- reference_path(context, relative)
  if (!file.exists(path)) stop("Required reference file absent: ", relative)
  fread(path, check.names = FALSE)
}

publication_schema <- function(context, id, data) {
  map <- fread(file.path(context$root, "inputs/metadata/table_column_map.csv"))
  columns <- map[table == id]
  missing <- setdiff(columns$analysis_column, names(data))
  if (length(missing)) stop(id, ": missing fields: ", paste(missing, collapse = ", "))
  out <- copy(data[, columns$analysis_column, with = FALSE])
  setnames(out, columns$publication_column)
  out
}

private_tables <- c("S15", "S16", "S17", "S18", "S19", "S20", "S28", "S29", "S31", "S32")

empirical_p <- function(observed, maxima) {
  (1 + sum(maxima >= observed))/(length(maxima) +
    1)
}


# Paired RNA expression and gene annotation -----------------------------------
load_RNA_cache <- function(context) {
  readRDS(result_path(context, "rnaseq/data/RNA_prepared.rds"))
}

paired_expression <- function(matrix, metadata, ids, environment) {
  by <- metadata[metadata$environment == environment & metadata$tester_state == "BY4741-derived",
    ]
  syn <- metadata[metadata$environment == environment & metadata$tester_state == "synII-derived",
    ]
  matrix[, syn$sample[match(ids, syn$segregant_id)],
    drop = FALSE] - matrix[, by$sample[match(ids, by$segregant_id)],
    drop = FALSE]
}

fit_expression_matrix <- function(matrix, genotype) {
  n_R <- sum(genotype == 1)
  n_B <- sum(genotype == 0)
  weights <- ifelse(genotype == 1, 1/n_R, -1/n_B)
  allocations <- combn(
    length(genotype),
    n_R
  )
  exact_weights <- matrix(
    -1/n_B, length(genotype),
    ncol(allocations)
  )
  for (j in seq_len(ncol(exact_weights))) {
    exact_weights[allocations[, j], j] <- 1/n_R
  }
  beta <- as.numeric(matrix %*% weights)
  mean_B <- rowMeans(matrix[, genotype == 0, drop = FALSE])
  mean_R <- rowMeans(matrix[, genotype == 1, drop = FALSE])
  rss <- rowSums((matrix[, genotype == 0, drop = FALSE] - mean_B)^2) +
    rowSums((matrix[, genotype == 1, drop = FALSE] - mean_R)^2)
  df <- length(genotype) -
    2L
  se <- sqrt(rss/df * (1/n_R + 1/n_B))
  exact <- matrix %*% exact_weights
  data.table(
    gene = rownames(matrix),
    beta_R_minus_B = beta, se = se, CI_low = beta - qt(0.975, df) *
      se, CI_high = beta + qt(0.975, df) *
      se, P_OLS = 2 * pt(
      abs(beta/se),
      df, lower.tail = FALSE
    ),
    P_exact_label = rowMeans(
      abs(exact) >=
        abs(beta) -
          1e-12
    ),
    n_B = n_B, n_R = n_R
  )
}

read_gene_models <- function(file) {
  lines <- readLines(file, warn = FALSE)
  first_fasta <- grep("^##FASTA", lines)
  if (length(first_fasta))
    lines <- lines[seq_len(first_fasta[1] - 1L)]
  lines <- lines[!grepl("^#", lines) &
    nzchar(lines)]
  gff <- fread(
    text = paste(lines, collapse = "\n"),
    sep = "\t", header = FALSE, quote = "", fill = TRUE
  )
  gff <- gff[V3 == "gene"]
  gene <- sub(".*(?:^|;)Name=([^;]+).*", "\\1", gff$V9, perl = TRUE)
  keep <- gene != gff$V9 & !duplicated(gene)
  data.table(gene = gene[keep], chromosome = gff$V1[keep], start = gff$V4[keep], end = gff$V5[keep])
}
