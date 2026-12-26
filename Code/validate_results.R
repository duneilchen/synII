#!/usr/bin/env Rscript
# Result verification
# Purpose: Compare generated data, marker scores and tables with full-precision references.

file <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file[1])))
source(file.path(script_dir, "utils.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- script_dir
context <- initialize_stage("validate_results", args)
checks <- list()
check <- function(label, passed, detail = "") {
  checks[[length(checks) +
    1L]] <<- data.table(
    check = label, passed = isTRUE(passed),
    detail = as.character(detail)
  )
}
compare <- function(label, actual_file, expected_file, keys) {
  actual <- fread(actual_file, check.names = FALSE)
  expected <- fread(expected_file, check.names = FALSE)
  if (!all(
    names(expected) %in%
      names(actual)
  )) {
    check(
      label, FALSE, paste(
        "Missing columns:", paste(
          setdiff(
          names(expected),
          names(actual)
        ),
          collapse = ", "
        )
      )
    )
    return(invisible(NULL))
  }
  keys <- intersect(keys, names(expected))
  if (!length(keys))
    keys <- names(expected)[1]
  setorderv(actual, keys)
  setorderv(expected, keys)
  valid <- nrow(actual) ==
    nrow(expected)
  largest <- 0
  mismatched <- character()
  if (valid)
    for (column in names(expected)) {
      x <- actual[[column]]
      y <- expected[[column]]
      if (is.numeric(x) &&
        is.numeric(y)) {
        same_missing <- identical(
          is.na(x),
          is.na(y)
        )
        finite <- is.finite(x) &
          is.finite(y)
        difference <- if (any(finite))
          max(abs(x[finite] - y[finite])) else 0
        same_infinite <- identical(
          x[!is.finite(x) &
          !is.na(x)],
          y[!is.finite(y) &
          !is.na(y)]
        )
        equal <- same_missing && same_infinite && difference < 1e-08
        largest <- max(largest, difference)
      } else {
        x <- as.character(x)
        y <- as.character(y)
        x[is.na(x)] <- ""
        y[is.na(y)] <- ""
        equal <- identical(x, y)
      }
      if (!equal)
        mismatched <- c(mismatched, column)
    }
  check(
    label, valid && !length(mismatched),
    paste0(
      "rows=", nrow(actual),
      "; max numeric difference=", format(largest, scientific = TRUE),
      if (length(mismatched))
        paste0("; mismatched fields: ", paste(mismatched, collapse = ", ")) else ""
    )
  )
}
for (file in c(
  "primary_spot_level_48h.csv", "primary_tester_means_48h.csv", "primary_paired_dataset_48h.csv"
)) {
  expected <- c(
    primary_spot_level_48h.csv = "01_Growth_measurements/colony_spots_48h.csv", primary_tester_means_48h.csv = "01_Growth_measurements/tester_state_means_48h.csv",
    primary_paired_dataset_48h.csv = "02_Paired_phenotypes/matched_backgrounds_48h.csv"
  )
  compare(
    file, result_path(context, paste0("data/", file)),
    file.path(context$root, "..", expected[file]),
    c("segregant_id", "environment", "tester_state", "spot_index")
  )
}
for (file in c(
  "qtl_full_sample_all_markers.csv", "qtl_common_cohort_all_markers.csv", "secondary_conditional_MgCl2_scan.csv"
)) {
  compare(
    file, result_path(context, paste0("tables/", file)),
    reference_path(context, paste0("primary_tables/", file)),
    c("environment", "marker")
  )
}
for (file in c(
  "Table1_covariate_adjusted_QTL.csv", "Table2_fixed_focal_effects.csv", "Main_tables_full_precision.csv"
)) {
  compare(
    file, result_path(context, paste0("main_tables/", file)),
    file.path(context$root, "reference/main_tables", file),
    c("Environment", "environment")
  )
}
index <- fread(file.path(context$root, "inputs/metadata/Supplementary_table_index.csv"))
keys <- list(
  S1 = c("environment", "haplotype"),
  S2 = "environment", S3 = "environment", S4 = c("environment", "response"),
  S5 = c("environment", "sensitivity"),
  S6 = c("environment", "source_plate"),
  S7 = "environment", S8 = "environment", S9 = c("condition", "construct"),
  S10 = c("condition", "construct"),
  S11 = c("condition", "previous_construct", "next_construct"),
  S12 = c("condition", "segregant_mate"),
  S13 = c("condition", "segregant_mate", "orf"),
  S14 = c("condition", "segregant_mate"),
  S15 = "contrast", S16 = c("gene", "contrast"),
  S17 = "layer", S18 = "gene", S19 = "environment", S20 = c("gene", "environment"),
  S21 = c("environment", "gene_id"),
  S22 = c("condition", "construct"),
  S23 = "gene", S24 = c("reference", "local_offset_bp"),
  S25 = c("marker1", "marker2"),
  S26 = c("environment", "marker"),
  S27 = "tester", S28 = c("gene", "environment", "normalization"),
  S29 = c("gene", "sample"),
  S30 = "construct", S31 = "segregant_id", S32 = "source_sample_id", S33 = c("mate_type", "plate_num", "well")
)
if (!"--full" %in% args) index <- index[!table %in% private_tables]
for (i in seq_len(nrow(index))) {
  table <- index$table[i]
  filename <- index$file[i]
  expected <- file.path(context$root, "reference/supplementary_tables", filename)
  if (table %in% private_tables) {
    expected <- file.path(context$root, "private_inputs/reference/supplementary_tables", filename)
    if (!file.exists(expected)) {
      message("Not compared (private reference unavailable): ", table)
      next
    }
  }
  mapped <- publication_schema(context, table, fread(expected))
  temp <- tempfile(fileext = ".csv")
  fwrite(mapped, temp, na = "NA")
  map <- fread(file.path(context$root, "inputs/metadata/table_column_map.csv"))[table == index$table[i]]
  key_columns <- keys[[table]]
  mapped_keys <- map[analysis_column %in% key_columns, publication_column]
  compare(table, result_path(context, paste0("supplementary_tables/", filename)), temp, mapped_keys)
  unlink(temp)
}
pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
metadata <- read_result(context, "data/primary_background_metadata.csv")
genotype <- load_genotype_cache(context)
check(
  "1008 backgrounds and 11623 complete markers", identical(
    dim(genotype$G),
    c(1008L, 11623L)
  ) &&
    !anyNA(genotype$G)
)
check("Final focal marker", identical(genotype$focal, context$config$focal_marker))
check(
  "Focal full-panel counts", sum(metadata$haplotype == "B") ==
    493L && sum(metadata$haplotype == "R") ==
    515L
)
check(
  "7056 expected background-environment records", nrow(pairs) ==
    7056L
)
check(
  "6924 complete matched pairs", sum(pairs$complete_pair) ==
    6924L
)
check(
  "Delta definition", max(
    abs(pairs$delta_mm2 - pairs$mean_mm2_synII + pairs$mean_mm2_BY4741),
    na.rm = TRUE
  ) <
    1e-11
)
if ("--full" %in% args) {
RNA <- load_RNA_cache(context)
check(
  "RNA count dimensions and retained genes", identical(
    dim(RNA$counts),
    c(6654L, 48L)
  ) &&
    sum(RNA$keep) ==
      6278L
)
check(
  "12 RNA backgrounds with 6 B and 6 R", length(RNA$ids) ==
    12L && sum(RNA$G) ==
    6L
)
}
semi <- read_result(context, "secondary/data/semisynthetic_paired_delta_all_backgrounds.csv")
check(
  "190 semisynthetic backgrounds", uniqueN(semi$segregant) ==
    190L && nrow(semi) ==
    7980L
)
calls <- unique(semi[, .(segregant, haplotype)])
check(
  "Semisynthetic final grouping 94 B and 96 R", sum(calls$haplotype == "B") ==
    94L && sum(calls$haplotype == "R") ==
    96L
)
current_scripts <- c(
  list.files(context$root, pattern = "[.]R$", full.names = TRUE),
  list.files(
    file.path(context$root, "R"),
    pattern = "[.]R$", full.names = TRUE
  ),
  list.files(
    file.path(context$root, "tests"),
    pattern = "[.]R$", full.names = TRUE
  ),
  list.files(
    file.path(context$root, "figures"),
    pattern = "[.]R$", full.names = TRUE
  )
)
check(
  "Current R scripts parse", all(
    vapply(
      current_scripts, function(file) {
        !inherits(
          try(
          parse(file),
          silent = TRUE
        ),
          "try-error"
        )
      }, logical(1)
    )
  )
)
host_pattern <- paste0("/", "Users/", "|/", "opt/working/")
check(
  "Current scripts have no fixed workstation paths", !any(
    vapply(
      current_scripts, function(file) any(grepl(host_pattern, readLines(file, warn = FALSE))),
      logical(1)
    )
  )
)
check(
  "All 21 requested analysis modules exist", length(list.files(context$root, pattern = "^[0-9]{2}_.*[.](R|sh)$")) ==
    21L
)
lock <- jsonlite::fromJSON(
  file.path(context$root, "renv.lock"),
  simplifyVector = FALSE
)
check(
  "Lockfile R version matches the validation runtime", identical(lock$R$Version, as.character(getRversion()))
)
for (package in names(lock$Packages)) {
  check(
    paste("Pinned package", package),
    identical(lock$Packages[[package]]$Version, as.character(packageDescription(package)$Version))
  )
}
manifest <- fread(file.path(context$root, "INPUT_MANIFEST.csv"))
for (i in seq_len(nrow(manifest))) {
  checksum <- digest::digest(
    file = file.path(context$root, manifest$file[i]),
    algo = "sha256", serialize = FALSE
  )
  check(
    paste("Input checksum", manifest$file[i]),
    identical(checksum, manifest$sha256[i])
  )
}
report <- rbindlist(checks)
write_result(context, report, "logs/validation_checks.csv")
jsonlite::write_json(
  list(
    checks_passed = sum(report$passed),
    checks_failed = sum(!report$passed),
    focal_marker = genotype$focal, full_sample_marker_scores = 81361L, common_cohort_marker_scores = 81361L,
    supplementary_tables_compared = sum(vapply(checks, function(x) x$check %in% index$table, logical(1))),
    all_permutations_rerun = FALSE, note = "Existing full null distributions are retained unless --recompute was used."
  ),
  result_path(context, "logs/validation_summary.json"),
  pretty = TRUE, auto_unbox = TRUE
)
print(report[passed == FALSE])
stopifnot(all(report$passed))
message(
  sum(report$passed),
  " checks passed."
)
finish_stage(context, "numerical consistency, inputs, syntax and environment validation")
