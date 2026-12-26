#!/usr/bin/env Rscript
# 01_prepare_growth_data.R
#
# Purpose: Read colony areas, average available spatial measurements and form matched
#   differences.
# Inputs: inputs/growth/*.Rdata; final focal genotype row.
# Outputs: results/data/primary_*_48h.csv; background metadata; all-1008 missingness
#   counts.
# Requires: None
# Run: Rscript 01_prepare_growth_data.R [package_directory]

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
  context <- initialize_stage("01_prepare_growth_data", args)

  by <- load_RData_object(
    input_path(context, "growth_BY"),
    "pheno_raw_BY4741"
  )
  syn <- load_RData_object(
    input_path(context, "growth_synII"),
    "pheno_raw_synII"
  )
  environments <- context$config$environments
  stopifnot(
    identical(
      names(by),
      environments
    ),
    identical(
      names(syn),
      environments
    )
  )
  ids <- names(by[[1]])
  stopifnot(
    length(ids) ==
      1008L, !anyDuplicated(ids)
  )
  stopifnot(
    all(
      vapply(
        c(by, syn),
        function(x) setequal(
          names(x),
          ids
        ),
        logical(1)
      )
    )
  )

  # Coordinates describe the 96-well source layout; spots occupy 2 x 2 blocks.
  alleles <- read_focal_genotypes(context)
  metadata <- data.table(
    segregant_id = ids, source_plate = sub("_.*", "", ids),
    source_well = as.integer(sub(".*_", "", ids))
  )
  metadata[, `:=`(source_row, ceiling(source_well/12))]
  metadata[, `:=`(source_col, (source_well - 1L)%%12L + 1L)]
  metadata[, `:=`(haplotype, unname(alleles[segregant_id]))]
  stopifnot(all(metadata$haplotype %in% c("B", "R")))
  spots <- rbindlist(
    lapply(
      environments, function(environment) {
        rbindlist(
          lapply(
          c("BY4741", "synII"),
          function(state) {
            measurements <- if (state == "BY4741")
            by[[environment]] else syn[[environment]]
            stopifnot(
            all(
              vapply(measurements, length, integer(1)) ==
              4L
            )
          )
            data.table(
            segregant_id = rep(ids, each = 4),
            environment = environment, tester_state = state, spot_index = rep(1:4, length(ids)),
            colony_area_mm2 = unlist(measurements[ids], use.names = FALSE)
          )
          }
        )
        )
      }
    )
  )
  stopifnot(
    !any(
      !is.finite(spots$colony_area_mm2) &
        !is.na(spots$colony_area_mm2)
    )
  )
  spots <- merge(spots, metadata, by = "segregant_id", sort = FALSE)
  spots[, `:=`(measurement_row_384, 2 * (source_row - 1) + ifelse(spot_index <= 2, 1, 2))]
  spots[, `:=`(measurement_col_384, 2 * (source_col - 1) + ifelse(spot_index%%2 == 1, 1, 2))]
  spots[, `:=`(sector_384, (measurement_row_384 - 1) * 24 + measurement_col_384 - 1)]
  means <- spots[, list(
    n_spots = sum(is.finite(colony_area_mm2)),
    mean_mm2 = mean_available(colony_area_mm2),
    sd_spots = sd(colony_area_mm2, na.rm = TRUE)
  ),
    by = .(segregant_id, environment, tester_state)]
  pairs <- dcast(
    means, segregant_id + environment ~ tester_state, value.var = c("n_spots", "mean_mm2", "sd_spots")
  )
  pairs <- merge(pairs, metadata, by = "segregant_id", sort = FALSE)
  pairs[, `:=`(delta_mm2, mean_mm2_synII - mean_mm2_BY4741)]
  pairs[, `:=`(complete_pair, is.finite(delta_mm2))]
  pairs[, `:=`(complete_four_spots, n_spots_BY4741 == 4 & n_spots_synII == 4)]
  pairs[, `:=`(
    log_ratio, ifelse(
      mean_mm2_synII > 0 & mean_mm2_BY4741 > 0, log(mean_mm2_synII/mean_mm2_BY4741),
      NA_real_
    )
  )]
  pairs[, `:=`(relative_change, mean_mm2_synII/mean_mm2_BY4741 - 1)]
  setorderv(pairs, c("environment", "segregant_id"))
  missingness <- pairs[, list(
    n_expected = .N, n_BY_available = sum(n_spots_BY4741 > 0),
    n_syn_available = sum(n_spots_synII > 0),
    n_complete_pair = sum(complete_pair),
    n_excluded_pair = sum(!complete_pair),
    n_four_spots_both = sum(complete_four_spots),
    n_BY_spots = sum(n_spots_BY4741),
    n_syn_spots = sum(n_spots_synII)
  ),
    by = .(environment, haplotype)]
  write_result(context, spots, "data/primary_spot_level_48h.csv")
  write_result(context, means, "data/primary_tester_means_48h.csv")
  write_result(context, pairs, "data/primary_paired_dataset_48h.csv")
  write_result(context, metadata, "data/primary_background_metadata.csv")
  write_result(context, missingness, "tables/missingness_all1008_by_haplotype.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
