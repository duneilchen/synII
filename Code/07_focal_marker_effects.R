#!/usr/bin/env Rscript
# 07_focal_marker_effects.R
#
# Purpose: Estimate focal effects, conventional/HC3 intervals and component-state
#   sensitivities.
# Inputs: Module 01 paired growth; module 03 genotype cache.
# Outputs: results/tables/focal_*.csv; state_decomposition_and_scale_sensitivity.csv.
# Requires: 01; 03
# Run: Rscript 07_focal_marker_effects.R [package_directory]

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
  context <- initialize_stage("07_focal_marker_effects", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  genotype <- load_genotype_cache(context)
  fixed <- decomposition <- sensitivity <- list()
  for (env_name in context$config$environments) {
    data <- pairs[pairs$environment == env_name & pairs$complete_pair]
    fixed[[env_name]] <- cbind(
      data.table(environment = env_name, marker = genotype$focal),
      fit_focal_effect(data, genotype)
    )
    decomposition[[env_name]] <- rbindlist(
      lapply(
        c("mean_mm2_BY4741", "mean_mm2_synII", "delta_mm2", "log_ratio"),
        function(response) cbind(
          data.table(environment = env_name, response = response),
          fit_focal_effect(data, genotype, response)
        )
      )
    )
    sensitivity[[env_name]] <- rbindlist(
      lapply(
        c("complete_four_spots", "positive_log_ratio"),
        function(type) {
          selected <- if (type == "complete_four_spots") {
          data[complete_four_spots == TRUE]
          } else {
          data[is.finite(log_ratio)]
          }
          response <- if (type == "positive_log_ratio")
          "log_ratio" else "delta_mm2"
          cbind(
          data.table(environment = env_name, sensitivity = type, response = response),
          fit_focal_effect(selected, genotype, response)
        )
        }
      )
    )
  }
  fixed <- rbindlist(fixed)
  fixed[, `:=`(q_BH7, p.adjust(p, "BH"))]
  fixed[, `:=`(hc3_q_BH7, p.adjust(hc3_p, "BH"))]
  decomposition <- rbindlist(decomposition)
  decomposition[, `:=`(q_within_scale_BH7, p.adjust(p, "BH")),
    by = response]
  write_result(context, fixed, "tables/focal_marker_effects.csv")
  write_result(context, decomposition, "tables/state_decomposition_and_scale_sensitivity.csv")
  write_result(
    context, rbindlist(sensitivity),
    "tables/focal_complete_four_and_log_sensitivity.csv"
  )
  plates <- read_result(context, "data/primary_background_metadata.csv")$source_plate
  plates <- unique(plates)
  within_plate <- rbindlist(
    lapply(
      c("YPD", "Magnesium_Chloride"),
      function(env_name) {
        rbindlist(
          lapply(
          plates, function(plate) {
            data <- copy(
            pairs[pairs$environment == env_name & pairs$complete_pair & pairs$source_plate ==
              plate]
          )
            data[, `:=`(R, genotype$G[segregant_id, genotype$focal])]
            fit <- lm(
            delta_mm2 ~ R + factor(source_row) +
              factor(source_col),
            data
          )
            coefficient <- coef(summary(fit))["R",
            ]
            interval <- confint(fit)["R",
            ]
            data.table(
            environment = env_name, source_plate = plate, n = nrow(data),
            n_B = sum(data$R == 0),
            n_R = sum(data$R == 1),
            beta = coefficient[1], se = coefficient[2], ci_low = interval[1],
            ci_high = interval[2], p = coefficient[4]
          )
          }
        )
        )
      }
    )
  )
  write_result(context, within_plate, "tables/focal_effect_by_source_plate.csv")
  group_means <- pairs[complete_pair == TRUE, {
    rbindlist(
      lapply(
        c("mean_mm2_BY4741", "mean_mm2_synII", "delta_mm2"),
        function(response) {
          estimate <- mean_interval(.SD[[response]])
          data.table(
          response = response, n = estimate$n, mean = estimate$mean, ci_low = estimate$lo,
          ci_high = estimate$hi
        )
        }
      )
    )
  }, by = .(environment, haplotype)]
  write_result(context, group_means, "tables/focal_genotype_group_means.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
