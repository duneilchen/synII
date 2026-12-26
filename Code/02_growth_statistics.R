#!/usr/bin/env Rscript
# 02_growth_statistics.R
#
# Purpose: Calculate paired tests, confidence intervals, BH adjustment and environment
#   correlations.
# Inputs: Module 01 matched growth and missingness outputs.
# Outputs: results/tables/paired_state_difference_summary.csv; correlation and
#   missingness tests.
# Requires: 01
# Run: Rscript 02_growth_statistics.R [package_directory]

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
  context <- initialize_stage("02_growth_statistics", args)

  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
  summary <- rbindlist(
    lapply(
      context$config$environments, function(env_name) {
        data <- pairs[pairs$environment == env_name & pairs$complete_pair]
        estimate <- mean_interval(data$delta_mm2)
        data.table(
          environment = env_name, n = nrow(data),
          BY_mean = mean(data$mean_mm2_BY4741),
          syn_mean = mean(data$mean_mm2_synII),
          delta_mean = estimate$mean, ci_low = estimate$lo, ci_high = estimate$hi,
          paired_t_p = estimate$p, wilcoxon_p = wilcox.test(data$delta_mm2, exact = FALSE)$p.value,
          n_positive = sum(data$delta_mm2 > 0),
          median_relative_change = median(data$relative_change),
          n_four_spots = sum(data$complete_four_spots)
        )
      }
    )
  )
  summary[, `:=`(paired_t_q_BH7, p.adjust(paired_t_p, "BH"))]
  write_result(context, summary, "tables/paired_state_difference_summary.csv")
  wide <- dcast(pairs[complete_pair == TRUE], segregant_id ~ environment, value.var = "delta_mm2")
  common <- wide[complete.cases(wide)]
  stopifnot(
    nrow(common) ==
      912L
  )
  for (method in c("pearson", "spearman")) {
    matrix <- cor(
      as.matrix(common[, -1, with = FALSE]),
      method = method
    )
    output <- data.table(
      environment = rownames(matrix),
      as.data.table(matrix)
    )
    name <- if (method == "pearson")
      "Pearson" else "Spearman"
    write_result(context, output, paste0("tables/delta_cross_environment_", name, "_common_cohort.csv"))
  }
  association <- pairs[, list(
    n_expected = .N, n_missing = sum(!complete_pair),
    fisher_p = fisher.test(table(haplotype, complete_pair))$p.value
  ),
    by = environment]
  association[, `:=`(q_BH7, p.adjust(fisher_p, "BH"))]
  write_result(context, association, "tables/missingness_haplotype_association.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
