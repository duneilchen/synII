#!/usr/bin/env Rscript
# Permutation replay test
# Purpose: Check recorded seed/order replay and projected versus direct least squares.

args <- commandArgs(trailingOnly = TRUE)
file <- grep("^--file=", commandArgs(), value = TRUE)
root <- if (length(args)) args[1] else dirname(dirname(normalizePath(sub("^--file=", "", file[1]))))
source(file.path(root, "utils.R"))
context <- initialize_stage("test_permutation_replay", root)
genotype <- load_genotype_cache(context)
pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")
observed <- list()
record <- function(model, environment, actual, expected) {
  difference <- max(abs(actual - expected))
  observed[[length(observed) +
    1L]] <<- data.table(
    model = model, environment = environment, permutations_checked = length(actual),
    maximum_absolute_LOD_difference = difference, passed = difference < 1e-09
  )
}
full <- read_reference(context, "primary_tables/qtl_full_sample_permutation_maxima.csv")
for (i in seq_along(context$config$environments)) {
  env <- context$config$environments[i]
  fit <- prepare_qtl_model(pairs[environment == env & complete_pair == TRUE], genotype)
  actual <- permutation_maxima(fit, 3L, context$config$seed + i)
  record("full sample", env, actual, full[environment == env][1:3, maxLOD])
  rm(fit)
  gc(FALSE)
}
common_ids <- pairs[complete_pair == TRUE, .N, by = segregant_id][N == 7, segregant_id]
set.seed(context$config$seed + 100L)
shared <- replicate(3L, sample.int(length(common_ids)))
joint <- read_reference(context, "primary_tables/qtl_common_cohort_permutation_maxima.csv")
for (env in context$config$environments) {
  fit <- prepare_qtl_model(pairs[environment == env & segregant_id %in% common_ids], genotype)
  actual <- permutation_maxima(fit, 3L, context$config$seed + 100L, shared)
  record("common cohort", env, actual, joint[[env]][1:3])
  rm(fit)
  gc(FALSE)
}
fit <- prepare_qtl_model(
  pairs[environment == "Magnesium_Chloride" & complete_pair == TRUE], genotype, genotype$focal
)
actual <- permutation_maxima(fit, 3L, context$config$seed + 200L)
conditional <- read_reference(context, "primary_tables/secondary_conditional_permutation_maxima.csv")
record("conditional", "Magnesium_Chloride", actual, conditional$maxLOD[1:3])
small <- fit
columns <- unique(c(1:4, which(genotype$markers$marker == context$config$linked_marker)))
small$M <- fit$M[, columns, drop = FALSE]
small$marker_ss <- fit$marker_ss[columns]
set.seed(context$config$seed + 200L)
index <- replicate(3L, sample.int(length(fit$response)))
projected <- permutation_maxima(small, 3L, 1L, index)
direct <- sapply(
  seq_len(3L),
  function(j) {
    y <- fit$response - fit$residuals + fit$residuals[index[, j]]
    rss0 <- sum(lm.fit(fit$design, y)$residuals^2)
    max(
      sapply(
        columns, function(k) {
          marker <- genotype$G[fit$data$segregant_id, k]
          rss1 <- sum(
          lm.fit(
            cbind(fit$design, marker),
            y
          )$residuals^2
        )
          length(y)/2 *
          log10(rss0/rss1)
        }
      )
    )
  }
)
record("projected versus direct nested fit", "Magnesium_Chloride", projected, direct)
report <- rbindlist(observed)
write_result(context, report, "logs/permutation_replay_checks.csv")
print(report)
stopifnot(all(report$passed))
finish_stage(context, "three recorded permutations per model and a direct-fit kernel check")
