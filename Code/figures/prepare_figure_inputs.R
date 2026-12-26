#!/usr/bin/env Rscript
# prepare figure inputs
# Inputs are prepared by run_figures.R; exports retain the manuscript asset names.

prepare_figure_inputs <- function(context) {
  workspace <- result_path(context, "figure_workspace")
  for (folder in c(
    "figure2_source_data", "extended_figure_source_data", "figures/main", "figures/extended",
    "ED9/source_data", "ED9/qa", "ED4/source_data", "ED4/qa"
  )) {
    dir.create(
      file.path(workspace, folder),
      recursive = TRUE, showWarnings = FALSE
    )
  }
  write <- function(data, name) fwrite(
    data, file.path(workspace, name),
    na = "NA"
  )
  pairs <- read_result(context, "data/primary_paired_dataset_48h.csv")[complete_pair ==
    TRUE]
  states <- melt(
    pairs, id.vars = c("segregant_id", "environment", "haplotype"),
    measure.vars = c("mean_mm2_BY4741", "mean_mm2_synII"),
    variable.name = "state", value.name = "area"
  )
  states[, `:=`(
    state, factor(
      state, levels = c("mean_mm2_BY4741", "mean_mm2_synII"),
      labels = c("BY4741-derived", "synII-derived")
    )
  )]
  write(states, "figure2_source_data/Figure2a_raw_background_means.csv")
  write(
    pairs[, .(segregant_id, environment, delta_mm2)],
    "figure2_source_data/Figure2b_paired_delta.csv"
  )
  files <- c(
    yko_direct_BY_contrast_all_ORFs.csv = "secondary/tables/yko_direct_BY_contrast_all_ORFs.csv",
    yko_direct_contrast_test_families.csv = "secondary/tables/yko_direct_contrast_test_families.csv",
    RNA_PCA_source_data.csv = "rnaseq/data/RNA_PCA_source_data.csv", RNA_genotype_interaction_all_genes.csv = "rnaseq/tables/RNA_genotype_interaction_all_genes.csv",
    chrXV_gene_set_ledger.csv = "rnaseq/data/chrXV_gene_set_ledger.csv", RNA_GO_pattern_summary.csv = "rnaseq/tables/RNA_GO_pattern_summary.csv"
  )
  if (!"--full" %in% context$args) files <- files[!grepl("^rnaseq/", files)]
  for (name in names(files)) {
    data <- read_result(context, files[[name]])
    write(data, paste0("extended_figure_source_data/", name))
    if (startsWith(name, "RNA_") ||
      name == "chrXV_gene_set_ledger.csv") {
      write(data, paste0("ED9/source_data/", name))
    }
  }
  scan <- read_result(context, "tables/qtl_full_sample_all_markers.csv")
  local <- scan[chr == 15 & pos >= 551800 & pos <= 570000 & environment %in% c("YPD", "Magnesium_Chloride")]
  local[, `:=`(env, ifelse(environment == "YPD", "YPD", "MgCl2"))]
  write(local, "ED4/source_data/ED4_local_scans.csv")
  write(
    read_result(context, "tables/candidate_genes_SGD.csv"),
    "ED4/source_data/ED4_gene_models.csv"
  )
  calls <- read_result(context, "tables/CAT5_marker_genotypes_1008.csv")
  counts <- calls[, .(n = .N),
    by = .(neighbour = marker559460, focal = marker559715)]
  grid <- CJ(
    neighbour = c("B", "R"),
    focal = c("B", "R")
  )
  counts <- merge(
    grid, counts, by = c("neighbour", "focal"),
    all.x = TRUE
  )
  counts[is.na(n),
    `:=`(n, 0L)]
  write(counts, "ED4/source_data/ED4_marker_genotype_counts.csv")
  effects <- read_result(context, "tables/state_decomposition_and_scale_sensitivity.csv")
  effects <- effects[environment %in% c("YPD", "Magnesium_Chloride") &
    response %in% c("mean_mm2_BY4741", "mean_mm2_synII", "delta_mm2")]
  write(effects, "ED4/source_data/ED4_state_effects.csv")
  workspace
}
