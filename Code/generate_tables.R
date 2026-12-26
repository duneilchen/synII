#!/usr/bin/env Rscript
# Publication table builder
# Purpose: Generate the main tables and S1-S33 from the fitted outputs.

file <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file[1])))
source(file.path(script_dir, "utils.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- script_dir
context <- initialize_stage("generate_tables", args)
peaks <- read_result(context, "tables/qtl_full_sample_peaks.csv")
fixed <- read_result(context, "tables/focal_marker_effects.csv")
environment_order <- context$config$environments
labels <- c("YPD", "YPD37C", "Sorbitol", "Ethanol", "MgCl2", "Cycloheximide", "Zeocin")
peak_order <- match(environment_order, peaks$environment)
fixed_order <- match(environment_order, fixed$environment)
peaks <- peaks[peak_order]
fixed <- fixed[fixed_order]
table1 <- data.table(
  Environment = labels, n = peaks$n, Lead_chr = as.character(as.roman(peaks$chr)),
  Lead_bp = peaks$pos, Peak_LOD = round(peaks$LOD, 3),
  Threshold95 = round(peaks$threshold95, 3),
  Genome_P = as.numeric(sprintf("%.2e", peaks$empirical_p))
)
table2 <- data.table(
  Environment = labels, n = fixed$n, B = fixed$n_B, R = fixed$n_R, Effect_mm2 = round(fixed$beta, 3),
  CI95_low = round(fixed$ci_low, 3),
  CI95_high = round(fixed$ci_high, 3),
  Nominal_P = as.numeric(sprintf("%.2e", fixed$p))
)
write_result(context, table1, "main_tables/Table1_covariate_adjusted_QTL.csv")
write_result(context, table2, "main_tables/Table2_fixed_focal_effects.csv")
precision <- data.table(
  environment = environment_order, n = peaks$n, lead_marker = peaks$lead, lead_chr = peaks$chr,
  lead_bp = peaks$pos, peak_LOD = peaks$LOD, threshold95 = peaks$threshold95, environment_empirical_p = peaks$empirical_p,
  permutations = peaks$B, focal_marker = fixed$marker, n_B = fixed$n_B, n_R = fixed$n_R,
  focal_effect_mm2 = fixed$beta, focal_CI95_low = fixed$ci_low, focal_CI95_high = fixed$ci_high,
  focal_P = fixed$p, focal_HC3_low = fixed$hc3_low, focal_HC3_high = fixed$hc3_high, focal_HC3_P = fixed$hc3_p
)
write_result(context, precision, "main_tables/Main_tables_full_precision.csv")
write_result(context, fread(file.path(context$root, "../04_Metadata/tester_genotypes.csv")), "tables/reported_tester_genotypes.csv")
if (!"--full" %in% args) {
  write_result(context, fread(file.path(context$root, "../04_Metadata/semisynthetic_strains.csv")), "tables/semisynthetic_strains.csv")
  reconstruction <- readRDS(result_path(context, "secondary/data/YKO_reconstruction.rds"))
  write_result(context, reconstruction$layout, "tables/YKO_source_plate_map.csv")
}
sources <- c(
  S1 = "tables/missingness_all1008_by_haplotype.csv", S2 = "tables/paired_state_difference_summary.csv",
  S3 = "tables/S3_common_cohort_studywide_QTL.csv", S4 = "tables/state_decomposition_and_scale_sensitivity.csv",
  S5 = "tables/focal_complete_four_and_log_sensitivity.csv", S6 = "tables/focal_effect_by_source_plate.csv",
  S7 = "tables/qtl_contiguous_support_intervals.csv", S8 = "tables/secondary_conditional_MgCl2_summary.csv",
  S9 = "secondary/tables/semisynthetic_mean_delta.csv", S10 = "secondary/tables/semisynthetic_focal_coordinate_sensitivity.csv",
  S11 = "secondary/tables/semisynthetic_segment_increment_effects.csv", S12 = "secondary/tables/yko_direct_contrast_test_families.csv",
  S13 = "secondary/tables/yko_exploratory_chrXV_effect_modification.csv", S14 = "secondary/tables/yko_layout_mapping_sensitivity.csv",
  S15 = "rnaseq/tables/RNA_interaction_summary.csv", S16 = "rnaseq/tables/RNA_genotype_interaction_all_genes.csv",
  S17 = "rnaseq/tables/RNA_GO_pattern_tests.csv", S18 = "rnaseq/data/chrXV_gene_set_ledger.csv",
  S19 = "rnaseq/tables/RNA_negative_binomial_summary.csv", S20 = "rnaseq/tables/RNA_phenotype_partial_correlations.csv",
  S21 = "tables/support_interval_annotation_overlap.csv", S22 = "secondary/tables/semisynthetic_full_similarity_shared_control_sensitivity.csv",
  S23 = "tables/candidate_gene_external_evidence.csv", S24 = "tables/local_coordinate_allele_consistency.csv",
  S25 = "tables/CAT5_marker_LD_1008.csv", S26 = "tables/manuscript_candidate_marker_scan_values.csv",
  S27 = "tables/reported_tester_genotypes.csv", S28 = "rnaseq/tables/candidate_tester_state_expression.csv",
  S29 = "rnaseq/data/candidate_sample_expression.csv", S30 = "tables/semisynthetic_strains.csv",
  S31 = "tables/background_characterization.csv", S32 = "tables/RNA_sequencing_QC.csv",
  S33 = "tables/YKO_source_plate_map.csv"
)
index <- fread(file.path(context$root, "inputs/metadata/Supplementary_table_index.csv"))
if (!"--full" %in% args) index <- index[!table %in% private_tables]
for (id in index$table) {
  filename <- index[table == id, file]
  output <- read_result(context, sources[[id]])
  output <- publication_schema(context, id, output)
  write_result(context, output, paste0("supplementary_tables/", filename))
}
index[, `:=`(generated_source, unname(sources[table]))]
write_result(context, index, "supplementary_tables/TABLE_OUTPUT_MANIFEST.csv")
finish_stage(context)
