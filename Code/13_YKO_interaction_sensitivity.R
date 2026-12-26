#!/usr/bin/env Rscript
# 13_YKO_interaction_sensitivity.R
#
# Purpose: Test focal haplotype modification by mating-type group and plate-map
#   orientation.
# Inputs: Module 12 reconstruction cache, merged contrasts and direct-growth families.
# Outputs: results/secondary/data/ and tables/: eligibility, interaction and orientation
#   outputs.
# Requires: 12
# Run: Rscript 13_YKO_interaction_sensitivity.R [package_directory]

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
  context <- initialize_stage("13_YKO_interaction_sensitivity", args)

  ye <- readRDS(result_path(context, "secondary/data/YKO_reconstruction.rds"))
  yb <- read_result(context, "secondary/data/yko_ORF_by_background_contrasts.csv")
  ys <- read_result(context, "secondary/tables/yko_direct_BY_contrast_all_ORFs.csv")
  yfam <- read_result(context, "secondary/tables/yko_direct_contrast_test_families.csv")
  cw <- copy(ye$controls_wide)
  stat1 <- mean_interval
  wr <- function(x, name, folder = "tables") {
    write_result(context, x, paste0("secondary/", folder, "/", name))
  }
  # New exploratory chrXV effect modification in the selected backgrounds.
  # Each ORF is tested only when both genotype groups have at least 3 backgrounds.
  yi <- yb[is.finite(effect) &
    haplotype %in% c("B", "R"),
    {
      nb <- sum(haplotype == "B")
      nr <- sum(haplotype == "R")
      if (nb >= context$config$minimum_YKO_per_haplotype && nr >= context$config$minimum_YKO_per_haplotype) {
        fit <- lm(effect ~ factor(haplotype))
        co <- summary(fit)$coefficients
        ci <- confint(fit)[2,
          ]
        list(
          n = .N, n_B = nb, n_R = nr, beta_R_minus_B = co[2, 1], lo = ci[1], hi = ci[2],
          p = co[2, 4], eligible = TRUE
        )
      } else list(
        n = .N, n_B = nb, n_R = nr, beta_R_minus_B = NA_real_, lo = NA_real_, hi = NA_real_,
        p = NA_real_, eligible = FALSE
      )
    }, by = .(condition, segregant_mate, orf)]
  yi[, `:=`(q, p.adjust(p, "BH")),
    by = .(condition, segregant_mate)]
  wr(yi, "yko_exploratory_chrXV_effect_modification.csv")
  yifam <- yi[, .(
    n_ORFs = .N, n_eligible = sum(eligible),
    n_FDR05 = sum(q < 0.05, na.rm = TRUE),
    min_B = min(n_B),
    min_R = min(n_R)
  ),
    by = .(condition, segregant_mate)]
  wr(yifam, "yko_chrXV_test_families.csv")

  # Controls are clustered at segregant level before calculating uncertainty.
  cb <- cw[is.finite(BY4741_control_mean) &
    is.finite(synII_control_mean),
    .(
      delta = mean(synII_control_mean - BY4741_control_mean),
      n_plates = .N
    ),
    by = .(condition, segregant_mate, segregant_id)]
  cst <- cb[, stat1(delta),
    by = .(condition, segregant_mate)]
  wr(cb, "yko_control_delta_by_background.csv", "data")
  wr(cst, "yko_control_delta_clustered_summary.csv")

  # Nominal file flow includes entirely absent assay folders.
  fa <- copy(ye$expected_files)
  wr(fa, "yko_expected_files_flow.csv")
  fs <- fa[, .(
    n_expected = .N, n_present = sum(exists),
    n_absent = sum(!exists)
  ),
    by = condition]
  wr(fs, "yko_file_flow_summary.csv")

  # Laboratory Work text also describes a vertical within-block repeat layout.
  # Preserve user-confirmed horizontal mapping as primary and quantify the
  # alternative without selecting a layout for stronger statistical results.
  alt <- copy(ye$raw)[,
    .(
      condition, seg_label, segregant_id, segregant_mate, pair_label, assay_folder,
      sector, growth_area_mm2
    )]
  alt[, `:=`(
    rr = floor(sector/24),
    cc = sector%%24
  )]
  alt[, `:=`(
    source_plate_num, ifelse(pair_label == "p1+p2", 1L, 3L) +
      (cc%%2)
  )]
  alt[, `:=`(
    well, paste0(
      LETTERS[floor(rr/2) +
        1L], floor(cc/2) +
        1L
    )
  )]
  alt <- merge(
    alt, ye$layout, by.x = c("segregant_mate", "source_plate_num", "well"),
    by.y = c("mate_type", "plate_num", "well"),
    all.x = TRUE
  )
  altwell <- alt[, .(growth = mean(growth_area_mm2, na.rm = TRUE)),
    by = .(
      condition, seg_label, segregant_id, segregant_mate, source_plate_num, well, role,
      orf
    )]
  altc <- altwell[role %in% c("BY4741_control", "synII_control"),
    .(growth = mean(growth, na.rm = TRUE)),
    by = .(condition, segregant_id, segregant_mate, source_plate_num, role)]
  altcw <- dcast(
    altc, condition + segregant_id + segregant_mate + source_plate_num ~ role, value.var = "growth"
  )
  altcb <- altcw[is.finite(synII_control) &
    is.finite(BY4741_control),
    .(delta = mean(synII_control - BY4741_control)),
    by = .(condition, segregant_mate, segregant_id)]
  altcs <- altcb[, stat1(delta),
    by = .(condition, segregant_mate)]
  wr(altcs, "yko_alternative_vertical_control_delta.csv")
  ac <- altwell[role == "BY4741_control", .(by_control = mean(growth, na.rm = TRUE)),
    by = .(condition, seg_label, segregant_id, segregant_mate, source_plate_num)]
  ay <- merge(
    altwell[role == "YKO" & is.finite(growth)],
    ac, by = c("condition", "seg_label", "segregant_id", "segregant_mate", "source_plate_num")
  )
  ay <- ay[, .(effect = mean(growth - by_control, na.rm = TRUE)),
    by = .(condition, segregant_mate, orf, segregant_id)]
  ayst <- ay[is.finite(effect),
    stat1(effect),
    by = .(condition, segregant_mate, orf)]
  ayst[, `:=`(eligible = n >= 5, q = NA_real_)]
  ayst[eligible == TRUE, `:=`(q, p.adjust(p, "BH")),
    by = .(condition, segregant_mate)]
  wr(ayst, "yko_alternative_vertical_mapping_ORF_contrasts.csv")
  cmp <- merge(
    ys[, .(condition, segregant_mate, orf, primary_mean = mean, primary_q = q)],
    ayst[, .(condition, segregant_mate, orf, alternative_mean = mean, alternative_q = q)],
    by = c("condition", "segregant_mate", "orf")
  )
  altst <- cmp[, .(
    n_ORFs_in_overlap = .N, r_effect = cor(primary_mean, alternative_mean, use = "complete.obs"),
    n_primary_FDR05_in_overlap = sum(primary_q < 0.05, na.rm = TRUE),
    n_alternative_FDR05_in_overlap = sum(alternative_q < 0.05, na.rm = TRUE),
    median_absolute_effect_difference = median(abs(primary_mean - alternative_mean))
  ),
    by = .(condition, segregant_mate)]
  afam <- ayst[, .(
    n_alternative_observed = .N, n_alternative_tests = sum(eligible),
    n_alternative_FDR05 = sum(q < 0.05, na.rm = TRUE)
  ),
    by = .(condition, segregant_mate)]
  altst <- merge(
    merge(altst, afam, by = c("condition", "segregant_mate")),
    yfam[, .(condition, segregant_mate, n_primary_tests = n_tests, n_primary_FDR05 = n_FDR05)],
    by = c("condition", "segregant_mate")
  )
  wr(altst, "yko_layout_mapping_sensitivity.csv")

  finish_stage(context)

}

if (sys.nframe() == 0L) main()
