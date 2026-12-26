#!/usr/bin/env Rscript
# plot ExtendedData1 3
# Inputs are prepared by run_figures.R; exports retain the manuscript asset names.

suppressPackageStartupMessages(
  {
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(grid)
  }
)
args <- commandArgs(TRUE)
stopifnot(
  length(args) ==
    1
)
root <- normalizePath(args[1])
for (folder in c("figures/extended", "figures/source_data")) dir.create(
  file.path(root, folder),
  recursive = TRUE, showWarnings = FALSE
)
rd <- function(name) fread(file.path(root, "tables", paste0(name, ".csv")))
outsource <- function(data, name) fwrite(data, file.path(root, "figures/source_data", paste0(name, ".csv")))
envs <- c(
  "YPD", "YPD:37C", "Sorbitol", "Ethanol", "Magnesium_Chloride", "Cycloheximide", "Zeocin"
)
labs_env <- c("YPD", "YPD\n37 C", "Sorbitol", "Ethanol", "MgCl2", "Cyclo-\nheximide", "Zeocin")
short <- c("YPD", "37 C", "Sorbitol", "Ethanol", "MgCl2", "Cycloheximide", "Zeocin")
ec <- function(x) factor(x, levels = envs, labels = labs_env)
state_col <- c(`BY4741-derived` = "#527FAA", `synII-derived` = "#D05A58")
theme_set(
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.text = element_text(size = 7, colour = "black"),
      axis.title = element_text(size = 7),
      strip.text = element_text(size = 7, face = "bold"),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 7),
      legend.key.size = unit(3, "mm"),
      legend.position = "top", plot.title = element_text(size = 7, face = "bold"),
      plot.subtitle = element_text(size = 7),
      plot.tag = element_text(size = 8, face = "bold"),
      panel.spacing = unit(3, "mm"),
      plot.margin = margin(3, 4, 3, 3)
    )
)
savefig <- function(p, name, w = 183, h = 130, folder = "extended") {
  stem <- file.path(root, "figures", folder, name)
  quartz(
    type = "pdf", file = paste0(stem, ".pdf"),
    width = w/25.4, height = h/25.4, family = "Arial"
  )
  print(p)
  dev.off()
  png(
    paste0(stem, ".png"),
    width = w, height = h, units = "mm", res = 600, type = "quartz", bg = "white"
  )
  print(p)
  dev.off()
  tiff(
    paste0(stem, ".tiff"),
    width = w, height = h, units = "mm", res = 600, type = "quartz", compression = "lzw",
    bg = "white"
  )
  print(p)
  dev.off()
}
pair <- fread(file.path(root, "data/primary_paired_dataset_48h.csv"))
scan <- rd("qtl_full_sample_all_markers")
ch <- scan[, .(chrlen = max(pos)),
  by = chr][order(chr)]
ch[, `:=`(
  offset, shift(
    cumsum(chrlen),
    fill = 0
  )
)]
ticks <- (ch$offset + ch$chrlen/2)/1e+06
de <- rd("state_decomposition_and_scale_sensitivity")
de[, `:=`(
  env, factor(
    environment, levels = rev(envs),
    labels = rev(short)
  )
)]
dd <- de[response %in% c("mean_mm2_BY4741", "mean_mm2_synII")]
dd[, `:=`(
  state, factor(
    response, levels = c("mean_mm2_BY4741", "mean_mm2_synII"),
    labels = names(state_col)
  )
)]
pa <- ggplot(dd, aes(beta, env, colour = state)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2, size = 0.3) +
  geom_errorbarh(
    aes(xmin = hc3_low, xmax = hc3_high),
    height = 0, size = 0.45, position = position_dodge(width = 0.45)
  ) +
  geom_point(
    aes(shape = state),
    size = 1.6, position = position_dodge(width = 0.45)
  ) +
  scale_colour_manual(values = state_col) +
  labs(
    x = expression("State R-B effect (mm"^2 * ")"),
    y = NULL, colour = NULL, shape = NULL
  )
db <- de[response == "delta_mm2"]
pb <- ggplot(db, aes(beta, env)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777", size = 0.3) +
  geom_errorbarh(
    aes(xmin = hc3_low, xmax = hc3_high),
    height = 0, size = 0.5, colour = "#725C9B"
  ) +
  geom_point(size = 1.6, colour = "#725C9B") +
  labs(
    x = expression("R-B effect on " * Delta * " (mm"^2 * ")"),
    y = NULL
  )
dc <- de[response == "log_ratio"]
pc <- ggplot(dc, aes(beta, env)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777", size = 0.3) +
  geom_errorbarh(
    aes(xmin = hc3_low, xmax = hc3_high),
    height = 0, size = 0.5, colour = "#408479"
  ) +
  geom_point(size = 1.6, colour = "#408479") +
  labs(x = "R-B effect on log(synII/BY)", y = NULL)
pl <- rd("focal_effect_by_source_plate")
pl[, `:=`(
  env, factor(
    environment, levels = c("YPD", "Magnesium_Chloride"),
    labels = c("YPD", "MgCl2")
  )
)]
pp <- ggplot(pl, aes(beta, factor(source_plate, levels = rev(unique(source_plate))))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777", size = 0.3) +
  geom_errorbarh(
    aes(xmin = ci_low, xmax = ci_high),
    height = 0, size = 0.45, colour = "#527FAA"
  ) +
  geom_point(size = 1.4, colour = "#527FAA") +
  facet_wrap(~env, nrow = 1) +
  labs(
    x = expression("R-B effect on " * Delta * " (mm"^2 * ")"),
    y = "Source plate"
  )
ed1 <- ((pa | pb)/(pc | pp)) + plot_annotation(tag_levels = "a")
savefig(ed1, "ExtendedDataFigure2_state_and_scale_sensitivity", 183, 175)
outsource(de, "ED1_state_scale_effects")
outsource(pl, "ED1_source_plate_effects")
mi <- rd("missingness_all1008_by_haplotype")
mi[, `:=`(env, ec(environment))]
mi[, `:=`(rate, n_complete_pair/n_expected)]
pm <- ggplot(mi, aes(env, 100 * rate, colour = haplotype, shape = haplotype)) +
  geom_point(
    position = position_dodge(0.45),
    size = 1.7
  ) +
  scale_colour_manual(values = c(B = "#527FAA", R = "#BD8A55")) +
  coord_cartesian(ylim = c(85, 100)) +
  labs(
    y = "Complete matched pairs (%)", x = NULL, colour = "chrXV haplotype", shape = "chrXV haplotype"
  )
ss <- rd("focal_complete_four_and_log_sensitivity")[sensitivity ==
  "complete_four_spots"]
ss[, `:=`(cohort, "Four spots in both states")]
ff <- rd("focal_marker_effects")
ff[, `:=`(cohort, "All complete pairs")]
ss <- rbindlist(
  list(
    ss[, .(environment, beta, ci_low, ci_high, cohort, n)],
    ff[, .(environment, beta, ci_low, ci_high, cohort, n)]
  )
)
ss[, `:=`(
  env, factor(
    environment, levels = rev(envs),
    labels = rev(short)
  )
)]
psens <- ggplot(ss, aes(beta, env, colour = cohort)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#777777", size = 0.3) +
  geom_errorbarh(
    aes(xmin = ci_low, xmax = ci_high),
    height = 0, size = 0.45, position = position_dodge(0.45)
  ) +
  geom_point(size = 1.6, position = position_dodge(0.45)) +
  scale_colour_manual(values = c("#527FAA", "#D1955C")) +
  labs(
    x = expression("Focal R-B effect on " * Delta * " (mm"^2 * ")"),
    y = NULL, colour = NULL
  )
cor <- rd("delta_cross_environment_Spearman_common_cohort")
cm <- melt(cor, id.vars = "environment", variable.name = "environment2", value.name = "rho")
cm[, `:=`(x, factor(environment, levels = envs, labels = short))]
cm[, `:=`(
  y, factor(
    environment2, levels = rev(envs),
    labels = rev(short)
  )
)]
ph <- ggplot(cm, aes(x, y, fill = rho)) +
  geom_tile() + geom_text(
  aes(label = sprintf("%.2f", rho)),
  size = 2.2
) +
  scale_fill_gradient2(
    low = "#9C6B8B", mid = "white", high = "#527FAA", limits = c(-1, 1),
    name = "Spearman r"
  ) +
  coord_equal() + labs(x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )
ed2 <- (pm/(psens | ph)) + plot_layout(heights = c(0.7, 1.4)) +
  plot_annotation(tag_levels = "a")
savefig(ed2, "ExtendedDataFigure1_completeness_and_environment", 183, 160)
outsource(mi, "ED2_missingness")
outsource(ss, "ED2_complete_four_sensitivity")
outsource(cm, "ED2_cross_environment_correlation")
cond <- rd("secondary_conditional_MgCl2_scan")
csum <- rd("secondary_conditional_MgCl2_summary")
cond <- merge(
  cond, ch[, .(chr, offset)],
  by = "chr", sort = FALSE
)
cond[, `:=`(x, (offset + pos)/1e+06)]
pg <- ggplot(cond, aes(x, conditional_LOD, colour = factor(chr%%2))) +
  geom_point(size = 0.28, stroke = 0) +
  scale_colour_manual(
    values = c("#527FAA", "#8DA9B2"),
    guide = "none"
  ) +
  geom_hline(yintercept = csum$threshold95, linetype = 2, colour = "#777777", size = 0.3) +
  scale_x_continuous(breaks = ticks, labels = as.character(as.roman(1:16))) +
  labs(
    x = "Chromosome", y = "Conditional LOD", title = "MgCl2 after conditioning on the focal chrXV marker"
  )
ld <- rd("chrXV_focal_LD")[pos >=
  5e+05 & pos <= 625000]
lp <- scan[environment %in% c("YPD", "Magnesium_Chloride") &
  chr == 15 & pos >= 5e+05 & pos <= 625000]
lp[, `:=`(
  env, factor(
    environment, levels = c("YPD", "Magnesium_Chloride"),
    labels = c("YPD", "MgCl2")
  )
)]
plocal <- ggplot(lp, aes(pos/1000, LOD, colour = env)) +
  geom_line(size = 0.5) +
  geom_vline(xintercept = 559.715, colour = "#725C9B", linetype = 2, size = 0.3) +
  scale_colour_manual(values = c("#D05A58", "#527FAA")) +
  labs(x = "chrXV position (kb)", y = "Covariate-conditioned LOD", colour = NULL)
pld <- ggplot(ld, aes(pos/1000, r2_to_focal)) +
  geom_point(colour = "#725C9B", size = 0.6) +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "#777777", size = 0.3) +
  labs(x = "chrXV position (kb)", y = expression(r^2 * " with focal marker"))
ed3 <- (pg/(plocal | pld)) + plot_layout(heights = c(0.9, 1)) +
  plot_annotation(tag_levels = "a")
savefig(ed3, "ExtendedDataFigure3_local_LD_and_secondary_scan", 183, 140)
outsource(cond, "ED3_conditional_scan")
outsource(csum, "ED3_conditional_threshold")
outsource(lp, "ED3_local_scan")
outsource(ld, "ED3_LD")

