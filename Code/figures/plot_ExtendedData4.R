#!/usr/bin/env Rscript
# plot ExtendedData4
# Inputs are prepared by run_figures.R; exports retain the manuscript asset names.

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages(
  {
    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(grid)
    library(pdftools)
    library(png)
  }
)
a <- commandArgs(TRUE)
root <- normalizePath(if (length(a)) a[1] else ".")
mode <- "revised"
stopifnot(mode %in% c("baseline", "revised"))
src <- file.path(root, "source_data")
out <- if (mode == "baseline") file.path(root, "qa") else root
stem <- if (mode == "baseline") "baseline" else "ExtendedDataFigure4_chrXV_candidate_evidence"
envs <- c(
  "YPD", "YPD:37C", "Sorbitol", "Ethanol", "Magnesium_Chloride", "Cycloheximide", "Zeocin"
)
labsenv <- c("YPD", "37 C", "Sorbitol", "Ethanol", "MgCl2", "Cycloheximide", "Zeocin")
ename <- function(x) factor(x, levels = envs, labels = labsenv)
theme_set(
  theme_classic(base_family = "Arial", base_size = 7.3) +
    theme(
      axis.text = element_text(size = 7, colour = "black"),
      axis.title = element_text(size = 7.3),
      strip.text = element_text(size = 7.3, face = "bold"),
      strip.background = element_rect(fill = "#EEF2F4", colour = NA),
      legend.title = element_blank(), legend.text = element_text(size = 7),
      legend.position = "top", panel.spacing = unit(3, "mm"),
      plot.title = element_text(size = 7.3, face = "bold"),
      plot.subtitle = element_text(size = 6.8),
      plot.tag = element_text(size = 8, face = "bold"),
      plot.margin = margin(5, 5, 5, 5)
    )
)
savefig <- function(p, stem, w, h) {
  quartz(
    type = "pdf", file = paste0(stem, ".pdf"),
    width = w/25.4, height = h/25.4, family = "Arial"
  )
  print(p)
  dev.off()
  png(
    paste0(stem, ".png"),
    width = w, height = h, units = "mm", res = 450, type = "quartz", bg = "white"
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
focal <- "10591261_chr15_559715_T_A"
near <- "10591006_chr15_559460_T_C"
loc <- fread(file.path(src, "ED4_local_scans.csv"))
loc[, `:=`(env, factor(env, levels = labsenv))]
pal <- if (mode == "baseline") c(YPD = "#397AAA", MgCl2 = "#D06A57") else c(YPD = "#D06A57", MgCl2 = "#397AAA")
scale_region <- function() scale_x_continuous(
  limits = c(551.8, 570),
  breaks = c(552, 556, 560, 564, 568),
  expand = expansion(mult = c(0.002, 0.002))
)
pa <- ggplot(loc, aes(pos/1000, LOD, colour = env)) +
  annotate(
    "rect", xmin = 552.776, xmax = 569.691, ymin = -Inf, ymax = Inf, fill = "#EDF0F2",
    alpha = 0.7
  ) +
  geom_line(size = 0.55) +
  geom_point(size = 0.85) +
  geom_vline(xintercept = 559.715, colour = "#775B9F", linetype = 2, size = 0.35) +
  geom_vline(xintercept = 559.46, colour = "#7E8B93", linetype = 3, size = 0.3) +
  scale_colour_manual(values = pal) +
  scale_region() + scale_y_continuous(
  limits = c(0, 10),
  breaks = c(0, 2.5, 5, 7.5, 10),
  expand = expansion(mult = c(0, 0.02))
) +
  labs(x = NULL, y = "LOD", title = "Local association") +
  theme(
    axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.key.width = unit(6, "mm")
  )
genes <- fread(file.path(src, "ED4_gene_models.csv"))
genes[, `:=`(y, ifelse(strand == "W", 1, 0.15))]
genes[, `:=`(
  colour, ifelse(gene == "CAT5", "#C8785E", ifelse(gene == "UBP2", "#527F9C", "#96A1AA"))
)]
genes[, `:=`(
  xstart = ifelse(strand == "W", start_bp, end_bp)/1000,
  xend = ifelse(strand == "W", end_bp, start_bp)/1000
)]
genes[, `:=`(
  label_y, ifelse(
    strand == "W", 1.32, ifelse(
      gene %in% c("LEO1", "IAH1"),
      0.85, 0.48
    )
  )
)]
pb <- ggplot(genes) +
  geom_vline(xintercept = 559.715, colour = "#775B9F", linetype = 2, size = 0.35) +
  geom_vline(xintercept = 559.46, colour = "#7E8B93", linetype = 3, size = 0.3) +
  geom_segment(
    aes(x = xstart, xend = xend, y = y, yend = y, colour = colour),
    size = 1.15, arrow = arrow(
      length = unit(1.2, "mm"),
      type = "closed"
    )
  ) +
  geom_segment(
    aes(
      x = (start_bp + end_bp)/2000, xend = (start_bp + end_bp)/2000, y = y + 0.07,
      yend = label_y - 0.12
    ),
    size = 0.22, colour = "#A6AFB6"
  ) +
  geom_label(
    aes(x = (start_bp + end_bp)/2000, y = label_y, label = gene),
    size = 2.55, colour = "#253645", fill = "white", label.size = NA, label.padding = unit(0.05, "lines")
  ) +
  scale_colour_identity() + scale_region() + scale_y_continuous(
  limits = c(-0.2, 1.65),
  breaks = c(0.15, 1),
  labels = c("−", "+"),
  expand = c(0, 0)
) +
  labs(
    x = "Chromosome XV position (kb)", y = "Strand", title = "Genes in the supported region"
  )
counts <- fread(file.path(src, "ED4_marker_genotype_counts.csv"))
counts[, `:=`(neighbour, factor(neighbour, levels = c("R", "B")))]
counts[, `:=`(focal, factor(focal, levels = c("B", "R")))]
pc <- ggplot(counts, aes(focal, neighbour, fill = n)) +
  geom_tile(colour = "white", size = 0.6) +
  geom_text(
    aes(label = n, colour = n > 250),
    size = 3.4
  ) +
  scale_colour_manual(
    values = c(`FALSE` = "#253645", `TRUE` = "white"),
    guide = "none"
  ) +
  scale_fill_gradient(low = "#F1F4F6", high = "#527F9C", guide = "none") +
  coord_equal() + labs(
  x = "Focal marker 559,715 bp", y = "Neighbour 559,460 bp", title = expression("Marker LD: " * r^2 * " = 0.9960"),
  subtitle = "1,008 backgrounds; 1 discordant"
) +
  theme(axis.line = element_blank(), axis.ticks = element_blank())
states <- fread(file.path(src, "ED4_state_effects.csv"))
states[, `:=`(env, ename(environment))]
states[, `:=`(
  state, factor(
    response, levels = c("delta_mm2", "mean_mm2_synII", "mean_mm2_BY4741"),
    labels = c("Delta", "synII-derived", "BY-derived")
  )
)]
pd <- ggplot(states, aes(beta, state, colour = state)) +
  geom_vline(xintercept = 0, colour = "#7F8992", linetype = 2, size = 0.3) +
  geom_errorbarh(
    aes(xmin = ci_low, xmax = ci_high),
    height = 0, size = 0.45
  ) +
  geom_point(size = 1.6) +
  facet_wrap(~env, ncol = 1) +
  scale_colour_manual(
    values = c(`BY-derived` = "#527FAA", `synII-derived` = "#D05A58", Delta = "#7B6AA5"),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(-0.5, 0.75),
    breaks = c(-0.4, 0, 0.4),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = expression("R-B effect (mm"^2 * ")"),
    y = NULL, title = "Component-state effects"
  ) +
  theme(panel.spacing = unit(2.5, "mm"))
figure <- ((pa/pb + plot_layout(heights = c(1.45, 0.8))) |
  (pc/pd + plot_layout(heights = c(1, 1.15)))) +
  plot_layout(widths = c(1.55, 1)) +
  plot_annotation(tag_levels = "a")
if (mode == "baseline") {
  quartz(
    type = "pdf", file = file.path(out, paste0(stem, ".pdf")),
    width = 183/25.4, height = 175/25.4, family = "Arial"
  )
  print(figure)
  dev.off()
} else savefig(
  figure, file.path(out, stem),
  183, 175
)
pdf <- file.path(out, paste0(stem, ".pdf"))
png::writePNG(
  pdftools::pdf_render_page(pdf, dpi = 180),
  file.path(root, "qa", paste0(mode, "_preview.png"))
)
stopifnot(
  pdftools::pdf_info(pdf)$pages ==
    1
)
fwrite(
  pdf_fonts(pdf),
  file.path(root, "qa", paste0(mode, "_fonts.csv"))
)
writeLines(
  capture.output(sessionInfo()),
  file.path(root, "qa", "R_sessionInfo.txt")
)
cat("Completed", mode, "with unchanged source data.\n")
