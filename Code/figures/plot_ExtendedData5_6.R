#!/usr/bin/env Rscript
# plot ExtendedData5 6
# Inputs are prepared by run_figures.R; exports retain the manuscript asset names.

suppressPackageStartupMessages(
  {
    library(data.table)
    library(ggplot2)
    library(patchwork)
  }
)
args <- commandArgs(TRUE)
stopifnot(
  length(args) ==
    1
)
base <- normalizePath(args[1])
dir.create(
  file.path(base, "figures"),
  showWarnings = FALSE
)
st <- fread(file.path(base, "tables/semisynthetic_mean_delta.csv"))
he <- fread(file.path(base, "tables/semisynthetic_chrXV_R_minus_B.csv"))
incst <- fread(file.path(base, "tables/semisynthetic_segment_increment_effects.csv"))
aseq <- c(
  "A_A", "A_C", "A_D", "A_F", "A_G", "A_H", "A_I", "A_J", "A_K", "A_L", "A_M", "A_N", "A_O",
  "A_P", "A_Q", "A_R"
)
rseq <- c("R_R", "R_V", "R_X")
theme_set(
  theme_classic(base_size = 9, base_family = "Arial") +
    theme(
      axis.text = element_text(colour = "#243B53", size = 8),
      axis.title = element_text(size = 9),
      strip.background = element_rect(fill = "#EEF2F5", colour = NA),
      strip.text = element_text(face = "bold", size = 9),
      legend.position = "top", legend.title = element_blank(), plot.tag = element_text(face = "bold", size = 11)
    )
)
savefig <- function(p, stem, w = 183, h = 170) {
  f <- file.path(base, "figures", stem)
  ww <- w/25.4
  hh <- h/25.4
  quartz(
    type = "pdf", file = paste0(f, ".pdf"),
    width = ww, height = hh, family = "Arial"
  )
  print(p)
  dev.off()
  png(
    paste0(f, ".png"),
    width = round(ww * 600),
    height = round(hh * 600),
    res = 600, type = "quartz"
  )
  print(p)
  dev.off()
}
orderc <- c(aseq, rseq, "synII")
ps <- st[construct != "BY4741"]
ps[, `:=`(construct, factor(construct, levels = rev(orderc)))]
ph <- he[construct != "BY4741"]
ph[, `:=`(construct, factor(construct, levels = rev(orderc)))]
pal <- c(YPD = "#C65E5E", MgCl2 = "#3C7FA2")
pa <- ggplot(ps, aes(mean, construct, colour = condition)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbarh(
    aes(xmin = lo, xmax = hi),
    height = 0.16, position = position_dodge(width = 0.45),
    size = 0.4
  ) +
  geom_point(
    position = position_dodge(width = 0.45),
    size = 1.7
  ) +
  scale_colour_manual(values = pal) +
  labs(
    x = expression("Mean paired " * Delta * " (mm"^2 * ")"),
    y = NULL
  )
pb <- ggplot(ph, aes(beta, construct, colour = condition)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbarh(
    aes(xmin = lo, xmax = hi),
    height = 0.16, position = position_dodge(width = 0.45),
    size = 0.4
  ) +
  geom_point(
    position = position_dodge(width = 0.45),
    size = 1.7
  ) +
  scale_colour_manual(values = pal) +
  labs(
    x = expression("chrXV R - B effect on " * Delta * " (mm"^2 * ")"),
    y = NULL
  )
semifig <- (pa | pb) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a")
savefig(semifig, "ExtendedDataFigure5_semisynthetic_construct_effects", 183, 180)
pi <- copy(incst)
pi[, `:=`(transition, factor(transition, levels = rev(unique(incst$transition))))]
pp <- ggplot(pi, aes(mean, transition, colour = condition)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbarh(
    aes(xmin = lo, xmax = hi),
    height = 0.15, position = position_dodge(width = 0.45),
    size = 0.4
  ) +
  geom_point(
    position = position_dodge(width = 0.45),
    size = 1.8
  ) +
  scale_colour_manual(values = pal) +
  labs(
    x = expression("Paired construct increment (mm"^2 * ")"),
    y = NULL
  )
savefig(pp, "ExtendedDataFigure6_semisynthetic_adjacent_increments", 130, 150)

