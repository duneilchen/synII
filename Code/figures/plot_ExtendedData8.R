#!/usr/bin/env Rscript
# plot ExtendedData8
# Inputs are prepared by run_figures.R; exports retain the manuscript asset names.

suppressPackageStartupMessages(
  {
    library(data.table)
    library(ggplot2)
    library(patchwork)
  }
)
a <- commandArgs(TRUE)
stopifnot(
  length(a) ==
    2
)
results <- normalizePath(a[1])
project <- normalizePath(a[2])
out <- file.path(project, "candidate_expression")
dir.create(out, showWarnings = FALSE)
dir.create(
  file.path(out, "qa"),
  showWarnings = FALSE
)
long <- fread(file.path(results, "rnaseq/data/candidate_sample_expression.csv"))
st <- fread(file.path(results, "rnaseq/tables/candidate_tester_state_expression.csv"))
theme_set(
  theme_classic(base_size = 8, base_family = "Arial") +
    theme(
      axis.text = element_text(size = 8, colour = "#30343A"),
      axis.title = element_text(size = 8),
      strip.background = element_rect(fill = "#F2F4F6", colour = NA),
      strip.text = element_text(size = 8, face = "bold"),
      legend.position = "top", legend.title = element_blank(), plot.tag = element_text(size = 9, face = "bold"),
      plot.title = element_text(size = 9, face = "bold"),
      plot.subtitle = element_text(size = 7.5),
      panel.spacing = unit(4, "mm"),
      plot.margin = margin(5, 6, 5, 5)
    )
)
cols <- c(`BY4741-derived` = "#527FAA", `synII-derived` = "#D05A58")
savefig <- function(p, name, h) {
  stem <- file.path(project, "figures/extended", "ExtendedDataFigure8_candidate_expression")
  w <- 183/25.4
  hh <- h/25.4
  quartz(
    type = "pdf", file = paste0(stem, ".pdf"),
    width = w, height = hh, family = "Arial"
  )
  print(p)
  dev.off()
  png(
    paste0(stem, ".png"),
    width = 183, height = h, units = "mm", res = 600, type = "quartz"
  )
  print(p)
  dev.off()
  tiff(
    paste0(stem, ".tiff"),
    width = 183, height = h, units = "mm", res = 600, type = "quartz", compression = "lzw"
  )
  print(p)
  dev.off()
  png(
    file.path(out, "qa", paste0(name, "_preview.png")),
    width = 183, height = h, units = "mm", res = 180, type = "quartz"
  )
  print(p)
  dev.off()
}
pl <- copy(long[symbol %in% c("CAT5", "UBP2")])
pl[, `:=`(symbol, factor(symbol, levels = c("CAT5", "UBP2")))]
pl[, `:=`(environment, factor(environment, levels = c("YPD", "MgCl2")))]
pl[, `:=`(tester_state, factor(tester_state, levels = names(cols)))]
labels <- st[normalization == "logCPM" & symbol %in% c("CAT5", "UBP2")]
labels[, `:=`(symbol, factor(symbol, levels = c("CAT5", "UBP2")))]
labels[, `:=`(environment, factor(environment, levels = c("YPD", "MgCl2")))]
labels[, `:=`(label, sprintf("synII/BY = %.3f; BH-adjusted P = %.3g", geometric_ratio_synII_BY, q_BH_6278))]
pa <- ggplot(pl, aes(tester_state, logCPM)) +
  geom_line(
    aes(group = segregant_id),
    colour = "#C2C6CA", size = 0.35
  ) +
  geom_point(
    aes(colour = tester_state, shape = haplotype),
    size = 2
  ) +
  facet_wrap(~symbol + environment, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = c(B = 16, R = 17)) +
  scale_x_discrete(labels = c(`BY4741-derived` = "BY4741-derived", `synII-derived` = "synII-derived")) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.22))) +
  geom_text(
    data = labels, aes(x = 1.5, y = Inf, label = label),
    inherit.aes = FALSE, vjust = 1.6, size = 2.5, colour = "#30343A"
  ) +
  labs(
    x = NULL, y = "Expression (log2 CPM)", title = "Paired expression of CAT5 and UBP2",
    subtitle = "12 matched backgrounds per environment; shapes show focal chrXV haplotype"
  )
savefig(pa, "Candidate_CAT5_UBP2_paired_expression", 140)
