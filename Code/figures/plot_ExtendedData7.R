#!/usr/bin/env Rscript
# plot ExtendedData7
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
selected <- if (length(a) >=
  2) a[2] else "7"
src <- file.path(root, "extended_figure_source_data")
out <- file.path(root, "figures/extended")
qa <- file.path(
  dirname(root),
  "qa"
)
dir.create(qa, showWarnings = FALSE)
read <- function(n) fread(file.path(src, n))
theme_set(
  theme_classic(base_size = 9, base_family = "Helvetica") +
    theme(
      axis.line = element_line(size = 0.35, colour = "#243B53"),
      axis.text = element_text(colour = "#243B53"),
      strip.background = element_rect(fill = "#EEF2F5", colour = NA),
      strip.text = element_text(face = "bold"),
      legend.position = "top", legend.title = element_blank(), plot.margin = margin(5, 7, 5, 5),
      plot.tag = element_text(size = 10, face = "bold")
    )
)
export <- function(draw, stem, width, height) {
  w <- width/25.4
  h <- height/25.4
  quartz(
    type = "pdf", file = file.path(out, paste0(stem, ".pdf")),
    width = w, height = h, family = "Arial"
  )
  draw()
  dev.off()
  png(
    file.path(out, paste0(stem, ".png")),
    width = w, height = h, units = "in", res = 600, type = "quartz", bg = "white"
  )
  draw()
  dev.off()
  tiff(
    file.path(out, paste0(stem, ".tiff")),
    width = w, height = h, units = "in", res = 600, type = "quartz", bg = "white", compression = "lzw"
  )
  draw()
  dev.off()
  p <- file.path(out, paste0(stem, ".pdf"))
  stopifnot(
    pdf_info(p)$pages ==
      1
  )
  fonts <- pdf_fonts(p)
  stopifnot(all(fonts$embedded))
  fwrite(fonts, file.path(qa, paste0(stem, "_fonts.csv")))
  b <- pdf_render_page(p, dpi = 220)
  png::writePNG(b, file.path(qa, paste0(stem, "_preview.png")))
}
ys <- read("yko_direct_BY_contrast_all_ORFs.csv")
cf <- read("yko_direct_contrast_test_families.csv")
stopifnot(
  nrow(ys) ==
    1401, nrow(cf) ==
    4
)
ys[, `:=`(condition, factor(condition, levels = c("YPD", "MgCl2")))]
ys[, `:=`(segregant_mate, factor(segregant_mate, levels = c("MATa", "MATalpha")))]
cf[, `:=`(condition, factor(condition, levels = c("YPD", "MgCl2")))]
cf[, `:=`(segregant_mate, factor(segregant_mate, levels = c("MATa", "MATalpha")))]
cf[, `:=`(label, paste0(n_FDR05, "/", n_tests))]
stopifnot(setequal(cf$label, c("194/346", "239/347", "213/346", "240/350")))
py1 <- ggplot(ys, aes(segregant_mate, mean, fill = segregant_mate)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60", size = 0.35) +
  geom_violin(colour = NA, alpha = 0.25, trim = TRUE) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 20261111),
    size = 0.55, alpha = 0.45
  ) +
  facet_wrap(~condition) +
  scale_fill_manual(values = c("#4E7FA3", "#C65E5E")) +
  labs(x = NULL, y = expression("Mean YKO - BY4741 (mm"^2 * ")")) +
  theme(legend.position = "none")
py2 <- ggplot(cf, aes(segregant_mate, n_FDR05/n_tests, fill = segregant_mate)) +
  geom_col(width = 0.6) +
  geom_text(
    aes(label = label),
    vjust = -0.5, size = 2.8
  ) +
  facet_wrap(~condition) +
  scale_fill_manual(values = c("#4E7FA3", "#C65E5E")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "ORF contrasts with BH-adjusted P < 0.05") +
  theme(legend.position = "none")
fig6 <- (py1/py2) + plot_annotation(tag_levels = "a")
if (selected %in% c("all", "7")) export(
  function() print(fig6),
  "ExtendedDataFigure7_YKO_direct_growth_contrasts", 130, 150
)

