#!/usr/bin/env Rscript
# plot Figure3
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
stopifnot(
  length(a) ==
    2
)
src <- normalizePath(a[1])
out <- normalizePath(a[2])
work <- dirname(out)
sd <- file.path(out, "figure3_source_data")
dir.create(sd, showWarnings = FALSE)
scan <- fread(file.path(src, "tables/qtl_full_sample_all_markers.csv"))
peaks <- fread(file.path(src, "tables/qtl_full_sample_peaks.csv"))
peaks[, `:=`(display, LOD > threshold95 & empirical_p < 0.05)]
chosen <- c("YPD", "Magnesium_Chloride", "Zeocin")
stopifnot(
  setequal(peaks[display == TRUE]$environment, chosen),
  nrow(scan) ==
    81361
)
chr <- scan[, .(len = max(pos)),
  by = chr][order(chr)]
chr[, `:=`(
  offset, shift(
    cumsum(len + 50000),
    fill = 0
  )
)]
chr[, `:=`(midpoint, (offset + len/2)/1e+06)]
sc <- merge(
  scan[environment %in% chosen], chr[, .(chr, offset)],
  by = "chr", sort = FALSE
)
sc[, `:=`(x, (offset + pos)/1e+06)]
pk <- merge(
  peaks[environment %in% chosen], chr[, .(chr, offset)],
  by = "chr", sort = FALSE
)
pk[, `:=`(x, (offset + pos)/1e+06)]
stopifnot(
  nrow(sc) ==
    3 * 11623, all(pk$n == 1002),
  all(pk$LOD > pk$threshold95)
)
labels <- c(YPD = "YPD", Magnesium_Chloride = "MgCl₂", Zeocin = "Zeocin")
palette <- c(`0` = "#268C82", `1` = "#346CA8")
orange <- "#C0563D"
styles <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(
    axis.text = element_text(size = 7, colour = "#20252A"),
    axis.title = element_text(size = 7, colour = "black"),
    axis.line = element_line(size = 0.3, colour = "#343A40"),
    axis.ticks = element_line(size = 0.3, colour = "#343A40"),
    axis.ticks.length = unit(1.1, "mm"),
    panel.grid.major.y = element_line(size = 0.18, colour = "#EDF0F2"),
    plot.title = element_text(size = 7, face = "bold", margin = margin(b = 2)),
    plot.subtitle = element_text(size = 6.6, colour = "#303940", margin = margin(b = 4)),
    plot.title.position = "plot", plot.margin = margin(3, 5, 2, 4),
    legend.position = "top", legend.title = element_blank(), legend.text = element_text(size = 6.5, colour = "black"),
    legend.key.width = unit(7, "mm"),
    legend.key.height = unit(3, "mm"),
    legend.spacing.x = unit(2.5, "mm"),
    legend.margin = margin(0, 0, 1, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )
plots <- lapply(
  seq_along(chosen),
  function(i) {
    e <- chosen[i]
    d <- sc[environment == e]
    p <- pk[environment == e]
    label <- sprintf(
      "Peak: chr XV, %s bp   |   LOD %.2f   |   n = 1,002", format(p$pos, big.mark = ",", scientific = FALSE, trim = TRUE),
      p$LOD
    )
    ggplot(d, aes(x, LOD)) +
      geom_point(
        aes(colour = factor(chr%%2)),
        size = 0.4, alpha = 0.95, stroke = 0
      ) +
      scale_colour_manual(values = palette, guide = "none") +
      geom_hline(
        data = p, aes(yintercept = threshold95, linetype = "95% genome-wide threshold"),
        size = 0.38, colour = "#56616C"
      ) +
      geom_point(
        data = p, aes(x = x, y = LOD, shape = "Lead marker"),
        size = 2, stroke = 0.6, colour = orange, fill = "white"
      ) +
      scale_shape_manual(name = NULL, values = c(`Lead marker` = 21)) +
      scale_linetype_manual(name = NULL, values = c(`95% genome-wide threshold` = "longdash")) +
      scale_x_continuous(
        breaks = chr$midpoint, labels = as.character(as.roman(chr$chr)),
        limits = c(
          0, max(sc$x) +
          0.025
        ),
        expand = c(0, 0)
      ) +
      scale_y_continuous(
        limits = c(0, 10),
        breaks = c(0, 2.5, 5, 7.5, 10),
        expand = expansion(mult = c(0, 0.018))
      ) +
      labs(
        title = if (e == "Magnesium_Chloride")
          expression(bold(MgCl[2])) else unname(labels[e]),
        subtitle = label, x = if (i == 3)
          "Chromosome" else NULL, y = "LOD"
      ) +
      guides(
        linetype = guide_legend(order = 1),
        shape = guide_legend(order = 2)
      ) +
      styles + theme(
      axis.text.x = if (i < 3)
        element_blank() else element_text(size = 7, colour = "#20252A"),
      axis.ticks.x = if (i < 3)
        element_blank() else element_line(size = 0.3, colour = "#343A40")
    )
  }
)
fig <- (guide_area()/plots[[1]]/plots[[2]]/plots[[3]]) + plot_layout(
  heights = c(0.12, 1, 1, 1.09),
  guides = "collect"
) &
  theme(legend.position = "top")
stem <- file.path(out, "figures/main/Figure3_covariate_conditioned_QTL_48h")
w <- 183/25.4
h <- 146/25.4
quartz(
  type = "pdf", file = paste0(stem, ".pdf"),
  width = w, height = h, family = "Arial"
)
print(fig)
dev.off()
png(
  paste0(stem, ".png"),
  width = 183, height = 146, units = "mm", res = 450, type = "quartz", bg = "white"
)
print(fig)
dev.off()
tiff(
  paste0(stem, ".tiff"),
  width = 183, height = 146, units = "mm", res = 600, type = "quartz", compression = "lzw",
  bg = "white"
)
print(fig)
dev.off()
qa <- file.path(work, "qa")
dir.create(qa, showWarnings = FALSE)
writePNG(
  pdf_render_page(
    paste0(stem, ".pdf"),
    page = 1, dpi = 220
  ),
  file.path(qa, "Figure3_vector_preview.png")
)
fwrite(sc, file.path(sd, "Figure3_scans_plotted.csv"))
fwrite(pk, file.path(sd, "Figure3_thresholds_and_peaks.csv"))
fwrite(peaks, file.path(sd, "Figure3_seven_environment_selection.csv"))
fwrite(chr, file.path(sd, "Figure3_chromosome_layout.csv"))
plate <- fread(file.path(src, "tables/focal_effect_by_source_plate.csv"))
direction <- plate[, .(
  negative = sum(beta < 0),
  positive = sum(beta > 0),
  total = .N
),
  by = environment]
stopifnot(
  direction[environment == "YPD"]$negative == 11, direction[environment == "Magnesium_Chloride"]$negative ==
    10
)
rat <- fread(file.path(src, "tables/state_decomposition_and_scale_sensitivity.csv"))[environment %in%
  c("YPD", "Magnesium_Chloride") &
  response == "log_ratio"]
stopifnot(all(rat$beta < 0))
fwrite(direction, file.path(sd, "Existing_plate_effect_directions.csv"))
fwrite(rat, file.path(sd, "Existing_log_ratio_effects.csv"))
fonts <- pdf_fonts(paste0(stem, ".pdf"))
stopifnot(all(fonts$embedded))
fwrite(fonts, file.path(qa, "Figure3_pdf_fonts.csv"))
stopifnot(
  pdf_info(paste0(stem, ".pdf"))$pages ==
    1
)
original <- scan[environment %in% chosen][order(environment, marker)]
replayed <- sc[, names(scan),
  with = FALSE][order(environment, marker)]
stopifnot(isTRUE(all.equal(original, replayed, check.attributes = FALSE, tolerance = 0)))
writeLines(
  capture.output(sessionInfo()),
  file.path(qa, "R_sessionInfo.txt")
)
cat(
  "Figure3 exports complete: YPD, MgCl2, zeocin; 34869 original scores; common LOD 0–10; 183 x 146 mm.\n"
)
