#!/usr/bin/env Rscript
# plot ExtendedData9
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
qa <- file.path(root, "qa")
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
pca <- read("RNA_PCA_source_data.csv")
res <- read("RNA_genotype_interaction_all_genes.csv")
ledger <- read("chrXV_gene_set_ledger.csv")
patterns <- read("RNA_GO_pattern_summary.csv")
if (mode == "revised") {
  pca[, `:=`(environment, factor(environment, levels = c("YPD", "MgCl2")))]
  res[, `:=`(
    contrast, factor(
      contrast, levels = c(
        "YPD", "MgCl2", setdiff(
          unique(contrast),
          c("YPD", "MgCl2")
        )
      )
    )
  )]
  patterns[, `:=`(layer, factor(layer, levels = c("YPD logCPM", "YPD TPM", "MgCl2 logCPM")))]
}
growth <- ledger[GO_growth == TRUE, gene]
stopifnot(
  nrow(pca) ==
    48, length(unique(pca$segregant_id)) ==
    12, length(growth) ==
    13
)
states <- c(`BY4741-derived` = "#547FA7", `synII-derived` = "#CF6260")
pa <- ggplot(pca, aes(PC1, PC2, colour = tester_state, shape = haplotype)) +
  geom_line(
    aes(group = interaction(environment, segregant_id)),
    colour = "grey80", size = 0.35
  ) +
  geom_point(size = 2.1) +
  facet_wrap(~environment, scales = "free") +
  scale_colour_manual(values = states, labels = c("BY4741", "synII")) +
  labs(x = "PC1 (35.5%)", y = "PC2 (13.9%)", tag = "a") +
  theme(legend.text = element_text(size = 7.3))
vr <- res[retained == TRUE & contrast %in% c("YPD", "MgCl2")]
vr[, `:=`(set, ifelse(chromosome == "chr15", "chrXV", "Other chromosomes"))]
pb <- ggplot(
  vr, aes(
    beta_R_minus_B, -log10(P_OLS),
    colour = set
  )
) +
  geom_point(size = 0.45, alpha = 0.5) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 2, colour = "grey55", size = 0.3
  ) +
  facet_wrap(~contrast) +
  scale_colour_manual(values = c(chrXV = "#7867A6", `Other chromosomes` = "#9FAAB4")) +
  labs(
    x = "R - B effect on paired expression contrast", y = expression(-log[10](P)),
    tag = "b"
  )
vd <- res[chromosome == "chr15" & retained == TRUE & contrast %in% c("YPD", "MgCl2")]
vd[, `:=`(set, ifelse(gene %in% growth, "GO growth-related", "Other chrXV genes"))]
stopifnot(
  all(
    vd[, .N, by = .(contrast, set)][set ==
      "GO growth-related", N] == 12
  ),
  all(
    vd[, .N, by = .(contrast, set)][set ==
      "Other chrXV genes", N] == 546
  )
)
pcplot <- ggplot(vd, aes(set, beta_R_minus_B, fill = set)) +
  geom_violin(scale = "width", alpha = 0.5, colour = NA) +
  geom_point(
    data = vd[set == "GO growth-related"], position = position_jitter(width = 0.08, seed = 4),
    size = 1, alpha = 0.8
  ) +
  stat_summary(fun.y = median, geom = "point", size = 1.4, colour = "#243B53") +
  facet_wrap(~contrast) +
  scale_fill_manual(values = c(`GO growth-related` = "#C98D6A", `Other chrXV genes` = "#9FB4C5")) +
  scale_x_discrete(
    labels = c(
      `GO growth-related` = "GO growth\nn = 12", `Other chrXV genes` = "Other chrXV\nn = 546"
    )
  ) +
  geom_hline(yintercept = 0, linetype = 2, size = 0.3, colour = "grey55") +
  labs(x = NULL, y = "R - B effect on paired logCPM contrast", tag = "c") +
  theme(legend.position = "none", axis.text.x = element_text(size = 7.2))
pd <- ggplot(patterns, aes(layer, fraction, colour = gene_set)) +
  geom_point(
    position = position_dodge(width = 0.45),
    size = 2
  ) +
  geom_text(
    aes(
      label = paste0(negative, "/", n),
      hjust = ifelse(gene_set == "GO growth-related", 1.1, -0.1)
    ),
    vjust = -0.65, position = position_dodge(width = 0.45),
    size = 2.6, show.legend = FALSE
  ) +
  scale_colour_manual(values = c(`GO growth-related` = "#C98D6A", `Other chrXV genes` = "#547FA7")) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = function(x) paste0(
      round(x * 100),
      "%"
    )
  ) +
  labs(x = NULL, y = "Genes with negative interaction effect", tag = "d") +
  theme(axis.text.x = element_text(size = 7.2))
pd <- pd + theme(
  legend.key.height = unit(2.5, "mm"),
  legend.key.width = unit(3, "mm"),
  legend.margin = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.box.spacing = unit(0, "mm"),
  legend.spacing.y = unit(0, "mm")
)
panel_height_mm <- function(plot) {
  g <- ggplotGrob(plot)
  panel_rows <- unique(g$layout[g$layout$name == "panel", "t"])
  79 - sum(convertHeight(g$heights[-panel_rows], "mm", valueOnly = TRUE))
}
draw7 <- function() {
  grid.newpage()
  height_mm <- panel_height_mm(pd)
  fwrite(
    data.table(panel = "d", plotting_height_mm = height_mm),
    file.path(qa, "ED9d_plotting_height_mm.csv")
  )
  stopifnot(height_mm > 65, height_mm < 67)
  pushViewport(
    viewport(
      layout = grid.layout(
        2, 2, heights = unit(
          c(81, 79),
          "mm"
        )
      )
    )
  )
  for (i in 1:4) {
    p <- list(pa, pb, pcplot, pd)[[i]]
    print(
      p, newpage = FALSE, vp = viewport(
        layout.pos.row = if (i <= 2)
          1 else 2, layout.pos.col = if (i%%2 == 1)
          1 else 2
      )
    )
  }
  popViewport()
}
objects <- list(a = pa, b = pb, c = pcplot, d = pd)
saveRDS(
  lapply(objects, ggplot_build),
  file.path(qa, paste0(mode, "_plot_builds.rds"))
)
file <- if (mode == "baseline") file.path(qa, "baseline") else file.path(root, "ExtendedDataFigure9_RNA_molecular_context")
quartz(
  type = "pdf", file = paste0(file, ".pdf"),
  width = 183/25.4, height = 160/25.4, family = "Arial"
)
draw7()
dev.off()
if (mode == "revised") {
  png(
    paste0(file, ".png"),
    width = 183/25.4, height = 160/25.4, units = "in", res = 600, type = "quartz", bg = "white"
  )
  draw7()
  dev.off()
  tiff(
    paste0(file, ".tiff"),
    width = 183/25.4, height = 160/25.4, units = "in", res = 600, type = "quartz", bg = "white",
    compression = "lzw"
  )
  draw7()
  dev.off()
}
png::writePNG(
  pdf_render_page(
    paste0(file, ".pdf"),
    dpi = 200
  ),
  file.path(qa, paste0(mode, "_preview.png"))
)
fwrite(
  pdf_fonts(paste0(file, ".pdf")),
  file.path(qa, paste0(mode, "_fonts.csv"))
)
writeLines(
  capture.output(sessionInfo()),
  file.path(qa, "R_sessionInfo.txt")
)
cat("Completed", mode, "without refitting.\n")
