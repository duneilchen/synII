#!/usr/bin/env Rscript
# plot Figure2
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
    1
)
root <- normalizePath(a[1])
sd <- file.path(root, "figure2_source_data")
states <- fread(file.path(sd, "Figure2a_raw_background_means.csv"))
pair <- fread(file.path(sd, "Figure2b_paired_delta.csv"))
envs <- c(
  "YPD", "YPD:37C", "Sorbitol", "Ethanol", "Magnesium_Chloride", "Cycloheximide", "Zeocin"
)
labs_env <- c("YPD", "YPD\n37 C", "Sorbitol", "Ethanol", "MgCl2", "Cyclo-\nheximide", "Zeocin")
axis_names <- c("YPD", "YPD 37 C", "Sorbitol", "Ethanol", "MgCl2", "Cycloheximide", "Zeocin")
ec <- function(x) factor(x, levels = envs, labels = labs_env)
states[, `:=`(env, ec(environment))]
pair[, `:=`(env, ec(environment))]
state_col <- c(`BY4741-derived` = "#527FAA", `synII-derived` = "#D05A58")
states[, `:=`(state, factor(state, levels = names(state_col)))]
counts <- pair[, .(n = uniqueN(segregant_id)),
  by = environment]
counts <- counts[match(envs, environment)]
stopifnot(
  nrow(pair) ==
    6924, nrow(states) ==
    13848, identical(counts$n, c(1002L, 912L, 1002L, 1002L, 1002L, 1002L, 1002L))
)
wide <- dcast(states, segregant_id + environment ~ state, value.var = "area")
check <- merge(
  pair, wide, by = c("segregant_id", "environment"),
  all = TRUE
)
stopifnot(
  nrow(check) ==
    6924, max(abs(check[["synII-derived"]] - check[["BY4741-derived"]] - check$delta_mm2)) <
    1e-12
)
counts[, `:=`(
  axis_label, paste0(
    axis_names, "\n(n = ", format(n, big.mark = ",", trim = TRUE),
    ")"
  )
)]
tick_labels <- setNames(counts$axis_label, labs_env)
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
pv <- ggplot(states, aes(env, area, fill = state)) +
  geom_violin(
    aes(group = interaction(env, state)),
    position = position_dodge(0.82),
    width = 0.78, alpha = 0.4, colour = NA, trim = TRUE
  ) +
  geom_point(
    aes(group = state),
    colour = "#33414A", position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.82, seed = 20261111),
    size = 0.26, alpha = 0.35, stroke = 0
  ) +
  scale_fill_manual(values = state_col) +
  scale_colour_manual(values = state_col) +
  labs(
    x = NULL, y = expression("Colony area (mm"^2 * ")"),
    fill = NULL, colour = NULL
  ) +
  theme(legend.position = "top")
pd <- ggplot(pair, aes(env, delta_mm2)) +
  geom_hline(yintercept = 0, linetype = 2, size = 0.3, colour = "#7A838C") +
  geom_violin(fill = "#C7DAD5", colour = NA, width = 0.72, trim = TRUE) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0, seed = 20261112),
    colour = "#426D64", alpha = 0.35, size = 0.25, stroke = 0
  ) +
  scale_x_discrete(labels = tick_labels) +
  labs(x = "Environment", y = expression(Delta * " colony area (mm"^2 * ")")) +
  theme(
    legend.position = "none", axis.text.x = element_text(size = 7, lineheight = 1.15, margin = margin(t = 3))
  )
stopifnot(
  !any(
    vapply(
      c(pv$layers, pd$layers),
      function(x) inherits(x$geom, "GeomText"),
      logical(1)
    )
  )
)
fig2 <- (pv/pd) + plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "a")
stem <- file.path(root, "figures/main/Figure2_tester_states_and_delta_48h")
quartz(
  type = "pdf", file = paste0(stem, ".pdf"),
  width = 183/25.4, height = 150/25.4, family = "Arial"
)
print(fig2)
dev.off()
png(
  paste0(stem, ".png"),
  width = 183, height = 150, units = "mm", res = 600, type = "quartz", bg = "white"
)
print(fig2)
dev.off()
tiff(
  paste0(stem, ".tiff"),
  width = 183, height = 150, units = "mm", res = 600, type = "quartz", compression = "lzw",
  bg = "white"
)
print(fig2)
dev.off()
qa <- file.path(
  dirname(root),
  "qa"
)
dir.create(qa, showWarnings = FALSE)
writePNG(
  pdf_render_page(
    paste0(stem, ".pdf"),
    page = 1, dpi = 220
  ),
  file.path(qa, "Figure2_vector_preview.png")
)
fonts <- pdf_fonts(paste0(stem, ".pdf"))
stopifnot(
  all(fonts$embedded),
  pdf_info(paste0(stem, ".pdf"))$pages ==
    1
)
fwrite(counts, file.path(sd, "Figure2_sample_sizes_and_axis_labels.csv"))
fwrite(fonts, file.path(qa, "Figure2_pdf_fonts.csv"))
writeLines(
  capture.output(sessionInfo()),
  file.path(qa, "R_sessionInfo.txt")
)
cat(
  "Figure2 exported; n in lower x-axis labels; 6924 paired backgrounds; existing state/delta values checked.\n"
)
