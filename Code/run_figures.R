#!/usr/bin/env Rscript
# Figure entry point
# Purpose: Prepare quantitative figure inputs; optionally render the supplied R figures.

file <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file[1])))
source(file.path(script_dir, "utils.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) ||
  all(grepl("^--", args))) args <- c(script_dir, args)
context <- initialize_stage("run_figures", args)
source(file.path(context$root, "figures/prepare_figure_inputs.R"))
workspace <- prepare_figure_inputs(context)
if (!"--prepare-only" %in% args) {
  if (!capabilities("aqua")) {
    stop(
      "The retained figure exports use macOS Quartz. The analysis and input preparation remain portable."
    )
  }
  run <- function(script, arguments) {
    log <- result_path(
      context, paste0(
        "logs/", sub("[.]R$", "", script),
        ".log"
      )
    )
    status <- system2(
      Sys.which("Rscript"),
      args = shQuote(
        c(
          file.path(context$root, "figures", script),
          arguments
        )
      ),
      stdout = log, stderr = log
    )
    if (status != 0L)
      stop("Figure script failed; see ", basename(log))
  }
  results <- result_path(context, "")
  for (folder in c("figures/main", "figures/extended")) {
    dir.create(
      file.path(results, folder),
      recursive = TRUE, showWarnings = FALSE
    )
  }
  for (extension in c("pdf", "png")) {
    file.copy(
      file.path(
        context$root, "inputs/figure_design", paste0("Figure1_experimental_design.", extension)
      ),
      file.path(results, "figures/main"),
      overwrite = TRUE
    )
  }
  run("plot_Figure2.R", workspace)
  run("plot_Figure3.R", c(results, workspace))
  run("plot_ExtendedData1_3.R", results)
  run("plot_ExtendedData4.R", file.path(workspace, "ED4"))
  run("plot_ExtendedData5_6.R", file.path(results, "secondary"))
  run("plot_ExtendedData7.R", c(workspace, "7"))
  if ("--full" %in% args) {
    run("plot_ExtendedData8.R", c(results, workspace))
    run("plot_ExtendedData9.R", file.path(workspace, "ED9"))
  }
  for (folder in c("figures/main", "figures/extended")) {
    files <- list.files(
      file.path(workspace, folder),
      full.names = TRUE
    )
    file.copy(
      files, file.path(results, folder),
      overwrite = TRUE
    )
  }
  for (folder in c("secondary/figures", "figure_workspace/ED9", "figure_workspace/ED4")) {
    files <- list.files(
      file.path(results, folder),
      pattern = "^ExtendedDataFigure.*[.](pdf|png|tiff)$", full.names = TRUE
    )
    file.copy(
      files, file.path(results, "figures/extended"),
      overwrite = TRUE
    )
  }
}
finish_stage(
  context, if ("--prepare-only" %in% args) "quantitative inputs prepared; figures not rendered" else "R-only quantitative figure exports"
)
