#!/usr/bin/env Rscript
# Analysis entry point
# Purpose: Run numbered R modules in separate processes and capture each command output.

args <- commandArgs(trailingOnly = TRUE)
file <- grep("^--file=", commandArgs(), value = TRUE)
default_root <- dirname(normalizePath(sub("^--file=", "", file[1])))
positional <- args[!grepl("^--", args)]
root <- normalizePath(if (length(positional)) positional[1] else default_root)
selection <- grep("^--stages=", args, value = TRUE)
parse_stages <- function(text) {
  unlist(
    lapply(
      strsplit(text, ",", fixed = TRUE)[[1]],
      function(part) {
        endpoints <- as.integer(strsplit(part, "-", fixed = TRUE)[[1]])
        if (length(endpoints) ==
          2L)
          seq.int(endpoints[1], endpoints[2]) else endpoints
      }
    )
  )
}
stages <- if (length(selection)) {
  parse_stages(sub("^--stages=", "", selection[1]))
} else {
  if ("--full" %in% args) seq_len(21L) else seq_len(13L)
}
forward <- args[grepl("^--", args) &
  !grepl("^--stages=", args) & args != "--full"]
scripts <- list.files(root, pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE)
numbers <- as.integer(
  substr(
    basename(scripts),
    1, 2
  )
)
scripts <- scripts[numbers %in% stages]
scripts <- scripts[order(basename(scripts))]
dir.create(
  file.path(root, "results/logs"),
  recursive = TRUE, showWarnings = FALSE
)
for (script in scripts) {
  log <- file.path(
    root, "results/logs", paste0(
      basename(script),
      ".log"
    )
  )
  message(
    "Running ", basename(script),
    "; log: ", basename(log)
  )
  status <- system2(
    Sys.which("Rscript"),
    args = shQuote(c(script, root, forward)),
    stdout = log, stderr = log
  )
  if (status != 0L) {
    cat(
      readLines(log, warn = FALSE),
      sep = "\n"
    )
    stop(
      "Stage failed: ", basename(script),
      "; exit status ", status
    )
  }
}
message(
  "Selected analysis modules completed. External quantification is not started automatically."
)
