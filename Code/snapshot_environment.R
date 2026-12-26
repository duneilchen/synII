#!/usr/bin/env Rscript
# Environment snapshot
# Purpose: Record installed package DESCRIPTION versions and the actual R session.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else getwd())
required <- c(
  "data.table", "readxl", "MASS", "qtl", "Matrix", "ggplot2", "patchwork", "pdftools",
  "png", "jsonlite", "digest", "formatR", "ggrepel"
)
installed <- installed.packages()
stopifnot(all(required %in% rownames(installed)))
dependencies <- tools::package_dependencies(
  required, db = installed, which = c("Depends", "Imports", "LinkingTo"),
  recursive = TRUE
)
packages <- sort(unique(c(required, unlist(dependencies))))
packages <- packages[packages %in% rownames(installed)]
packages <- packages[is.na(installed[packages, "Priority"]) |
  installed[packages, "Priority"] != "base"]
records <- setNames(
  lapply(
    packages, function(package) {
      description <- packageDescription(package)
      dependencies <- tools::package_dependencies(
        package, db = installed, which = c("Depends", "Imports", "LinkingTo"),
        recursive = FALSE
      )[[1]]
      list(
        Package = package, Version = as.character(description$Version),
        Source = "Repository", Repository = "CRAN", Requirements = as.list(sort(unique(dependencies[!is.na(dependencies)])))
      )
    }
  ),
  packages
)
lock <- list(
  R = list(
    Version = as.character(getRversion()),
    Repositories = list(list(Name = "CRAN", URL = "https://cloud.r-project.org"))
  ),
  Packages = records
)
writeLines(
  jsonlite::toJSON(lock, auto_unbox = TRUE, pretty = TRUE),
  file.path(root, "renv.lock")
)
versions <- data.frame(
  package = packages, version = installed[packages, "Version"], library = installed[packages,
    "LibPath"], row.names = NULL
)
write.csv(
  versions, file.path(root, "results/logs/package_versions.csv"),
  row.names = FALSE
)
writeLines(
  capture.output(sessionInfo()),
  file.path(root, "results/logs/environment_snapshot_sessionInfo.txt")
)
message(
  "Recorded ", length(packages),
  " installed package versions; restore was not attempted."
)
