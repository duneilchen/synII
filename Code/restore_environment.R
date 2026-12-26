#!/usr/bin/env Rscript
# Environment restoration
# Purpose: Restore pinned versions only when explicitly invoked; requires renv.

if (!requireNamespace("renv", quietly = TRUE)) {
  stop("Install renv before restoring: install.packages('renv')")
}
renv::restore(project = getwd(), lockfile = "renv.lock", prompt = TRUE)
