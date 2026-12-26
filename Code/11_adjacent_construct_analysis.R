#!/usr/bin/env Rscript
# 11_adjacent_construct_analysis.R
#
# Purpose: Compare adjacent construct stages using paired differences and a 34-test BH
#   family.
# Inputs: Module 10 paired construct values; construction interval endpoints.
# Outputs: results/secondary/data/semisynthetic_segment_increment_source.csv; segment
#   effect table.
# Requires: 10
# Run: Rscript 11_adjacent_construct_analysis.R [package_directory]

script_dir <- local(
  {
    file <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(file))
      dirname(normalizePath(sub("^--file=", "", file[1]))) else getwd()
  }
)
source(file.path(script_dir, "utils.R"))

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) ||
    all(grepl("^--", args)))
    args <- c(script_dir, args)
  context <- initialize_stage("11_adjacent_construct_analysis", args)

  data <- read_result(context, "secondary/data/semisynthetic_paired_delta_all_backgrounds.csv")
  intervals <- fread(file.path(context$root, "../04_Metadata/semisynthetic_construct_intervals.csv"))
  sequences <- list(
    c(
      "A_A", "A_C", "A_D", "A_F", "A_G", "A_H", "A_I", "A_J", "A_K", "A_L", "A_M",
      "A_N", "A_O", "A_P", "A_Q", "A_R"
    ),
    c("R_R", "R_V", "R_X")
  )
  transitions <- list()
  for (sequence in sequences) for (i in 2:length(sequence)) {
    previous_id <- sequence[i - 1L]
    next_id <- sequence[i]
    values <- merge(
      data[construct == previous_id, .(condition, segregant, previous = delta)],
      data[construct == next_id, .(condition, segregant, next_value = delta)],
      by = c("condition", "segregant")
    )
    values[, `:=`(
      increment = next_value - previous, previous_construct = previous_id, next_construct = next_id,
      start_kb = intervals$interval_end[match(previous_id, intervals$construct)],
      end_kb = intervals$interval_end[match(next_id, intervals$construct)]
    )]
    transitions[[length(transitions) +
      1L]] <- values
  }
  transitions <- rbindlist(transitions)
  effects <- transitions[is.finite(increment),
    mean_interval(increment),
    by = .(condition, previous_construct, next_construct, start_kb, end_kb)]
  stopifnot(
    nrow(effects) ==
      34L
  )
  effects[, `:=`(q, p.adjust(p, "BH"))]
  effects[, `:=`(transition, paste0(previous_construct, " to ", next_construct))]
  write_result(context, transitions, "secondary/data/semisynthetic_segment_increment_source.csv")
  write_result(context, effects, "secondary/tables/semisynthetic_segment_increment_effects.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
