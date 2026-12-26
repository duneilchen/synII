#!/usr/bin/env Rscript
# 10_semisynthetic_analysis.R
#
# Purpose: Reconstruct 190 backgrounds and fit construct means, haplotype effects and
#   control sharing.
# Inputs: 42 raw AllColonies.tsv files; P1/P2 source maps; module 03 genotype cache.
# Outputs: results/secondary/data/semisynthetic_*.csv;
#   results/secondary/tables/semisynthetic_*.csv.
# Requires: 03
# Run: Rscript 10_semisynthetic_analysis.R [package_directory]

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
  context <- initialize_stage("10_semisynthetic_analysis", args)

  genotype <- load_genotype_cache(context)
  read_panel <- function(name) {
    data <- fread(file.path(context$root, "inputs/semisynthetic", paste0(name, ".csv")))
    data[, `:=`(
      panel = name, Well = toupper(trimws(Well)),
      Segregant = trimws(Segregant)
    )]
    data[, `:=`(
      nonblank, !is.na(Segregant) &
        nzchar(Segregant) &
        Segregant != "blank"
    )]
    data
  }
  panels <- rbindlist(
    lapply(
      c("P1", "P2"),
      read_panel
    )
  )
  map <- data.table(sector = 0:383)
  map[, `:=`(
    physical_row = floor(sector/24),
    physical_col = sector%%24
  )]
  map[, `:=`(panel, ifelse(physical_row%%2 == 0, "P1", "P2"))]
  map[, `:=`(
    Well, paste0(
      LETTERS[floor(physical_row/2) +
        1L], floor(physical_col/2) +
        1L
    )
  )]
  map <- merge(
    map, panels[, .(panel, Well, Segregant, nonblank)],
    by = c("panel", "Well"),
    all.x = TRUE, sort = FALSE
  )
  map <- map[nonblank == TRUE]
  stopifnot(
    uniqueN(map$Segregant) ==
      190L
  )
  files <- list.files(
    file.path(context$root, "inputs/semisynthetic/colonies"),
    pattern = "^AllColonies[.]tsv$", recursive = TRUE, full.names = TRUE
  )
  stopifnot(
    length(files) ==
      42L
  )
  growth <- rbindlist(
    lapply(
      files, function(file) {
        folder <- basename(dirname(file))
        condition <- if (grepl("_MgCl2_", folder))
          "MgCl2" else "YPD"
        construct <- sub(".*_(MgCl2|YPD)_", "", folder)
        raw <- fread(
          file, na.strings = c("", "NA"),
          check.names = FALSE
        )
        area_column <- names(raw)[grepl("^Colony_Area", names(raw))]
        stopifnot(
          length(area_column) ==
          1L, "SourcePlate_Sector" %in% names(raw)
        )
        raw[, `:=`(sector, as.integer(SourcePlate_Sector))]
        raw[, `:=`(area, suppressWarnings(as.numeric(get(area_column))))]
        sector <- raw[sector %in% 0:383, .(area = mean_available(area)),
          by = sector]
        values <- merge(map, sector, by = "sector", all.x = TRUE, sort = FALSE)
        values[, .(
          condition = condition, construct = construct, panel = panel[1], growth = mean_available(area),
          n_spots = sum(is.finite(area)),
          expected_spots = 2L, complete_2spot = sum(is.finite(area)) ==
          2L
        ),
          by = .(segregant = Segregant)]
      }
    )
  )
  growth[, `:=`(haplotype, ifelse(genotype$G[segregant, genotype$focal] == 1, "R", "B"))]
  by <- growth[construct == "BY4741", .(condition, segregant, BY = growth, n_BY = n_spots)]
  full <- growth[construct == "synII", .(condition, segregant, full = growth, n_full = n_spots)]
  data <- merge(
    merge(growth, by, by = c("condition", "segregant")),
    full, by = c("condition", "segregant")
  )
  data[, `:=`(delta = growth - BY, delta_full = full - BY)]
  write_result(context, data, "secondary/data/semisynthetic_paired_delta_all_backgrounds.csv")
  means <- data[is.finite(delta),
    mean_interval(delta),
    by = .(condition, construct)]
  means[, `:=`(q, p.adjust(p, "BH")),
    by = condition]
  grouped <- data[is.finite(delta),
    mean_interval(delta),
    by = .(condition, construct, haplotype)]
  effects <- data[is.finite(delta),
    {
      fit <- lm(
        delta ~ factor(haplotype),
        data = .SD
      )
      coefficient <- summary(fit)$coefficients[2,
        ]
      interval <- confint(fit)[2,
        ]
      list(
        n = .N, n_B = sum(haplotype == "B"),
        n_R = sum(haplotype == "R"),
        beta = coefficient[1], se = coefficient[2], lo = interval[1], hi = interval[2],
        p = coefficient[4]
      )
    }, by = .(condition, construct)]
  effects[, `:=`(q, p.adjust(p, "BH")),
    by = condition]
  coordinates <- panels[nonblank == TRUE, .(
    segregant = Segregant, source_panel = panel, source_row = sub("[0-9]+$", "", Well),
    source_col = as.integer(sub("^[A-Z]+", "", Well))
  )]
  adjusted <- merge(data, coordinates, by = "segregant", all.x = TRUE)
  adjusted[, `:=`(R_haplotype, as.integer(haplotype == "R"))]
  sensitivity <- adjusted[construct != "BY4741" & is.finite(delta),
    {
      fit <- lm(
        delta ~ R_haplotype + factor(source_panel) +
          factor(source_row) +
          factor(source_col),
        data = .SD
      )
      coefficient <- summary(fit)$coefficients["R_haplotype",
        ]
      interval <- confint(fit)["R_haplotype",
        ]
      X <- model.matrix(fit)
      inverse <- solve(crossprod(X))
      residual <- resid(fit)/pmax(
        1 - hatvalues(fit),
        1e-08
      )
      hc3 <- inverse %*% crossprod(X * as.numeric(residual)) %*%
        inverse
      se3 <- sqrt(hc3["R_haplotype", "R_haplotype"])
      beta <- unname(coefficient[1])
      df <- df.residual(fit)
      list(
        n = .N, n_B = sum(R_haplotype == 0),
        n_R = sum(R_haplotype == 1),
        beta = beta, se = unname(coefficient[2]),
        lo = interval[1], hi = interval[2], p = unname(coefficient[4]),
        hc3_se = se3, hc3_lo = beta - qt(0.975, df) *
          se3, hc3_hi = beta + qt(0.975, df) *
          se3, hc3_p = 2 * pt(
          -abs(beta/se3),
          df
        ),
        residual_df = df, model = "Delta ~ R haplotype + categorical source panel + source row + source column"
      )
    }, by = .(condition, construct)]
  sensitivity[, `:=`(
    q = p.adjust(p, "BH"),
    hc3_q = p.adjust(hc3_p, "BH")
  ),
    by = condition]
  sensitivity <- merge(
    sensitivity, effects[, .(condition, construct, unadjusted_beta = beta, unadjusted_q = q)],
    by = c("condition", "construct"),
    all.x = TRUE
  )
  correlations <- data[!construct %in% c("BY4741", "synII"),
    {
      valid <- .SD[is.finite(growth) &
        is.finite(full) &
        is.finite(BY)]
      residual_x <- resid(lm(growth ~ BY, valid))
      residual_y <- resid(lm(full ~ BY, valid))
      list(
        n = nrow(valid),
        r_delta = cor(valid$delta, valid$delta_full),
        r_raw_states = cor(valid$growth, valid$full),
        r_partial_BY = cor(residual_x, residual_y),
        rmse_vs_full = sqrt(mean((valid$growth - valid$full)^2)),
        mean_difference_vs_full = mean(valid$growth - valid$full)
      )
    }, by = .(condition, construct)]
  for (object in c("means", "grouped", "effects", "sensitivity", "correlations")) {
    names <- c(
      means = "semisynthetic_mean_delta", grouped = "semisynthetic_delta_by_chrXV",
      effects = "semisynthetic_chrXV_R_minus_B", sensitivity = "semisynthetic_focal_coordinate_sensitivity",
      correlations = "semisynthetic_full_similarity_shared_control_sensitivity"
    )
    write_result(
      context, get(object),
      paste0("secondary/tables/", names[object], ".csv")
    )
  }
  write_result(context, panels, "secondary/data/semisynthetic_source_panels.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
