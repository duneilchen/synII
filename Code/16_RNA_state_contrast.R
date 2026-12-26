#!/usr/bin/env Rscript
# 16_RNA_state_contrast.R
#
# Purpose: Estimate paired expression changes, expression ratios and BH-adjusted state
#   contrasts.
# Inputs: Module 15 normalized expression cache and candidate gene definitions.
# Outputs: results/rnaseq/tables/RNA_mean_tester_state_contrasts.csv; candidate
#   expression outputs.
# Requires: 15
# Run: Rscript 16_RNA_state_contrast.R [package_directory]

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
  context <- initialize_stage("16_RNA_state_contrast", args)

  RNA <- load_RNA_cache(context)
  genes <- context$config$candidate_genes
  paired_test <- function(matrix) {
    estimate <- rowMeans(matrix)
    se <- apply(matrix, 1, sd)/sqrt(length(RNA$ids))
    df <- length(RNA$ids) -
      1L
    p <- 2 * pt(
      abs(estimate/se),
      df, lower.tail = FALSE
    )
    adjusted <- rep(NA_real_, length(p))
    adjusted[RNA$keep] <- p.adjust(p[RNA$keep], "BH")
    data.table(
      gene = rownames(matrix),
      mean_log2_synII_minus_BY = estimate, se = se, CI_low = estimate - qt(0.975, df) *
        se, CI_high = estimate + qt(0.975, df) *
        se, P_paired_t = p, q_BH_6278 = adjusted, n_backgrounds = length(RNA$ids)
    )
  }
  all_states <- list()
  for (environment in c("YPD", "MgCl2")) for (normalization in c("logCPM", "median_ratio")) {
    matrix <- if (normalization == "logCPM")
      RNA$delta[[environment]] else RNA$delta_median[[environment]]
    table <- paired_test(matrix)
    table[, `:=`(environment = environment, normalization = normalization)]
    all_states[[paste(environment, normalization)]] <- table
  }
  all_states <- rbindlist(all_states)
  all_states[, `:=`(q_BH_12556, NA_real_)]
  for (normalization in unique(all_states$normalization)) {
    eligible <- which(
      all_states$normalization == normalization & all_states$gene %in% rownames(RNA$counts)[RNA$keep]
    )
    all_states$q_BH_12556[eligible] <- p.adjust(all_states$P_paired_t[eligible], "BH")
  }
  primary <- all_states[normalization == "logCPM", .(
    gene, environment, mean_state_delta = mean_log2_synII_minus_BY, se, CI_low, CI_high,
    P = P_paired_t, q_BH_retained = q_BH_6278, retained = gene %in% rownames(RNA$counts)[RNA$keep],
    n = n_backgrounds
  )]
  candidate <- all_states[gene %in% genes]
  candidate[, `:=`(symbol, names(genes)[match(gene, genes)])]
  candidate[, `:=`(
    geometric_ratio_synII_BY = 2^mean_log2_synII_minus_BY, ratio_CI_low = 2^CI_low, ratio_CI_high = 2^CI_high
  )]
  setcolorder(
    candidate, c(
      "symbol", "gene", "environment", "normalization", setdiff(
        names(candidate),
        c("symbol", "gene", "environment", "normalization")
      )
    )
  )
  # All eight positional candidates remain available; no expression-sign selection.
  samples <- rbindlist(
    lapply(
      seq_along(genes),
      function(i) {
        data <- as.data.table(RNA$metadata)
        data[, `:=`(
          gene = unname(genes[i]),
          symbol = names(genes)[i]
        )]
        data[, `:=`(
          raw_count = RNA$counts[gene[1], sample], CPM = RNA$CPM[gene[1], sample],
          logCPM = RNA$logCPM[gene[1], sample], median_ratio_log_expression = RNA$median_log[gene[1],
          sample]
        )]
        data
      }
    )
  )
  paired <- rbindlist(
    lapply(
      names(RNA$delta),
      function(environment) {
        data <- data.table(
          gene = rep(
          unname(genes),
          each = 12
        ),
          symbol = rep(
          names(genes),
          each = 12
        ),
          segregant_id = rep(RNA$ids, length(genes)),
          expression_delta_logCPM = as.numeric(t(RNA$delta[[environment]][genes, , drop = FALSE]))
        )
        data[, `:=`(
          environment = environment, haplotype = ifelse(
          RNA$G[match(segregant_id, RNA$ids)] ==
            1, "R", "B"
        )
        )]
        data
      }
    )
  )
  groups <- samples[, .(
    n = .N, mean_CPM = mean(CPM),
    median_CPM = median(CPM),
    mean_logCPM = mean(logCPM),
    median_raw_count = median(raw_count)
  ),
    by = .(symbol, gene, environment, tester_state, haplotype)]
  write_result(context, primary, "rnaseq/tables/RNA_mean_tester_state_contrasts.csv")
  write_result(context, candidate, "rnaseq/tables/candidate_tester_state_expression.csv")
  write_result(context, samples, "rnaseq/data/candidate_sample_expression.csv")
  write_result(context, paired, "rnaseq/data/candidate_paired_expression_deltas.csv")
  write_result(context, groups, "rnaseq/tables/candidate_four_group_expression_summary.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
