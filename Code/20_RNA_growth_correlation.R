#!/usr/bin/env Rscript
# 20_RNA_growth_correlation.R
#
# Purpose: Estimate expression-growth rank correlations while controlling the focal
#   genotype.
# Inputs: Module 01 paired growth; module 15 paired expression cache.
# Outputs: results/rnaseq/tables/RNA_phenotype_partial_correlations.csv; matched growth
#   and candidates.
# Requires: 01; 15
# Run: Rscript 20_RNA_growth_correlation.R [package_directory]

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
  context <- initialize_stage("20_RNA_growth_correlation", args)

  RNA <- load_RNA_cache(context)
  delta <- RNA$delta
  keep <- RNA$keep
  ids <- RNA$ids
  G <- RNA$G
  ga <- as.data.frame(RNA$gene_models)
  write_csv <- function(data, name) write_result(context, data, paste0("rnaseq/", name))
  # Correlation is exploratory and shares 12 selected backgrounds with the QTL; adjust for focal genotype.
  phfile <- result_path(context, "data/primary_paired_dataset_48h.csv")
  ph <- fread(phfile)
  cors <- list()
  phenotype_matched <- list()
  for (e in names(delta)) {
    pe <- if (e == "MgCl2" && !e %in% ph$environment)
      "Magnesium_Chloride" else e
    p <- as.data.frame(ph[ph$environment == pe & ph$complete_pair, ])
    p$delta_residualized <- resid(
      lm(
        delta_mm2 ~ factor(source_plate) +
          factor(source_row) +
          factor(source_col),
        data = p
      )
    )
    py <- p$delta_residualized[match(ids, p$segregant_id)]
    if (anyNA(py)) {
      warning("Missing phenotype matching for ", e)
      next
    }
    phenotype_matched[[e]] <- p[match(ids, p$segregant_id),
      ]
    Y <- delta[[e]][keep, , drop = FALSE]
    ry <- resid(
      lm(
        rank(py) ~
          G
      )
    )
    XX <- t(apply(Y, 1, rank))
    Xr <- t(apply(XX, 1, function(x) resid(lm(x ~ G))))
    rr <- as.numeric(
      Xr %*% ry/sqrt(
        rowSums(Xr^2) *
          sum(ry^2)
      )
    )
    pp <- 2 * pt(
      abs(rr * sqrt(9/(1 - rr^2))),
      9, lower.tail = FALSE
    )
    cors[[e]] <- data.frame(
      gene = rownames(Y),
      environment = e, n = 12, partial_spearman = rr, P = pp
    )
  }
  write_csv(
    rbindlist(phenotype_matched),
    "data/RNA_matched_colony_phenotype_source.csv"
  )
  if (length(cors)) {
    co <- rbindlist(cors)
    co$q_BH_genome_2env <- p.adjust(co$P, "BH")
    co <- merge(co, ga, by = "gene", all.x = TRUE)
    co$local_200kb <- co$chromosome == "chr15" & co$start <= 659715 & co$end >= 459715
    co$q_BH_local_2env <- NA_real_
    ix <- which(co$local_200kb)
    co$q_BH_local_2env[ix] <- p.adjust(co$P[ix], "BH")
    write_csv(co, "tables/RNA_phenotype_partial_correlations.csv")
  }

  candidate <- co[gene %in% context$config$candidate_genes]
  candidate[, `:=`(
    symbol, names(context$config$candidate_genes)[match(gene, context$config$candidate_genes)]
  )]
  write_result(context, candidate, "rnaseq/tables/candidate_expression_growth_correlations.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
