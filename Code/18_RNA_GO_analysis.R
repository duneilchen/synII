#!/usr/bin/env Rscript
# 18_RNA_GO_analysis.R
#
# Purpose: Define independent GO growth sets and test negative-effect fractions with
#   Fisher tests.
# Inputs: Official frozen OBO/GAF and GFF; modules 15, 17; supplied YPD TPM matrix.
# Outputs: results/rnaseq/data/chrXV_GO_growth_evidence.csv; GO membership, fractions
#   and tests.
# Requires: 15; 17
# Run: Rscript 18_RNA_GO_analysis.R [package_directory]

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
  context <- initialize_stage("18_RNA_GO_analysis", args)

  RNA <- load_RNA_cache(context)
  counts <- RNA$counts
  keep <- RNA$keep
  ga <- as.data.frame(RNA$gene_models)
  meta <- RNA$metadata
  ids <- RNA$ids
  G <- RNA$G
  res <- read_result(context, "rnaseq/tables/RNA_genotype_interaction_all_genes.csv")
  ann <- file.path(context$root, "inputs/annotation")
  dat <- file.path(context$root, "private_inputs/RNA")
  fitmat <- function(matrix) as.data.frame(fit_expression_matrix(matrix, G))
  write_csv <- function(data, name) write_result(context, data, paste0("rnaseq/", name))
  # Frozen official ontology: is_a descendants of growth and cell growth, excluding NOT annotations.
  ontology_connection <- gzfile(file.path(ann, "go-basic.obo.gz"), open = "rt")
  obo <- tryCatch(readLines(ontology_connection, warn = FALSE),
                  finally = close(ontology_connection))
  blocks <- split(obo, cumsum(grepl("^\\[Term\\]$", obo)))
  terms <- list()
  for (b in blocks) {
    if (!any(grepl("^id: GO:", b)) ||
      any(grepl("^is_obsolete: true", b)))
      next
    id <- sub("^id: ", "", b[grep("^id: ", b)[1]])
    terms[[id]] <- list(
      name = sub("^name: ", "", b[grep("^name: ", b)[1]]),
      parents = sub("^is_a: ([^ ]+).*", "\\1", b[grep("^is_a: GO:", b)])
    )
  }
  closure <- c("GO:0040007", "GO:0016049")
  repeat {
    new <- setdiff(
      names(terms)[vapply(
        terms, function(x) any(x$parents %in% closure),
        logical(1)
      )],
      closure
    )
    if (!length(new))
      break
    closure <- c(closure, new)
  }
  go_terms <- data.frame(
    GO_ID = closure, name = vapply(
      terms[closure], function(x) x$name,
      character(1)
    )
  )
  write_csv(go_terms, "data/GO_growth_term_closure.csv")
  gaf <- read.delim(
    gzfile(file.path(ann, "YEAST-mod.gaf.gz")),
    header = FALSE, comment.char = "!", quote = "", fill = TRUE
  )
  gaf <- gaf[!grepl("(^|\\|)NOT(\\||$)", gaf$V4) &
    gaf$V5 %in% closure, ]
  map <- rbindlist(
    lapply(
      seq_len(nrow(gaf)),
      function(i) {
        genes <- unique(c(gaf$V3[i], strsplit(gaf$V11[i], "\\|")[[1]]))
        genes <- intersect(genes, ga$gene[ga$chromosome == "chr15"])
        if (!length(genes))
          return(NULL)
        data.frame(
          gene = genes, GO_ID = gaf$V5[i], qualifier = gaf$V4[i], evidence = gaf$V7[i],
          reference = gaf$V6[i], assigned_by = gaf$V15[i]
        )
      }
    )
  )
  growth <- sort(unique(map$gene))
  write_csv(map, "data/chrXV_GO_growth_evidence.csv")
  gene_ledger <- ga[ga$chromosome == "chr15" & ga$gene %in% rownames(counts),
    ]
  gene_ledger$GO_growth <- gene_ledger$gene %in% growth
  gene_ledger$RNA_filter_retained <- keep[match(gene_ledger$gene, rownames(counts))]
  write_csv(gene_ledger, "data/chrXV_gene_set_ledger.csv")
  tpm <- as.matrix(readRDS(file.path(dat, "tpm_all_isoform.rds")))
  core <- sub("_[12]$", "", sub("^[0-9]+_", "", colnames(tpm)))
  stopifnot(all(grepl("^YPD_", core)))
  tpmcollapsed <- sapply(
    unique(core),
    function(s) rowMeans(tpm[, core == s, drop = FALSE], na.rm = TRUE)
  )
  rownames(tpmcollapsed) <- rownames(tpm)
  mb <- meta[meta$environment == "YPD" & meta$tester_state == "BY4741-derived", ]
  ms <- meta[meta$environment == "YPD" & meta$tester_state == "synII-derived", ]
  td <- tpmcollapsed[, ms$sample[match(ids, ms$segregant_id)]] -
    tpmcollapsed[, mb$sample[match(ids, mb$segregant_id)]]
  tc <- complete.cases(td)
  tr <- fitmat(td[tc, , drop = FALSE])
  tr$GO_growth <- tr$gene %in% growth
  tr$chrXV <- tr$gene %in% gene_ledger$gene
  write_csv(tr, "tables/RNA_YPD_TPM_sensitivity.csv")
  patterns <- list()
  k <- 1
  addpattern <- function(layer, z, flag) {
    for (s in c(TRUE, FALSE)) {
      ix <- z$gene %in% growth
      yy <- flag[ix == s]
      patterns[[k]] <<- data.frame(
        layer = layer, gene_set = if (s)
          "GO growth-related" else "Other chrXV genes", negative = sum(yy, na.rm = TRUE),
        n = sum(!is.na(yy)),
        fraction = mean(yy, na.rm = TRUE)
      )
      k <<- k + 1
    }
  }
  chrres <- res[res$chromosome == "chr15" & res$retained, ]
  for (e in c("YPD", "MgCl2")) {
    z <- chrres[chrres$contrast == e, ]
    addpattern(
      paste(e, "logCPM"),
      z, z$beta_R_minus_B < 0
    )
  }
  z <- tr[tr$chrXV, ]
  addpattern("YPD TPM", z, z$beta_R_minus_B < 0)
  patterns <- rbindlist(patterns)
  write_csv(patterns, "tables/RNA_GO_pattern_summary.csv")
  tests <- rbindlist(
    lapply(
      unique(patterns$layer),
      function(l) {
        z <- patterns[patterns$layer == l, ]
        tt <- fisher.test(cbind(z$negative, z$n - z$negative))
        data.frame(
          layer = l, test = "two-sided Fisher sign enrichment", P = tt$p.value, odds_ratio = unname(tt$estimate)
        )
      }
    )
  )
  tests$q_BH_3_layers <- p.adjust(tests$P, "BH")
  write_csv(tests, "tables/RNA_GO_pattern_tests.csv")
  jy <- chrres[chrres$contrast == "YPD", ]
  jm <- chrres[chrres$contrast == "MgCl2", ]
  jflag <- jy$beta_R_minus_B < 0 & jm$beta_R_minus_B[match(jy$gene, jm$gene)] <
    0
  jgo <- jy$gene %in% growth
  joint <- data.frame(
    gene_set = c("GO growth-related", "Other chrXV genes"),
    negative_both = c(
      sum(jflag[jgo]),
      sum(jflag[!jgo])
    ),
    n = c(
      sum(jgo),
      sum(!jgo)
    )
  )
  joint$Fisher_P <- fisher.test(cbind(joint$negative_both, joint$n - joint$negative_both))$p.value
  write_csv(joint, "tables/RNA_GO_both_environments_negative.csv")

  candidate <- as.data.table(tr)[gene %in%
    context$config$candidate_genes]
  candidate[, `:=`(
    symbol, names(context$config$candidate_genes)[match(gene, context$config$candidate_genes)]
  )]
  write_result(context, candidate, "rnaseq/tables/candidate_TPM_haplotype_sensitivity.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
