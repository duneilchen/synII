#!/usr/bin/env Rscript
# 09_local_QTL_and_LD.R
#
# Purpose: Calculate local support, LD, gene overlap and reference-coordinate checks.
# Inputs: Modules 03-06; bundled GFF, SGD annotation and local reference FASTA.
# Outputs: results/tables/qtl_contiguous_support_intervals.csv; LD, candidate and
#   coordinate tables.
# Requires: 03; 04; 05; 06
# Run: Rscript 09_local_QTL_and_LD.R [package_directory]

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
  context <- initialize_stage("09_local_QTL_and_LD", args)

  scan <- read_result(context, "tables/qtl_full_sample_all_markers.csv")
  peaks <- read_result(context, "tables/qtl_full_sample_peaks.csv")
  genotype <- load_genotype_cache(context)
  intervals <- rbindlist(
    lapply(
      c("YPD", "Magnesium_Chloride", "Zeocin"),
      function(e) {
        peak <- peaks[environment == e]
        local <- scan[environment == e & chr == peak$chr]
        setorder(local, pos)
        index <- which(local$marker == peak$lead)
        low <- high <- index
        while (low > 1 && local$LOD[low - 1] >= peak$LOD - 1.5) low <- low - 1L
        while (high < nrow(local) &&
          local$LOD[high + 1] >= peak$LOD - 1.5) high <- high + 1L
        data.table(
          environment = e, lead = peak$lead, chr = peak$chr, start_bp = local$pos[low],
          end_bp = local$pos[high], n_markers = high - low + 1L, rule = "contiguous 1.5-LOD drop support interval; not a confidence interval"
        )
      }
    )
  )
  write_result(context, intervals, "tables/qtl_contiguous_support_intervals.csv")
  chrXV <- genotype$markers[chr == 15]
  ld <- cor(genotype$G[, chrXV$marker, drop = FALSE], genotype$G[, genotype$focal])^2
  chrXV[, `:=`(r2_to_focal, as.numeric(ld))]
  write_result(context, chrXV, "tables/chrXV_focal_LD.csv")

  # Keep the project coordinate system. Offsets below are local diagnostics.
  local_intervals <- intervals[environment %in% c("YPD", "Magnesium_Chloride")]
  low <- min(local_intervals$start_bp)
  high <- max(local_intervals$end_bp)
  local_markers <- genotype$markers[chr == 15 & pos >= low & pos <= high]
  pieces <- strsplit(local_markers$marker, "_", fixed = TRUE)
  first_allele <- vapply(
    pieces, `[`, character(1),
    4
  )
  second_allele <- vapply(
    pieces, `[`, character(1),
    5
  )
  fasta <- function(name) {
    lines <- readLines(
      file.path(context$root, "inputs/annotation", name),
      warn = FALSE
    )
    toupper(
      paste(
        lines[!grepl("^>", lines)],
        collapse = ""
      )
    )
  }
  comparisons <- audits <- list()
  for (version in c("4", "6")) {
    sequence <- fasta(paste0("chrXV_NC_001147_", version, "_551000_571000.fasta"))
    for (offset in -1:1) {
      bases <- substring(
        sequence, local_markers$pos + offset - 551000 + 1, local_markers$pos + offset -
          551000 + 1
      )
      comparisons[[length(comparisons) +
        1L]] <- data.table(
        reference = paste0("NC_001147.", version),
        local_offset_bp = offset, n_markers = nrow(local_markers),
        reference_matches_first_marker_allele = sum(bases == first_allele),
        reference_matches_either_marker_allele = sum(bases == first_allele | bases == second_allele),
        status = "Local allele-consistency diagnostic; no global coordinate conversion asserted"
      )
    }
    direct <- substring(sequence, local_markers$pos - 551000 + 1, local_markers$pos - 551000 + 1)
    minus1 <- substring(sequence, local_markers$pos - 551000, local_markers$pos - 551000)
    audits[[version]] <- data.table(
      reference = paste0("NC_001147.", version),
      marker = local_markers$marker, marker_bp = local_markers$pos, allele1 = first_allele,
      allele2 = second_allele, reference_at_named_bp = direct, reference_at_named_bp_minus1 = minus1,
      direct_match = direct == first_allele | direct == second_allele, minus1_match = minus1 ==
        first_allele | minus1 == second_allele
    )
  }
  write_result(
    context, rbindlist(comparisons),
    "tables/local_coordinate_allele_consistency.csv"
  )
  write_result(
    context, rbindlist(audits),
    "tables/all_23_local_marker_reference_checks.csv"
  )
  features <- fread(
    file.path(context$root, "inputs/annotation/SGD_features.tab"),
    sep = "\t", header = FALSE, quote = "", fill = TRUE
  )
  features <- features[V2 == "ORF" & V9 == "15" & nzchar(V10) &
    nzchar(V11)]
  features[, `:=`(
    start_bp = pmin(
      as.numeric(V10),
      as.numeric(V11)
    ),
    end_bp = pmax(
      as.numeric(V10),
      as.numeric(V11)
    )
  )]
  genes <- features[start_bp <= high & end_bp >= low, .(
    SGD_ID = V1, ORF = V4, gene = V5, start_bp, end_bp, strand = V12, aliases = V6, description = V16
  )]
  setorder(genes, start_bp)
  stopifnot(
    nrow(genes) ==
      8L
  )
  write_result(context, genes, "tables/candidate_genes_SGD.csv")
  calls <- data.table(
    segregant_id = genotype$ids, marker559460 = ifelse(genotype$G[, context$config$linked_marker] == 1, "R", "B"),
    marker559715 = ifelse(genotype$G[, genotype$focal] == 1, "R", "B")
  )
  calls[, `:=`(discordant, marker559460 != marker559715)]
  counts <- table(calls$marker559460, calls$marker559715)
  pair_ld <- data.table(
    marker1 = context$config$linked_marker, marker2 = genotype$focal, n = nrow(calls),
    RR = counts["R", "R"], RB = counts["R", "B"], BR = counts["B", "R"], BB = counts["B",
      "B"], discordant = sum(calls$discordant),
    r_squared = cor(genotype$G[, context$config$linked_marker], genotype$G[, genotype$focal])^2
  )
  write_result(context, calls, "tables/CAT5_marker_genotypes_1008.csv")
  write_result(context, pair_ld, "tables/CAT5_marker_LD_1008.csv")
  gff_lines <- readLines(
    input_path(context, "gene_models"),
    warn = FALSE
  )
  boundary <- grep("^##FASTA", gff_lines)
  if (length(boundary))
    gff_lines <- gff_lines[seq_len(boundary[1] - 1L)]
  gff_lines <- gff_lines[!grepl("^#", gff_lines) &
    nzchar(gff_lines)]
  gff <- fread(
    text = paste(gff_lines, collapse = "\n"),
    header = FALSE, sep = "\t", quote = "", fill = TRUE
  )
  setnames(
    gff, 1:9, c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes")
  )
  gff[, `:=`(chrnum, suppressWarnings(as.integer(sub("^chr", "", seqid))))]
  gff[seqid %in% c("chrXV", "XV"),
    `:=`(chrnum, 15L)]
  gff[, `:=`(gene_id, sub(".*Name=([^;]+).*", "\\1", attributes, perl = TRUE))]
  overlap <- rbindlist(
    lapply(
      seq_len(nrow(intervals)),
      function(i) {
        interval <- intervals[i]
        matched <- gff[chrnum == interval$chr & start <= interval$end_bp & end >=
          interval$start_bp & type == "gene"]
        cbind(
          data.table(
          environment = interval$environment, interval_start = interval$start_bp,
          interval_end = interval$end_bp
        ),
          matched
        )
      }
    ),
    fill = TRUE
  )
  overlap[, `:=`(
    coordinate_status, "provided BY4741 GFF; equivalence to marker assembly not independently certified"
  )]
  write_result(context, overlap, "tables/support_interval_annotation_overlap.csv")
  evidence <- read_reference(
    context, "metadata/candidate_gene_evidence.csv"
  )
  write_result(context, evidence, "tables/candidate_gene_external_evidence.csv")
  selected <- scan[marker %in% c(genotype$focal, context$config$linked_marker) &
    environment %in% c("YPD", "Magnesium_Chloride")]
  write_result(context, selected, "tables/manuscript_candidate_marker_scan_values.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
