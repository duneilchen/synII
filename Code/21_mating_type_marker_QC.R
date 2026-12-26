#!/usr/bin/env Rscript
# 21_mating_type_marker_QC.R
#
# Purpose: Assemble strain, mating-type, focal-marker and sequencing-record QC metadata.
# Inputs: Original laboratory workbook; modules 01, 03, 12, 15; sequencing-record list.
# Outputs: results/tables/background_characterization.csv; RNA_sequencing_QC.csv;
#   source/strain maps.
# Requires: 01; 03; 12; 15
# Run: Rscript 21_mating_type_marker_QC.R [package_directory]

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
  context <- initialize_stage("21_mating_type_marker_QC", args)

  suppressPackageStartupMessages(library(readxl))
  workbook <- input_path(context, "source_workbook")
  sheet <- function(name) as.data.frame(
    read_excel(
      workbook, sheet = name, col_names = FALSE, col_types = "text", .name_repair = "minimal"
    )
  )
  data_rows <- function(table) table[seq.int(3L, nrow(table)),
    , drop = FALSE]
  mating <- data_rows(sheet("2. Mating type"))
  depth_sheet <- sheet("3. Genotypic marker (depth)")
  depth <- data_rows(depth_sheet)
  coverage <- data_rows(sheet("4. Genptypic marker (coverage)"))
  markers <- as.character(depth_sheet[2, -1])
  primary <- read_result(context, "data/primary_background_metadata.csv")
  characters <- rbindlist(
    lapply(
      seq_len(nrow(primary)),
      function(i) {
        data <- primary[i]
        sid <- data$segregant_id
        m <- mating[match(sid, mating[[1]]),
          ]
        d <- depth[match(sid, depth[[1]]),
          ]
        c <- coverage[match(sid, coverage[[1]]),
          ]
        ratio <- as.numeric(m[[4]])/as.numeric(m[[3]])
        call <- if (ratio > context$config$mating_ratio_threshold)
          "MATa" else "MATα"
        stopifnot(
          abs(ratio - as.numeric(m[[5]])) <
          1e-10, identical(
          as.character(m[[6]]),
          if (call == "MATa")
            "A" else "alpha"
        )
        )
        row <- data.table(
          segregant_id = sid, source_plate = data$source_plate, source_well_index = data$source_well,
          source_row = data$source_row, source_col = data$source_col, focal_chrXV_haplotype = data$haplotype,
          mating_type_as_recorded = call, mating_chrIII_reference = m[[2]], mating_chrIII_depth = as.numeric(m[[3]]),
          mating_MATa_depth = as.numeric(m[[4]]),
          mating_MATa_chrIII_depth_ratio = ratio
        )
        for (j in seq_along(markers)) {
          row[[paste0(markers[j], "_depth")]] <- as.numeric(d[[j + 1L]])
          row[[paste0(markers[j], "_coverage_fraction")]] <- as.numeric(c[[j + 1L]])
        }
        row
      }
    )
  )
  stopifnot(
    nrow(characters) ==
      1008L, sum(characters$mating_type_as_recorded == "MATa") ==
      490L
  )
  metadata <- read_result(context, "rnaseq/data/RNA_library_metadata.csv")
  sequencing_sheet <- sheet("9. RNA-seq")
  raw <- data_rows(sequencing_sheet)
  fields <- as.character(sequencing_sheet[2, -1])
  QC <- rbindlist(
    lapply(
      seq_len(nrow(raw)),
      function(i) {
        record <- raw[i, ]
        sample <- record[[1]]
        key <- sub("_[12]$", "", sub("^[0-9]+_", "", sample))
        matched <- metadata[sample == key]
        stopifnot(
          nrow(matched) ==
          1L
        )
        row <- data.table(
          source_sample_id = sample, expression_sample_key = key, segregant_id = matched$segregant_id,
          environment = matched$environment, tester_state = matched$tester_state,
          focal_chrXV_haplotype = matched$haplotype, source_suffix = sub(".*_", "", sample)
        )
        for (j in seq_along(fields)) {
          value <- record[[j + 1L]]
          row[[fields[j]]] <- if (grepl("^Sam", fields[j]) ||
          fields[j] == "Barcode")
          as.numeric(value) else value
        }
        row[, `:=`(source_excel_row, i + 2L)]
        row
      }
    )
  )
  stopifnot(
    nrow(QC) ==
      96L, uniqueN(QC$expression_sample_key) ==
      48L, all(QC[, .N, by = expression_sample_key]$N == 2L)
  )
  intervals <- fread(file.path(context$root, "../04_Metadata/semisynthetic_construct_intervals.csv"))
  semi <- data_rows(sheet("7. Semisynthetic strains"))
  strains <- rbindlist(
    lapply(
      seq_len(nrow(semi)),
      function(i) {
        record <- semi[i, ]
        construct <- gsub(
          "-", "_", sub("synII", "", record[[2]]),
          fixed = TRUE
        )
        if (!construct %in% intervals$construct)
          return(NULL)
        endpoints <- regmatches(record[[3]], regexec("[[]([0-9]+)-([0-9]+)kb[]]", record[[3]]))[[1]]
        data.table(
          strain_id = record[[1]], construct = construct, alias_as_recorded = record[[2]],
          synthetic_start_kb = as.numeric(endpoints[2]),
          synthetic_end_kb = as.numeric(endpoints[3]),
          mating_type_as_recorded = if (startsWith(record[[4]], "MATa "))
          "MATa" else "MATα", genotype_as_recorded = record[[4]], assayed_conditions = "YPD; MgCl2",
          growth_time_h = 48L, backgrounds_per_condition = 190L, source_excel_row = i +
          2L
        )
      }
    )
  )
  reconstruction <- readRDS(result_path(context, "secondary/data/YKO_reconstruction.rds"))
  write_result(context, characters, "tables/background_characterization.csv")
  write_result(context, QC, "tables/RNA_sequencing_QC.csv")
  write_result(context, strains, "tables/semisynthetic_strains.csv")
  write_result(context, reconstruction$layout, "tables/YKO_source_plate_map.csv")
  finish_stage(context)

}

if (sys.nframe() == 0L) main()
