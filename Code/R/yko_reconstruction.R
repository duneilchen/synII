#!/usr/bin/env Rscript
# Deletion-cross reconstruction
# Purpose: Map raw colony sectors through the recorded parental plate layouts.

reconstruct_yko <- function(context) {
  out <- result_path(context, "secondary/data/YKO_reconstructed")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  data_root <- file.path(context$root, "inputs/YKO")
  layout_a_file <- file.path(data_root, "chroII YKO hits MATa.xlsx")
  layout_alpha_file <- file.path(data_root, "chroII YKO hits MATalpha.xlsx")
  seg_file <- file.path(data_root, "segregant.csv")
  mg_root <- file.path(data_root, "MgCl2")
  ypd_root <- file.path(data_root, "YPD")
  safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))

  read_layout <- function(file, mate_label, prefix) {
    sheets <- paste0(prefix, 1:4)
    ans <- vector("list", length(sheets))
    for (i in seq_along(sheets)) {
      z <- as.data.table(read_excel(file, sheet = sheets[i], col_names = FALSE))
      # The spreadsheets have a blank first row and a well identifier in column 1.
      # ORF/strain are columns 4/5 in all four sheets; fill absent columns explicitly.
      if (ncol(z) <
        5)
        for (j in (ncol(z) +
          1):5) z[[j]] <- NA_character_
      setnames(z, 1:5, c("well", "display_name", "record_no", "orf", "strain"))
      z <- z[!is.na(well) &
        well != ""]
      z[, `:=`(plate_num, i)]
      z[, `:=`(plate_label, paste0(prefix, i))]
      z[, `:=`(mate_type, mate_label)]
      z[, `:=`(
        role, fifelse(
          grepl("^BY4741", display_name),
          "BY4741_control", fifelse(
          grepl("^synII", display_name),
          "synII_control", fifelse(
            !is.na(orf) &
            orf != "", "YKO", "blank"
          )
        )
        )
      )]
      z[, `:=`(record_no, as.character(record_no))]
      z[, `:=`(orf, as.character(orf))]
      z[, `:=`(strain, as.character(strain))]
      ans[[i]] <- z[, .(
        mate_type, plate_num, plate_label, well, display_name, record_no, orf, strain,
        role
      )]
    }
    rbindlist(ans, fill = TRUE)
  }

  layout <- rbind(
    read_layout(layout_a_file, "MATa", "a plate"),
    read_layout(layout_alpha_file, "MATalpha", "alpha plate")
  )
  fwrite(layout, file.path(out, "YKO_plate_layout_audited.csv"))

  seg <- fread(seg_file)
  setnames(
    seg, c("ID", "Segregant"),
    c("seg_label", "segregant_id")
  )
  seg[, `:=`(segregant_id, toupper(gsub("_", "_", as.character(segregant_id))))]
  seg[, `:=`(
    mate_type, fifelse(
      grepl("^aS", seg_label),
      "MATa", "MATalpha"
    )
  )]
  fwrite(seg, file.path(out, "selected_segregants.csv"))

  parse_file <- function(f, condition, root_dir) {
    bn <- basename(dirname(f))
    # Folder examples: 2DAYS_1000SEQxYKO_alphaS1_p1+p2 and the YPD-prefixed equivalent.
    m <- regexec("2DAYS_1000SEQxYKO(?:_YPD)?_(aS[0-9]+|alphaS[0-9]+)_(p[13]\\+p[24])$", bn)
    hit <- regmatches(bn, m)[[1]]
    if (length(hit) !=
      3)
      stop("Cannot parse assay folder: ", bn)
    seg_label <- hit[2]
    pair_label <- hit[3]
    pair_num <- if (pair_label == "p1+p2")
      c(1L, 2L) else c(3L, 4L)
    z <- fread(
      f, na.strings = c("", "NA", "NaN"),
      showProgress = FALSE
    )
    if (!"SourcePlate_Sector" %in% names(z))
      stop("Missing SourcePlate_Sector: ", f)
    area_col <- "Colony_Area_(mm2)"
    if (!area_col %in% names(z))
      stop("Missing colony area column: ", f)
    z[, `:=`(sector, as.integer(SourcePlate_Sector))]
    z <- z[!is.na(sector) &
      sector >= 0 & sector <= 383]
    z[, `:=`(
      assay_folder = bn, condition = condition, seg_label = seg_label, pair_label = pair_label,
      pair_first_plate = pair_num[1], plate_row_384 = floor(sector/24),
      plate_col_384 = sector%%24
    )]
    # The laboratory layout described by the user interleaves the two source
    # 96-well plates by 384-well row: odd source rows are represented by two
    # horizontal sectors, then the corresponding row of the second plate.
    z[, `:=`(
      source_plate_num = ifelse(plate_row_384%%2 == 0, pair_num[1], pair_num[2]),
      source_row = floor(plate_row_384/2) +
        1L, source_col = floor(plate_col_384/2) +
        1L, horizontal_rep = plate_col_384%%2 + 1L
    )]
    z[, `:=`(well, paste0(LETTERS[source_row], source_col))]
    z[, `:=`(growth_area_mm2, safe_num(get(area_col)))]
    z[, `:=`(SourcePlate_Sector, NULL)]
    z[, `:=`(root_dir, root_dir)]
    z[, .(
      condition, seg_label, pair_label, assay_folder, sector, plate_row_384, plate_col_384,
      source_plate_num, source_row, source_col, well, horizontal_rep, Colony_Name,
      growth_area_mm2, root_dir
    )]
  }

  read_condition <- function(path, condition) {
    fs <- list.files(path, pattern = "^AllColonies\\.tsv$", recursive = TRUE, full.names = TRUE)
    fs <- fs[grepl("2DAYS", fs)]
    if (!length(fs))
      stop("No 48-h AllColonies.tsv files found in ", path)
    rbindlist(
      lapply(fs, parse_file, condition = condition, root_dir = path),
      fill = TRUE
    )
  }

  raw <- rbind(
    read_condition(mg_root, "MgCl2"),
    read_condition(ypd_root, "YPD")
  )

  # File-level completeness starts from the 20 requested segregant labels, not
  # from the files that happened to be found. This keeps fully missing assays
  # visible (notably alphaS4, and the missing YPD aS2 p1+p2 file).
  expected_files <- rbindlist(
    lapply(
      c("MgCl2", "YPD"),
      function(cc) {
        root_cc <- if (cc == "MgCl2")
          mg_root else ypd_root
        rbindlist(
          lapply(
          seg$seg_label, function(ss) {
            rbindlist(
            lapply(
              c("p1+p2", "p3+p4"),
              function(pp) {
              bn <- paste0(
                "2DAYS_1000SEQxYKO", if (cc == "YPD")
                "_YPD" else "", "_", ss, "_", pp, "/AllColonies.tsv"
              )
              fp <- file.path(root_cc, bn)
              data.table(
                condition = cc, seg_label = ss, pair_label = pp, expected_path = fp,
                exists = file.exists(fp)
              )
              }
            )
          )
          }
        )
        )
      }
    )
  )
  fwrite(expected_files, file.path(out, "expected_48h_file_audit.csv"))

  plate_design_summary <- layout[, .(
    n_rows = .N, n_YKO = sum(role == "YKO"),
    n_BY4741_control = sum(role == "BY4741_control"),
    n_synII_control = sum(role == "synII_control"),
    n_blank = sum(role == "blank")
  ),
    by = .(mate_type, plate_num, plate_label)]
  fwrite(plate_design_summary, file.path(out, "plate_design_summary.csv"))

  raw <- merge(
    raw, seg[, .(seg_label, segregant_id, segregant_mate = mate_type)],
    by = "seg_label", all.x = TRUE
  )
  raw <- merge(
    raw, layout, by.x = c("segregant_mate", "source_plate_num", "well"),
    by.y = c("mate_type", "plate_num", "well"),
    all.x = TRUE
  )
  setcolorder(
    raw, c(
      "condition", "seg_label", "segregant_id", "segregant_mate", "pair_label", "assay_folder",
      "source_plate_num", "well", "role", "orf", "strain", "record_no", "sector", "horizontal_rep",
      "growth_area_mm2"
    )
  )
  fwrite(raw, file.path(out, "YKO_phenotype_mapped_48h.csv"))

  # Mapping/QC audit. The raw source files are retained as observations; no
  # imputation is performed.  A plate well is considered observed when at least
  # one of its two horizontal sectors has an area measurement.
  well_qc <- raw[, .(
    n_raw_rows = .N, n_area = sum(!is.na(growth_area_mm2)),
    n_source_wells = uniqueN(well),
    n_orf = uniqueN(orf[role == "YKO" & !is.na(orf)]),
    n_BY_control = sum(role == "BY4741_control" & !is.na(growth_area_mm2)),
    n_synII_control = sum(role == "synII_control" & !is.na(growth_area_mm2))
  ),
    by = .(condition, seg_label, pair_label, source_plate_num, assay_folder)]
  fwrite(well_qc, file.path(out, "mapping_qc_by_file.csv"))

  # Average the two horizontal image measurements to one observation per source
  # well. This avoids treating the duplicated horizontal sectors as independent
  # biological replicates.
  well <- raw[, .(
    growth_area_mm2 = if (all(is.na(growth_area_mm2)))
      NA_real_ else mean(growth_area_mm2, na.rm = TRUE),
    n_horizontal = sum(!is.na(growth_area_mm2)),
    sector_count = .N
  ),
    by = .(
      condition, seg_label, segregant_id, segregant_mate, pair_label, assay_folder,
      source_plate_num, well, role, orf, strain, record_no
    )]

  controls <- well[role %in% c("BY4741_control", "synII_control") &
    !is.na(growth_area_mm2),
    .(
      control_mean = mean(growth_area_mm2),
      control_n = .N
    ),
    by = .(
      condition, seg_label, segregant_id, segregant_mate, pair_label, assay_folder,
      source_plate_num, role
    )]
  controls_wide <- dcast(
    controls, condition + seg_label + segregant_id + segregant_mate + pair_label + assay_folder +
      source_plate_num ~ role, value.var = c("control_mean", "control_n"),
    fill = NA_real_
  )
  setnames(
    controls_wide, old = c(
      "control_mean_BY4741_control", "control_mean_synII_control", "control_n_BY4741_control",
      "control_n_synII_control"
    ),
    new = c("BY4741_control_mean", "synII_control_mean", "BY4741_control_n", "synII_control_n"),
    skip_absent = TRUE
  )

  yko <- well[role == "YKO" & !is.na(orf) &
    !is.na(growth_area_mm2)]
  yko <- merge(
    yko, controls_wide, by = c(
      "condition", "seg_label", "segregant_id", "segregant_mate", "pair_label", "assay_folder",
      "source_plate_num"
    ),
    all.x = TRUE
  )
  yko[, `:=`(
    effect_vs_BY4741 = growth_area_mm2 - BY4741_control_mean, effect_vs_synII = growth_area_mm2 -
      synII_control_mean, control_delta_synII_minus_BY4741 = synII_control_mean - BY4741_control_mean
  )]
  fwrite(yko, file.path(out, "YKO_well_effects_48h.csv"))
  fwrite(controls_wide, file.path(out, "YKO_controls_by_plate_48h.csv"))


  list(
    raw = raw, well = well, yko = yko, controls_wide = controls_wide, expected_files = expected_files,
    layout = layout, seg = seg
  )
}
