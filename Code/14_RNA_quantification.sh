#!/usr/bin/env bash
# 14_RNA_quantification.sh
#
# Purpose: Expose the recovered XAEM workflow with explicit external-path configuration.
# Inputs: External XAEM/gffread; reference sequences; FASTQ files; RNAseq_list.csv.
# Outputs: results/quantification/; see QUANTIFICATION_STATUS.md for the library
#   handoff.
# Requires: External programs and reads; not invoked by run_pipeline.R
# Run: bash 14_RNA_quantification.sh [--dry-run|--execute]

set -euo pipefail

ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:---dry-run}"
if [[ "$MODE" == "--help" ]]; then
  cat <<'HELP'
Usage: bash 14_RNA_quantification.sh [--dry-run|--execute]

Copy quantification_config.example.sh to quantification_config.sh and set paths.
The workflow generates transcript references, XAEM design matrices, equivalence
classes and group-specific expression estimates. It does not infer how the
suffix-labelled sequencing records were combined into the supplied 48-library
count matrix. See QUANTIFICATION_STATUS.md.
HELP
  exit 0
fi
if [[ "$MODE" != "--dry-run" && "$MODE" != "--execute" ]]; then
  printf 'Unknown mode: %s\n' "$MODE" >&2
  exit 2
fi
if [[ -f "$ROOT/quantification_config.sh" ]]; then
  # This is an explicit user configuration file, never a downloaded script.
  source "$ROOT/quantification_config.sh"
fi

XAEM_HOME="${XAEM_HOME:-/path/to/XAEM-binary-0.1.1}"
GFFREAD="${GFFREAD:-/path/to/gffread}"
REFERENCE_DIR="${REFERENCE_DIR:-/path/to/reference_sequences}"
FASTQ_DIR="${FASTQ_DIR:-/path/to/res_RNAseq_QC}"
WORK_DIR="${WORK_DIR:-$ROOT/results/quantification}"
SAMPLE_SHEET="${SAMPLE_SHEET:-$ROOT/private_inputs/RNA_quantification/RNAseq_list.csv}"
THREADS="${THREADS:-8}"
RSCRIPT="${RSCRIPT:-Rscript}"

if [[ "$MODE" == "--execute" ]]; then
  for executable in "$GFFREAD" "$XAEM_HOME/bin/TxIndexer" \
    "$XAEM_HOME/bin/GenTC" "$XAEM_HOME/bin/XAEM"; do
    [[ -x "$executable" ]] || { printf 'Missing executable: %s\n' "$executable" >&2; exit 1; }
  done
  for reference in BY4741.gff BY4741.fsa synII_new.gff synII_new.fsa; do
    [[ -f "$REFERENCE_DIR/$reference" ]] || {
      printf 'Missing reference input: %s\n' "$REFERENCE_DIR/$reference" >&2
      exit 1
    }
  done
fi
mkdir -p "$WORK_DIR"
"$RSCRIPT" "$ROOT/R/prepare_XAEM_manifest.R" "$SAMPLE_SHEET" "$WORK_DIR/samples.tsv"

run_command() {
  printf '%q ' "$@"
  printf '\n'
  if [[ "$MODE" == "--execute" ]]; then
    "$@"
  fi
}

for group in BY synII; do
  if [[ "$group" == "BY" ]]; then
    reference="BY4741"
  else
    reference="synII_new"
  fi
  transcript="$WORK_DIR/${reference}.transcripts.fa"
  index="$WORK_DIR/TxIndexer_idx_$group"
  design="$WORK_DIR/design_matrix_$group"
  equivalence="$WORK_DIR/eqc_$group"
  mkdir -p "$design" "$equivalence"

  run_command "$GFFREAD" "$REFERENCE_DIR/$reference.gff" \
    -g "$REFERENCE_DIR/$reference.fsa" -w "$transcript"
  run_command "$XAEM_HOME/bin/TxIndexer" -t "$transcript" -o "$index"
  run_command "$RSCRIPT" "$XAEM_HOME/R/genPolyesterSimulation.R" "$transcript" "$design"
  run_command "$XAEM_HOME/bin/GenTC" -i "$index" -l IU \
    -1 "$design/sample_01_1.fasta" -2 "$design/sample_01_2.fasta" -o "$design"
  run_command "$RSCRIPT" "$XAEM_HOME/R/buildCRP.R" \
    "in=$design/eqClass.txt" "out=$design/X_matrix.RData" H=0.025

  while IFS=$'\t' read -r sample_id sample_group read1 read2; do
    [[ "$sample_group" == "$group" ]] || continue
    output="$equivalence/eqc_$sample_id"
    if [[ "$MODE" == "--execute" ]]; then
      [[ -f "$FASTQ_DIR/$read1" && -f "$FASTQ_DIR/$read2" ]] || {
        printf 'Missing reads for sample: %s\n' "$sample_id" >&2
        exit 1
      }
      "$XAEM_HOME/bin/XAEM" -i "$index" -l IU \
        -1 <(gunzip -c "$FASTQ_DIR/$read1") \
        -2 <(gunzip -c "$FASTQ_DIR/$read2") -p "$THREADS" -o "$output"
    else
      printf '%q -i %q -l IU -1 <(gunzip -c %q) -2 <(gunzip -c %q) -p %q -o %q\n' \
        "$XAEM_HOME/bin/XAEM" "$index" "$FASTQ_DIR/$read1" \
        "$FASTQ_DIR/$read2" "$THREADS" "$output"
    fi
  done < "$WORK_DIR/samples.tsv"

  run_command "$RSCRIPT" "$XAEM_HOME/R/Create_count_matrix.R" \
    "workdir=$equivalence" "design.matrix=$design/X_matrix.RData" "core=$THREADS"
  run_command "$RSCRIPT" "$XAEM_HOME/R/AEM_update_X_beta.R" \
    "workdir=$equivalence" "core=$THREADS" "design.matrix=$design/X_matrix.RData" \
    isoform.out=XAEM_isoform_expression.RData paralog.out=XAEM_paralog_expression.RData \
    merge.paralogs=FALSE isoform.method=average remove.ycount=TRUE
done
printf 'Finished %s. No automatic 96-record to 48-library merging was applied.\n' "$MODE"
