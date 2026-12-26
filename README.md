# Non-heritable fitness of synthetic yeast carrying synII

Analysis code and data accompanying the manuscript by Jiantao Chen, Ju Zheng and colleagues.

This study compares colony growth at 48 h in matched yeast tester crosses, using BY4741-derived and synthetic chromosome II (synII)-derived testers across recombinant BY × RM genetic backgrounds. The analyses include paired phenotypes, coordinate-adjusted genome-wide QTL mapping, focal-marker effects, semisynthetic-chromosome and gene-deletion experiments, and RNA expression analyses.

## Repository contents

| Directory | Contents |
| --- | --- |
| [01_Growth_measurements](01_Growth_measurements/) | Spot-level colony growth measurements and background-level tester-state means at 48 h. |
| [02_Paired_phenotypes](02_Paired_phenotypes/) | Matched growth differences, coordinate residuals, semisynthetic construct contrasts and yeast knockout (YKO) contrasts. |
| [03_QTL_scan_statistics](03_QTL_scan_statistics/) | Full-sample, common-cohort and conditional MgCl2 scans, archived permutation maxima and local support intervals. |
| [04_Metadata](04_Metadata/) | BY × RM genotypes, focal haplotypes, plate layout, strain information, construct intervals, YKO background information and annotation provenance. |
| [Code](Code/) | Numbered R and shell analysis scripts, shared functions, figure code and validation records. |

The experimental panel comprises 1,008 recombinant backgrounds. The analysis-specific sample sizes reflect measured-data completeness; the common-cohort QTL analysis uses 912 backgrounds. The paired growth response is the synII-derived minus BY4741-derived tester-state mean in mm².

## Analysis workflow

| Modules | Analysis |
| --- | --- |
| 01–02 | Growth data preparation and paired phenotype statistics |
| 03–09 | Genotype preparation, full/common-cohort/conditional QTL scans, permutation calibration, focal-marker effects and local linkage |
| 10–11 | Semisynthetic construct and adjacent-stage contrasts |
| 12–13 | YKO contrasts and sensitivity analyses |
| 14 | Optional XAEM quantification launcher |
| 15–20 | RNA preprocessing, tester-state and haplotype effects, gene-set analysis, count-model sensitivity and RNA–growth correlations |
| 21 | Mating-type, marker and sequencing QC metadata |

Shared functions are under `Code/R/`. Figure scripts are under `Code/figures/`. The numerical validation records are under [Code/validation](Code/validation/).

## Reproduce the public-data analyses

The reference software environment is R 3.6.3 with the package versions recorded in `Code/renv.lock` and `Code/sessionInfo.txt`. Install R and the recorded packages before running the analysis. No clean-machine restoration has been certified.

A complete checkout must include `Code/inputs/`, `Code/reference/`, `Code/inputs/metadata/table_column_map.csv`, `Code/INPUT_MANIFEST.csv`, `Code/renv.lock`, `Code/tests/test_permutation_replay.R` and `04_Metadata/candidate_gene_evidence.csv` in addition to the numbered scripts and data directories. If any of these are absent, the checkout contains only part of the required release and the complete workflow cannot run from that checkout alone.

Clone from a parent directory, then run the commands in the Code directory after obtaining all public release files. If you already have a complete checkout, skip the clone step:

```bash
git clone https://github.com/duneilchen/synII.git
cd synII/Code
# Optional: restore the recorded R packages.
Rscript restore_environment.R .

# Refit the public-data models and produce tables.
Rscript run_pipeline.R .
Rscript generate_tables.R .
Rscript validate_results.R .

# Check the archived permutation calibration.
Rscript tests/test_permutation_replay.R .

# Prepare quantitative figure inputs.
Rscript run_figures.R . --prepare-only
```

The default workflow runs modules 01–13 and produces both main tables and Supplementary Tables S1–S14, S21–S27, S30 and S33. S27 and S30 use curated metadata. S33 is reconstructed from the YKO source maps. Generated outputs are written to `Code/results/` and are not intended for version control.

The archived permutation maxima are included in the QTL statistics directory. By default, the workflow recalculates the observed statistics and reuses the recorded null distributions. To recalculate the full permutation calibrations (1,000 permutations per calibration by default) after preparing the model inputs:

```bash
Rscript 05_QTL_permutation.R . --recompute
Rscript 06_QTL_common_cohort.R . --recompute
Rscript 08_conditional_QTL.R . --recompute
```

The permutation replay test checks selected archived permutations and a direct-fit kernel. It is not a new full permutation calibration.

## Figures

Public-data figure preparation covers Figs. 2–3 and Extended Data Figs. 1–7. Fig. 1 is supplied experimental-design artwork. Extended Data Figs. 8–9 depend on the RNA inputs described below.

For figure export on the recorded macOS graphics environment, after obtaining the complete inputs and running the public analyses:

```bash
Rscript run_figures.R .
```

The figure scripts use Quartz and the fonts specified in the plotting scripts. Other platforms may require graphics-device and font adaptation.

## RNA and sequencing metadata availability

Raw RNA-seq reads, the final count and TPM matrices, sequencing sample records, the original mating-type/marker/sequencing QC workbook and the private RNA numerical references are not distributed in this repository. Consequently, Supplementary Tables S15–S20, S28–S29 and S31–S32 cannot be regenerated from public files alone.

The corresponding analysis scripts are included for transparency. Authorized local copies of the required inputs must be placed under `Code/private_inputs/` according to `Code/README.md` (full-release workflow). For instance, the expected expression inputs are:

- `Code/private_inputs/RNA/countData.txt`
- `Code/private_inputs/RNA/tpm_all_isoform.rds`
- `Code/private_inputs/metadata/SuppTables_SA.xlsx`

After supplying all authorized inputs, the optional full workflow is:

```bash
Rscript run_pipeline.R . --full
Rscript generate_tables.R . --full
Rscript validate_results.R . --full
Rscript run_figures.R . --full
```

Stage 14 is a separate dry-run-first XAEM workflow. XAEM, original reads and external reference sequences are not bundled. A verified end-to-end transformation from all 96 sequencing records to the final 48-library count matrix has not been established in this code package. The expression-analysis stages start from the supplied manuscript count matrix. Stage 19 defaults to archived count-model results when these are provided; it can also be invoked separately with `--recompute` after preparing its inputs.

No public sequencing accession is asserted here. See `Code/QUANTIFICATION_STATUS.md` in the complete release for details. Do not commit unpublished input data or output caches.

## Verification

The stored validation report documents 284 passed checks for the public-data release, with zero failures, including comparisons against the numerical reference tables. The complete local workflow was tested separately with authorized private inputs (296 passed checks, including comparisons of all 33 supplementary tables). These records describe the tested release and do not certify that an incomplete checkout can reproduce it or that the raw-read quantification has been fully rerun. See `Code/BUILD_VERIFICATION.md` and `Code/validation/`.

## Data provenance and reuse

- BY × RM genotype data: [YeastCross_BYxRM](http://genomics-pubs.princeton.edu/YeastCross_BYxRM/).
- Earlier phenotype/analysis archive: [JTChen98/F2_synII](https://github.com/JTChen98/F2_synII). The earlier scripts describe a previous analysis; the numbered scripts in this repository describe the revised 48 h workflow.
- Reference and annotation sources: [04_Metadata/Annotation_source_versions.csv](04_Metadata/Annotation_source_versions.csv), with more detailed version and checksum manifests in the complete code release.

## Citation

Please cite the associated manuscript when using these data or analysis scripts:

-   Chen, J., Zheng, J. et al. *Non-heritable fitness of synthetic yeast carrying synII*. (2027).

Add the published article citation and DOI when available; no DOI or publication status is asserted here.
