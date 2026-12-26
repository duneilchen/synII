# Non-heritable fitness of synthetic yeast carrying synII

Analysis code and data accompanying the manuscript by Jiantao Chen, Ju Zheng and colleagues.

This study compares colony growth at 48 h in matched yeast tester crosses, using BY4741-derived and synthetic chromosome II (synII)-derived testers across recombinant BY × RM genetic backgrounds. The analyses include paired phenotypes, coordinate-adjusted genome-wide QTL mapping, focal-marker effects, semisynthetic-chromosome and gene-deletion experiments, and RNA expression analyses.

## Data

### 01_Growth_measurements

- `colony_spots_48h.csv`: Individual colony area measurements at 48 h.
- `tester_state_means_48h.csv`: Background-level mean colony areas for each tester state and growth condition.

### 02_Paired_phenotypes

- `matched_backgrounds_48h.csv`: Matched background-level growth measurements and paired differences between synII-derived and BY4741-derived testers.
- `coordinate_residuals_48h.csv`: Coordinate-adjusted paired growth phenotypes.
- `semisynthetic_construct_deltas.csv`: Paired growth differences for semisynthetic chromosome II constructs.
- `semisynthetic_adjacent_stage_contrasts.csv`: Growth contrasts between adjacent chromosome construction stages.
- `YKO_gene_by_background_contrasts.csv`: Gene deletion-associated growth contrasts across recombinant backgrounds.

### 03_QTL_scan_statistics

This directory contains genome-wide quantitative trait locus (QTL) mapping results, including:

- Full-sample genome-wide scans.
- Common-cohort genome-wide scans and study-wide permutation results.
- Conditional QTL analysis under MgCl₂.
- Empirical significance thresholds and permutation maxima.
- Descriptive local support intervals.

### 04_Metadata

This directory contains the complete BY × RM genotype matrix, focal-marker genotypes, source-plate layouts, semisynthetic strain information, chromosome construction intervals, yeast knockout screening metadata and annotation source information.

The original BY × RM genotype data are available at:

http://genomics-pubs.princeton.edu/YeastCross_BYxRM/

## Analysis code

The `Code/` directory contains the R and shell scripts used for statistical analyses and figure generation.

| Scripts | Analysis |
|---|---|
| 01–02 | Growth phenotype preparation and statistical analysis |
| 03–09 | Genotype preparation, QTL mapping, permutation tests, focal-marker effects and local association analyses |
| 10–11 | Semisynthetic chromosome II growth analyses |
| 12–13 | Yeast knockout screening and sensitivity analyses |
| 14–20 | RNA quantification and gene expression analyses |
| 21 | Mating-type, genotypic-marker and sequencing quality control |

Shared analysis functions are provided in `Code/R/`, and figure-generation scripts are provided in `Code/figures/`. Numerical validation records are available in `Code/validation/`.

The analyses were conducted using R version 3.6.3. Additional input files and software dependencies are required to execute certain scripts. The analysis scripts are provided to document the statistical procedures used in the manuscript.

## Data availability

This repository provides the processed growth phenotypes, genotype data, QTL scan statistics and numerical results available for the associated study. Raw RNA-sequencing reads and the expression matrices required for RNA analyses are not included in this repository.

Additional numerical results are provided in the Source Data and Supplementary Tables accompanying the manuscript.

## Citation

Please cite the associated manuscript when using these data or analysis scripts:

-   Chen, J., Zheng, J. et al. *Non-heritable fitness of synthetic yeast carrying synII*. (2027).

Add the published article citation and DOI when available; no DOI or publication status is asserted here.
