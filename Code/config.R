#!/usr/bin/env Rscript
# Analysis configuration
# Purpose: Final marker, cohorts, seeds, test settings and package-relative input paths.

list(
  environments = c(
    "YPD", "YPD:37C", "Sorbitol", "Ethanol", "Magnesium_Chloride", "Cycloheximide", "Zeocin"
  ),
  focal_marker = "10591261_chr15_559715_T_A", linked_marker = "10591006_chr15_559460_T_C",
  seed = 20261111L, permutations = 1000L, permutation_batch_size = 100L, local_window = c(459715, 659715),
  GO_roots = c("GO:0040007", "GO:0016049"),
  minimum_YKO_backgrounds = 5L, minimum_YKO_per_haplotype = 3L, mating_ratio_threshold = 1.3,
  candidate_genes = c(
    PFY1 = "YOR122C", LEO1 = "YOR123C", UBP2 = "YOR124C", CAT5 = "YOR125C", IAH1 = "YOR126C",
    RGA1 = "YOR127W", ADE2 = "YOR128C", AFI1 = "YOR129C"
  ),
  files = list(
    growth_BY = "inputs/growth/pheno_raw_BY.Rdata", growth_synII = "inputs/growth/pheno_raw_synII.Rdata",
    genotype = "../04_Metadata/BYxRM_GenoData.txt", focal_genotype = "../04_Metadata/focal_marker_genotypes.tsv",
    counts = "private_inputs/RNA/countData.txt", TPM = "private_inputs/RNA/tpm_all_isoform.rds", gene_models = "inputs/annotation/BY4741.gff",
    GO_ontology = "inputs/annotation/go-basic.obo.gz", GO_annotations = "inputs/annotation/YEAST-mod.gaf.gz",
    source_workbook = "private_inputs/metadata/SuppTables_SA.xlsx"
  )
)
