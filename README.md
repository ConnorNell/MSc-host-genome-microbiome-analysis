# Host genomics and gut microbiome analyses in psychiatric outcomes

This repository contains generalised filtering, quality-control and statistical-analysis scripts used in an MSc study investigating host genomic factors, gut microbial composition and probable PTSD, MDD and anxiety disorder outcomes in a South African cohort.

Only analytical code is provided. Participant-level genotype, phenotype, microbiome and covariate data are not included because of ethical and privacy restrictions. Controlled or licence-restricted reference datasets and genome-wide association study (GWAS) summary statistics are also not distributed.

## Repository structure

### `01_genotype_qc`

- `01_genotype_quality_control.sh`: combines the final variant- and participant-level PLINK QC steps, including missingness, minor allele frequency, Hardy–Weinberg equilibrium, differential missingness, heterozygosity exclusions, sex concordance, LD pruning, relatedness and PCA preparation.

Heterozygosity and relatedness removal lists require review before exclusion and are therefore supplied to the script rather than selected automatically.

### `02_imputation_prs`

- `01_reference_alignment_check.sh`: runs the HRC/1000 Genomes BIM alignment checker used before imputation.

The final post-imputation QC, PRSice-2 construction and standalone PRS association scripts are not yet included because their available OneDrive copies were empty placeholders or could not be identified confidently as the final versions.

### `03_microbiome`

Scripts are numbered in execution order:

1. `00_import_single_end_reads.sh`: imports FASTQ files using a QIIME 2 manifest and summarises demultiplexed reads.
2. `01_denoise_ccs.sh`: processes PacBio full-length 16S rRNA gene reads using DADA2 `denoise-ccs`, the specified primers, a 1,000–1,600 bp length range and pseudo-pooling.
3. `02_filter_and_merge_batches.sh`: retains eligible samples, excludes controls, merges the 2025 and 2026 batches, removes participants reporting antibiotic use and excludes samples with fewer than 2,500 reads.
4. `03_taxonomy_and_feature_tables.sh`: assigns Greengenes2 taxonomy, filters features, collapses the table to genus and species level, and exports count tables.
5. `04_diversity_rarefaction.sh`: generates phylogenetic and non-phylogenetic diversity outputs at the study rarefaction depth of 2,500 reads and calculates Simpson diversity.

### `04_microbiome_statistics`

- `01_alpha_diversity_analysis.R`: Wilcoxon rank-sum tests, Spearman correlations and age/batch-adjusted linear models for the primary, batch-specific and disorder-specific scenarios.
- `02_beta_diversity_analysis.R`: PERMANOVA with 999 permutations and multivariate dispersion testing for Bray–Curtis and weighted UniFrac distances.
- `03_maaslin3_abundance_prevalence.R`: final scenario-specific genus- and species-level MaAsLin3 abundance and prevalence workflow using total-sum scaling, log transformation and Benjamini–Hochberg correction.

### `05_integrated_analysis`

- `01_prs_microbiome_association_models.R`: analysis-only version of the PRS–microbiome workflow. It fits phenotype/covariate models, adds the corresponding PRS, assesses PRS-by-phenotype interactions for binary scenarios, calculates HC3 robust standard errors, applies Benjamini–Hochberg correction and performs repeated five-fold cross-validation.

### `06_control_qc`

- `01_control_qc_summary.R`: calculates positive- and negative-control sequencing depth, positive-control genus composition and the ten most abundant genera across negative extraction controls. Figure generation is intentionally excluded.

## Main analytical parameters

- Genotype missingness: 3% per variant and 1% per participant.
- Minor allele frequency: 1%.
- Hardy–Weinberg equilibrium: p < 1 × 10⁻⁶.
- Differential missingness: p < 0.05.
- LD pruning: 50-SNP windows, five-SNP steps and r² = 0.2 after excluding recognised high-LD regions.
- Relatedness: π̂ > 0.1875.
- Full-length 16S rRNA gene read-length range: 1,000–1,600 bp.
- Diversity rarefaction depth: 2,500 reads.
- Beta-diversity permutations: 999, with seed 123.
- MaAsLin3: total-sum scaling, log transformation and Benjamini–Hochberg correction.
- Integrated analysis: minimum 80 non-zero observations for abundance modelling, minimum binary outcome group sizes of 20, HC3 robust standard errors, and five repeats of five-fold cross-validation with seed 20260922.

## Software

The scripts require the relevant installations of:

- PLINK 1.9
- QIIME 2 amplicon distribution 2026.1
- DADA2 through QIIME 2
- Greengenes2 full-length classifier, 2024.09 release
- BIOM utilities
- R 4.5.0 and the packages listed within each R script
- MaAsLin3
- Slurm and an Anaconda-based QIIME 2 environment for the high-performance computing scripts

Installation-specific module and Anaconda initialisation commands may require adjustment on another computing system.

## Outcome and metadata fields

The statistical scripts expect analysis-ready metadata containing the study outcomes and covariates. The main outcomes are probable PTSD–MDD–anxiety disorder status and the PTS–depression–anxiety symptom score. Secondary variables represent probable PTSD, MDD and anxiety status and their corresponding continuous symptom scores. The scripts do not create these classifications and do not distribute the participant-level metadata.

## Data availability

The scripts document the analysis commands and parameters but cannot be executed without the corresponding study data and metadata. Access to participant-level data is restricted by the study consent and ethics requirements. Researchers seeking further information should contact the study investigators through the institutional channels associated with the thesis.

## Status

This is an initial repository draft. Scripts will be updated as the remaining final genotype, imputation and PRS files are recovered and verified.
