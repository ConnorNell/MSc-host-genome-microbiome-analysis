# Suggested thesis appendix entry

## Analysis scripts

The generalised scripts used for data filtering, quality control and statistical analyses are available from the accompanying GitHub repository: **[insert repository URL]**. The version used for the submitted thesis is archived as **[insert release and commit identifier]**. Participant-level genotype, phenotype, microbiome and covariate data are not included because of ethical and privacy restrictions. Controlled or licence-restricted reference datasets and GWAS summary statistics are also not distributed.

| Repository section | Included analyses |
|---|---|
| Genotype quality control | Variant and participant missingness, minor allele frequency, Hardy–Weinberg equilibrium, differential missingness, heterozygosity, sex concordance, LD pruning, relatedness and PCA preparation. |
| Imputation preparation | Alignment of the target BIM file to the 1000 Genomes reference before imputation. |
| Microbiome processing | FASTQ import, DADA2 `denoise-ccs`, sample filtering, batch merging, antibiotic exclusion, Greengenes2 taxonomy, genus/species feature tables and diversity processing at 2,500 reads. |
| Microbiome statistical analyses | Alpha diversity, beta diversity, dispersion, and MaAsLin3 abundance and prevalence analyses. |
| Integrated analysis | PRS main-effect and PRS-by-phenotype interaction models for selected microbial abundance and prevalence features. |
| Control quality assessment | Sequencing-depth and taxonomic summaries of positive microbial community controls and negative extraction controls. |

The repository contains analysis-only scripts and excludes participant-level data, metadata-preparation scripts and figure-generation code.
