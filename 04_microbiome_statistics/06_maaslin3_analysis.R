#!/usr/bin/env Rscript

# Name of analysis: Differential microbial relative abundance and prevalence
# Data needed:
#   genus_table.tsv: samples in rows and genus-level taxa in columns
#   species_table.tsv: samples in rows and species-level taxa in columns
#   metadata.tsv: sample_id, case_control, combined_score, age, batch,
#                 ptsd_case_control, pcl_total_score, mdd_case_control,
#                 cesd_total_score, anxiety_case_control, anxiety_score

library(readr)
library(maaslin3)

# Step 1: Import the taxonomic tables and metadata
genus <- read_tsv("genus_table.tsv", show_col_types = FALSE)
species <- read_tsv("species_table.tsv", show_col_types = FALSE)
metadata <- read_tsv("metadata.tsv", show_col_types = FALSE)

genus <- as.data.frame(genus)
species <- as.data.frame(species)
metadata <- as.data.frame(metadata)

rownames(genus) <- genus$sample_id
rownames(species) <- species$sample_id
rownames(metadata) <- metadata$sample_id
genus$sample_id <- NULL
species$sample_id <- NULL
metadata$sample_id <- NULL

# Step 2: Align samples across the files
sample_ids <- Reduce(intersect, list(rownames(genus), rownames(species), rownames(metadata)))
genus <- genus[sample_ids, , drop = FALSE]
species <- species[sample_ids, , drop = FALSE]
metadata <- metadata[sample_ids, , drop = FALSE]

# Step 3: Primary binary analysis at genus level
maaslin3(
  input_data = genus,
  input_metadata = metadata,
  output = "results/genus_primary_binary",
  formula = ~ case_control + age + (1 | batch),
  normalization = "TSS", transform = "LOG", correction = "BH",
  standardize = TRUE, plot_associations = FALSE
)

# Step 4: Primary binary analysis at species level
maaslin3(
  input_data = species,
  input_metadata = metadata,
  output = "results/species_primary_binary",
  formula = ~ case_control + age + (1 | batch),
  normalization = "TSS", transform = "LOG", correction = "BH",
  standardize = TRUE, plot_associations = FALSE
)

# Step 5: Primary continuous analysis at genus level
maaslin3(
  input_data = genus,
  input_metadata = metadata,
  output = "results/genus_primary_continuous",
  formula = ~ combined_score + age + (1 | batch),
  normalization = "TSS", transform = "LOG", correction = "BH",
  standardize = TRUE, plot_associations = FALSE
)

# Step 6: Primary continuous analysis at species level
maaslin3(
  input_data = species,
  input_metadata = metadata,
  output = "results/species_primary_continuous",
  formula = ~ combined_score + age + (1 | batch),
  normalization = "TSS", transform = "LOG", correction = "BH",
  standardize = TRUE, plot_associations = FALSE
)

# Step 7: PTSD-specific binary and continuous analyses
maaslin3(genus, metadata, "results/genus_ptsd_binary",
         formula = ~ ptsd_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_ptsd_binary",
         formula = ~ ptsd_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(genus, metadata, "results/genus_ptsd_continuous",
         formula = ~ pcl_total_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_ptsd_continuous",
         formula = ~ pcl_total_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)

# Step 8: MDD-specific binary and continuous analyses
maaslin3(genus, metadata, "results/genus_mdd_binary",
         formula = ~ mdd_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_mdd_binary",
         formula = ~ mdd_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(genus, metadata, "results/genus_mdd_continuous",
         formula = ~ cesd_total_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_mdd_continuous",
         formula = ~ cesd_total_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)

# Step 9: Anxiety disorder-specific binary and continuous analyses
maaslin3(genus, metadata, "results/genus_anxiety_binary",
         formula = ~ anxiety_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_anxiety_binary",
         formula = ~ anxiety_case_control + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(genus, metadata, "results/genus_anxiety_continuous",
         formula = ~ anxiety_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)
maaslin3(species, metadata, "results/species_anxiety_continuous",
         formula = ~ anxiety_score + age + (1 | batch),
         normalization = "TSS", transform = "LOG", correction = "BH",
         standardize = TRUE, plot_associations = FALSE)

# Step 10: Batch-specific primary analyses
metadata_2025 <- metadata[metadata$batch == "2025", , drop = FALSE]
metadata_2026 <- metadata[metadata$batch == "2026", , drop = FALSE]

maaslin3(genus[rownames(metadata_2025), ], metadata_2025, "results/genus_2025_binary",
         formula = ~ case_control + age, normalization = "TSS", transform = "LOG",
         correction = "BH", standardize = TRUE, plot_associations = FALSE)
maaslin3(species[rownames(metadata_2025), ], metadata_2025, "results/species_2025_binary",
         formula = ~ case_control + age, normalization = "TSS", transform = "LOG",
         correction = "BH", standardize = TRUE, plot_associations = FALSE)
maaslin3(genus[rownames(metadata_2026), ], metadata_2026, "results/genus_2026_binary",
         formula = ~ case_control + age, normalization = "TSS", transform = "LOG",
         correction = "BH", standardize = TRUE, plot_associations = FALSE)
maaslin3(species[rownames(metadata_2026), ], metadata_2026, "results/species_2026_binary",
         formula = ~ case_control + age, normalization = "TSS", transform = "LOG",
         correction = "BH", standardize = TRUE, plot_associations = FALSE)

