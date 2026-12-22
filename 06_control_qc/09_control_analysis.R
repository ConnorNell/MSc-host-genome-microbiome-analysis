#!/usr/bin/env Rscript

# Name of analysis: Positive and negative microbiome control assessment
# Data needed:
#   control_counts.tsv: feature_id and sample count columns
#   taxonomy.tsv: feature_id and genus
#   control_metadata.tsv: sample_id, batch, control_type
#   expected_mock_composition.tsv: genus and expected_relative_abundance

library(readr)
library(dplyr)
library(tidyr)
library(vegan)

# Step 1: Import the control data
counts <- read_tsv("control_counts.tsv", comment = "#", show_col_types = FALSE)
taxonomy <- read_tsv("taxonomy.tsv", show_col_types = FALSE)
metadata <- read_tsv("control_metadata.tsv", show_col_types = FALSE)
expected <- read_tsv("expected_mock_composition.tsv", show_col_types = FALSE)

# Step 2: Convert the count table to long format
names(counts)[1] <- "feature_id"
control_data <- counts %>%
  pivot_longer(-feature_id, names_to = "sample_id", values_to = "count") %>%
  left_join(taxonomy, by = "feature_id") %>%
  left_join(metadata, by = "sample_id")

# Step 3: Calculate total reads for each control
read_depth <- control_data %>%
  group_by(sample_id, batch, control_type) %>%
  summarise(total_reads = sum(count), .groups = "drop")

# Step 4: Calculate genus-level relative abundance
genus_composition <- control_data %>%
  group_by(sample_id, batch, control_type, genus) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  group_by(sample_id) %>%
  mutate(relative_abundance = count / sum(count)) %>%
  ungroup()

# Step 5: Compare positive controls with the expected mock community
positive_controls <- genus_composition %>%
  filter(control_type == "positive") %>%
  left_join(expected, by = "genus") %>%
  mutate(difference = relative_abundance - expected_relative_abundance)

observed_matrix <- positive_controls %>%
  select(sample_id, genus, relative_abundance) %>%
  pivot_wider(names_from = genus, values_from = relative_abundance, values_fill = 0)

observed_values <- as.matrix(observed_matrix[, -1])
expected_values <- expected$expected_relative_abundance[match(colnames(observed_values), expected$genus)]
expected_values[is.na(expected_values)] <- 0

bray_curtis <- apply(observed_values, 1, function(observed) {
  as.numeric(vegdist(rbind(observed, expected_values), method = "bray"))
})

positive_control_summary <- data.frame(
  sample_id = observed_matrix$sample_id,
  bray_curtis_from_expected = bray_curtis
)

# Step 6: Identify the ten most abundant genera in negative controls
negative_control_top_taxa <- genus_composition %>%
  filter(control_type == "negative") %>%
  group_by(genus) %>%
  summarise(total_count = sum(count), .groups = "drop") %>%
  arrange(desc(total_count)) %>%
  slice_head(n = 10)

# Step 7: Save the control summaries
write_csv(read_depth, "control_read_depth.csv")
write_csv(positive_controls, "positive_control_composition.csv")
write_csv(positive_control_summary, "positive_control_bray_curtis.csv")
write_csv(negative_control_top_taxa, "negative_control_top_taxa.csv")

