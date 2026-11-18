#!/usr/bin/env Rscript

# Analysis-only summary of positive microbial community controls and negative
# extraction controls. No participant-level plots or identifiers are produced.
#
# Usage: Rscript 01_control_qc_summary.R counts.tsv taxonomy.tsv metadata.tsv output_dir
# counts.tsv: feature IDs in the first column and sample counts in later columns
# taxonomy.tsv: feature_id and taxonomy columns
# metadata.tsv: sample_id, batch and control_type columns

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 01_control_qc_summary.R counts.tsv taxonomy.tsv metadata.tsv output_dir")
}

counts <- read_tsv(args[[1]], comment = "#", show_col_types = FALSE)
taxonomy <- read_tsv(args[[2]], show_col_types = FALSE)
metadata <- read_tsv(args[[3]], show_col_types = FALSE)
output_dir <- args[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

names(counts)[1] <- "feature_id"
required_taxonomy <- c("feature_id", "taxonomy")
required_metadata <- c("sample_id", "batch", "control_type")
if (!all(required_taxonomy %in% names(taxonomy))) {
  stop("Taxonomy file must contain feature_id and taxonomy")
}
if (!all(required_metadata %in% names(metadata))) {
  stop("Metadata file must contain sample_id, batch and control_type")
}

extract_genus <- function(x) {
  genus <- str_extract(x, "(?:^|;)\\s*g__[^;]+")
  genus <- str_remove(genus, "^(?:;\\s*)?g__")
  if_else(is.na(genus) | genus == "", "Unclassified", genus)
}

long_counts <- counts %>%
  pivot_longer(-feature_id, names_to = "sample_id", values_to = "count") %>%
  mutate(count = as.numeric(count)) %>%
  left_join(taxonomy %>% select(feature_id, taxonomy), by = "feature_id") %>%
  mutate(genus = extract_genus(taxonomy)) %>%
  left_join(metadata %>% select(all_of(required_metadata)), by = "sample_id")

if (any(is.na(long_counts$control_type))) {
  stop("One or more count-table samples were not classified in the metadata")
}

read_depth <- long_counts %>%
  group_by(sample_id, batch, control_type) %>%
  summarise(total_reads = sum(count, na.rm = TRUE), .groups = "drop")

genus_composition <- long_counts %>%
  group_by(sample_id, batch, control_type, genus) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(sample_id) %>%
  mutate(relative_abundance = if_else(sum(count) > 0, count / sum(count), 0)) %>%
  ungroup()

negative_top_taxa <- genus_composition %>%
  filter(str_detect(str_to_lower(control_type), "negative|blank")) %>%
  group_by(genus) %>%
  summarise(total_count = sum(count), .groups = "drop") %>%
  arrange(desc(total_count)) %>%
  slice_head(n = 10)

positive_composition <- genus_composition %>%
  filter(str_detect(str_to_lower(control_type), "positive|zymo|standard"))

write_csv(read_depth, file.path(output_dir, "control_read_depth.csv"))
write_csv(positive_composition, file.path(output_dir, "positive_control_genus_composition.csv"))
write_csv(negative_top_taxa, file.path(output_dir, "negative_control_top_10_genera.csv"))
