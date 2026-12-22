#!/usr/bin/env Rscript

# Name of analysis: Beta-diversity analysis
# Data needed:
#   bray_curtis.tsv: square Bray-Curtis distance matrix
#   weighted_unifrac.tsv: square weighted UniFrac distance matrix
#   metadata.tsv: sample_id, case_control, combined_score, age, batch,
#                 ptsd_case_control, pcl_total_score, mdd_case_control,
#                 cesd_total_score, anxiety_case_control, anxiety_score

library(readr)
library(vegan)
library(ggplot2)

# Step 1: Import the metadata and distance matrices
metadata <- read_tsv("metadata.tsv", show_col_types = FALSE)
bray_matrix <- as.matrix(read.delim("bray_curtis.tsv", row.names = 1, check.names = FALSE))
unifrac_matrix <- as.matrix(read.delim("weighted_unifrac.tsv", row.names = 1, check.names = FALSE))

# Step 2: Match the sample order
sample_ids <- metadata$sample_id[metadata$sample_id %in% rownames(bray_matrix)]
metadata <- metadata[match(sample_ids, metadata$sample_id), ]
bray <- as.dist(bray_matrix[sample_ids, sample_ids])
unifrac <- as.dist(unifrac_matrix[sample_ids, sample_ids])

metadata$case_control <- factor(metadata$case_control, levels = c("control", "case"))
metadata$ptsd_case_control <- factor(metadata$ptsd_case_control, levels = c("control", "case"))
metadata$mdd_case_control <- factor(metadata$mdd_case_control, levels = c("control", "case"))
metadata$anxiety_case_control <- factor(metadata$anxiety_case_control, levels = c("control", "case"))
metadata$batch <- factor(metadata$batch)

# Step 3: Adjusted primary binary PERMANOVA models
# These models adjust for age and sequencing batch.
set.seed(123)
adonis2(bray ~ case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ case_control + age + batch, data = metadata, permutations = 999, by = "margin")

# Step 4: Primary binary dispersion tests
set.seed(123)
permutest(betadisper(bray, metadata$case_control), permutations = 999)
set.seed(123)
permutest(betadisper(unifrac, metadata$case_control), permutations = 999)

# Step 5: Adjusted primary continuous PERMANOVA models
# These models adjust for age and sequencing batch.
set.seed(123)
adonis2(bray ~ combined_score + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ combined_score + age + batch, data = metadata, permutations = 999, by = "margin")

# Step 6: PTSD-specific analyses
set.seed(123)
adonis2(bray ~ ptsd_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ ptsd_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(bray ~ pcl_total_score + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ pcl_total_score + age + batch, data = metadata, permutations = 999, by = "margin")

# Step 7: MDD-specific analyses
set.seed(123)
adonis2(bray ~ mdd_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ mdd_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(bray ~ cesd_total_score + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ cesd_total_score + age + batch, data = metadata, permutations = 999, by = "margin")

# Step 8: Anxiety disorder-specific analyses
set.seed(123)
adonis2(bray ~ anxiety_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ anxiety_case_control + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(bray ~ anxiety_score + age + batch, data = metadata, permutations = 999, by = "margin")
set.seed(123)
adonis2(unifrac ~ anxiety_score + age + batch, data = metadata, permutations = 999, by = "margin")

# Step 9: Disorder-specific dispersion tests
set.seed(123)
permutest(betadisper(bray, metadata$ptsd_case_control), permutations = 999)
set.seed(123)
permutest(betadisper(unifrac, metadata$ptsd_case_control), permutations = 999)
set.seed(123)
permutest(betadisper(bray, metadata$mdd_case_control), permutations = 999)
set.seed(123)
permutest(betadisper(unifrac, metadata$mdd_case_control), permutations = 999)
set.seed(123)
permutest(betadisper(bray, metadata$anxiety_case_control), permutations = 999)
set.seed(123)
permutest(betadisper(unifrac, metadata$anxiety_case_control), permutations = 999)

# Step 10: Plot primary beta-diversity ordinations
bray_pcoa <- cmdscale(bray, eig = TRUE, k = 2)
bray_plot_data <- data.frame(
  sample_id = rownames(bray_pcoa$points),
  Axis1 = bray_pcoa$points[, 1],
  Axis2 = bray_pcoa$points[, 2]
)
bray_plot_data <- merge(bray_plot_data, metadata, by = "sample_id")
bray_variance <- 100 * bray_pcoa$eig[1:2] / sum(bray_pcoa$eig[bray_pcoa$eig > 0])

bray_binary_plot <- ggplot(bray_plot_data, aes(Axis1, Axis2, colour = case_control)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(level = 0.95) +
  labs(x = paste0("PCoA1 (", round(bray_variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(bray_variance[2], 1), "%)"),
       colour = "Probable case status") +
  theme_classic()
ggsave("bray_curtis_binary_pcoa.png", bray_binary_plot, width = 7, height = 5, dpi = 300)

bray_continuous_plot <- ggplot(bray_plot_data, aes(Axis1, Axis2, colour = combined_score)) +
  geom_point(alpha = 0.8) +
  labs(x = paste0("PCoA1 (", round(bray_variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(bray_variance[2], 1), "%)"),
       colour = "Combined symptom score") +
  theme_classic()
ggsave("bray_curtis_continuous_pcoa.png", bray_continuous_plot, width = 7, height = 5, dpi = 300)

unifrac_pcoa <- cmdscale(unifrac, eig = TRUE, k = 2)
unifrac_plot_data <- data.frame(
  sample_id = rownames(unifrac_pcoa$points),
  Axis1 = unifrac_pcoa$points[, 1],
  Axis2 = unifrac_pcoa$points[, 2]
)
unifrac_plot_data <- merge(unifrac_plot_data, metadata, by = "sample_id")
unifrac_variance <- 100 * unifrac_pcoa$eig[1:2] / sum(unifrac_pcoa$eig[unifrac_pcoa$eig > 0])

unifrac_binary_plot <- ggplot(unifrac_plot_data, aes(Axis1, Axis2, colour = case_control)) +
  geom_point(alpha = 0.8) +
  stat_ellipse(level = 0.95) +
  labs(x = paste0("PCoA1 (", round(unifrac_variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(unifrac_variance[2], 1), "%)"),
       colour = "Probable case status") +
  theme_classic()
ggsave("weighted_unifrac_binary_pcoa.png", unifrac_binary_plot, width = 7, height = 5, dpi = 300)

unifrac_continuous_plot <- ggplot(unifrac_plot_data, aes(Axis1, Axis2, colour = combined_score)) +
  geom_point(alpha = 0.8) +
  labs(x = paste0("PCoA1 (", round(unifrac_variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(unifrac_variance[2], 1), "%)"),
       colour = "Combined symptom score") +
  theme_classic()
ggsave("weighted_unifrac_continuous_pcoa.png", unifrac_continuous_plot, width = 7, height = 5, dpi = 300)

