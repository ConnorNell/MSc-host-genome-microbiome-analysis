#!/usr/bin/env Rscript

# Name of analysis: Alpha-diversity analysis
# Data needed:
#   alpha_diversity.tsv: sample_id, shannon, simpson, observed
#   metadata.tsv: sample_id, case_control, combined_score, age, batch,
#                 ptsd_case_control, pcl_total_score, mdd_case_control,
#                 cesd_total_score, anxiety_case_control, anxiety_score

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

# Step 1: Import and merge the data
alpha <- read_tsv("alpha_diversity.tsv", show_col_types = FALSE)
metadata <- read_tsv("metadata.tsv", show_col_types = FALSE)
data <- inner_join(metadata, alpha, by = "sample_id")

data$case_control <- factor(data$case_control, levels = c("control", "case"))
data$ptsd_case_control <- factor(data$ptsd_case_control, levels = c("control", "case"))
data$mdd_case_control <- factor(data$mdd_case_control, levels = c("control", "case"))
data$anxiety_case_control <- factor(data$anxiety_case_control, levels = c("control", "case"))
data$batch <- factor(data$batch)

# Step 2: Unadjusted primary binary comparisons
wilcox.test(shannon ~ case_control, data = data)
wilcox.test(simpson ~ case_control, data = data)
wilcox.test(observed ~ case_control, data = data)

# Step 3: Adjusted primary binary models
summary(lm(shannon ~ case_control + age + batch, data = data))
summary(lm(simpson ~ case_control + age + batch, data = data))
summary(lm(observed ~ case_control + age + batch, data = data))

# Step 4: Unadjusted primary continuous associations
cor.test(data$shannon, data$combined_score, method = "spearman", exact = FALSE)
cor.test(data$simpson, data$combined_score, method = "spearman", exact = FALSE)
cor.test(data$observed, data$combined_score, method = "spearman", exact = FALSE)

# Step 5: Adjusted primary continuous models
summary(lm(shannon ~ combined_score + age + batch, data = data))
summary(lm(simpson ~ combined_score + age + batch, data = data))
summary(lm(observed ~ combined_score + age + batch, data = data))

# Step 6: Adjusted PTSD-specific models
summary(lm(shannon ~ ptsd_case_control + age + batch, data = data))
summary(lm(simpson ~ ptsd_case_control + age + batch, data = data))
summary(lm(observed ~ ptsd_case_control + age + batch, data = data))

summary(lm(shannon ~ pcl_total_score + age + batch, data = data))
summary(lm(simpson ~ pcl_total_score + age + batch, data = data))
summary(lm(observed ~ pcl_total_score + age + batch, data = data))

# Step 7: Adjusted MDD-specific models
summary(lm(shannon ~ mdd_case_control + age + batch, data = data))
summary(lm(simpson ~ mdd_case_control + age + batch, data = data))
summary(lm(observed ~ mdd_case_control + age + batch, data = data))

summary(lm(shannon ~ cesd_total_score + age + batch, data = data))
summary(lm(simpson ~ cesd_total_score + age + batch, data = data))
summary(lm(observed ~ cesd_total_score + age + batch, data = data))

# Step 8: Adjusted anxiety disorder-specific models
summary(lm(shannon ~ anxiety_case_control + age + batch, data = data))
summary(lm(simpson ~ anxiety_case_control + age + batch, data = data))
summary(lm(observed ~ anxiety_case_control + age + batch, data = data))

summary(lm(shannon ~ anxiety_score + age + batch, data = data))
summary(lm(simpson ~ anxiety_score + age + batch, data = data))
summary(lm(observed ~ anxiety_score + age + batch, data = data))

# Step 9: Batch-specific adjusted primary models
data_2025 <- filter(data, batch == "2025")
data_2026 <- filter(data, batch == "2026")

summary(lm(shannon ~ case_control + age, data = data_2025))
summary(lm(simpson ~ case_control + age, data = data_2025))
summary(lm(observed ~ case_control + age, data = data_2025))
summary(lm(shannon ~ combined_score + age, data = data_2025))
summary(lm(simpson ~ combined_score + age, data = data_2025))
summary(lm(observed ~ combined_score + age, data = data_2025))

summary(lm(shannon ~ case_control + age, data = data_2026))
summary(lm(simpson ~ case_control + age, data = data_2026))
summary(lm(observed ~ case_control + age, data = data_2026))
summary(lm(shannon ~ combined_score + age, data = data_2026))
summary(lm(simpson ~ combined_score + age, data = data_2026))
summary(lm(observed ~ combined_score + age, data = data_2026))

# Step 10: Plot primary alpha-diversity comparisons
alpha_long <- data %>%
  select(sample_id, case_control, combined_score, shannon, simpson, observed) %>%
  pivot_longer(cols = c(shannon, simpson, observed),
               names_to = "measure", values_to = "diversity")

binary_plot <- ggplot(alpha_long, aes(x = case_control, y = diversity, fill = case_control)) +
  geom_boxplot() +
  facet_wrap(~ measure, scales = "free_y") +
  labs(x = "Probable PTSD–MDD–anxiety disorder status", y = "Alpha diversity") +
  theme_classic() +
  theme(legend.position = "none")
ggsave("alpha_diversity_binary.png", binary_plot, width = 8, height = 5, dpi = 300)

continuous_plot <- ggplot(alpha_long, aes(x = combined_score, y = diversity)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  facet_wrap(~ measure, scales = "free_y") +
  labs(x = "PTS–depression–anxiety symptom score", y = "Alpha diversity") +
  theme_classic()
ggsave("alpha_diversity_continuous.png", continuous_plot, width = 8, height = 5, dpi = 300)

