#!/usr/bin/env Rscript

# Name of analysis: Polygenic risk score association and performance analysis
# Data needed:
#   prs_scores.tsv: sample_id and the seven PRS columns listed below
#   metadata.tsv: sample_id, case_control, combined_score, age, sex, PC1, PC2,
#                 ptsd_case_control, mdd_case_control, anxiety_case_control

library(readr)
library(dplyr)
library(pROC)

# Step 1: Import and merge the data
prs <- read_tsv("prs_scores.tsv", show_col_types = FALSE)
metadata <- read_tsv("metadata.tsv", show_col_types = FALSE)
data <- inner_join(metadata, prs, by = "sample_id")

data$case_control <- factor(data$case_control, levels = c("control", "case"))
data$ptsd_case_control <- factor(data$ptsd_case_control, levels = c("control", "case"))
data$mdd_case_control <- factor(data$mdd_case_control, levels = c("control", "case"))
data$anxiety_case_control <- factor(data$anxiety_case_control, levels = c("control", "case"))

# Step 2: Standardise the seven PRSs
prs_names <- c("PTSD_AFR", "PTSD_EUR", "PTSD_HNA", "PTSD_TRANS",
               "MDD_EUR", "MDD_DIV", "ANX")

for (prs_name in prs_names) {
  data[[paste0(prs_name, "_z")]] <- as.numeric(scale(data[[prs_name]]))
}

# Step 3: Test the seven PRSs against probable PTSD-MDD-anxiety disorder status
binary_results <- data.frame()

for (prs_name in prs_names) {
  prs_column <- paste0(prs_name, "_z")

  covariate_model <- glm(case_control ~ age + sex + PC1 + PC2,
                         data = data, family = binomial())
  full_model <- glm(reformulate(c(prs_column, "age", "sex", "PC1", "PC2"),
                                response = "case_control"),
                    data = data, family = binomial())

  coefficient <- summary(full_model)$coefficients[prs_column, ]
  likelihood_test <- anova(covariate_model, full_model, test = "LRT")
  roc_result <- roc(data$case_control, fitted(full_model), quiet = TRUE)

  binary_results <- rbind(binary_results, data.frame(
    PRS = prs_name,
    beta = coefficient["Estimate"],
    p_value = coefficient["Pr(>|z|)"],
    odds_ratio = exp(coefficient["Estimate"]),
    confidence_low = exp(coefficient["Estimate"] - 1.96 * coefficient["Std. Error"]),
    confidence_high = exp(coefficient["Estimate"] + 1.96 * coefficient["Std. Error"]),
    likelihood_ratio_p = likelihood_test$`Pr(>Chi)`[2],
    auc = as.numeric(auc(roc_result))
  ))
}

# Step 4: Correct the binary PRS p-values for multiple testing
binary_results$q_value <- p.adjust(binary_results$p_value, method = "BH")
write_csv(binary_results, "binary_prs_results.csv")

# Step 5: Test the seven PRSs against the PTS-depression-anxiety symptom score
continuous_results <- data.frame()

for (prs_name in prs_names) {
  prs_column <- paste0(prs_name, "_z")

  covariate_model <- lm(combined_score ~ age + sex + PC1 + PC2, data = data)
  full_model <- lm(reformulate(c(prs_column, "age", "sex", "PC1", "PC2"),
                               response = "combined_score"), data = data)

  coefficient <- summary(full_model)$coefficients[prs_column, ]
  model_test <- anova(covariate_model, full_model)

  continuous_results <- rbind(continuous_results, data.frame(
    PRS = prs_name,
    beta = coefficient["Estimate"],
    p_value = coefficient["Pr(>|t|)"],
    covariate_r_squared = summary(covariate_model)$r.squared,
    full_r_squared = summary(full_model)$r.squared,
    change_r_squared = summary(full_model)$r.squared - summary(covariate_model)$r.squared,
    f_test_p = model_test$`Pr(>F)`[2]
  ))
}

# Step 6: Correct the continuous PRS p-values for multiple testing
continuous_results$q_value <- p.adjust(continuous_results$p_value, method = "BH")
write_csv(continuous_results, "continuous_prs_results.csv")

# Step 7: Phenotype-matched PTSD PRS analyses
matched_results <- data.frame()

for (prs_name in c("PTSD_AFR", "PTSD_EUR", "PTSD_HNA", "PTSD_TRANS")) {
  prs_column <- paste0(prs_name, "_z")
  model <- glm(reformulate(c(prs_column, "age", "sex", "PC1", "PC2"),
                           response = "ptsd_case_control"),
               data = data, family = binomial())
  coefficient <- summary(model)$coefficients[prs_column, ]
  roc_result <- roc(data$ptsd_case_control, fitted(model), quiet = TRUE)

  matched_results <- rbind(matched_results, data.frame(
    PRS = prs_name, outcome = "probable PTSD",
    beta = coefficient["Estimate"], p_value = coefficient["Pr(>|z|)"],
    odds_ratio = exp(coefficient["Estimate"]), auc = as.numeric(auc(roc_result))
  ))
}

# Step 8: Phenotype-matched MDD PRS analyses
for (prs_name in c("MDD_EUR", "MDD_DIV")) {
  prs_column <- paste0(prs_name, "_z")
  model <- glm(reformulate(c(prs_column, "age", "sex", "PC1", "PC2"),
                           response = "mdd_case_control"),
               data = data, family = binomial())
  coefficient <- summary(model)$coefficients[prs_column, ]
  roc_result <- roc(data$mdd_case_control, fitted(model), quiet = TRUE)

  matched_results <- rbind(matched_results, data.frame(
    PRS = prs_name, outcome = "probable MDD",
    beta = coefficient["Estimate"], p_value = coefficient["Pr(>|z|)"],
    odds_ratio = exp(coefficient["Estimate"]), auc = as.numeric(auc(roc_result))
  ))
}

# Step 9: Phenotype-matched anxiety disorder PRS analysis
model <- glm(anxiety_case_control ~ ANX_z + age + sex + PC1 + PC2,
             data = data, family = binomial())
coefficient <- summary(model)$coefficients["ANX_z", ]
roc_result <- roc(data$anxiety_case_control, fitted(model), quiet = TRUE)

matched_results <- rbind(matched_results, data.frame(
  PRS = "ANX", outcome = "probable anxiety disorder",
  beta = coefficient["Estimate"], p_value = coefficient["Pr(>|z|)"],
  odds_ratio = exp(coefficient["Estimate"]), auc = as.numeric(auc(roc_result))
))

# Step 10: Correct the phenotype-matched p-values for multiple testing
matched_results$q_value <- p.adjust(matched_results$p_value, method = "BH")
write_csv(matched_results, "phenotype_matched_prs_results.csv")

