#!/usr/bin/env Rscript

# Name of analysis: Integrated host genome-gut microbiome analysis
# Data needed:
#   integrated_data.tsv: one row per participant and microbial taxon, containing
#     sample_id, scenario, feature, component, transformed_abundance, detected,
#     phenotype, prs_z, age, sex, PC1, PC2 and batch
#
# Scenario names:
#   primary_binary, primary_continuous, ptsd, mdd, anxiety
# Component names:
#   abundance, prevalence

library(readr)
library(dplyr)
library(lmtest)
library(sandwich)

# Step 1: Import the matched host-genome and microbiome data
data <- read_tsv("integrated_data.tsv", show_col_types = FALSE)
data$sex <- factor(data$sex)
data$batch <- factor(data$batch)

# Step 2: Retain taxa associated at uncorrected p < 0.05 in MaAsLin3
data <- filter(data, maaslin_p < 0.05)

# Step 3: Apply the abundance sample-size requirement
abundance_data <- data %>%
  filter(component == "abundance", !is.na(transformed_abundance)) %>%
  group_by(scenario, feature) %>%
  filter(n() >= 80) %>%
  ungroup()

# Step 4: Apply the prevalence sample-size requirement
prevalence_data <- data %>%
  filter(component == "prevalence") %>%
  group_by(scenario, feature) %>%
  filter(sum(detected == 1) >= 20, sum(detected == 0) >= 20) %>%
  ungroup()

# Step 5: Fit abundance models
abundance_results <- data.frame()

for (scenario_name in unique(abundance_data$scenario)) {
  scenario_data <- filter(abundance_data, scenario == scenario_name)

  for (taxon in unique(scenario_data$feature)) {
    taxon_data <- filter(scenario_data, feature == taxon)

    model_0 <- lm(transformed_abundance ~ phenotype + age + sex + PC1 + PC2 + batch,
                  data = taxon_data)
    model_1 <- lm(transformed_abundance ~ phenotype + prs_z + age + sex + PC1 + PC2 + batch,
                  data = taxon_data)

    robust_prs <- coeftest(model_1, vcov. = vcovHC(model_1, type = "HC3"))["prs_z", ]
    model_test <- anova(model_0, model_1)

    abundance_results <- rbind(abundance_results, data.frame(
      scenario = scenario_name,
      feature = taxon,
      effect = "PRS main effect",
      estimate = robust_prs["Estimate"],
      robust_standard_error = robust_prs["Std. Error"],
      p_value = robust_prs["Pr(>|t|)"],
      nested_model_p = model_test$`Pr(>F)`[2],
      adjusted_r2_model_0 = summary(model_0)$adj.r.squared,
      adjusted_r2_model_1 = summary(model_1)$adj.r.squared,
      aic_model_0 = AIC(model_0),
      aic_model_1 = AIC(model_1)
    ))

    if (scenario_name != "primary_continuous") {
      model_2 <- lm(transformed_abundance ~ phenotype * prs_z + age + sex + PC1 + PC2 + batch,
                    data = taxon_data)
      interaction_name <- grep("phenotype.*:prs_z|prs_z:phenotype", names(coef(model_2)), value = TRUE)
      robust_interaction <- coeftest(model_2, vcov. = vcovHC(model_2, type = "HC3"))[interaction_name, ]
      interaction_test <- anova(model_1, model_2)

      abundance_results <- rbind(abundance_results, data.frame(
        scenario = scenario_name,
        feature = taxon,
        effect = "PRS by phenotype interaction",
        estimate = robust_interaction["Estimate"],
        robust_standard_error = robust_interaction["Std. Error"],
        p_value = robust_interaction["Pr(>|t|)"],
        nested_model_p = interaction_test$`Pr(>F)`[2],
        adjusted_r2_model_0 = summary(model_1)$adj.r.squared,
        adjusted_r2_model_1 = summary(model_2)$adj.r.squared,
        aic_model_0 = AIC(model_1),
        aic_model_1 = AIC(model_2)
      ))
    }
  }
}

# Step 6: Fit prevalence models
prevalence_results <- data.frame()

for (scenario_name in unique(prevalence_data$scenario)) {
  scenario_data <- filter(prevalence_data, scenario == scenario_name)

  for (taxon in unique(scenario_data$feature)) {
    taxon_data <- filter(scenario_data, feature == taxon)

    model_0 <- glm(detected ~ phenotype + age + sex + PC1 + PC2 + batch,
                   data = taxon_data, family = binomial())
    model_1 <- glm(detected ~ phenotype + prs_z + age + sex + PC1 + PC2 + batch,
                   data = taxon_data, family = binomial())

    robust_prs <- coeftest(model_1, vcov. = vcovHC(model_1, type = "HC3"))["prs_z", ]
    model_test <- anova(model_0, model_1, test = "LRT")

    prevalence_results <- rbind(prevalence_results, data.frame(
      scenario = scenario_name,
      feature = taxon,
      effect = "PRS main effect",
      estimate = robust_prs["Estimate"],
      odds_ratio = exp(robust_prs["Estimate"]),
      robust_standard_error = robust_prs["Std. Error"],
      p_value = robust_prs["Pr(>|z|)"],
      nested_model_p = model_test$`Pr(>Chi)`[2],
      aic_model_0 = AIC(model_0),
      aic_model_1 = AIC(model_1)
    ))

    if (scenario_name != "primary_continuous") {
      model_2 <- glm(detected ~ phenotype * prs_z + age + sex + PC1 + PC2 + batch,
                     data = taxon_data, family = binomial())
      interaction_name <- grep("phenotype.*:prs_z|prs_z:phenotype", names(coef(model_2)), value = TRUE)
      robust_interaction <- coeftest(model_2, vcov. = vcovHC(model_2, type = "HC3"))[interaction_name, ]
      interaction_test <- anova(model_1, model_2, test = "LRT")

      prevalence_results <- rbind(prevalence_results, data.frame(
        scenario = scenario_name,
        feature = taxon,
        effect = "PRS by phenotype interaction",
        estimate = robust_interaction["Estimate"],
        odds_ratio = exp(robust_interaction["Estimate"]),
        robust_standard_error = robust_interaction["Std. Error"],
        p_value = robust_interaction["Pr(>|z|)"],
        nested_model_p = interaction_test$`Pr(>Chi)`[2],
        aic_model_0 = AIC(model_1),
        aic_model_1 = AIC(model_2)
      ))
    }
  }
}

# Step 7: Apply Benjamini-Hochberg correction
abundance_results$q_value <- p.adjust(abundance_results$p_value, method = "BH")
prevalence_results$q_value <- p.adjust(prevalence_results$p_value, method = "BH")

# Step 8: Save the results
write_csv(abundance_results, "integrated_abundance_results.csv")
write_csv(prevalence_results, "integrated_prevalence_results.csv")

