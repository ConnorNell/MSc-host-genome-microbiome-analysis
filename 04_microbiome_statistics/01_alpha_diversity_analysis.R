#!/usr/bin/env Rscript

# Analysis-only alpha-diversity workflow.
# Usage: Rscript 01_alpha_diversity_analysis.R alpha_metrics.tsv metadata.tsv output.csv
#
# alpha_metrics.tsv must contain: sample_id, shannon, simpson, observed
# metadata.tsv must contain the predictors and covariates listed below.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 01_alpha_diversity_analysis.R alpha_metrics.tsv metadata.tsv output.csv")
}

metrics_file <- args[[1]]
metadata_file <- args[[2]]
output_file <- args[[3]]

metrics <- read_tsv(metrics_file, show_col_types = FALSE)
metadata <- read_tsv(metadata_file, show_col_types = FALSE)

required_metrics <- c("sample_id", "shannon", "simpson", "observed")
required_metadata <- c(
  "sample_id", "case_control", "age", "batch", "combined_score",
  "ptsd_case_control", "pcl_total_score", "mdd_case_control",
  "cesd_total_score", "anxiety_case_control", "anxiety_combined_score"
)

missing_columns <- c(
  setdiff(required_metrics, names(metrics)),
  setdiff(required_metadata, names(metadata))
)
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(unique(missing_columns), collapse = ", "))
}

analysis_data <- inner_join(metadata, metrics, by = "sample_id") %>%
  mutate(
    case_control = factor(case_control, levels = c("control", "case")),
    ptsd_case_control = factor(ptsd_case_control, levels = c("control", "case")),
    mdd_case_control = factor(mdd_case_control, levels = c("control", "case")),
    anxiety_case_control = factor(anxiety_case_control, levels = c("control", "case")),
    batch = factor(batch)
  )

metric_names <- c("shannon", "simpson", "observed")

coefficient_row <- function(model, term) {
  tab <- summary(model)$coefficients
  if (!term %in% rownames(tab)) return(c(beta = NA_real_, p = NA_real_))
  c(beta = unname(tab[term, "Estimate"]), p = unname(tab[term, "Pr(>|t|)"]))
}

analyse_binary <- function(data, scenario, metric, predictor, covariates) {
  complete <- data %>%
    select(all_of(c(metric, predictor, covariates))) %>%
    drop_na()
  complete[[predictor]] <- droplevels(complete[[predictor]])
  if (nlevels(complete[[predictor]]) != 2) return(tibble())

  raw <- wilcox.test(reformulate(predictor, response = metric), data = complete)
  adjusted <- lm(reformulate(c(predictor, covariates), response = metric), data = complete)
  adjusted_stats <- coefficient_row(adjusted, paste0(predictor, "case"))
  counts <- table(complete[[predictor]])

  tibble(
    scenario = scenario, analysis = "binary", metric = metric,
    predictor = predictor, covariates = paste(covariates, collapse = " + "),
    n = nrow(complete), n_control = unname(counts["control"]),
    n_case = unname(counts["case"]), raw_statistic = unname(raw$statistic),
    raw_effect = NA_real_, raw_p = raw$p.value,
    adjusted_beta = adjusted_stats[["beta"]], adjusted_p = adjusted_stats[["p"]]
  )
}

analyse_continuous <- function(data, scenario, metric, predictor, covariates) {
  complete <- data %>%
    select(all_of(c(metric, predictor, covariates))) %>%
    drop_na()
  if (nrow(complete) < 3) return(tibble())

  raw <- cor.test(complete[[metric]], complete[[predictor]],
                  method = "spearman", exact = FALSE)
  adjusted <- lm(reformulate(c(predictor, covariates), response = metric), data = complete)
  adjusted_stats <- coefficient_row(adjusted, predictor)

  tibble(
    scenario = scenario, analysis = "continuous", metric = metric,
    predictor = predictor, covariates = paste(covariates, collapse = " + "),
    n = nrow(complete), n_control = NA_integer_, n_case = NA_integer_,
    raw_statistic = unname(raw$statistic), raw_effect = unname(raw$estimate),
    raw_p = raw$p.value, adjusted_beta = adjusted_stats[["beta"]],
    adjusted_p = adjusted_stats[["p"]]
  )
}

scenarios <- list(
  overall = list(data = analysis_data, binary = "case_control",
                 continuous = "combined_score", covariates = c("age", "batch")),
  batch_2025 = list(data = filter(analysis_data, batch == "2025"),
                    binary = "case_control", continuous = "combined_score",
                    covariates = "age"),
  batch_2026 = list(data = filter(analysis_data, batch == "2026"),
                    binary = "case_control", continuous = "combined_score",
                    covariates = "age"),
  ptsd = list(data = analysis_data, binary = "ptsd_case_control",
              continuous = "pcl_total_score", covariates = c("age", "batch")),
  mdd = list(data = analysis_data, binary = "mdd_case_control",
             continuous = "cesd_total_score", covariates = c("age", "batch")),
  anxiety = list(data = analysis_data, binary = "anxiety_case_control",
                 continuous = "anxiety_combined_score", covariates = c("age", "batch"))
)

results <- imap_dfr(scenarios, function(spec, scenario_name) {
  bind_rows(
    map_dfr(metric_names, ~ analyse_binary(
      spec$data, scenario_name, .x, spec$binary, spec$covariates
    )),
    map_dfr(metric_names, ~ analyse_continuous(
      spec$data, scenario_name, .x, spec$continuous, spec$covariates
    ))
  )
})

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
write_csv(results, output_file)
