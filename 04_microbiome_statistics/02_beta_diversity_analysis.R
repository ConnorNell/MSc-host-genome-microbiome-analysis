#!/usr/bin/env Rscript

# Analysis-only beta-diversity workflow using Bray-Curtis and weighted UniFrac.
# Usage: Rscript 02_beta_diversity_analysis.R bray.tsv weighted_unifrac.tsv \
#        metadata.tsv output_directory

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(vegan)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 02_beta_diversity_analysis.R bray.tsv weighted.tsv metadata.tsv output_dir")
}

PERMUTATIONS <- 999L
SEED <- 123L

read_distance <- function(path) {
  x <- read.delim(path, row.names = 1, check.names = FALSE) |> as.matrix()
  storage.mode(x) <- "numeric"
  if (nrow(x) != ncol(x) || !identical(rownames(x), colnames(x))) {
    stop("Invalid distance matrix: ", path)
  }
  x
}

distances <- list(
  bray_curtis = read_distance(args[[1]]),
  weighted_unifrac = read_distance(args[[2]])
)
metadata <- read_tsv(args[[3]], show_col_types = FALSE) %>%
  mutate(
    case_control = factor(case_control, levels = c("control", "case")),
    ptsd_case_control = factor(ptsd_case_control, levels = c("control", "case")),
    mdd_case_control = factor(mdd_case_control, levels = c("control", "case")),
    anxiety_case_control = factor(anxiety_case_control, levels = c("control", "case")),
    batch = factor(batch)
  )
output_dir <- args[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

scenarios <- list(
  overall = list(filter = NULL, binary = "case_control",
                 continuous = "combined_score", covariates = c("age", "batch")),
  batch_2025 = list(filter = "2025", binary = "case_control",
                    continuous = "combined_score", covariates = "age"),
  batch_2026 = list(filter = "2026", binary = "case_control",
                    continuous = "combined_score", covariates = "age"),
  ptsd = list(filter = NULL, binary = "ptsd_case_control",
              continuous = "pcl_total_score", covariates = c("age", "batch")),
  mdd = list(filter = NULL, binary = "mdd_case_control",
             continuous = "cesd_total_score", covariates = c("age", "batch")),
  anxiety = list(filter = NULL, binary = "anxiety_case_control",
                 continuous = "anxiety_combined_score", covariates = c("age", "batch"))
)

extract_term <- function(fit, term) {
  row <- fit[term, , drop = FALSE]
  tibble(
    df = row$Df, sum_of_squares = row$SumOfSqs, r_squared = row$R2,
    f_statistic = row$F, p_value = row$`Pr(>F)`
  )
}

run_permanova <- function(matrix, data, predictor, covariates, scenario,
                          distance_name, analysis_type) {
  needed <- c("sample_id", predictor, covariates)
  model_data <- data %>% select(all_of(needed)) %>% drop_na()
  ids <- intersect(model_data$sample_id, rownames(matrix))
  model_data <- model_data %>% filter(sample_id %in% ids) %>%
    arrange(match(sample_id, ids))
  ids <- model_data$sample_id
  distance_object <- as.dist(matrix[ids, ids, drop = FALSE])

  raw_formula <- reformulate(predictor, response = "distance_object")
  adjusted_formula <- reformulate(c(predictor, covariates), response = "distance_object")
  set.seed(SEED)
  raw <- adonis2(raw_formula, data = model_data, permutations = PERMUTATIONS,
                 by = "margin")
  set.seed(SEED)
  adjusted <- adonis2(adjusted_formula, data = model_data,
                      permutations = PERMUTATIONS, by = "margin")

  stats <- bind_rows(
    extract_term(raw, predictor) %>% mutate(model = "unadjusted"),
    extract_term(adjusted, predictor) %>% mutate(model = "adjusted")
  ) %>% mutate(
    scenario = scenario, distance = distance_name, analysis = analysis_type,
    predictor = predictor, n = nrow(model_data), permutations = PERMUTATIONS,
    seed = SEED, .before = 1
  )

  dispersion <- tibble()
  if (analysis_type == "binary") {
    groups <- droplevels(model_data[[predictor]])
    dispersion_fit <- betadisper(distance_object, groups)
    set.seed(SEED)
    test <- permutest(dispersion_fit, permutations = PERMUTATIONS)
    dispersion <- tibble(
      scenario = scenario, distance = distance_name, predictor = predictor,
      n = length(groups), f_statistic = test$tab[1, "F"],
      p_value = test$tab[1, "Pr(>F)"], permutations = PERMUTATIONS, seed = SEED
    )
  }
  list(permanova = stats, dispersion = dispersion)
}

all_results <- list()
index <- 1L
for (scenario_name in names(scenarios)) {
  spec <- scenarios[[scenario_name]]
  scenario_data <- metadata
  if (!is.null(spec$filter)) scenario_data <- filter(scenario_data, batch == spec$filter)
  for (distance_name in names(distances)) {
    all_results[[index]] <- run_permanova(
      distances[[distance_name]], scenario_data, spec$binary, spec$covariates,
      scenario_name, distance_name, "binary"
    )
    index <- index + 1L
    all_results[[index]] <- run_permanova(
      distances[[distance_name]], scenario_data, spec$continuous, spec$covariates,
      scenario_name, distance_name, "continuous"
    )
    index <- index + 1L
  }
}

write_csv(map_dfr(all_results, "permanova"), file.path(output_dir, "permanova_results.csv"))
write_csv(map_dfr(all_results, "dispersion"), file.path(output_dir, "dispersion_results.csv"))
