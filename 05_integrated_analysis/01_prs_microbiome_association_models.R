###############################################################
## PRS contribution to psychiatric-associated microbial abundance
## and prevalence
##
## Abundance and prevalence Model 0: outcome ~ phenotype + covariates
## Abundance and prevalence Model 1: outcome ~ phenotype + PRS + covariates
##
## Taxa are selected independently for each MaAsLin3 scenario and
## component using nominal individual p < 0.05.
###############################################################

required_packages <- c(
  "tidyverse", "data.table", "sandwich", "lmtest"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required. Install it before running this script.")
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(sandwich)
  library(lmtest)
})

###############################################################
## User paths and analysis settings
###############################################################

microbiome_base <- Sys.getenv(
  "MICROBIOME_BASE",
  unset = NA_character_
)

prs_base <- Sys.getenv(
  "PRS_BASE",
  unset = NA_character_
)

if (is.na(microbiome_base) || is.na(prs_base)) {
  stop("Set MICROBIOME_BASE and PRS_BASE before running this script.")
}

maaslin_root <- file.path(
  microbiome_base, "export", "maaslin3_scenarios_updated_score"
)

output_root <- Sys.getenv(
  "PRS_INTERACTION_OUTPUT",
  unset = file.path(
    getwd(), "prs_microbiome_incremental_models"
  )
)

genetic_metadata_file <- file.path(prs_base, "PRS_metadata.txt")

microbiome_metadata_file <- file.path(
  prs_base, "Microbiome", "merged_metadata_final.tsv"
)

nominal_threshold <- 0.05
minimum_nonzero_n <- 80L
minimum_binary_group_n <- 20L
minimum_prevalence_outcome_n <- 20L
cv_folds <- 5L
cv_repeats <- 5L
cv_seed <- 20260922L

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_root, "tables"), recursive = TRUE, showWarnings = FALSE)

###############################################################
## Scenario definitions
###############################################################

scenario_manifest <- tribble(
  ~tier,        ~scenario,          ~analysis_type, ~predictor,                 ~phenotype_column,         ~prs_name,                    ~scenario_label,
  "primary",   "case_control_all", "binary",       "case_control",            "case_control",            "PRS_transdiagnostic_binary", "Overall case-control",
  "primary",   "case_control_all", "continuous",   "combined_score",          "combined_score_z",         "PRS_transdiagnostic_cont",   "Combined symptom score",
  "secondary", "ptsd",             "binary",       "ptsd_case_control",       "ptsd_case_control",       "PRS_PTSD_matched",           "PTSD case-control",
  "secondary", "mdd",              "binary",       "mdd_case_control",        "mdd_case_control",        "PRS_MDD_matched",            "MDD case-control",
  "secondary", "anxiety",          "binary",       "anxiety_case_control",    "anxiety_case_control",    "PRS_ANX_matched",            "Anxiety case-control"
)

prs_manifest <- tribble(
  ~prs_name,                    ~component, ~analysis_type, ~relative_path,
  "PRS_ANX_binary",            "ANX",     "binary",       "results/ANX/ANX_combined.best",
  "PRS_MDD_binary",            "MDD",     "binary",       "results/MDD/MDD_EUR_combined.best",
  "PRS_PTSD_binary",           "PTSD",    "binary",       "results/PTSD/PTSD_TRANS_combined.best",
  "PRS_ANX_cont",              "ANX",     "continuous",   "results/ANX_continuous/ANX_combined.best",
  "PRS_MDD_cont",              "MDD",     "continuous",   "results/MDD_continuous/MDD_EUR_combined.best",
  "PRS_PTSD_cont",             "PTSD",    "continuous",   "results/PTSD_continuous/PTSD_AFR_combined.best",
  "PRS_ANX_matched",           "ANX",     "matched",      "results/phenotype_matched_PRS/Anxiety_both/ANX_to_Anxiety_both.best",
  "PRS_MDD_matched",           "MDD",     "matched",      "results/phenotype_matched_PRS/Depression/MDD_EUR_to_Depression.best",
  "PRS_PTSD_matched",          "PTSD",    "matched",      "results/phenotype_matched_PRS/PTSD/PTSD_TRANS_to_PTSD.best"
) %>%
  mutate(path = file.path(prs_base, relative_path))

###############################################################
## Helper functions
###############################################################

canonical_id <- function(x) {
  x <- trimws(as.character(x))
  x <- toupper(x)
  x <- sub("^NGOG", "NG", x)
  x
}

safe_read_tsv <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  readr::read_tsv(path, show_col_types = FALSE, na = c("", "NA", "NaN"))
}

z_score <- function(x) {
  x <- as.numeric(x)
  if (sum(is.finite(x)) < 2L || sd(x, na.rm = TRUE) == 0) {
    stop("Cannot standardise a non-varying or insufficient variable.")
  }
  as.numeric(scale(x))
}

format_p <- function(x) {
  case_when(
    is.na(x) ~ "NA",
    x < 0.001 ~ format(x, scientific = TRUE, digits = 2),
    TRUE ~ sprintf("%.3f", x)
  )
}

clean_feature <- function(x) {
  x %>%
    str_remove("^[a-z]__") %>%
    str_replace_all("_", " ")
}

robust_term <- function(fit, term) {
  robust_test <- lmtest::coeftest(
    fit,
    vcov. = sandwich::vcovHC(fit, type = "HC3")
  )

  if (!term %in% rownames(robust_test)) {
    stop("Term not found in fitted model: ", term)
  }

  estimate <- unname(robust_test[term, 1])
  robust_se <- unname(robust_test[term, 2])
  p_value <- unname(robust_test[term, 4])

  tibble(
    estimate = estimate,
    robust_se = robust_se,
    confidence_low = estimate - qnorm(0.975) * robust_se,
    confidence_high = estimate + qnorm(0.975) * robust_se,
    robust_p = p_value
  )
}

make_balanced_folds <- function(n, v, seed) {
  set.seed(seed)
  sample(rep(seq_len(v), length.out = n))
}

cv_compare_models <- function(model_data, formula_0, formula_1, repeats, v, seed) {
  if (nrow(model_data) < v * 3L) {
    return(tibble(
      cv_rmse_model0 = NA_real_, cv_rmse_model1 = NA_real_,
      cv_delta_rmse = NA_real_, cv_r2_model0 = NA_real_,
      cv_r2_model1 = NA_real_, cv_delta_r2 = NA_real_
    ))
  }

  # Build the design matrices once from the full complete-case dataset. This
  # preserves identical factor coding when a small training fold happens to
  # contain no observations from a rare factor level.
  x0 <- model.matrix(formula_0, data = model_data)
  x1 <- model.matrix(formula_1, data = model_data)
  y <- model_data$outcome

  fit_predict_matrix <- function(x, train_index, test_index) {
    fit <- lm.fit(x = x[train_index, , drop = FALSE], y = y[train_index])
    coefficients <- fit$coefficients
    # A coefficient can be non-estimable within a training fold when a factor
    # level is absent. Its contribution is set to zero for that fold rather
    # than changing the design matrix or stopping the entire analysis.
    coefficients[is.na(coefficients)] <- 0
    as.numeric(x[test_index, , drop = FALSE] %*% coefficients)
  }

  repeat_metrics <- map_dfr(seq_len(repeats), function(repeat_id) {
    folds <- make_balanced_folds(
      nrow(model_data), v,
      seed = seed + repeat_id
    )

    predictions <- map_dfr(seq_len(v), function(fold) {
      train_index <- which(folds != fold)
      test_index <- which(folds == fold)

      tibble(
        observed = y[test_index],
        predicted0 = fit_predict_matrix(x0, train_index, test_index),
        predicted1 = fit_predict_matrix(x1, train_index, test_index)
      )
    })

    sst <- sum((predictions$observed - mean(predictions$observed))^2)

    tibble(
      repeat_id = repeat_id,
      rmse0 = sqrt(mean((predictions$observed - predictions$predicted0)^2)),
      rmse1 = sqrt(mean((predictions$observed - predictions$predicted1)^2)),
      r2_0 = 1 - sum((predictions$observed - predictions$predicted0)^2) / sst,
      r2_1 = 1 - sum((predictions$observed - predictions$predicted1)^2) / sst
    )
  })

  summarise(
    repeat_metrics,
    cv_rmse_model0 = mean(rmse0),
    cv_rmse_model1 = mean(rmse1),
    cv_delta_rmse = mean(rmse1 - rmse0),
    cv_r2_model0 = mean(r2_0),
    cv_r2_model1 = mean(r2_1),
    cv_delta_r2 = mean(r2_1 - r2_0)
  )
}

binary_auc <- function(observed, predicted) {
  observed <- as.integer(observed)
  n_case <- sum(observed == 1L)
  n_control <- sum(observed == 0L)
  if (n_case == 0L || n_control == 0L) return(NA_real_)
  ranks <- rank(predicted, ties.method = "average")
  (sum(ranks[observed == 1L]) - n_case * (n_case + 1) / 2) /
    (n_case * n_control)
}

make_stratified_folds <- function(outcome, v, seed) {
  set.seed(seed)
  folds <- integer(length(outcome))
  for (outcome_value in sort(unique(outcome))) {
    indices <- which(outcome == outcome_value)
    folds[indices] <- sample(rep(seq_len(v), length.out = length(indices)))
  }
  folds
}

cv_compare_logistic_models <- function(model_data, formula_0, formula_1,
                                       repeats, v, seed) {
  x0 <- model.matrix(formula_0, data = model_data)
  x1 <- model.matrix(formula_1, data = model_data)
  y <- as.integer(model_data$outcome)

  fit_predict_matrix <- function(x, train_index, test_index) {
    # Sparse factor combinations can produce extreme probabilities within an
    # individual training fold. Predictions are bounded below; full-sample
    # models are separately checked for convergence and unstable PRS estimates.
    fit <- suppressWarnings(
      glm.fit(
        x = x[train_index, , drop = FALSE],
        y = y[train_index],
        family = binomial()
      )
    )
    coefficients <- fit$coefficients
    coefficients[is.na(coefficients)] <- 0
    linear_predictor <- as.numeric(
      x[test_index, , drop = FALSE] %*% coefficients
    )
    pmin(pmax(plogis(linear_predictor), 1e-8), 1 - 1e-8)
  }

  repeat_metrics <- map_dfr(seq_len(repeats), function(repeat_id) {
    folds <- make_stratified_folds(
      y, v,
      seed = seed + repeat_id
    )

    predictions <- map_dfr(seq_len(v), function(fold) {
      train_index <- which(folds != fold)
      test_index <- which(folds == fold)
      tibble(
        observed = y[test_index],
        predicted0 = fit_predict_matrix(x0, train_index, test_index),
        predicted1 = fit_predict_matrix(x1, train_index, test_index)
      )
    })

    log_loss <- function(observed, predicted) {
      -mean(observed * log(predicted) + (1 - observed) * log(1 - predicted))
    }

    tibble(
      repeat_id = repeat_id,
      logloss0 = log_loss(predictions$observed, predictions$predicted0),
      logloss1 = log_loss(predictions$observed, predictions$predicted1),
      auc0 = binary_auc(predictions$observed, predictions$predicted0),
      auc1 = binary_auc(predictions$observed, predictions$predicted1)
    )
  })

  summarise(
    repeat_metrics,
    cv_logloss_model0 = mean(logloss0),
    cv_logloss_model1 = mean(logloss1),
    cv_delta_logloss = mean(logloss1 - logloss0),
    cv_auc_model0 = mean(auc0),
    cv_auc_model1 = mean(auc1),
    cv_delta_auc = mean(auc1 - auc0)
  )
}

###############################################################
## Read and prepare phenotype/covariate metadata
###############################################################

genetic_metadata <- safe_read_tsv(genetic_metadata_file) %>%
  transmute(
    participant_id = canonical_id(sample.id),
    age = as.numeric(Age),
    sex = factor(Sex),
    case_control = factor(
      if_else(as.integer(Combined_case_control) == 1L, "case", "control"),
      levels = c("control", "case")
    ),
    ptsd_case_control = factor(
      if_else(as.integer(PTSD) == 1L, "case", "control"),
      levels = c("control", "case")
    ),
    mdd_case_control = factor(
      if_else(as.integer(Depression) == 1L, "case", "control"),
      levels = c("control", "case")
    ),
    anxiety_case_control = factor(
      if_else(
        as.integer(Anxiety_State) == 1L & as.integer(Anxiety_Trait) == 1L,
        "case", "control"
      ),
      levels = c("control", "case")
    ),
    combined_score = as.numeric(Combined_score),
    pcl_total_score = as.numeric(PCL),
    cesd_total_score = as.numeric(CESD),
    state_total_score = as.numeric(STAI_State),
    trait_total_score = as.numeric(STAI_Trait),
    PC1 = as.numeric(PC1),
    PC2 = as.numeric(PC2)
  )

microbiome_metadata <- safe_read_tsv(microbiome_metadata_file)
names(microbiome_metadata)[1] <- "sample_id"

microbiome_metadata <- microbiome_metadata %>%
  transmute(
    participant_id = canonical_id(sample_id),
    batch = factor(batch)
  )

metadata <- genetic_metadata %>%
  left_join(microbiome_metadata, by = "participant_id") %>%
  mutate(
    anxiety_combined_score = state_total_score + trait_total_score,
    combined_score_z = z_score(combined_score),
    pcl_total_score_z = z_score(pcl_total_score),
    cesd_total_score_z = z_score(cesd_total_score),
    anxiety_score_z = z_score(anxiety_combined_score)
  )

if (anyDuplicated(metadata$participant_id)) stop("Duplicated participant IDs in metadata.")

###############################################################
## Read, standardise, and combine the six selected PRSs
###############################################################

read_prs <- function(prs_row) {
  prs_path <- prs_row$path[[1]]
  if (!file.exists(prs_path)) stop("File not found: ", prs_path, call. = FALSE)
  raw <- readr::read_table(
    prs_path,
    show_col_types = FALSE,
    na = c("", "NA", "NaN")
  )
  required <- c("IID", "PRS")
  missing <- setdiff(required, names(raw))
  if (length(missing) > 0) stop("Missing columns in ", prs_row$path[[1]], ": ", paste(missing, collapse = ", "))

  score_name <- prs_row$prs_name[[1]]
  raw %>%
    transmute(
      participant_id = canonical_id(IID),
      score = as.numeric(PRS)
    ) %>%
    distinct(participant_id, .keep_all = TRUE) %>%
    mutate(score = z_score(score)) %>%
    rename(!!score_name := score)
}

prs_tables <- map(
  split(prs_manifest, seq_len(nrow(prs_manifest))),
  read_prs
)

prs_data <- reduce(prs_tables, full_join, by = "participant_id") %>%
  mutate(
    PRS_transdiagnostic_binary = z_score(
      rowMeans(
        pick(PRS_ANX_binary, PRS_MDD_binary, PRS_PTSD_binary),
        na.rm = FALSE
      )
    ),
    PRS_transdiagnostic_cont = z_score(
      rowMeans(
        pick(PRS_ANX_cont, PRS_MDD_cont, PRS_PTSD_cont),
        na.rm = FALSE
      )
    )
  )

metadata <- metadata %>% left_join(prs_data, by = "participant_id")

###############################################################
## Identify nominal abundance/prevalence taxa and prepare outcomes
###############################################################

read_scenario_taxa <- function(scenario_row, taxonomic_level, maaslin_component) {
  scenario <- scenario_row$scenario[[1]]
  analysis_type <- scenario_row$analysis_type[[1]]
  predictor <- scenario_row$predictor[[1]]
  component_value <- maaslin_component

  result_file <- file.path(
    maaslin_root, taxonomic_level, scenario,
    analysis_type, "all_results.tsv"
  )
  feature_file <- file.path(
    maaslin_root, taxonomic_level, scenario,
    analysis_type, "features", "data_transformed.tsv"
  )

  results <- safe_read_tsv(result_file) %>%
    filter(
      metadata == predictor,
      model == maaslin_component,
      is.finite(pval_individual),
      pval_individual < nominal_threshold
    ) %>%
    arrange(pval_individual, feature)

  if (nrow(results) == 0) return(tibble())

  features <- safe_read_tsv(feature_file)
  names(features)[1] <- "participant_id"
  features <- features %>%
    mutate(participant_id = canonical_id(participant_id))

  missing_features <- setdiff(results$feature, names(features))
  if (length(missing_features) > 0) {
    stop("Selected feature(s) absent from ", feature_file, ": ", paste(missing_features, collapse = ", "))
  }

  results %>%
    transmute(
      tier = scenario_row$tier[[1]],
      scenario = scenario,
      scenario_label = scenario_row$scenario_label[[1]],
      analysis_type = analysis_type,
      predictor = predictor,
      phenotype_column = scenario_row$phenotype_column[[1]],
      prs_name = scenario_row$prs_name[[1]],
      taxonomic_level = taxonomic_level,
      maaslin_component = component_value,
      feature,
      maaslin_coef = coef,
      maaslin_p = pval_individual,
      maaslin_q = qval_individual,
      transformed_file = feature_file,
      outcome_values = map(feature, function(feature_name) {
        feature_values <- features %>%
          select(participant_id, transformed_value = all_of(feature_name))

        if (component_value == "abundance") {
          feature_values %>%
            transmute(participant_id, outcome = transformed_value)
        } else {
          feature_values %>%
            transmute(
              participant_id,
              outcome = as.integer(!is.na(transformed_value))
            )
        }
      })
    )
}

selected_taxa <- map_dfr(
  split(scenario_manifest, seq_len(nrow(scenario_manifest))),
  function(scenario_row) {
    bind_rows(
      read_scenario_taxa(scenario_row, "genus", "abundance"),
      read_scenario_taxa(scenario_row, "species", "abundance"),
      read_scenario_taxa(scenario_row, "genus", "prevalence"),
      read_scenario_taxa(scenario_row, "species", "prevalence")
    )
  }
) %>%
  mutate(selection_id = row_number())

if (nrow(selected_taxa) == 0) stop("No nominal abundance or prevalence taxa were identified.")

write_csv(
  selected_taxa %>% select(-outcome_values),
  file.path(output_root, "tables", "selected_nominal_taxa.csv")
)

###############################################################
## Fit Model 0 and Model 1 for every selected taxon
###############################################################

fit_one_taxon <- function(selection_row) {
  phenotype <- selection_row$phenotype_column[[1]]
  prs <- selection_row$prs_name[[1]]
  component <- selection_row$maaslin_component[[1]]
  analysis_type <- selection_row$analysis_type[[1]]
  outcome_values <- selection_row$outcome_values[[1]]

  model_data <- metadata %>%
    select(
      participant_id, age, sex, PC1, PC2, batch,
      all_of(phenotype), all_of(prs)
    ) %>%
    left_join(outcome_values, by = "participant_id") %>%
    rename(phenotype = all_of(phenotype), prs_z = all_of(prs)) %>%
    filter(complete.cases(.)) %>%
    droplevels()

  n_controls <- if (is.factor(model_data$phenotype)) {
    sum(model_data$phenotype == "control")
  } else NA_integer_
  n_cases <- if (is.factor(model_data$phenotype)) {
    sum(model_data$phenotype == "case")
  } else NA_integer_
  n_present <- if (component == "prevalence") sum(model_data$outcome == 1L) else NA_integer_
  n_absent <- if (component == "prevalence") sum(model_data$outcome == 0L) else NA_integer_

  # data_transformed.tsv uses NA for absence. Complete-case filtering therefore
  # models abundance among samples in which the selected taxon was detected.
  if (component == "abundance" && nrow(model_data) < minimum_nonzero_n) {
    return(tibble(
      n = nrow(model_data),
      n_controls = n_controls,
      n_cases = n_cases,
      n_present = n_present,
      n_absent = n_absent,
      error = paste0(
        "Fewer than ", minimum_nonzero_n,
        " complete non-zero observations"
      )
    ))
  }

  if (
    component == "abundance" &&
    is.factor(model_data$phenotype) &&
      min(n_controls, n_cases) < minimum_binary_group_n
  ) {
    return(tibble(
      n = nrow(model_data),
      n_controls = n_controls,
      n_cases = n_cases,
      n_present = n_present,
      n_absent = n_absent,
      error = paste0(
        "Fewer than ", minimum_binary_group_n,
        " observations in one binary phenotype group"
      )
    ))
  }

  if (component == "prevalence" && min(n_present, n_absent) < minimum_prevalence_outcome_n) {
    return(tibble(
      n = nrow(model_data),
      n_controls = n_controls,
      n_cases = n_cases,
      n_present = n_present,
      n_absent = n_absent,
      error = paste0(
        "Fewer than ", minimum_prevalence_outcome_n,
        " observations in one prevalence outcome group"
      )
    ))
  }

  formula_0 <- outcome ~ phenotype + age + sex + PC1 + PC2 + batch
  formula_1 <- outcome ~ phenotype + prs_z + age + sex + PC1 + PC2 + batch
  formula_2 <- outcome ~ phenotype * prs_z + age + sex + PC1 + PC2 + batch

  if (component == "abundance") {
    fit0 <- lm(formula_0, data = model_data)
    fit1 <- lm(formula_1, data = model_data)
    prs_result <- robust_term(fit1, "prs_z") %>%
      mutate(odds_ratio = NA_real_, odds_ratio_low = NA_real_, odds_ratio_high = NA_real_)
    comparison <- anova(fit0, fit1)
    nested_p <- comparison$`Pr(>F)`[2]
    cv <- cv_compare_models(
      model_data, formula_0, formula_1,
      repeats = cv_repeats, v = cv_folds,
      seed = cv_seed + selection_row$selection_id[[1]] * 100L
    )
    model_fit <- tibble(
      adjusted_r2_model0 = summary(fit0)$adj.r.squared,
      adjusted_r2_model1 = summary(fit1)$adj.r.squared,
      delta_adjusted_r2 = summary(fit1)$adj.r.squared - summary(fit0)$adj.r.squared,
      pseudo_r2_model0 = NA_real_, pseudo_r2_model1 = NA_real_,
      delta_pseudo_r2 = NA_real_
    )
  } else {
    fit0 <- glm(formula_0, data = model_data, family = binomial())
    fit1 <- glm(formula_1, data = model_data, family = binomial())

    if (!fit0$converged || !fit1$converged || any(!is.finite(coef(fit1)))) {
      return(tibble(
        n = nrow(model_data), n_controls = n_controls, n_cases = n_cases,
        n_present = n_present, n_absent = n_absent,
        error = "Prevalence logistic model did not converge"
      ))
    }

    prs_result <- robust_term(fit1, "prs_z") %>%
      mutate(
        odds_ratio = exp(estimate),
        odds_ratio_low = exp(confidence_low),
        odds_ratio_high = exp(confidence_high)
      )

    if (abs(prs_result$estimate) > 10 || prs_result$robust_se > 10) {
      return(tibble(
        n = nrow(model_data), n_controls = n_controls, n_cases = n_cases,
        n_present = n_present, n_absent = n_absent,
        error = "Unstable prevalence estimate consistent with separation"
      ))
    }

    comparison <- anova(fit0, fit1, test = "LRT")
    nested_p <- comparison$`Pr(>Chi)`[2]
    intercept_fit <- glm(outcome ~ 1, data = model_data, family = binomial())
    pseudo0 <- 1 - as.numeric(logLik(fit0) / logLik(intercept_fit))
    pseudo1 <- 1 - as.numeric(logLik(fit1) / logLik(intercept_fit))
    cv <- cv_compare_logistic_models(
      model_data, formula_0, formula_1,
      repeats = cv_repeats, v = cv_folds,
      seed = cv_seed + selection_row$selection_id[[1]] * 100L
    )
    model_fit <- tibble(
      adjusted_r2_model0 = NA_real_, adjusted_r2_model1 = NA_real_,
      delta_adjusted_r2 = NA_real_,
      pseudo_r2_model0 = pseudo0, pseudo_r2_model1 = pseudo1,
      delta_pseudo_r2 = pseudo1 - pseudo0
    )
  }

  interaction_output <- tibble(
    aic_model2 = NA_real_, delta_aic_model2_minus_model1 = NA_real_,
    adjusted_r2_model2 = NA_real_, delta_adjusted_r2_model2_minus_model1 = NA_real_,
    pseudo_r2_model2 = NA_real_, delta_pseudo_r2_model2_minus_model1 = NA_real_,
    interaction_nested_p = NA_real_, interaction_term = NA_character_,
    interaction_estimate = NA_real_, interaction_robust_se = NA_real_,
    interaction_confidence_low = NA_real_, interaction_confidence_high = NA_real_,
    interaction_robust_p = NA_real_, interaction_odds_ratio_ratio = NA_real_,
    interaction_or_ratio_low = NA_real_, interaction_or_ratio_high = NA_real_,
    cv_rmse_model2 = NA_real_, cv_delta_rmse_model2_minus_model1 = NA_real_,
    cv_r2_model2 = NA_real_, cv_delta_r2_model2_minus_model1 = NA_real_,
    cv_logloss_model2 = NA_real_, cv_delta_logloss_model2_minus_model1 = NA_real_,
    cv_auc_model2 = NA_real_, cv_delta_auc_model2_minus_model1 = NA_real_,
    interaction_error = NA_character_
  )

  if (analysis_type == "binary") {
    interaction_fit <- tryCatch(
      {
        if (component == "abundance") {
          lm(formula_2, data = model_data)
        } else {
          glm(formula_2, data = model_data, family = binomial())
        }
      },
      error = function(e) e
    )

    if (inherits(interaction_fit, "error")) {
      interaction_output$interaction_error <- conditionMessage(interaction_fit)
    } else if (
      component == "prevalence" &&
        (!interaction_fit$converged || any(!is.finite(coef(interaction_fit))))
    ) {
      interaction_output$interaction_error <- "Interaction prevalence model did not converge"
    } else {
      candidate_terms <- names(coef(interaction_fit))[
        str_detect(names(coef(interaction_fit)), fixed(":")) &
          str_detect(names(coef(interaction_fit)), fixed("phenotype")) &
          str_detect(names(coef(interaction_fit)), fixed("prs_z"))
      ]

      if (length(candidate_terms) != 1L) {
        interaction_output$interaction_error <- paste0(
          "Expected one phenotype-by-PRS interaction term; found ",
          length(candidate_terms)
        )
      } else {
        interaction_term <- candidate_terms[[1]]
        interaction_result <- tryCatch(
          robust_term(interaction_fit, interaction_term),
          error = function(e) e
        )

        if (inherits(interaction_result, "error")) {
          interaction_output$interaction_error <- conditionMessage(interaction_result)
        } else if (
          component == "prevalence" &&
            (abs(interaction_result$estimate) > 10 || interaction_result$robust_se > 10)
        ) {
          interaction_output$interaction_error <-
            "Unstable interaction estimate consistent with separation"
        } else {
          comparison_12 <- if (component == "abundance") {
            anova(fit1, interaction_fit)
          } else {
            anova(fit1, interaction_fit, test = "LRT")
          }

          interaction_nested_p <- if (component == "abundance") {
            comparison_12$`Pr(>F)`[2]
          } else {
            comparison_12$`Pr(>Chi)`[2]
          }

          if (component == "abundance") {
            cv_12 <- cv_compare_models(
              model_data, formula_1, formula_2,
              repeats = cv_repeats, v = cv_folds,
              seed = cv_seed + selection_row$selection_id[[1]] * 100L
            )
            interaction_output <- interaction_output %>%
              mutate(
                aic_model2 = AIC(interaction_fit),
                delta_aic_model2_minus_model1 = AIC(interaction_fit) - AIC(fit1),
                adjusted_r2_model2 = summary(interaction_fit)$adj.r.squared,
                delta_adjusted_r2_model2_minus_model1 =
                  summary(interaction_fit)$adj.r.squared - summary(fit1)$adj.r.squared,
                interaction_nested_p = .env$interaction_nested_p,
                interaction_term = .env$interaction_term,
                interaction_estimate = interaction_result$estimate,
                interaction_robust_se = interaction_result$robust_se,
                interaction_confidence_low = interaction_result$confidence_low,
                interaction_confidence_high = interaction_result$confidence_high,
                interaction_robust_p = interaction_result$robust_p,
                cv_rmse_model2 = cv_12$cv_rmse_model1,
                cv_delta_rmse_model2_minus_model1 = cv_12$cv_delta_rmse,
                cv_r2_model2 = cv_12$cv_r2_model1,
                cv_delta_r2_model2_minus_model1 = cv_12$cv_delta_r2
              )
          } else {
            cv_12 <- cv_compare_logistic_models(
              model_data, formula_1, formula_2,
              repeats = cv_repeats, v = cv_folds,
              seed = cv_seed + selection_row$selection_id[[1]] * 100L
            )
            interaction_output <- interaction_output %>%
              mutate(
                aic_model2 = AIC(interaction_fit),
                delta_aic_model2_minus_model1 = AIC(interaction_fit) - AIC(fit1),
                pseudo_r2_model2 = 1 - as.numeric(logLik(interaction_fit) / logLik(intercept_fit)),
                delta_pseudo_r2_model2_minus_model1 = pseudo_r2_model2 - .env$pseudo1,
                interaction_nested_p = .env$interaction_nested_p,
                interaction_term = .env$interaction_term,
                interaction_estimate = interaction_result$estimate,
                interaction_robust_se = interaction_result$robust_se,
                interaction_confidence_low = interaction_result$confidence_low,
                interaction_confidence_high = interaction_result$confidence_high,
                interaction_robust_p = interaction_result$robust_p,
                interaction_odds_ratio_ratio = exp(interaction_result$estimate),
                interaction_or_ratio_low = exp(interaction_result$confidence_low),
                interaction_or_ratio_high = exp(interaction_result$confidence_high),
                cv_logloss_model2 = cv_12$cv_logloss_model1,
                cv_delta_logloss_model2_minus_model1 = cv_12$cv_delta_logloss,
                cv_auc_model2 = cv_12$cv_auc_model1,
                cv_delta_auc_model2_minus_model1 = cv_12$cv_delta_auc
              )
          }
        }
      }
    }
  }

  bind_cols(
    tibble(
      n = nrow(model_data), n_controls = n_controls, n_cases = n_cases,
      n_present = n_present, n_absent = n_absent,
      aic_model0 = AIC(fit0), aic_model1 = AIC(fit1),
      delta_aic_model1_minus_model0 = AIC(fit1) - AIC(fit0),
      nested_model_p = nested_p, error = NA_character_
    ),
    model_fit, prs_result, cv, interaction_output
  )
}

model_results <- map_dfr(
  split(selected_taxa, seq_len(nrow(selected_taxa))),
  function(selection_row) {
    bind_cols(
      selection_row %>% select(-outcome_values),
      fit_one_taxon(selection_row)
    )
  }
) %>%
  group_by(tier, maaslin_component) %>%
  mutate(prs_q_tier = p.adjust(robust_p, method = "BH")) %>%
  ungroup() %>%
  group_by(tier, maaslin_component, scenario, analysis_type, taxonomic_level) %>%
  mutate(prs_q_scenario_level = p.adjust(robust_p, method = "BH")) %>%
  ungroup() %>%
  group_by(tier, maaslin_component) %>%
  mutate(interaction_q_tier = p.adjust(interaction_robust_p, method = "BH")) %>%
  ungroup() %>%
  group_by(tier, maaslin_component, scenario, taxonomic_level) %>%
  mutate(
    interaction_q_scenario_level = p.adjust(interaction_robust_p, method = "BH")
  ) %>%
  ungroup()

write_csv(
  model_results,
  file.path(output_root, "tables", "all_incremental_prs_model_results.csv")
)

write_csv(
  filter(model_results, tier == "primary"),
  file.path(output_root, "tables", "primary_incremental_prs_model_results.csv")
)

write_csv(
  filter(model_results, tier == "secondary"),
  file.path(output_root, "tables", "secondary_incremental_prs_model_results.csv")
)

write_csv(
  model_results %>%
    filter(!is.na(error)) %>%
    select(
      tier, scenario_label, analysis_type, maaslin_component, taxonomic_level,
      feature, n, n_controls, n_cases, n_present, n_absent, error
    ),
  file.path(output_root, "tables", "taxa_excluded_from_modelling.csv")
)

sample_audit <- tibble(
  dataset = c(
    "PRS metadata",
    "Old microbiome metadata",
    "Current final MaAsLin3 feature table",
    "Shared PRS-microbiome participants"
  ),
  n = c(
    nrow(genetic_metadata),
    nrow(microbiome_metadata),
    nrow(safe_read_tsv(file.path(
      maaslin_root, "genus", "case_control_all", "binary",
      "features", "data_transformed.tsv"
    ))),
    length(intersect(
      metadata$participant_id,
      canonical_id(safe_read_tsv(file.path(
        maaslin_root, "genus", "case_control_all", "binary",
        "features", "data_transformed.tsv"
      ))[[1]])
    ))
  )
)

write_csv(
  sample_audit,
  file.path(output_root, "tables", "sample_audit.csv")
)

###############################################################
## Identify identical genus/species abundance profiles
###############################################################

profile_data <- selected_taxa %>%
  filter(maaslin_component == "abundance") %>%
  transmute(
    tier, scenario, analysis_type, taxonomic_level, feature,
    outcome_values
  )

duplicate_profiles <- profile_data %>%
  inner_join(
    profile_data,
    by = c("tier", "scenario", "analysis_type"),
    suffix = c("_1", "_2"),
    relationship = "many-to-many"
  ) %>%
  filter(
    taxonomic_level_1 == "genus",
    taxonomic_level_2 == "species"
  ) %>%
  mutate(
    comparison = map2(outcome_values_1, outcome_values_2, function(x, y) {
      joined <- inner_join(x, y, by = "participant_id", suffix = c("_1", "_2"))
      complete <- complete.cases(joined$outcome_1, joined$outcome_2)
      exact <- identical(joined$outcome_1, joined$outcome_2)
      correlation <- if (sum(complete) >= 3L) {
        cor(joined$outcome_1[complete], joined$outcome_2[complete])
      } else NA_real_
      tibble(exact_profile = exact, correlation = correlation)
    })
  ) %>%
  unnest(comparison) %>%
  filter(exact_profile | (!is.na(correlation) & correlation > 0.999999)) %>%
  select(
    tier, scenario, analysis_type,
    genus_feature = feature_1,
    species_feature = feature_2,
    exact_profile, correlation
  )

write_csv(
  duplicate_profiles,
  file.path(output_root, "tables", "identical_genus_species_profiles.csv")
)

###############################################################
## End of analysis-only workflow
###############################################################
