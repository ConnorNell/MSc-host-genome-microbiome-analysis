###############################################################
## MaAsLin3 abundance and prevalence scenario analysis
## Genus and species levels
###############################################################

## Interactive RStudio use:
## source("/path/to/abundance_scenarios_maaslin3.R")
##
## Terminal use:
## Rscript abundance_scenarios_maaslin3.R "/path/to/Alpha diversity 2500"
##
## Optional dry run (prepares and validates data without fitting models):
## Rscript abundance_scenarios_maaslin3.R "/path/to/Alpha diversity 2500" \
##   "/path/to/test-output" "dry-run"

packages <- c("tidyverse", "maaslin3")

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package '", pkg, "' is required. Install it before running this script."
    )
  }
  library(pkg, character.only = TRUE)
}

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[[1]] else getwd()

output_root <- if (length(args) >= 2) {
  args[[2]]
} else {
  file.path(base_dir, "export", "maaslin3_scenarios_updated_score")
}

run_mode <- if (length(args) >= 3) args[[3]] else "run"

model_limit <- if (length(args) >= 4) {
  as.integer(args[[4]])
} else {
  Inf
}

if (!run_mode %in% c("run", "dry-run")) {
  stop("Run mode must be either 'run' or 'dry-run'.")
}

if (is.na(model_limit) || model_limit < 1) {
  stop("Optional model limit must be a positive integer.")
}

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

input_paths <- list(
  species = file.path(
    base_dir,
    "export",
    "exported_species",
    "feature_table_species_l7.tsv"
  ),
  genus = file.path(
    base_dir,
    "export",
    "exported_genus",
    "feature_table_genus_l6.tsv"
  ),
  metadata = file.path(base_dir, "merged_metadata_final_updated.tsv"),
  phenotypes = file.path(base_dir, "metadata_second_degree_phenotypes.tsv")
)

missing_files <- names(input_paths)[!file.exists(unlist(input_paths))]

if (length(missing_files) > 0) {
  stop(
    "The following input files were not found:\n",
    paste(
      paste0(missing_files, ": ", unlist(input_paths[missing_files])),
      collapse = "\n"
    )
  )
}

###############################################################
## Taxonomic naming and aggregation
###############################################################

rank_names <- c(
  d = "domain",
  p = "phylum",
  c = "class",
  o = "order",
  f = "family",
  g = "genus",
  s = "species"
)

parse_taxonomy <- function(taxonomy_string) {
  ranks <- trimws(strsplit(taxonomy_string, ";", fixed = TRUE)[[1]])
  prefixes <- substr(ranks, 1, 1)
  values <- sub("^[a-z]__", "", ranks)
  values[values %in% c("", "_", "__", "NA", "Unassigned")] <- NA_character_

  parsed <- setNames(rep(NA_character_, length(rank_names)), names(rank_names))

  for (rank in names(rank_names)) {
    matches <- values[prefixes == rank & !is.na(values)]
    if (length(matches) > 0) parsed[[rank]] <- matches[[1]]
  }

  parsed
}

deepest_available_rank <- function(parsed, permitted_ranks) {
  for (rank in permitted_ranks) {
    if (!is.na(parsed[[rank]]) && nzchar(parsed[[rank]])) {
      return(rank)
    }
  }
  NA_character_
}

make_taxon_label <- function(taxonomy_string, target_level, feature_number) {
  parsed <- parse_taxonomy(taxonomy_string)

  if (target_level == "species") {
    if (!is.na(parsed[["s"]]) && !is.na(parsed[["g"]])) {
      species_value <- parsed[["s"]]
      genus_prefix <- paste0(parsed[["g"]], " ")

      if (startsWith(species_value, genus_prefix)) {
        species_value <- substring(species_value, nchar(genus_prefix) + 1)
      }

      return(list(
        label = paste(parsed[["g"]], species_value),
        assigned_rank = "species",
        fallback = FALSE
      ))
    }

    fallback_rank <- deepest_available_rank(
      parsed,
      c("s", "g", "f", "o", "c", "p", "d")
    )
  } else {
    if (!is.na(parsed[["g"]])) {
      return(list(
        label = parsed[["g"]],
        assigned_rank = "genus",
        fallback = FALSE
      ))
    }

    fallback_rank <- deepest_available_rank(
      parsed,
      c("f", "o", "c", "p", "d")
    )
  }

  if (is.na(fallback_rank)) {
    return(list(
      label = paste0("unclassified__feature_", feature_number),
      assigned_rank = "unclassified",
      fallback = TRUE
    ))
  }

  list(
    label = paste0(fallback_rank, "__", parsed[[fallback_rank]]),
    assigned_rank = unname(rank_names[[fallback_rank]]),
    fallback = TRUE
  )
}

prepare_feature_table <- function(path, target_level) {
  raw_table <- read.delim(
    path,
    skip = 1,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    comment.char = "",
    stringsAsFactors = FALSE
  )

  taxonomy <- raw_table[[1]]
  counts <- raw_table[, -1, drop = FALSE]

  non_numeric <- names(counts)[
    !vapply(counts, is.numeric, logical(1))
  ]

  if (length(non_numeric) > 0) {
    stop(
      "Non-numeric sample columns in the ", target_level, " table: ",
      paste(non_numeric, collapse = ", ")
    )
  }

  label_info <- map2(
    taxonomy,
    seq_along(taxonomy),
    ~ make_taxon_label(.x, target_level, .y)
  )

  taxonomy_map <- tibble(
    original_taxonomy = taxonomy,
    analysis_label = map_chr(label_info, "label"),
    target_level = target_level,
    assigned_rank = map_chr(label_info, "assigned_rank"),
    fallback_used = map_lgl(label_info, "fallback")
  )

  feature_by_sample <- as.matrix(counts)
  rownames(feature_by_sample) <- taxonomy_map$analysis_label

  ## Aggregate rows only after the final rank-aware labels are assigned.
  aggregated_by_taxon <- rowsum(
    feature_by_sample,
    group = rownames(feature_by_sample),
    reorder = FALSE
  )

  sample_by_taxon <- as.data.frame(
    t(aggregated_by_taxon),
    check.names = FALSE
  )

  qc <- tibble(
    target_level = target_level,
    original_taxonomic_rows = nrow(raw_table),
    final_taxa = ncol(sample_by_taxon),
    duplicate_labels_aggregated =
      nrow(raw_table) - n_distinct(taxonomy_map$analysis_label),
    fallback_labels = sum(taxonomy_map$fallback_used),
    unclassified_labels = sum(
      taxonomy_map$assigned_rank == "unclassified"
    ),
    samples = nrow(sample_by_taxon)
  )

  list(
    table = sample_by_taxon,
    taxonomy_map = taxonomy_map,
    qc = qc
  )
}

species_prepared <- prepare_feature_table(input_paths$species, "species")
genus_prepared <- prepare_feature_table(input_paths$genus, "genus")

feature_tables <- list(
  species = species_prepared$table,
  genus = genus_prepared$table
)

taxonomy_maps <- list(
  species = species_prepared$taxonomy_map,
  genus = genus_prepared$taxonomy_map
)

feature_qc <- bind_rows(species_prepared$qc, genus_prepared$qc)

write_csv(
  taxonomy_maps$species,
  file.path(output_root, "species_taxonomy_label_map.csv")
)

write_csv(
  taxonomy_maps$genus,
  file.path(output_root, "genus_taxonomy_label_map.csv")
)

write_csv(
  feature_qc,
  file.path(output_root, "feature_table_quality_control.csv")
)

###############################################################
## Metadata and scenario classifications
###############################################################

metadata <- read.delim(
  input_paths$metadata,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  rownames_to_column("sample_id")

phenotypes <- read.delim(
  input_paths$phenotypes,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  rename(sample_id = sample.id)

required_metadata <- c(
  "sample_id", "case_control", "age", "batch", "combined_score",
  "pcl_total_score", "state_total_score", "trait_total_score",
  "cesd_total_score"
)

required_phenotypes <- c(
  "sample_id", "ptsd_probable", "depression_probable",
  "state_anxiety_probable", "trait_anxiety_probable"
)

missing_metadata <- setdiff(required_metadata, names(metadata))
missing_phenotypes <- setdiff(required_phenotypes, names(phenotypes))

if (length(missing_metadata) > 0) {
  stop("Missing main metadata columns: ", paste(missing_metadata, collapse = ", "))
}

if (length(missing_phenotypes) > 0) {
  stop(
    "Missing phenotype columns: ",
    paste(missing_phenotypes, collapse = ", ")
  )
}

if (anyDuplicated(metadata$sample_id)) {
  stop("Duplicate sample IDs were found in the main metadata.")
}

if (anyDuplicated(phenotypes$sample_id)) {
  stop("Duplicate sample IDs were found in the phenotype metadata.")
}

expected_combined_score <-
  metadata$pcl_total_score / 80 +
  (
    metadata$state_total_score / 80 +
      metadata$trait_total_score / 80
  ) / 2 +
  metadata$cesd_total_score / 60

score_difference <- abs(metadata$combined_score - expected_combined_score)

if (any(score_difference > 1e-10, na.rm = TRUE)) {
  stop(
    "The combined_score column does not match the corrected formula. ",
    "Run update_combined_score.R before this analysis."
  )
}

metadata <- metadata %>%
  left_join(
    phenotypes %>% select(all_of(required_phenotypes)),
    by = "sample_id"
  ) %>%
  mutate(
    case_control = factor(case_control, levels = c("control", "case")),
    batch = factor(as.character(batch), levels = c("2025", "2026")),
    ptsd_case_control = factor(
      if_else(ptsd_probable == 1, "case", "control", missing = NA_character_),
      levels = c("control", "case")
    ),
    mdd_case_control = factor(
      if_else(
        depression_probable == 1,
        "case",
        "control",
        missing = NA_character_
      ),
      levels = c("control", "case")
    ),
    anxiety_case_control = factor(
      if_else(
        state_anxiety_probable == 1 & trait_anxiety_probable == 1,
        "case",
        "control",
        missing = NA_character_
      ),
      levels = c("control", "case")
    ),
    anxiety_combined_score = state_total_score + trait_total_score
  ) %>%
  column_to_rownames("sample_id")

###############################################################
## Scenario and model manifest
###############################################################

scenario_definitions <- list(
  case_control_all = list(
    title = "Case-control - all samples",
    subset_batch = NA_character_,
    binary = "case_control",
    continuous = "combined_score",
    covariates = "age",
    random_effect = "batch"
  ),
  case_control_2025 = list(
    title = "Case-control - 2025 batch",
    subset_batch = "2025",
    binary = "case_control",
    continuous = "combined_score",
    covariates = "age",
    random_effect = NA_character_
  ),
  case_control_2026 = list(
    title = "Case-control - 2026 batch",
    subset_batch = "2026",
    binary = "case_control",
    continuous = "combined_score",
    covariates = "age",
    random_effect = NA_character_
  ),
  ptsd = list(
    title = "PTSD",
    subset_batch = NA_character_,
    binary = "ptsd_case_control",
    continuous = "pcl_total_score",
    covariates = "age",
    random_effect = "batch"
  ),
  mdd = list(
    title = "MDD",
    subset_batch = NA_character_,
    binary = "mdd_case_control",
    continuous = "cesd_total_score",
    covariates = "age",
    random_effect = "batch"
  ),
  anxiety = list(
    title = "Combined state and trait anxiety",
    subset_batch = NA_character_,
    binary = "anxiety_case_control",
    continuous = "anxiety_combined_score",
    covariates = "age",
    random_effect = "batch"
  )
)

make_formula_string <- function(predictor, covariates, random_effect) {
  terms <- c(predictor, covariates)

  if (!is.na(random_effect)) {
    terms <- c(terms, paste0("(1 | ", random_effect, ")"))
  }

  paste("~", paste(terms, collapse = " + "))
}

model_manifest <- imap_dfr(
  scenario_definitions,
  function(definition, scenario_id) {
    map_dfr(
      c("binary", "continuous"),
      function(analysis_type) {
        predictor <- definition[[analysis_type]]

        tibble(
          scenario = scenario_id,
          scenario_title = definition$title,
          analysis_type = analysis_type,
          predictor = predictor,
          subset_batch = definition$subset_batch,
          covariates = paste(definition$covariates, collapse = " + "),
          random_effect = definition$random_effect,
          formula = make_formula_string(
            predictor,
            definition$covariates,
            definition$random_effect
          )
        )
      }
    )
  }
) %>%
  crossing(taxonomic_level = c("species", "genus")) %>%
  select(taxonomic_level, everything())

prepare_model_inputs <- function(manifest_row) {
  level <- manifest_row$taxonomic_level[[1]]
  predictor <- manifest_row$predictor[[1]]
  subset_batch <- manifest_row$subset_batch[[1]]
  covariates <- strsplit(manifest_row$covariates[[1]], " \\+ ")[[1]]
  random_effect <- manifest_row$random_effect[[1]]

  model_metadata <- metadata

  if (!is.na(subset_batch)) {
    model_metadata <- model_metadata[
      as.character(model_metadata$batch) == subset_batch,
      ,
      drop = FALSE
    ]
  }

  required_variables <- c(predictor, covariates)
  if (!is.na(random_effect)) required_variables <- c(required_variables, random_effect)

  complete_rows <- complete.cases(model_metadata[, required_variables, drop = FALSE])
  model_metadata <- model_metadata[complete_rows, , drop = FALSE]

  common_ids <- intersect(rownames(model_metadata), rownames(feature_tables[[level]]))
  model_metadata <- model_metadata[common_ids, , drop = FALSE]
  model_features <- feature_tables[[level]][common_ids, , drop = FALSE]

  if (!identical(rownames(model_metadata), rownames(model_features))) {
    stop("Sample order mismatch for ", level, " ", manifest_row$scenario[[1]])
  }

  if (manifest_row$analysis_type[[1]] == "binary") {
    model_metadata[[predictor]] <- droplevels(model_metadata[[predictor]])

    if (nlevels(model_metadata[[predictor]]) != 2) {
      stop("Binary predictor '", predictor, "' does not have two levels.")
    }
  }

  if (!is.na(random_effect) && nlevels(droplevels(model_metadata[[random_effect]])) < 2) {
    stop("Random effect '", random_effect, "' has fewer than two levels.")
  }

  if (nrow(model_features) < 3) {
    stop("Fewer than three samples remain for a model.")
  }

  list(features = model_features, metadata = model_metadata)
}

manifest_with_counts <- pmap_dfr(
  model_manifest,
  function(...) {
    row <- tibble(...)
    inputs <- prepare_model_inputs(row)
    predictor <- row$predictor[[1]]

    group_counts <- if (row$analysis_type[[1]] == "binary") {
      counts <- table(inputs$metadata[[predictor]])
      paste(names(counts), as.integer(counts), sep = "=", collapse = "; ")
    } else {
      NA_character_
    }

    row %>%
      mutate(
        n_samples = nrow(inputs$metadata),
        n_taxa = ncol(inputs$features),
        binary_group_counts = group_counts
      )
  }
)

write_csv(
  manifest_with_counts,
  file.path(output_root, "maaslin3_model_manifest.csv")
)

cat("\nFeature-table quality control\n")
cat("--------------------------------\n")
print(feature_qc)
cat("\nModel manifest\n")
cat("--------------------------------\n")
print(
  manifest_with_counts %>%
    select(
      taxonomic_level,
      scenario,
      analysis_type,
      predictor,
      formula,
      n_samples,
      n_taxa,
      binary_group_counts
    ),
  n = Inf
)

if (run_mode == "dry-run") {
  cat("\nDry run complete. No MaAsLin3 models were fitted.\n")
  cat("Validation outputs saved to:\n", normalizePath(output_root), "\n")
  quit(save = "no", status = 0)
}

###############################################################
## Fit MaAsLin3 models
###############################################################

run_one_model <- function(manifest_row) {
  level <- manifest_row$taxonomic_level[[1]]
  scenario <- manifest_row$scenario[[1]]
  analysis_type <- manifest_row$analysis_type[[1]]
  formula_string <- manifest_row$formula[[1]]

  model_output <- file.path(
    output_root,
    level,
    scenario,
    analysis_type
  )

  completion_file <- file.path(model_output, "all_results.tsv")

  if (file.exists(completion_file)) {
    cat(
      "Skipping completed model:",
      level, scenario, analysis_type,
      "\n"
    )
    return(invisible(NULL))
  }

  if (dir.exists(model_output) && length(list.files(model_output)) > 0) {
    stop(
      "Incomplete non-empty output directory found: ", model_output,
      "\nMove or remove this directory before rerunning that model."
    )
  }

  dir.create(model_output, recursive = TRUE, showWarnings = FALSE)
  inputs <- prepare_model_inputs(manifest_row)

  cat("\nRunning:", level, scenario, analysis_type, "\n")
  cat("Formula:", formula_string, "\n")
  cat("Samples:", nrow(inputs$metadata), "Taxa:", ncol(inputs$features), "\n")

  maaslin3(
    input_data = inputs$features,
    input_metadata = inputs$metadata,
    output = model_output,
    formula = as.formula(formula_string),
    normalization = "TSS",
    transform = "LOG",
    correction = "BH",
    max_significance = 0.05,
    standardize = TRUE,
    plot_associations = FALSE,
    plot_summary_plot = TRUE,
    cores = 1
  )
}

walk(
  split(
    head(manifest_with_counts, model_limit),
    seq_len(min(nrow(manifest_with_counts), model_limit))
  ),
  run_one_model
)

###############################################################
## Consolidate results
###############################################################

collect_model_results <- function(manifest_row) {
  results_file <- file.path(
    output_root,
    manifest_row$taxonomic_level[[1]],
    manifest_row$scenario[[1]],
    manifest_row$analysis_type[[1]],
    "all_results.tsv"
  )

  if (!file.exists(results_file)) return(NULL)

  read_tsv(results_file, show_col_types = FALSE) %>%
    mutate(
      taxonomic_level = manifest_row$taxonomic_level[[1]],
      scenario = manifest_row$scenario[[1]],
      scenario_title = manifest_row$scenario_title[[1]],
      analysis_type = manifest_row$analysis_type[[1]],
      requested_predictor = manifest_row$predictor[[1]],
      model_formula = manifest_row$formula[[1]],
      n_samples = manifest_row$n_samples[[1]],
      .before = 1
    )
}

all_results <- map_dfr(
  split(manifest_with_counts, seq_len(nrow(manifest_with_counts))),
  collect_model_results
)

write_csv(
  all_results,
  file.path(output_root, "all_maaslin3_scenario_results.csv")
)

if ("qval" %in% names(all_results)) {
  write_csv(
    all_results %>% filter(qval < 0.05),
    file.path(output_root, "all_maaslin3_qvalue_below_0.05.csv")
  )
}

cat("\nAll MaAsLin3 scenario analyses completed.\n")
cat("Results saved to:\n", normalizePath(output_root), "\n")
