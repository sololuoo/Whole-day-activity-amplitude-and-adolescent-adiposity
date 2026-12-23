#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(splines)
  library(survey)
})

default_root <- "@HISTORY_STAGE@"
root <- normalizePath(Sys.getenv("NHANES_PROJECT_ROOT", unset = default_root), mustWork = TRUE)
stopifnot(file.exists(file.path(root,"results/stage6/F1_decision.json")))
source(file.path(root, "scripts", "17_candidate_association_diagnostics.R"))
stage7 <- file.path(root, "results", "stage7")
python <- "@PYTHON_EXECUTABLE@"
dir.create(stage7, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(NHANES_PROJECT_ROOT = root)
options(survey.lonely.psu = "adjust")

f1 <- fromJSON(file.path(root, "results", "stage6", "F1_decision.json"), simplifyVector = TRUE)
if (!identical(f1$decision, "GO_TO_ASSOCIATION")) stop("Task 7 refused because F1 is not GO_TO_ASSOCIATION")
registry <- fromJSON(
  file.path(root, "config", "feature_candidate_registry.json"),
  simplifyVector = FALSE
)
eligible_ids <- unlist(f1$eligible_candidate_ids, use.names = FALSE)
eligible <- Filter(
  function(candidate) candidate$candidate_id %in% eligible_ids,
  registry$candidates
)
eligible <- eligible[match(eligible_ids, vapply(eligible, `[[`, character(1), "candidate_id"))]
if (length(eligible) != 42L || any(vapply(eligible, is.null, logical(1)))) {
  stop("eligible candidate registry mapping failed")
}
if (!all(vapply(eligible, function(candidate) {
  as.integer(candidate$df) == length(unlist(candidate$components, use.names = FALSE))
}, logical(1)))) stop("registered candidate df/component mapping failed")

analysis_path <- file.path(stage7, "candidate_analysis_frame.csv.gz")
if (!file.exists(analysis_path)) stop("candidate analysis frame is missing")
frame <- as.data.table(read.csv(gzfile(analysis_path), check.names = FALSE))
if (nrow(frame) != 19151L || anyDuplicated(frame, by = c("cycle", "SEQN"))) {
  stop("candidate analysis frame key/row contract failed")
}

frame[, sex_f := relevel(
  factor(RIAGENDR, levels = 1:2, labels = c("Male", "Female")),
  ref = "Male"
)]
frame[, race_f := relevel(
  factor(
    RIDRETH3,
    levels = c(1, 2, 3, 4, 6, 7),
    labels = c(
      "Mexican American", "Other Hispanic", "Non-Hispanic White",
      "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial"
    )
  ),
  ref = "Non-Hispanic White"
)]
frame[, season_f := relevel(
  factor(RIDEXMON, levels = 1:2, labels = c("Nov-Apr", "May-Oct")),
  ref = "Nov-Apr"
)]
frame[, cycle_f := relevel(
  factor(cycle, levels = c("G", "H"), labels = c("2011-2012", "2013-2014")),
  ref = "2011-2012"
)]

age_term <- "ns(age_years_exam, knots=c(14.25,16.9166667), Boundary.knots=c(12,19.9166667))"
base_rhs <- paste(
  "quantity_z + intensity_gradient_z + M60_z +", age_term,
  "+ sex_f + race_f + INDFMPIR + season_f + cycle_f"
)
cycle_rhs <- paste(
  "quantity_z + intensity_gradient_z + M60_z +", age_term,
  "+ sex_f + race_f + INDFMPIR + season_f"
)

outcomes <- list(
  total_fat = list(field = "DXDTOPF", domain = "domain_total_fat_complete_case"),
  trunk_fat = list(field = "DXDTRPF", domain = "domain_trunk_fat_complete_case")
)

# The full combined MEC design is declared before any outcome/candidate domain restriction.
full_design <- svydesign(
  ids = ~SDMVPSU,
  strata = ~SDMVSTRA,
  weights = ~WTMEC4YR,
  nest = TRUE,
  data = frame
)
cycle_indices <- lapply(c("G", "H"), function(cycle_name) frame$cycle == cycle_name)
names(cycle_indices) <- c("G", "H")
# Each two-year cycle design is likewise declared before candidate-specific restriction.
cycle_designs <- lapply(c("G", "H"), function(cycle_name) {
  svydesign(
    ids = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = ~WTMEC2YR,
    nest = TRUE,
    data = frame[cycle_indices[[cycle_name]]]
  )
})
names(cycle_designs) <- c("G", "H")

safe_message <- function(value) {
  text <- gsub("[\r\n]+", " ", as.character(value))
  substr(text, 1L, 500L)
}

condition_index <- function(model) {
  matrix <- model.matrix(model)
  matrix <- matrix[, colnames(matrix) != "(Intercept)", drop = FALSE]
  if (ncol(matrix) < 2L) return(1)
  standard_deviation <- apply(matrix, 2L, sd)
  keep <- is.finite(standard_deviation) & standard_deviation > sqrt(.Machine$double.eps)
  matrix <- matrix[, keep, drop = FALSE]
  if (ncol(matrix) < 2L) return(1)
  matrix <- scale(matrix)
  values <- eigen(crossprod(matrix), symmetric = TRUE, only.values = TRUE)$values
  if (!length(values) || !is.finite(max(values)) || max(values) <= 0) return(NA_real_)
  values <- values[is.finite(values) & values > max(values) * 1e-12]
  if (!length(values)) return(NA_real_)
  sqrt(max(values) / min(values))
}

candidate_coefficient_correlation <- function(model, candidate_terms) {
  covariance <- try(vcov(model), silent = TRUE)
  if (inherits(covariance, "try-error")) {
    return(list(maximum = NA_real_, term = NA_character_, over_0_90 = NA))
  }
  present <- intersect(candidate_terms, rownames(covariance))
  other <- setdiff(rownames(covariance), c("(Intercept)", candidate_terms))
  if (!length(present)) {
    return(list(maximum = NA_real_, term = NA_character_, over_0_90 = NA))
  }
  if (!length(other)) {
    return(list(maximum = 0, term = NA_character_, over_0_90 = FALSE))
  }
  correlation <- suppressWarnings(cov2cor(covariance))
  values <- abs(correlation[present, other, drop = FALSE])
  if (!any(is.finite(values))) {
    return(list(maximum = NA_real_, term = NA_character_, over_0_90 = NA))
  }
  values[!is.finite(values)] <- -Inf
  maximum_index <- which(values == max(values), arr.ind = TRUE)[1L, ]
  maximum <- values[maximum_index[[1L]], maximum_index[[2L]]]
  list(
    maximum = as.numeric(maximum),
    term = colnames(values)[maximum_index[[2L]]],
    over_0_90 = maximum > 0.90
  )
}

leave_one_psu_change <- function(model, design, formula, candidate_terms) {
  variables <- design$variables
  groups <- interaction(
    variables$cycle,
    variables$SDMVSTRA,
    variables$SDMVPSU,
    drop = TRUE
  )
  group_names <- levels(groups)
  expected_group_n <- length(group_names)
  reference <- coef(model)[candidate_terms]
  scale <- sqrt(diag(vcov(model)))[candidate_terms]
  if (any(!is.finite(reference)) || any(!is.finite(scale)) || any(scale <= 0)) {
    return(summarize_leave_one_psu_changes(
      rep(NA_real_, expected_group_n), expected_group_n
    ))
  }
  changes <- vapply(group_names, function(group_name) {
    reduced <- try(design[groups != group_name, ], silent = TRUE)
    if (inherits(reduced, "try-error")) return(NA_real_)
    fitted <- try(svyglm(formula, design = reduced, family = gaussian()), silent = TRUE)
    if (inherits(fitted, "try-error")) return(NA_real_)
    candidate <- coef(fitted)[candidate_terms]
    if (any(!is.finite(candidate))) return(NA_real_)
    max(abs((candidate - reference) / scale))
  }, numeric(1))
  summarize_leave_one_psu_changes(changes, expected_group_n)
}

wald_named_terms <- function(model, terms) {
  if (!all(terms %in% names(coef(model)))) {
    stop("named interaction term absent: ", paste(setdiff(terms, names(coef(model))), collapse = ","))
  }
  beta <- coef(model)[terms]
  covariance <- vcov(model)[terms, terms, drop = FALSE]
  if (qr(covariance)$rank != length(terms)) stop("named interaction covariance is rank deficient")
  statistic <- as.numeric(crossprod(beta, solve(covariance, beta)) / length(terms))
  list(
    Ftest = statistic,
    df = length(terms),
    ddf = model$df.residual,
    p = pf(statistic, length(terms), model$df.residual, lower.tail = FALSE)
  )
}

main_rows <- list()
coefficient_rows <- list()
cycle_rows <- list()
interaction_rows <- list()
diagnostic_rows <- list()

for (candidate in eligible) {
  candidate_id <- candidate$candidate_id
  component_names <- unlist(candidate$components, use.names = FALSE)
  components <- paste0(component_names, "_z")
  registered_df <- as.integer(candidate$df)

  for (outcome_name in names(outcomes)) {
    outcome <- outcomes[[outcome_name]]
    required <- c(
      outcome$field, "quantity_z", "intensity_gradient_z", "M60_z", components,
      "age_years_exam", "RIAGENDR", "RIDRETH3", "INDFMPIR", "RIDEXMON",
      "cycle", "SDMVSTRA", "SDMVPSU", "WTMEC4YR"
    )
    keep <- frame[[outcome$domain]] %in% TRUE & complete.cases(frame[, ..required])
    candidate_domain <- full_design[keep, ]

    base_formula <- as.formula(paste(outcome$field, "~", base_rhs))
    main_formula <- as.formula(paste(
      outcome$field, "~", base_rhs, "+", paste(components, collapse = " + ")
    ))
    interaction_terms <- paste0(components, ":cycle_f")
    interaction_formula <- as.formula(paste(
      outcome$field, "~", base_rhs, "+", paste(components, collapse = " + "),
      "+", paste(interaction_terms, collapse = " + ")
    ))

    weighted_population_total <- try(sum(weights(candidate_domain, type = "sampling")), silent = TRUE)
    if (inherits(weighted_population_total, "try-error")) weighted_population_total <- NA_real_
    weighted_outcome_mean <- try(
      as.numeric(coef(svymean(as.formula(paste0("~", outcome$field)), candidate_domain, na.rm = TRUE))),
      silent = TRUE
    )
    if (inherits(weighted_outcome_mean, "try-error")) weighted_outcome_mean <- NA_real_

    baseline_model <- try(svyglm(base_formula, design = candidate_domain, family = gaussian()), silent = TRUE)
    main_model <- try(svyglm(main_formula, design = candidate_domain, family = gaussian()), silent = TRUE)
    main_test <- if (!inherits(main_model, "try-error")) {
      try(regTermTest(
        main_model,
        as.formula(paste("~", paste(components, collapse = " + "))),
        method = "Wald"
      ), silent = TRUE)
    } else main_model

    failure_stage <- NA_character_
    failure_message <- NA_character_
    if (inherits(baseline_model, "try-error")) {
      failure_stage <- "baseline_fit"
      failure_message <- safe_message(baseline_model)
    } else if (inherits(main_model, "try-error")) {
      failure_stage <- "main_fit"
      failure_message <- safe_message(main_model)
    } else if (inherits(main_test, "try-error")) {
      failure_stage <- "main_block_test"
      failure_message <- safe_message(main_test)
    }
    fit_status <- if (is.na(failure_stage)) "FIT_SUCCESS" else "FIT_FAILED"

    baseline_n <- if (inherits(baseline_model, "try-error")) NA_integer_ else nrow(baseline_model$model)
    augmented_n <- if (inherits(main_model, "try-error")) NA_integer_ else nrow(main_model$model)
    sample_equal <- is.finite(baseline_n) && is.finite(augmented_n) && baseline_n == augmented_n
    design_df <- as.numeric(degf(candidate_domain))
    residual_design_df <- if (inherits(main_model, "try-error")) NA_real_ else as.numeric(main_model$df.residual)

    model_rank <- NA_integer_
    model_column_n <- NA_integer_
    aliased_candidate_n <- registered_df
    alias_status <- "FAILED_MODEL_UNAVAILABLE"
    condition <- NA_real_
    coefficient_correlation <- list(
      maximum = NA_real_, term = NA_character_, over_0_90 = NA
    )
    influence <- list(
      maximum = NA_real_, failed_n = NA_integer_, total_n = NA_integer_,
      expected_n = NA_integer_, complete = FALSE
    )
    if (!inherits(main_model, "try-error")) {
      model_matrix <- model.matrix(main_model)
      model_rank <- qr(model_matrix)$rank
      model_column_n <- ncol(model_matrix)
      present <- components %in% names(coef(main_model)) & is.finite(coef(main_model)[components])
      aliased_candidate_n <- sum(!present)
      alias_status <- if (aliased_candidate_n == 0L && model_rank == model_column_n) {
        "PASS_NO_ALIAS"
      } else {
        "FAILED_ALIAS"
      }
      condition <- try(condition_index(main_model), silent = TRUE)
      if (inherits(condition, "try-error")) condition <- NA_real_
      coefficient_correlation <- try(
        candidate_coefficient_correlation(main_model, components),
        silent = TRUE
      )
      if (inherits(coefficient_correlation, "try-error")) {
        coefficient_correlation <- list(
          maximum = NA_real_, term = NA_character_, over_0_90 = NA
        )
      }
      if (alias_status == "PASS_NO_ALIAS") {
        influence <- leave_one_psu_change(main_model, candidate_domain, main_formula, components)
      }
    }

    diagnostic_status <- if (fit_status != "FIT_SUCCESS") {
      "FAILED_MAIN_FIT"
    } else if (alias_status != "PASS_NO_ALIAS") {
      "FAILED_ALIAS"
    } else if (!is.finite(condition)) {
      "FAILED_CONDITION_UNAVAILABLE"
    } else if (!is.finite(coefficient_correlation$maximum)) {
      "FAILED_CORRELATION_UNAVAILABLE"
    } else if (!isTRUE(influence$complete) || influence$failed_n != 0L ||
      influence$total_n != influence$expected_n) {
      "FAILED_INFLUENCE_INCOMPLETE"
    } else if (!is.finite(influence$maximum)) {
      "FAILED_INFLUENCE_UNAVAILABLE"
    } else {
      "PASS_DIAGNOSTICS_AVAILABLE"
    }

    diagnostic_rows[[length(diagnostic_rows) + 1L]] <- data.table(
      candidate_id = candidate_id,
      family = candidate$family,
      outcome = outcome_name,
      registered_df = registered_df,
      fit_status = fit_status,
      design_df = design_df,
      residual_design_df = residual_design_df,
      model_rank = model_rank,
      model_column_n = model_column_n,
      aliased_candidate_n = aliased_candidate_n,
      alias_status = alias_status,
      condition_index = as.numeric(condition),
      max_abs_candidate_coefficient_correlation = as.numeric(coefficient_correlation$maximum),
      max_correlated_term = as.character(coefficient_correlation$term),
      coefficient_correlation_gt_0_90 = as.logical(coefficient_correlation$over_0_90),
      max_leave_one_psu_standardized_change = as.numeric(influence$maximum),
      leave_one_psu_failed_n = as.integer(influence$failed_n),
      leave_one_psu_total_n = as.integer(influence$total_n),
      leave_one_psu_expected_n = as.integer(influence$expected_n),
      leave_one_psu_complete = as.logical(influence$complete),
      diagnostic_status = diagnostic_status,
      failure_stage = failure_stage,
      failure_message = failure_message
    )

    if (!inherits(main_model, "try-error")) {
      summary_table <- summary(main_model)$coefficients
      critical <- if (is.finite(residual_design_df) && residual_design_df > 0) {
        qt(0.975, residual_design_df)
      } else NA_real_
      for (index in seq_along(components)) {
        term <- components[[index]]
        estimable <- term %in% rownames(summary_table) && all(is.finite(summary_table[term, 1:2]))
        estimate <- if (estimable) summary_table[term, 1] else NA_real_
        standard_error <- if (estimable) summary_table[term, 2] else NA_real_
        coefficient_rows[[length(coefficient_rows) + 1L]] <- data.table(
          candidate_id = candidate_id,
          family = candidate$family,
          outcome = outcome_name,
          component = component_names[[index]],
          term = term,
          registered_df = registered_df,
          estimate = estimate,
          std_error = standard_error,
          ci_low = if (estimable) estimate - critical * standard_error else NA_real_,
          ci_high = if (estimable) estimate + critical * standard_error else NA_real_,
          component_raw_p = if (estimable) summary_table[term, 4] else NA_real_,
          estimable = estimable,
          coefficient_status = if (estimable) "ESTIMABLE" else "FAILED_NOT_ESTIMABLE",
          unweighted_n = augmented_n,
          residual_design_df = residual_design_df,
          unit = "fat percentage points per frozen candidate SD"
        )
      }
    } else {
      for (index in seq_along(components)) {
        coefficient_rows[[length(coefficient_rows) + 1L]] <- data.table(
          candidate_id = candidate_id,
          family = candidate$family,
          outcome = outcome_name,
          component = component_names[[index]],
          term = components[[index]],
          registered_df = registered_df,
          estimate = NA_real_,
          std_error = NA_real_,
          ci_low = NA_real_,
          ci_high = NA_real_,
          component_raw_p = NA_real_,
          estimable = FALSE,
          coefficient_status = "FAILED_MODEL_UNAVAILABLE",
          unweighted_n = augmented_n,
          residual_design_df = residual_design_df,
          unit = "fat percentage points per frozen candidate SD"
        )
      }
    }

    numerator_df <- registered_df
    denominator_df <- residual_design_df
    statistic <- NA_real_
    raw_p <- NA_real_
    if (!inherits(main_test, "try-error")) {
      observed_df <- as.numeric(main_test$df)
      if (!identical(as.integer(observed_df), registered_df)) {
        fit_status <- "FIT_FAILED"
        failure_stage <- "main_block_df"
        failure_message <- paste0("observed numerator df ", observed_df, " differs from registered df ", registered_df)
      } else {
        numerator_df <- observed_df
        denominator_df <- as.numeric(main_test$ddf)
        statistic <- as.numeric(main_test$Ftest)
        raw_p <- as.numeric(main_test$p)
      }
    }

    main_rows[[length(main_rows) + 1L]] <- data.table(
      candidate_id = candidate_id,
      family = candidate$family,
      outcome = outcome_name,
      registered_df = registered_df,
      test = "candidate_block_Wald_F",
      test_statistic = statistic,
      numerator_df = numerator_df,
      denominator_df = denominator_df,
      raw_p = raw_p,
      baseline_n = baseline_n,
      augmented_n = augmented_n,
      sample_equal = sample_equal,
      unweighted_n = augmented_n,
      weighted_population_total = as.numeric(weighted_population_total),
      weighted_outcome_mean = as.numeric(weighted_outcome_mean),
      design_df = design_df,
      residual_design_df = residual_design_df,
      fit_status = fit_status,
      alias_status = alias_status,
      condition_index = as.numeric(condition),
      max_abs_candidate_coefficient_correlation = as.numeric(coefficient_correlation$maximum),
      max_leave_one_psu_standardized_change = as.numeric(influence$maximum),
      leave_one_psu_failed_n = as.integer(influence$failed_n),
      leave_one_psu_total_n = as.integer(influence$total_n),
      leave_one_psu_expected_n = as.integer(influence$expected_n),
      leave_one_psu_complete = as.logical(influence$complete),
      failure_stage = failure_stage,
      failure_message = failure_message
    )

    cycle_estimates <- list()
    cycle_estimable <- list()
    for (cycle_name in c("G", "H")) {
      cycle_keep <- keep[cycle_indices[[cycle_name]]]
      cycle_domain <- cycle_designs[[cycle_name]][cycle_keep, ]
      cycle_formula <- as.formula(paste(
        outcome$field, "~", cycle_rhs, "+", paste(components, collapse = " + ")
      ))
      cycle_model <- try(svyglm(cycle_formula, design = cycle_domain, family = gaussian()), silent = TRUE)
      cycle_estimates[[cycle_name]] <- setNames(rep(NA_real_, length(components)), components)
      cycle_estimable[[cycle_name]] <- setNames(rep(FALSE, length(components)), components)
      if (!inherits(cycle_model, "try-error")) {
        for (term in components) {
          if (term %in% names(coef(cycle_model)) && is.finite(coef(cycle_model)[term])) {
            cycle_estimates[[cycle_name]][term] <- coef(cycle_model)[term]
            cycle_estimable[[cycle_name]][term] <- TRUE
          }
        }
      }
      for (index in seq_along(components)) {
        term <- components[[index]]
        estimable <- cycle_estimable[[cycle_name]][term]
        cycle_rows[[length(cycle_rows) + 1L]] <- data.table(
          candidate_id = candidate_id,
          family = candidate$family,
          outcome = outcome_name,
          component = component_names[[index]],
          term = term,
          cycle = cycle_name,
          estimate = as.numeric(cycle_estimates[[cycle_name]][term]),
          estimable = as.logical(estimable),
          fit_status = if (inherits(cycle_model, "try-error")) {
            "FIT_FAILED"
          } else if (estimable) {
            "FIT_SUCCESS"
          } else {
            "FAILED_NOT_ESTIMABLE"
          },
          unweighted_n = if (inherits(cycle_model, "try-error")) NA_integer_ else nrow(cycle_model$model),
          design_df = as.numeric(degf(cycle_domain)),
          residual_design_df = if (inherits(cycle_model, "try-error")) NA_real_ else as.numeric(cycle_model$df.residual),
          weighted_population_total = tryCatch(
            as.numeric(sum(weights(cycle_domain, type = "sampling"))),
            error = function(error) NA_real_
          ),
          failure_stage = if (inherits(cycle_model, "try-error")) "cycle_fit" else NA_character_,
          failure_message = if (inherits(cycle_model, "try-error")) safe_message(cycle_model) else NA_character_
        )
      }
    }

    all_cycle_estimable <- all(cycle_estimable$G) && all(cycle_estimable$H)
    scalar_sign_same <- NA
    scalar_abs_ratio <- NA_real_
    circular_cosine_similarity <- NA_real_
    circular_norm_ratio <- NA_real_
    descriptive_stability_pass <- FALSE
    if (all_cycle_estimable && registered_df == 1L) {
      beta_g <- as.numeric(cycle_estimates$G[components[[1]]])
      beta_h <- as.numeric(cycle_estimates$H[components[[1]]])
      scalar_sign_same <- beta_g * beta_h > 0
      maximum <- max(abs(beta_g), abs(beta_h))
      scalar_abs_ratio <- if (maximum > 0) min(abs(beta_g), abs(beta_h)) / maximum else NA_real_
      descriptive_stability_pass <- isTRUE(scalar_sign_same) && is.finite(scalar_abs_ratio) && scalar_abs_ratio >= 0.25
    } else if (all_cycle_estimable) {
      vector_g <- as.numeric(cycle_estimates$G[components])
      vector_h <- as.numeric(cycle_estimates$H[components])
      norm_g <- sqrt(sum(vector_g^2))
      norm_h <- sqrt(sum(vector_h^2))
      if (norm_g > 0 && norm_h > 0) {
        circular_cosine_similarity <- sum(vector_g * vector_h) / (norm_g * norm_h)
        circular_norm_ratio <- norm_g / norm_h
        descriptive_stability_pass <- circular_cosine_similarity >= 0.50 &&
          circular_norm_ratio >= 0.25 && circular_norm_ratio <= 4.00
      }
    }

    interaction_model <- try(
      svyglm(interaction_formula, design = candidate_domain, family = gaussian()),
      silent = TRUE
    )
    interaction_test <- interaction_model
    interaction_failure_stage <- NA_character_
    interaction_failure_message <- NA_character_
    interaction_n <- NA_integer_
    interaction_residual_df <- NA_real_
    interaction_statistic <- NA_real_
    interaction_p <- NA_real_
    if (inherits(interaction_model, "try-error")) {
      interaction_failure_stage <- "interaction_fit"
      interaction_failure_message <- safe_message(interaction_model)
    } else {
      interaction_n <- nrow(interaction_model$model)
      interaction_residual_df <- as.numeric(interaction_model$df.residual)
      coefficient_names <- names(coef(interaction_model))
      named_terms <- vapply(components, function(term) {
        forward <- paste0(term, ":cycle_f2013-2014")
        reverse <- paste0("cycle_f2013-2014:", term)
        if (forward %in% coefficient_names) forward else if (reverse %in% coefficient_names) reverse else NA_character_
      }, character(1))
      if (anyNA(named_terms)) {
        interaction_failure_stage <- "interaction_alias"
        interaction_failure_message <- paste("interaction coefficient absent for", paste(components[is.na(named_terms)], collapse = ","))
      } else {
        interaction_test <- try(wald_named_terms(interaction_model, named_terms), silent = TRUE)
        if (inherits(interaction_test, "try-error")) {
          interaction_failure_stage <- "interaction_block_test"
          interaction_failure_message <- safe_message(interaction_test)
        } else if (as.integer(interaction_test$df) != registered_df) {
          interaction_failure_stage <- "interaction_block_df"
          interaction_failure_message <- paste0(
            "observed interaction numerator df ", interaction_test$df,
            " differs from registered df ", registered_df
          )
        } else {
          interaction_statistic <- as.numeric(interaction_test$Ftest)
          interaction_p <- as.numeric(interaction_test$p)
        }
      }
    }
    interaction_fit_status <- if (is.na(interaction_failure_stage)) "FIT_SUCCESS" else "FIT_FAILED"
    interaction_rows[[length(interaction_rows) + 1L]] <- data.table(
      candidate_id = candidate_id,
      family = candidate$family,
      outcome = outcome_name,
      registered_df = registered_df,
      test = "candidate_by_cycle_block_Wald_F",
      test_statistic = interaction_statistic,
      numerator_df = registered_df,
      denominator_df = interaction_residual_df,
      raw_p = interaction_p,
      main_n = augmented_n,
      interaction_n = interaction_n,
      sample_equal = is.finite(augmented_n) && is.finite(interaction_n) && augmented_n == interaction_n,
      unweighted_n = interaction_n,
      weighted_population_total = as.numeric(weighted_population_total),
      weighted_outcome_mean = as.numeric(weighted_outcome_mean),
      design_df = design_df,
      residual_design_df = interaction_residual_df,
      fit_status = interaction_fit_status,
      scalar_sign_same = scalar_sign_same,
      scalar_abs_ratio = scalar_abs_ratio,
      circular_cosine_similarity = circular_cosine_similarity,
      circular_norm_ratio = circular_norm_ratio,
      descriptive_stability_pass = descriptive_stability_pass,
      failure_stage = interaction_failure_stage,
      failure_message = interaction_failure_message
    )

    cat(sprintf(
      "STAGE7_PAIR candidate=%s outcome=%s n=%s main=%s interaction=%s cycle_estimable=%s\n",
      candidate_id,
      outcome_name,
      format(augmented_n),
      fit_status,
      interaction_fit_status,
      all_cycle_estimable
    ))
  }
}

main <- rbindlist(main_rows, fill = TRUE)
coefficients <- rbindlist(coefficient_rows, fill = TRUE)
cycle_coefficients <- rbindlist(cycle_rows, fill = TRUE)
interactions <- rbindlist(interaction_rows, fill = TRUE)
diagnostics <- rbindlist(diagnostic_rows, fill = TRUE)

apply_fail_closed_bh <- function(table) {
  valid <- is.finite(table$raw_p) & table$raw_p >= 0 & table$raw_p <= 1
  table[, bh_input_p := fifelse(valid, raw_p, 1.0)]
  table[, bh_q := p.adjust(bh_input_p, method = "BH")]
  table[, family_size := .N]
  table[, multiplicity_status := fifelse(valid, "RAW_P_INCLUDED", "FAILED_P_SUBSTITUTED_ONE")]
  table
}

main <- apply_fail_closed_bh(main)
interactions <- apply_fail_closed_bh(interactions)
main[, association_gate_pass :=
  fit_status == "FIT_SUCCESS" & is.finite(raw_p) & bh_q < 0.05 &
    residual_design_df >= 10 & alias_status == "PASS_NO_ALIAS" &
    is.finite(condition_index) & condition_index < 30 &
    leave_one_psu_complete %in% TRUE & leave_one_psu_failed_n == 0L &
    leave_one_psu_total_n == leave_one_psu_expected_n &
    is.finite(max_leave_one_psu_standardized_change) &
    max_leave_one_psu_standardized_change < 1.0]
interactions[, interaction_bh_supported :=
  fit_status == "FIT_SUCCESS" & is.finite(raw_p) & bh_q < 0.05]
interactions[, cycle_stability_pass :=
  descriptive_stability_pass & fit_status == "FIT_SUCCESS" &
    is.finite(raw_p) & bh_q >= 0.05]

setorder(main, candidate_id, outcome)
setorder(coefficients, candidate_id, outcome, component)
setorder(cycle_coefficients, candidate_id, outcome, component, cycle)
setorder(interactions, candidate_id, outcome)
setorder(diagnostics, candidate_id, outcome)

ledger_main <- main[, .(
  family = "candidate_main_block",
  candidate_id,
  outcome,
  raw_p,
  bh_input_p,
  bh_q,
  family_size,
  multiplicity_status,
  fit_status,
  failure_stage,
  failure_message
)]
ledger_interaction <- interactions[, .(
  family = "candidate_by_cycle_interaction",
  candidate_id,
  outcome,
  raw_p,
  bh_input_p,
  bh_q,
  family_size,
  multiplicity_status,
  fit_status,
  failure_stage,
  failure_message
)]
multiplicity_ledger <- rbindlist(list(ledger_main, ledger_interaction), use.names = TRUE)
setorder(multiplicity_ledger, family, candidate_id, outcome)

fwrite(coefficients, file.path(stage7, "candidate_main_coefficients.csv"), na = "")
fwrite(main, file.path(stage7, "candidate_main_block_tests.csv"), na = "")
fwrite(cycle_coefficients, file.path(stage7, "candidate_cycle_coefficients.csv"), na = "")
fwrite(interactions, file.path(stage7, "candidate_cycle_interactions.csv"), na = "")
fwrite(diagnostics, file.path(stage7, "candidate_influence_diagnostics.csv"), na = "")
fwrite(multiplicity_ledger, file.path(stage7, "association_multiplicity_ledger.csv"), na = "")

