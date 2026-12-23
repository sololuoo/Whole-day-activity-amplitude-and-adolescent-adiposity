suppressPackageStartupMessages({library(data.table); library(yaml); library(survey); library(splines); library(jsonlite)})
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")

stage10_init <- function(root) {
  source(file.path(root, "scripts", "stage4_utils.R"), local = .GlobalEnv)
  gates <- list(
    c("19_verify_exposure_freeze.R", "EXPOSURE_FREEZE_GATE_PASS"),
    c("23_verify_stage5_domain_freeze.R", "STAGE5_DOMAIN_FREEZE_GATE_PASS"),
    c("25_verify_stage6_covariate_mi_freeze.R", "STAGE6_COVARIATE_MI_FREEZE_GATE_PASS")
  )
  for (g in gates) {
    z <- system2("Rscript", c(file.path(root, "scripts", g[1]), root), stdout = TRUE, stderr = TRUE)
    if (!any(grepl(g[2], z, fixed = TRUE))) stop("Required freeze gate failed: ", g[1])
  }
  contract_path <- file.path(root, "config", "stage10_remaining_sensitivity_contract.yml")
  if (!file.exists(contract_path)) stop("Missing Stage 10 contract")
  list(
    frame = as.data.table(readRDS(file.path(root, "data_derived", "stage6_covariates_mi", "mec_stage6_encoded_frame.rds"))),
    stage6 = read_yaml(file.path(root, "config", "stage6_covariate_mi_contract_2026-08-27.yml")),
    stage10 = read_yaml(contract_path),
    contract_path = contract_path,
    contract_sha256 = sha256_file(contract_path),
    primary_models = readRDS(file.path(root, "data_derived", "stage7_primary_models", "primary_complete_case_models.rds"))
  )
}

fpc_terms <- paste0("fpc_svy_z", 1:4)
outcome_specs <- list(
  total_fat = list(y = "DXDTOPF", domain = "domain_total_fat", cc = "domain_total_fat_cc"),
  trunk_fat = list(y = "DXDTRPF", domain = "domain_trunk_fat", cc = "domain_trunk_fat_cc")
)

encode_stage10 <- function(d) {
  d$sex_f <- relevel(factor(d$sex_f, levels = c("Male", "Female")), ref = "Male")
  d$race_f <- relevel(factor(d$race_f, levels = c("Mexican American", "Other Hispanic", "Non-Hispanic White", "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial")), ref = "Non-Hispanic White")
  d$household_education_f <- relevel(factor(d$household_education_f, levels = c("Less than 9th grade", "9th-11th grade", "High school/GED", "Some college/AA", "College graduate or above")), ref = "High school/GED")
  d$season_f <- relevel(factor(d$season_f, levels = c("Nov-Apr", "May-Oct")), ref = "Nov-Apr")
  d$cycle_f <- relevel(factor(d$cycle_f, levels = c("2011-2012", "2013-2014")), ref = "2011-2012")
  d
}

make_stage10_design <- function(d, weight = "WTMEC4YR") {
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = as.formula(paste0("~", weight)),
            nest = TRUE, data = encode_stage10(as.data.frame(d)))
}

age_term <- function(stage6) {
  k <- as.numeric(unlist(stage6$encoding$age$knots))
  b <- as.numeric(unlist(stage6$encoding$age$boundary_knots))
  sprintf("ns(age_years_exam, knots=c(%s), Boundary.knots=c(%s))*sex_f",
          paste(format(k, digits = 16), collapse = ","), paste(format(b, digits = 16), collapse = ","))
}

full_rhs <- function(stage6, pir = "INDFMPIR", cycle = "cycle_f") {
  paste(c(fpc_terms, age_term(stage6), "race_f", pir, "household_education_f", "season_f", cycle), collapse = " + ")
}

basic_rhs <- function(stage6) paste(c(fpc_terms, age_term(stage6), "race_f", "cycle_f"), collapse = " + ")

wald_terms <- function(model, terms) {
  b <- coef(model)[terms]
  V <- vcov(model)[terms, terms, drop = FALSE]
  if (anyNA(b) || anyNA(V) || qr(V)$rank < length(terms)) stop("Invalid Wald covariance block")
  k <- length(terms); Fv <- as.numeric(crossprod(b, solve(V, b)) / k); ddf <- model$df.residual
  data.table(statistic = Fv, numerator_df = k, denominator_df = ddf,
             p_raw = pf(Fv, k, ddf, lower.tail = FALSE))
}

extract_terms <- function(model, terms, analysis, outcome) {
  b <- coef(model)[terms]; se <- sqrt(diag(vcov(model)[terms, terms, drop = FALSE])); df <- model$df.residual
  data.table(analysis = analysis, outcome = outcome, term = terms, estimate = b, se = se,
             lower_95 = b + qt(.025, df) * se, upper_95 = b + qt(.975, df) * se,
             p_raw = 2 * pt(abs(b / se), df, lower.tail = FALSE), df = df)
}

model_diag <- function(model, analysis, outcome) {
  mm <- model.matrix(model); d <- model$survey.design
  w <- weights(d, type = "sampling")
  data.table(analysis = analysis, outcome = outcome, n = nrow(mm), design_df = degf(d),
             residual_df = model$df.residual, model_columns = ncol(mm), model_rank = qr(mm)$rank,
             weight_min = min(w), weight_p99 = as.numeric(quantile(w, .99)), weight_max = max(w),
             max_weight_share = max(w) / sum(w))
}

assert_model <- function(model, label) {
  mm <- model.matrix(model)
  if (model$df.residual <= 0) stop("Non-positive residual design df: ", label)
  if (qr(mm)$rank != ncol(mm)) stop("Rank-deficient model: ", label)
  if (any(!is.finite(coef(model))) || any(!is.finite(vcov(model)))) stop("Non-finite model: ", label)
  invisible(TRUE)
}

weighted_quantile <- function(x, w, probs) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]; o <- order(x); x <- x[o]; w <- w[o]
  cw <- (cumsum(w) - 0.5 * w) / sum(w)
  as.numeric(approx(cw, x, xout = probs, rule = 2, ties = "ordered")$y)
}

make_nonlinear_basis_spec <- function(x, w) {
  knots <- weighted_quantile(x, w, c(1/3, 2/3)); bounds <- range(x[is.finite(x)])
  B <- ns(x, knots = knots, Boundary.knots = bounds)
  C <- cbind(1, x); sw <- sqrt(w / sum(w))
  A <- qr.solve(sw * C, sw * B)
  R <- B - C %*% A
  q <- qr(sw * R, tol = 1e-10)
  if (q$rank != 2L) stop("Unexpected nonlinear residual-basis rank")
  keep <- q$pivot[seq_len(2)]
  list(knots = knots, bounds = bounds, projection = A, keep = keep)
}

apply_nonlinear_basis <- function(x, spec, prefix) {
  B <- ns(x, knots = spec$knots, Boundary.knots = spec$bounds)
  C <- cbind(1, x)
  R <- B[, spec$keep, drop = FALSE] - C %*% spec$projection[, spec$keep, drop = FALSE]
  colnames(R) <- paste0(prefix, "_nl", 1:2)
  R
}

primary_fpc_estimates <- function(primary_models) {
  rbindlist(lapply(names(primary_models), function(nm) {
    data.table(outcome = nm, term = fpc_terms, primary_estimate = coef(primary_models[[nm]])[fpc_terms])
  }))
}

finalize_manifest <- function(root, qc, status, analysis, files, contract_sha, extra = list()) {
  m <- c(list(status = status, generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
              analysis = analysis, contract_sha256 = contract_sha, gmm_models_fitted = FALSE,
              output_sha256 = as.list(setNames(vapply(files, sha256_file, character(1)), names(files)))), extra)
  write_yaml(m, file.path(qc, "manifest.yml"))
}
