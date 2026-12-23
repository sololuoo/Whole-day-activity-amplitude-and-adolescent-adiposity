suppressPackageStartupMessages({
  library(data.table); library(survey); library(splines); library(yaml)
})
options(stringsAsFactors = FALSE, warn = 1, survey.lonely.psu = "adjust")

stage14_fpc_terms <- paste0("fpc_svy_z", 1:4)

stage14_gate <- function(root) {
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
  ct_path <- file.path(root, "config", "stage14_secondary_outcomes_contract.yml")
  if (!file.exists(ct_path)) stop("Missing Stage 14 contract")
  ct <- read_yaml(ct_path)
  refs <- ct$cdc_reference
  checks <- c(original_lms = refs$original_lms$sha256,
              extended_2022 = refs$extended_2022$sha256,
              independent_code = refs$independent_code$sha256)
  paths <- c(refs$original_lms$file, refs$extended_2022$file, refs$independent_code$file)
  observed <- vapply(file.path(root, paths), sha256_file, character(1))
  if (!identical(unname(observed), unname(checks))) {
    stop("CDC reference checksum mismatch: ", paste(names(checks)[observed != checks], collapse = ", "))
  }
  list(contract = ct, contract_path = ct_path, contract_sha256 = sha256_file(ct_path))
}

stage14_encode_refs <- function(d) {
  d$sex_f <- relevel(factor(d$sex_f, levels = c("Male", "Female")), ref = "Male")
  d$race_f <- relevel(factor(d$race_f, levels = c("Mexican American", "Other Hispanic", "Non-Hispanic White", "Non-Hispanic Black", "Non-Hispanic Asian", "Other or multiracial")), ref = "Non-Hispanic White")
  d$household_education_f <- relevel(factor(d$household_education_f,
    levels = c("Less than 9th grade", "9th-11th grade", "High school/GED", "Some college/AA", "College graduate or above")),
    ref = "High school/GED")
  d$season_f <- relevel(factor(d$season_f, levels = c("Nov-Apr", "May-Oct")), ref = "Nov-Apr")
  d$cycle_f <- relevel(factor(d$cycle_f, levels = c("2011-2012", "2013-2014")), ref = "2011-2012")
  d
}

stage14_design <- function(d, weight = "WTMEC4YR") {
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA,
            weights = as.formula(paste0("~", weight)), nest = TRUE,
            data = stage14_encode_refs(as.data.frame(d)))
}

stage14_age_term <- function(stage6_contract) {
  k <- as.numeric(unlist(stage6_contract$encoding$age$knots))
  b <- as.numeric(unlist(stage6_contract$encoding$age$boundary_knots))
  sprintf("ns(age_years_exam, knots=c(%s), Boundary.knots=c(%s))*sex_f",
          paste(format(k, digits = 16), collapse = ","),
          paste(format(b, digits = 16), collapse = ","))
}

stage14_rhs <- function(stage6_contract, fpc = stage14_fpc_terms) {
  paste(c(fpc, stage14_age_term(stage6_contract), "race_f", "INDFMPIR",
          "household_education_f", "season_f", "cycle_f"), collapse = " + ")
}

stage14_assert_model <- function(model, label) {
  mm <- model.matrix(model)
  if (model$df.residual <= 0) stop("Non-positive residual design df: ", label)
  if (qr(mm)$rank != ncol(mm)) stop("Rank-deficient model: ", label)
  if (any(!is.finite(coef(model))) || any(!is.finite(vcov(model)))) stop("Non-finite model: ", label)
  invisible(TRUE)
}

stage14_wald <- function(model, terms) {
  b <- coef(model)[terms]; V <- vcov(model)[terms, terms, drop = FALSE]; k <- length(terms)
  if (anyNA(b) || anyNA(V) || qr(V)$rank < k) stop("Invalid Wald block")
  Fv <- as.numeric(crossprod(b, solve(V, b)) / k); ddf <- model$df.residual
  data.table(statistic = Fv, numerator_df = k, denominator_df = ddf,
             p_raw = pf(Fv, k, ddf, lower.tail = FALSE))
}

stage14_extract <- function(model, terms, analysis, outcome, exponentiate = FALSE) {
  b <- coef(model)[terms]; se <- sqrt(diag(vcov(model)[terms, terms, drop = FALSE])); df <- model$df.residual
  lo <- b + qt(.025, df) * se; hi <- b + qt(.975, df) * se
  z <- data.table(analysis, outcome, term = terms, estimate_link = b, se_link = se,
                  lower_link = lo, upper_link = hi,
                  p_raw = 2 * pt(abs(b / se), df, lower.tail = FALSE), residual_df = df)
  if (exponentiate) z[, `:=`(estimate = exp(estimate_link), lower_95 = exp(lower_link), upper_95 = exp(upper_link), scale = "ratio")]
  else z[, `:=`(estimate = estimate_link, lower_95 = lower_link, upper_95 = upper_link, scale = "difference")]
  z
}

stage14_rubin_pool <- function(models, terms, exponentiate = FALSE) {
  Q <- do.call(rbind, lapply(models, coef)); U <- lapply(models, vcov); m <- nrow(Q)
  qbar <- colMeans(Q); ubar <- Reduce("+", U) / m; B <- stats::cov(Q); Tm <- ubar + (1 + 1/m) * B
  v0 <- min(vapply(models, function(x) x$df.residual, numeric(1)))
  within <- diag(ubar); between <- diag(B); r <- (1 + 1/m) * between / within
  vold <- ifelse(r > 0, (m - 1) * (1 + 1/r)^2, Inf)
  lambda <- ifelse(is.finite(vold), (r + 2/(vold + 3))/(r + 1), 0)
  vobs <- ((v0 + 1)/(v0 + 3)) * v0 * (1 - lambda)
  df <- ifelse(is.finite(vold), vold * vobs/(vold + vobs), v0)
  se <- sqrt(diag(Tm)); lo <- qbar + qt(.025, df) * se; hi <- qbar + qt(.975, df) * se
  coef_tab <- data.table(term = names(qbar), estimate_link = qbar, se_link = se,
                         lower_link = lo, upper_link = hi,
                         p_raw = 2 * pt(abs(qbar/se), df, lower.tail = FALSE),
                         mi_df = df, missing_information = lambda)
  if (exponentiate) coef_tab[, `:=`(estimate = exp(estimate_link), lower_95 = exp(lower_link), upper_95 = exp(upper_link), scale = "ratio")]
  else coef_tab[, `:=`(estimate = estimate_link, lower_95 = lower_link, upper_95 = upper_link, scale = "difference")]
  ix <- match(terms, names(qbar)); b <- qbar[ix]; Ut <- ubar[ix,ix,drop=FALSE]; Bt <- B[ix,ix,drop=FALSE]; Tt <- Tm[ix,ix,drop=FALSE]
  k <- length(ix); rj <- (1 + 1/m) * sum(diag(solve(Ut, Bt))) / k
  voldj <- if (rj > 0) (m - 1) * (1 + 1/rj)^2 else Inf
  lambdaj <- if (is.finite(voldj)) (rj + 2/(voldj + 3))/(rj + 1) else 0
  vobsj <- ((v0 + 1)/(v0 + 3)) * v0 * (1 - lambdaj)
  dfj <- if (is.finite(voldj)) voldj*vobsj/(voldj+vobsj) else v0
  Fv <- as.numeric(crossprod(b, solve(Tt, b))/k)
  list(coef = coef_tab[term %in% terms],
       joint = data.table(statistic = Fv, numerator_df = k, denominator_df = dfj,
                          p_raw = pf(Fv, k, dfj, lower.tail = FALSE), missing_information = lambdaj),
       qbar = qbar, T = Tm)
}

stage14_weighted_quantile <- function(x, w, probs) {
  ok <- is.finite(x) & is.finite(w) & w > 0; x <- x[ok]; w <- w[ok]
  o <- order(x); x <- x[o]; w <- w[o]; cw <- (cumsum(w) - .5*w)/sum(w)
  as.numeric(approx(cw, x, xout = probs, rule = 2, ties = "ordered")$y)
}
