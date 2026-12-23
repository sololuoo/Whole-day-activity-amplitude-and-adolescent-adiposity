#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(svglite)
  library(ragg); library(scales); library(survey)
})
out <- file.path(root, "data_derived", "stage4_exposure")
qc <- file.path(root, "results", "qc", "stage4")
figdir <- file.path(root, "figures", "stage4")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(out, "stage4_fpca_objects.rds"))
eff <- fread(file.path(out, "fpca_effect_curves.csv"))
vv <- fread(file.path(qc, "fpca_variance_direction.csv"))
stab <- fread(file.path(qc, "fpca_sensitivity_stability.csv"))
boot <- fread(file.path(qc, "fpca_psu_bootstrap.csv"))
ps <- fread(file.path(qc, "gmm_profile_summary_unlabeled.csv"))
gs <- jsonlite::read_json(file.path(qc, "stage4_gmm_summary.json"), simplifyVector = TRUE)

# Design-based 95% CIs for frozen-profile mean curves. The complete MEC frame
# is retained and membership is represented as a domain ratio, preserving the
# NHANES strata/PSU structure rather than treating the eligible sample as SRS.
assign <- fread(file.path(out, "gmm_profile_assignments.csv"))
mec <- as.data.table(readRDS(file.path(root, "data_derived", "mec_full_frame.rds")))
idx_full <- match(paste(obj$meta$cycle, obj$meta$SEQN), paste(mec$cycle, mec$SEQN))
stopifnot(!anyNA(idx_full), nrow(assign) == nrow(obj$Y))
options(survey.lonely.psu = "adjust")
d0 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC4YR,
                nest = TRUE, data = mec)
curve_ci <- rbindlist(lapply(sort(unique(assign$profile_id)), function(g) {
  ii <- which(assign$profile_id == g)
  den <- numeric(nrow(mec)); den[idx_full[ii]] <- 1
  num <- matrix(0, nrow = nrow(mec), ncol = ncol(obj$Y))
  num[idx_full[ii], ] <- obj$Y[ii, , drop = FALSE]
  colnames(num) <- paste0("y", seq_len(ncol(num)))
  dg <- d0
  dg$variables <- cbind(dg$variables, as.data.frame(num), den = den)
  rr <- svyratio(as.formula(paste("~", paste(colnames(num), collapse = "+"))),
                 ~den, dg, na.rm = TRUE)
  est <- as.numeric(coef(rr)); se <- as.numeric(SE(rr))
  data.table(profile_id = g, minute_of_day = 0:287 * 5,
             weighted_mean_mims = est,
             lower_95 = pmax(0, est - qnorm(.975) * se),
             upper_95 = est + qnorm(.975) * se,
             ci_method = "Taylor linearization; frozen-profile domain")
}))
fwrite(curve_ci, file.path(out, "gmm_profile_curves_design_ci.csv"))

pal <- c("#3D6D9E", "#D38B3A", "#4E9275", "#A65D75")
theme_n <- function() theme_classic(base_size = 7, base_family = "sans") +
  theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3),
        axis.text = element_text(size = 6.5, color = "black"), axis.title = element_text(size = 7),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.5),
        strip.text = element_text(size = 7, face = "bold"),
        plot.title = element_text(size = 7, face = "bold"),
        plot.tag = element_text(size = 8, face = "bold"), panel.grid = element_blank())
save_vec <- function(p, name, w = 183, h = 125) {
  svglite(file.path(figdir, paste0(name, ".svg")), width = w / 25.4, height = h / 25.4); print(p); dev.off()
  cairo_pdf(file.path(figdir, paste0(name, ".pdf")), width = w / 25.4, height = h / 25.4, family = "sans"); print(p); dev.off()
  agg_png(file.path(figdir, paste0(name, ".png")), width = w / 25.4, height = h / 25.4, units = "in", res = 300); print(p); dev.off()
}

mean_dt <- data.table(minute_of_day = 0:287 * 5, mean_mims = colMeans(obj$Y),
                      q05 = apply(obj$Y, 2, quantile, .05), q95 = apply(obj$Y, 2, quantile, .95))
pmean <- ggplot(mean_dt, aes(minute_of_day / 60, mean_mims)) +
  geom_ribbon(aes(ymin = q05, ymax = q95), fill = "#D8E4EF") +
  geom_line(color = pal[1], linewidth = .55) +
  labs(x = "Clock time (h)", y = "MIMS", title = "Observed 24-h trajectories (n = 1,830)") +
  scale_x_continuous(breaks = seq(0, 24, 4)) + theme_n()
component_levels <- c("high_amplitude", "early_activity_window", "early_activity_peak", "prolonged_activity_reduced_rest")
component_labels <- c("Amplitude", "Activity window", "Activity peak", "Activity duration / rest")
eff[, component := factor(component, levels = component_levels, labels = component_labels)]
peff <- ggplot(eff, aes(minute_of_day / 60)) +
  geom_line(aes(y = curve_minus_1sd, linetype = "-1 SD"), color = "#777777", linewidth = .42) +
  geom_line(aes(y = curve_plus_1sd, linetype = "+1 SD"), color = pal[1], linewidth = .55) +
  facet_wrap(~component, ncol = 2, scales = "free_y") +
  scale_linetype_manual(values = c("-1 SD" = "22", "+1 SD" = "solid")) +
  labs(x = "Clock time (h)", y = "Smoothed MIMS", linetype = NULL,
       title = "Outcome-blind functional components") +
  scale_x_continuous(breaks = seq(0, 24, 6)) + theme_n() + theme(legend.position = "top")
vplot <- rbind(
  data.table(component_order = 1:4, source = "Current study", value = vv$variance_explained),
  data.table(component_order = 1:4, source = "Yeung et al.", value = c(.428, .244, .083, .071)))
pvar <- ggplot(vplot, aes(factor(component_order), value, fill = source)) +
  geom_col(position = position_dodge(.72), width = .66) +
  scale_fill_manual(values = c("Current study" = pal[1], "Yeung et al." = "#C8C8C8")) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, .08))) +
  labs(x = "fPC", y = "Variance explained", fill = NULL,
       title = paste0("First four cumulative: ", percent(sum(vv$variance_explained), accuracy = .1))) +
  theme_n() + theme(legend.position = "top")
stab2 <- stab[comparison %in% c("basis_7", "basis_11", "basis_25", "log1p", "survey_weighted", "sex_male", "sex_female", "cycle_G", "cycle_H")]
stab2[, comparison := factor(comparison,
  levels = c("basis_7", "basis_11", "basis_25", "log1p", "survey_weighted", "sex_male", "sex_female", "cycle_G", "cycle_H"),
  labels = c("7 basis", "11 basis", "25 basis + GCV", "log1p", "Survey-weighted", "Male", "Female", "2011-2012", "2013-2014"))]
stab2[, component := factor(component, levels = component_levels, labels = component_labels)]
pstab <- ggplot(stab2, aes(component, comparison, fill = loading_cor)) +
  geom_tile(color = "white", linewidth = .25) + geom_text(aes(label = sprintf("%.2f", loading_cor)), size = 2) +
  scale_fill_gradient(limits = c(0, 1), low = "#F2F2F2", high = pal[1]) +
  labs(x = NULL, y = NULL, fill = "Loading r", title = "Transformation and subgroup stability") +
  theme_n() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
fig1 <- (pmean | pvar) / (peff | pstab) +
  plot_layout(heights = c(.8, 1.4), widths = c(1.25, 1)) + plot_annotation(tag_levels = "a")
save_vec(fig1, "Figure1_stage4_fpca", 183, 150)

curve_ci[, profile := factor(profile_id)]
cols <- setNames(pal[seq_len(length(unique(curve_ci$profile_id)))], sort(unique(curve_ci$profile_id)))
pprof <- ggplot(curve_ci, aes(minute_of_day / 60, weighted_mean_mims,
                             color = profile, fill = profile)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = .14, color = NA) +
  geom_line(linewidth = .65) + scale_color_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = seq(0, 24, 4)) +
  labs(x = "Clock time (h)", y = "Survey-weighted mean MIMS", color = "Profile", fill = "Profile",
       title = "GMM profiles (translation layer; 95% CI)") + theme_n()
score_long <- melt(ps, id.vars = c("profile_id", "n", "weighted_fraction"),
  measure.vars = paste0("fpc", 1:4), variable.name = "component", value.name = "mean_z")
pscore <- ggplot(score_long, aes(component, mean_z, group = factor(profile_id), color = factor(profile_id))) +
  geom_hline(yintercept = 0, color = "#BBBBBB", linewidth = .3) + geom_line(linewidth = .5) + geom_point(size = 1.4) +
  scale_color_manual(values = cols) +
  labs(x = NULL, y = "Mean standardized fPC", color = "Profile", title = "Continuous-space composition") + theme_n()
ppost <- ggplot(ps, aes(factor(profile_id), mean_max_posterior, fill = factor(profile_id))) +
  geom_col(width = .7) + geom_hline(yintercept = .70, linetype = "dashed", linewidth = .35) +
  geom_text(aes(label = paste0("n=", n, "\n", percent(weighted_fraction, accuracy = .1))), vjust = -.25, size = 2.1) +
  scale_fill_manual(values = cols) + coord_cartesian(ylim = c(0, 1.12)) +
  labs(x = "Profile", y = "Mean maximum posterior",
       title = paste0("Model ", gs$modelName, "; median bootstrap ARI ", sprintf("%.2f", gs$median_bootstrap_ari))) +
  theme_n() + theme(legend.position = "none")
fig2 <- pprof / (pscore | ppost) + plot_layout(heights = c(1.35, 1)) + plot_annotation(tag_levels = "a")
save_vec(fig2, "Figure2_stage4_gmm", 183, 125)

fwrite(mean_dt, file.path(figdir, "SourceData_Figure1_mean_curve.csv"))
fwrite(eff, file.path(figdir, "SourceData_Figure1_fpca_effects.csv"))
fwrite(vv, file.path(figdir, "SourceData_Figure1_variance.csv"))
fwrite(stab2, file.path(figdir, "SourceData_Figure1_stability.csv"))
fwrite(curve_ci, file.path(figdir, "SourceData_Figure2_profiles.csv"))
fwrite(ps, file.path(figdir, "SourceData_Figure2_profile_summary.csv"))
cat("Stage 4 figures PASS\n")
