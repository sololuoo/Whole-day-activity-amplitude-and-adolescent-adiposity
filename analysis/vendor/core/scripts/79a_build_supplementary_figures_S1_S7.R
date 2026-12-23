#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1L]] else ".", mustWork = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
  library(patchwork)
  library(scales)
  library(splines)
  library(survey)
  library(yaml)
})
source(file.path(root, "scripts", "supplementary_figure_utils.R"))
source(file.path(root, "scripts", "stage14_utils.R"))
source(file.path(root, "scripts", "stage10_sensitivity_utils.R"))
stage14_gate(root)

OUTPUT_FORMATS <- c(".pdf", ".svg", ".tiff", ".png")
figure_final <- file.path(root, "figures", "manuscript_integration", "supplementary_figures_v3_ridreth3")
result_final <- file.path(root, "results", "manuscript_integration", "supplementary_figures_v3_ridreth3")
figure_dir <- paste0(figure_final, ".__building__")
result_dir <- paste0(result_final, ".__building__")
source_dir <- file.path(result_dir, "source_data")
qa_dir <- file.path(result_dir, "qa")
assert_true(!dir.exists(figure_final) && !dir.exists(result_final), "Refusing to overwrite finalized v3 supplementary figures")
assert_true(!dir.exists(figure_dir) && !dir.exists(result_dir), "A previous incomplete v3 build directory exists")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

tab <- file.path(root, "results", "tables")
tab14 <- file.path(tab, "stage14_secondary_outcomes")
qc <- file.path(root, "results", "qc")
manifest_rows <- list()
add_figure <- function(plot, stem, height_mm) {
  manifest_rows[[length(manifest_rows) + 1L]] <<- save_supp_figure(plot, figure_dir, stem, 183, height_mm)
}
fpc_levels <- paste0("fpc_svy_z", 1:4)
fpc_labels <- setNames(paste0("fPC", 1:4), fpc_levels)
outcome_labels <- c(bmiz = "BMI-z", whtr = "WHtR ×100", obesity = "Obesity prevalence ratio")

# Supplementary Figure S1: outcome domains, availability and distributions.
f <- as.data.table(readRDS(file.path(root, "data_derived", "stage14_secondary_outcomes", "mec_stage14_secondary_outcomes.rds")))
flow <- fread(file.path(tab14, "secondary_outcome_domain_flow.csv"))
flow_order <- c("Full MEC frame", "Age 144-239 months", "Frozen valid PAX exposure", "BMI-z domain", "WHtR domain", "Obesity domain")
flow[, stage := factor(stage, levels = flow_order)]
availability <- fread(file.path(qc, "stage14_secondary_outcomes", "secondary_outcome_availability.csv"))
availability[, outcome := factor(outcome, levels = c("domain_bmiz", "domain_whtr", "domain_obesity"), labels = c("BMI-z", "WHtR", "Obesity"))]

weighted_density <- function(x, w, outcome) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  bandwidth <- bw.nrd0(x[ok])
  dd <- density(x[ok], weights = w[ok] / sum(w[ok]), bw = bandwidth, n = 256, na.rm = TRUE)
  data.table(outcome = outcome, value = dd$x, weighted_density = dd$y, unweighted_n = sum(ok),
             bandwidth = bandwidth, bandwidth_method = "unweighted nrd0; survey weights applied to density")
}
dens <- rbindlist(list(
  weighted_density(f[domain_bmiz == TRUE]$bmi_z_cdc2000, f[domain_bmiz == TRUE]$WTMEC4YR, "BMI-z"),
  weighted_density(f[domain_whtr == TRUE]$whtr * 100, f[domain_whtr == TRUE]$WTMEC4YR, "WHtR ×100")
))
des_ob <- stage14_design(f)
ob <- as.data.table(svyby(~obesity_official, ~sex_f, subset(des_ob, domain_obesity), svymean, na.rm = TRUE, vartype = "ci"))
setnames(ob, c("obesity_official", "ci_l", "ci_u"), c("prevalence", "lower_95", "upper_95"))
ob_n <- f[domain_obesity == TRUE, .(unweighted_n = .N), by = sex_f]
ob <- merge(ob, ob_n, by = "sex_f", all.x = TRUE)
write_source_csv(flow, source_dir, "Figure_S1_domain_flow.csv")
write_source_csv(availability, source_dir, "Figure_S1_outcome_availability.csv")
write_source_csv(dens, source_dir, "Figure_S1_weighted_density.csv")
write_source_csv(ob, source_dir, "Figure_S1_obesity_prevalence.csv")

p1a <- ggplot(flow, aes(n, stage)) +
  geom_col(width = 0.66, fill = "#506680") +
  geom_text(aes(label = comma(n)), hjust = -0.08, size = TEXT_SIZE_MM) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Unweighted participants", y = NULL, title = "Analysis-domain flow") + supp_theme()
p1b <- ggplot(availability, aes(outcome, weighted_available_pct)) +
  geom_col(width = 0.62, fill = "#4C8C8A") +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%s)", weighted_available_pct, comma(available_n))), vjust = -0.12, size = TEXT_SIZE_MM) +
  scale_y_continuous(limits = c(0, 112), breaks = c(0, 25, 50, 75, 100), labels = label_percent(scale = 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Survey-weighted availability", title = "Outcome availability") + supp_theme()
p1c <- ggplot(dens, aes(value, weighted_density)) +
  geom_area(fill = "#8DB6C6", alpha = 0.6) + geom_line(colour = "#315C6E", linewidth = 0.55) +
  facet_wrap(~outcome, scales = "free", nrow = 1) +
  labs(x = NULL, y = "Survey-weighted density", title = "Continuous adiposity distributions") + supp_theme()
p1d <- ggplot(ob, aes(sex_f, prevalence, fill = sex_f)) +
  geom_col(width = 0.58) + geom_errorbar(aes(ymin = lower_95, ymax = upper_95), width = 0.12, linewidth = 0.45) +
  geom_text(aes(y = upper_95, label = sprintf("%.1f%%\n(n=%s)", 100 * prevalence, comma(unweighted_n))), vjust = -0.35, size = TEXT_SIZE_MM) +
  scale_fill_manual(values = supplementary_palette[c("Male", "Female")], guide = "none") +
  scale_y_continuous(labels = label_percent(), limits = c(0, max(ob$upper_95) * 1.28), expand = c(0, 0)) +
  labs(x = NULL, y = "Survey-weighted prevalence (95% CI)", title = "Obesity prevalence") + supp_theme()
fig1 <- (p1a | p1b) / (p1c | p1d) + plot_annotation(tag_levels = "a")
add_figure(fig1, "Figure_S1", 155)

# Supplementary Figure S2: all secondary outcome estimates.
s2 <- fread(file.path(tab14, "secondary_fpc_models.csv"))[analysis == "complete_case_primary"]
assert_true(nrow(s2) == 12L, "S2 requires exactly 12 complete-case estimates")
s2[, reference := fifelse(outcome == "obesity", 1, 0)]
s2[outcome == "whtr", c("estimate", "lower_95", "upper_95") := lapply(.SD, function(x) x * 100), .SDcols = c("estimate", "lower_95", "upper_95")]
s2[, fpc := factor(term, levels = fpc_levels, labels = fpc_labels)]
s2_n <- s2[, .(n_model = unique(n_model)), by = outcome]
assert_true(all(lengths(s2[, .(list(unique(n_model))), by = outcome]$V1) == 1L), "S2 has inconsistent outcome-specific n")
s2_facet_labels <- setNames(sprintf("%s (n=%s)", outcome_labels[s2_n$outcome], comma(s2_n$n_model)), s2_n$outcome)
s2[, outcome_f := factor(outcome, levels = names(outcome_labels), labels = s2_facet_labels[names(outcome_labels)])]
assert_interval(s2, label = "S2 intervals")
write_source_csv(s2, source_dir, "Figure_S2_source_data.csv")
p2 <- ggplot(s2, aes(estimate, fpc, colour = term)) +
  geom_vline(data = unique(s2[, .(outcome_f, reference)]), aes(xintercept = reference), inherit.aes = FALSE, colour = "#777777", linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y", width = 0.14, linewidth = 0.55) +
  geom_point(size = 2.1, shape = 21, fill = "white", stroke = 0.65) +
  facet_wrap(~outcome_f, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = supplementary_palette[fpc_levels], guide = "none") +
  labs(x = "Adjusted association per 1-SD higher fPC score (95% CI)", y = NULL,
       title = "Continuous rest–activity dimensions and secondary adiposity outcomes",
       subtitle = "Survey-weighted complete-case models; all four frozen fPCs entered jointly") + supp_theme()
add_figure(p2, "Figure_S2", 92)

# Supplementary Figure S3: GMM-DXA secondary analysis and classification uncertainty.
rf <- fread(file.path(tab, "tableS_gmm_dxa_reference_contrasts.csv"))[profile_a == 2L | profile_b == 2L]
gl <- fread(file.path(tab, "tableS_gmm_dxa_global_tests.csv"))
rf[, `:=`(
  profile = fifelse(profile_b == 2L, profile_a, profile_b),
  profile_label = fifelse(profile_b == 2L, label_a, label_b),
  estimate = fifelse(profile_b == 2L, estimate, -estimate),
  lower_95 = fifelse(profile_b == 2L, lower_95, -upper_95),
  upper_95 = fifelse(profile_b == 2L, upper_95, -lower_95)
)]
analysis_order <- c("modal_complete_case", "modal_pmax_ge_070", "posterior_probability_soft", "pseudo_class_200")
analysis_labels <- c(
  modal_complete_case = "Modal class",
  modal_pmax_ge_070 = "Modal, posterior ≥0.70",
  posterior_probability_soft = "Posterior-probability model",
  pseudo_class_200 = "Pseudo-class (200 draws)"
)
profile_labels <- c(low_amplitude_late_timed = "Low amplitude–late timed", high_amplitude_later_timed = "High amplitude–later timed")
dxa_labels <- c(total_fat = "Total body fat", trunk_fat = "Trunk fat")
rf[, analysis_f := factor(analysis, levels = rev(analysis_order), labels = rev(analysis_labels[analysis_order]))]
rf[, outcome_f := factor(outcome, levels = names(dxa_labels), labels = dxa_labels)]
rf[, profile_f := factor(profile_label, levels = names(profile_labels), labels = profile_labels)]
gl[, analysis_f := factor(analysis, levels = rev(analysis_order), labels = rev(analysis_labels[analysis_order]))]
gl[, outcome_f := factor(outcome, levels = names(dxa_labels), labels = dxa_labels)]
ari <- fread(file.path(qc, "stage5_gmm_stability_v2", "gmm_psu_bootstrap_all_candidates_v2.csv"))[candidate_key == "3_VVE" & success == TRUE]
assert_true(nrow(ari) == 200L && all(ari$ari >= 0 & ari$ari <= 1), "Selected 3-VVE ARI bootstrap is incomplete or invalid")
ari_median <- median(ari$ari)
write_source_csv(rf, source_dir, "Figure_S3_reference_contrasts.csv")
write_source_csv(gl, source_dir, "Figure_S3_global_tests.csv")
write_source_csv(ari, source_dir, "Figure_S3_ari_distribution.csv")

p3a <- ggplot(rf, aes(estimate, analysis_f, colour = profile_f)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y", width = 0.12, position = position_dodge(width = 0.45), linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.45), size = 2) + facet_wrap(~outcome_f, nrow = 1) +
  scale_colour_manual(values = c("Low amplitude–late timed" = "#3B6FB6", "High amplitude–later timed" = "#009E73")) +
  labs(x = "Adjusted difference from intermediate-amplitude reference (percentage points)", y = NULL, colour = NULL, title = "Reference-profile contrasts") +
  supp_theme() + theme(legend.position = "top")
p3b <- ggplot(gl, aes(p_holm, analysis_f, colour = outcome_f, shape = outcome_f)) +
  geom_vline(xintercept = 0.05, colour = "#777777", linetype = 2, linewidth = 0.4) + geom_point(size = 2.1) +
  annotate("text", x = .05, y = Inf, label = "0.05", vjust = 1.25, hjust = 0, size = TEXT_SIZE_MM, colour = "#555555") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
  scale_colour_manual(values = c("Total body fat" = "#6A51A3", "Trunk fat" = "#D95F02")) +
  labs(x = "Holm-adjusted global P value", y = NULL, colour = NULL, shape = NULL, title = "Global tests") + supp_theme() + theme(legend.position = "top")
p3c <- ggplot(ari, aes(ari)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "#7B8FA1", colour = "white") +
  geom_vline(xintercept = 0.70, linetype = 2, colour = "#B33A3A", linewidth = 0.6) +
  geom_vline(xintercept = ari_median, colour = "#1F5F5B", linewidth = 0.6) +
  annotate("text", x = 0.03, y = Inf, vjust = 1.25, hjust = 0, size = TEXT_SIZE_MM,
           label = sprintf("3-VVE, 200 stratified-PSU replicates\nmedian ARI = %.3f; 0.70 gate shown dashed", ari_median)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
  labs(x = "Adjusted Rand index", y = "Bootstrap replicates", title = "Classification uncertainty") + supp_theme()
fig3 <- (p3a / (p3b | p3c)) + plot_layout(heights = c(1.35, 1)) +
  plot_annotation(tag_levels = "a", title = "GMM–DXA secondary analysis",
                  subtitle = "Classification uncertainty: uncertainty-aware estimates and the full 3-VVE ARI distribution")
add_figure(fig3, "Figure_S3", 175)

# Supplementary Figure S4: sex heterogeneity.
sx_primary <- fread(file.path(tab, "sex_marginal_slopes.csv"))[analysis == "complete_case_primary_interaction"]
setnames(sx_primary, "fpc", "term")
sx_primary[, `:=`(fpc = factor(term, levels = fpc_levels, labels = fpc_labels), sex = factor(sex, levels = c("Male", "Female")), outcome_f = factor(outcome, levels = names(dxa_labels), labels = dxa_labels))]
sx_secondary <- fread(file.path(tab14, "secondary_stratified_fpc_estimates.csv"))[group == "sex"]
sx_secondary[outcome == "whtr", c("estimate", "lower_95", "upper_95") := lapply(.SD, function(x) x * 100), .SDcols = c("estimate", "lower_95", "upper_95")]
sx_secondary[, `:=`(fpc = factor(term, levels = fpc_levels, labels = fpc_labels), sex = factor(level, levels = c("Male", "Female")), outcome_f = factor(outcome, levels = names(outcome_labels), labels = outcome_labels))]
tests_primary <- fread(file.path(tab, "sex_interaction_joint_tests.csv"))[analysis == "complete_case_primary_interaction", .(family = "Primary DXA", outcome, numerator_df, denominator_df, p_raw, p_adjusted = p_holm)]
tests_secondary <- fread(file.path(tab14, "secondary_interaction_joint_tests.csv"))[group == "sex", .(family = "Secondary adiposity", outcome, numerator_df, denominator_df, p_raw, p_adjusted = p_fdr_bh)]
tests_s4 <- rbindlist(list(tests_primary, tests_secondary), fill = TRUE)
tests_s4[, outcome_label := fifelse(outcome %in% names(dxa_labels), dxa_labels[outcome], outcome_labels[outcome])]
assert_true(all(tests_s4$numerator_df == 4L) && all(is.finite(tests_s4$p_adjusted)), "S4 joint interaction tests are invalid")
write_source_csv(sx_primary, source_dir, "Figure_S4_primary_sex_estimates.csv")
write_source_csv(sx_secondary, source_dir, "Figure_S4_secondary_sex_estimates.csv")
write_source_csv(tests_s4, source_dir, "Figure_S4_joint_interaction_tests.csv")

p4a <- ggplot(sx_primary, aes(estimate, fpc, colour = sex, shape = sex)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y", width = 0.12, position = position_dodge(width = .48), linewidth = .5) +
  geom_point(position = position_dodge(width = .48), size = 2) + facet_wrap(~outcome_f, nrow = 1) +
  scale_colour_manual(values = supplementary_palette[c("Male", "Female")]) +
  labs(x = "Sex-specific adjusted difference (percentage points; 95% CI)", y = NULL, colour = NULL, shape = NULL, title = "Primary DXA outcomes") + supp_theme() + theme(legend.position = "top")
p4b <- ggplot(sx_secondary, aes(estimate, fpc, colour = sex, shape = sex)) +
  geom_vline(data = unique(sx_secondary[, .(outcome_f, reference = fifelse(outcome == "obesity", 1, 0))]), aes(xintercept = reference), inherit.aes = FALSE, colour = "#777777", linetype = 2, linewidth = 0.4) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y", width = 0.12, position = position_dodge(width = .48), linewidth = .5) +
  geom_point(position = position_dodge(width = .48), size = 2) + facet_wrap(~outcome_f, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = supplementary_palette[c("Male", "Female")]) +
  labs(x = "Sex-specific adjusted association (95% CI)", y = NULL, colour = NULL, shape = NULL, title = "Secondary adiposity outcomes") + supp_theme() + theme(legend.position = "top")
p4c <- ggplot(tests_s4, aes(p_adjusted, reorder(outcome_label, p_adjusted), colour = family)) +
  geom_vline(xintercept = .05, colour = "#777777", linetype = 2, linewidth = .4) + geom_point(size = 2.2) +
  geom_text(aes(label = sprintf("df=%d; P=%s", numerator_df, format.pval(p_adjusted, digits = 2, eps = .001))), hjust = -0.08, size = TEXT_SIZE_MM, show.legend = FALSE) +
  scale_x_continuous(limits = c(0, max(.20, max(tests_s4$p_adjusted) * 1.32)), expand = expansion(mult = c(0, .02))) +
  labs(x = "Multiplicity-adjusted joint interaction P value", y = NULL, colour = NULL,
       title = "Prespecified four-df joint interaction tests",
       subtitle = "Sex-specific estimates are descriptive; heterogeneity inference rests on these joint tests") + supp_theme() + theme(legend.position = "top")
fig4 <- p4a / p4b / p4c + plot_layout(heights = c(1, 1, .78)) + plot_annotation(tag_levels = "a")
add_figure(fig4, "Figure_S4", 210)

# Supplementary Figure S5: primary and secondary sensitivity diagnostics.
normalise_model <- function(path, group, analysis_col = "analysis") {
  d <- fread(path)
  if ("scenario" %in% names(d)) setnames(d, "scenario", "analysis")
  d[, group := group]
  d
}
primary_models <- rbindlist(list(
  normalise_model(file.path(tab, "table2_primary_fpca_models.csv"), "Primary / MI"),
  normalise_model(file.path(tab, "sensitivity_accelerometer_fpca_models.csv"), "Wear-time / valid-day"),
  normalise_model(file.path(tab, "sensitivity_accelerometer_transform_smoothing_models.csv"), "Transform / smoothing"),
  normalise_model(file.path(tab, "sensitivity_covariate_encoding_fpca_models.csv"), "Covariate encoding"),
  normalise_model(file.path(tab, "sensitivity_influence_age_fpca_models.csv"), "Influence / age"),
  normalise_model(file.path(tab, "sensitivity_selection_weighted_fpca_models.csv"), "Selection weighting")
), fill = TRUE)
primary_fpc1 <- primary_models[term == "fpc_svy_z1"]
primary_fpc1[, scenario_id := paste(group, analysis, sep = ": ")]
primary_fpc1[, scenario_id := factor(scenario_id, levels = rev(unique(scenario_id)))]
primary_fpc1[, outcome_f := factor(outcome, levels = names(dxa_labels), labels = dxa_labels)]
assert_interval(primary_fpc1, label = "S5 primary fPC1 intervals")

normalise_joint <- function(path, group) {
  d <- fread(path)
  if ("scenario" %in% names(d)) setnames(d, "scenario", "analysis")
  pcol <- intersect(c("p_holm", "p_holm_within_target", "p_fdr_bh"), names(d))[1L]
  assert_true(length(pcol) == 1L && !is.na(pcol), paste("No adjusted P column in", basename(path)))
  d[, `:=`(group = group, p_adjusted = get(pcol), adjustment_field = pcol)]
  d
}
primary_joint <- rbindlist(list(
  normalise_joint(file.path(tab, "table2_primary_fpca_joint_tests.csv"), "Primary / MI"),
  normalise_joint(file.path(tab, "sensitivity_accelerometer_fpca_joint_tests.csv"), "Wear-time / valid-day"),
  normalise_joint(file.path(tab, "sensitivity_accelerometer_transform_smoothing_joint_tests.csv"), "Transform / smoothing"),
  normalise_joint(file.path(tab, "sensitivity_covariate_encoding_joint_tests.csv"), "Covariate encoding"),
  normalise_joint(file.path(tab, "sensitivity_influence_age_fpca_joint_tests.csv"), "Influence / age"),
  normalise_joint(file.path(tab, "sensitivity_selection_weighted_fpca_joint_tests.csv"), "Selection weighting")
), fill = TRUE)
primary_joint[, scenario_id := factor(paste(group, analysis, sep = ": "), levels = levels(primary_fpc1$scenario_id))]
primary_joint[, outcome_f := factor(outcome, levels = names(dxa_labels), labels = dxa_labels)]

secondary_signal <- fread(file.path(tab14, "figure5_sensitivity_signal_data.csv"))
secondary_signal[, fpc := factor(term, levels = fpc_levels, labels = fpc_labels)]
secondary_signal[, outcome_f := factor(outcome, levels = names(outcome_labels), labels = c("BMI-z", "WHtR ×100", "Obesity PR"))]
secondary_signal[, analysis_f := factor(analysis_label, levels = rev(unique(analysis_label)))]
primary_w <- fread(file.path(qc, "stage8_selection_weights", "stage8_selection_weight_diagnostics.csv"))[, .(family = "Primary DXA", outcome, base_kish, weighted_kish = adjusted_kish)]
secondary_w <- fread(file.path(qc, "stage14_secondary_outcomes", "secondary_selection_weight_diagnostics.csv"))[, .(family = "Secondary adiposity", outcome, base_kish, weighted_kish = ipw_kish)]
weight_diag <- rbindlist(list(primary_w, secondary_w), fill = TRUE)
weight_outcome_labels <- c(total_fat = "Total", trunk_fat = "Trunk", bmiz = "BMI-z", whtr = "WHtR", obesity = "Obes.")
weight_diag[, outcome_label := weight_outcome_labels[outcome]]
weight_long <- melt(weight_diag, id.vars = c("family", "outcome", "outcome_label"), measure.vars = c("base_kish", "weighted_kish"), variable.name = "weighting", value.name = "kish_n")
weight_long[, family_short := factor(family, levels = c("Primary DXA", "Secondary adiposity"), labels = c("DXA", "Secondary"))]
write_source_csv(primary_fpc1, source_dir, "Figure_S5_primary_fpc1_scenarios.csv")
write_source_csv(primary_joint, source_dir, "Figure_S5_primary_joint_tests.csv")
write_source_csv(secondary_signal, source_dir, "Figure_S5_secondary_signal_matrix.csv")
write_source_csv(weight_long, source_dir, "Figure_S5_selection_weight_diagnostics.csv")

p5a <- ggplot(primary_fpc1, aes(estimate, scenario_id, colour = outcome)) +
  geom_vline(xintercept = 0, colour = "#777777", linetype = 2, linewidth = .4) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y", width = .1, linewidth = .45) +
  geom_point(size = 1.9) + facet_wrap(~outcome_f, nrow = 1) +
  scale_colour_manual(values = c(total_fat = "#6A51A3", trunk_fat = "#D95F02"), guide = "none") +
  labs(x = "Primary fPC1 association (percentage points; 95% CI)", y = NULL,
       title = "Primary-result sensitivity scenarios",
       subtitle = "Includes minimum-days-3, log1p and selection-weighted/IPW variants") + supp_theme()
p5b <- ggplot(primary_joint[!is.na(scenario_id)], aes(outcome_f, scenario_id, fill = p_adjusted)) +
  geom_tile(colour = "white", linewidth = .3) +
  geom_text(aes(label = format.pval(p_adjusted, digits = 3, eps = .001)), size = TEXT_SIZE_MM) +
  scale_fill_gradient(low = "#315C6E", high = "#F3F3F3", limits = c(0, 1), guide = "none") +
  labs(x = NULL, y = NULL, title = "Adjusted joint P") + supp_theme() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p5c <- ggplot(secondary_signal, aes(fpc, analysis_f, fill = signal)) +
  geom_tile(colour = "white", linewidth = .25) + facet_wrap(~outcome_f, nrow = 1) +
  scale_fill_gradient2(low = "#3B6EA8", mid = "#F7F7F7", high = "#B76E50", midpoint = 0, limits = c(-4, 4), oob = squish, name = "Estimate / SE") +
  scale_x_discrete(labels = setNames(as.character(1:4), paste0("fPC",1:4))) +
  labs(x = "fPC", y = NULL, title = "Secondary-result sensitivity matrix", subtitle = "Signed standardized signal; no significance-based selection") + supp_theme() + theme(legend.position = "top")
p5d <- ggplot(weight_long, aes(outcome_label, kish_n, fill = weighting)) +
  geom_col(position = position_dodge(width = .72), width = .64) + facet_wrap(~family_short, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c(base_kish = "#AAB4BE", weighted_kish = "#315C6E"), guide = "none") +
  labs(x = NULL, y = "Kish effective sample size", fill = NULL,
       title = "Kish ESS\nLight=base; dark=IPW") + supp_theme() +
  theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1))
top5 <- (p5a | p5b) + plot_layout(widths = c(1.55, .85))
bottom5 <- (p5c | p5d) + plot_layout(widths = c(1.55, .85))
fig5 <- top5 / bottom5 + plot_layout(heights = c(1.5, 1)) + plot_annotation(tag_levels = "a")
add_figure(fig5, "Figure_S5", 245)

# Supplementary Figure S6: weekday-weekend stability and Stage 13 failure gates.
stage13 <- file.path(root, "results", "stage13_weekday_weekend_metrics")
stage13_contract <- read_yaml(file.path(root, "config", "stage13_weekday_weekend_metrics_contract.yml"))
loading_gate <- as.numeric(stage13_contract$acceptance_gates$component_loading_abs_correlation_minimum)
assert_true(length(loading_gate) == 1L && is.finite(loading_gate) && loading_gate > 0 && loading_gate < 1,
            "Stage 13 loading-correlation gate is invalid")
curve13 <- fread(file.path(stage13, "survey_weighted_weekday_weekend_curves.csv"))
stab13 <- fread(file.path(stage13, "weekday_weekend_fpca_stability.csv"))
checks13 <- fread(file.path(stage13, "stage13_validation_checks.csv"))
status13 <- fromJSON(file.path(stage13, "stage13_validation_manifest.json"))
assert_true(identical(status13$status, "REVIEW_REQUIRED"), "Stage 13 status unexpectedly changed")
assert_true(identical(as.character(status13$timing_metrics_withheld), "delta_peak_time_h"), "Stage 13 withheld metric unexpectedly changed")
gate_rows <- checks13[severity == "scientific_stability" | check == "paired_sample_gate"]
gate_rows[, `:=`(status = status13$status, paired_n = status13$paired_n, withheld_metric = as.character(status13$timing_metrics_withheld), gate_pass = as.logical(pass))]
write_source_csv(curve13, source_dir, "Figure_S6_weighted_curves.csv")
write_source_csv(stab13, source_dir, "Figure_S6_fpca_stability.csv")
write_source_csv(gate_rows, source_dir, "Figure_S6_gate_status.csv")

p6a <- ggplot(curve13[period %in% c("weekday", "weekend")], aes(time_h, estimate, colour = period, fill = period)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = .14, colour = NA) + geom_line(linewidth = .6) +
  scale_colour_manual(values = supplementary_palette[c("weekday", "weekend")], labels = c(weekday = "Weekday", weekend = "Weekend")) +
  scale_fill_manual(values = supplementary_palette[c("weekday", "weekend")], labels = c(weekday = "Weekday", weekend = "Weekend")) +
  scale_x_continuous(breaks = seq(0, 24, 4)) + labs(x = "Clock time (h)", y = "Survey-weighted mean MIMS", colour = NULL, fill = NULL, title = "Weekday and weekend mean curves") + supp_theme() + theme(legend.position = "top")
p6b <- ggplot(curve13[period == "delta"], aes(time_h, estimate)) +
  geom_hline(yintercept = 0, colour = "#777777", linetype = 2, linewidth = .4) + geom_ribbon(aes(ymin = lower_95, ymax = upper_95), fill = "#B8B8B8", alpha = .45) + geom_line(colour = supplementary_palette[["delta"]], linewidth = .6) +
  scale_x_continuous(breaks = seq(0, 24, 4)) + labs(x = "Clock time (h)", y = "Weekend − weekday MIMS", title = "Paired difference curve") + supp_theme()
stab_long <- melt(stab13, id.vars = c("period", "component", "maximum_subspace_angle_degrees"), measure.vars = c("loading_correlation", "score_correlation_weighted"), variable.name = "metric", value.name = "correlation")
p6c <- ggplot(stab_long, aes(correlation, component, colour = period, shape = metric)) +
  geom_vline(xintercept = loading_gate, colour = "#B33A3A", linetype = 2, linewidth = .45) + geom_point(size = 2.1, position = position_dodge(width = .4)) +
  scale_colour_manual(values = supplementary_palette[c("weekday", "weekend")], labels = c(weekday = "Weekday", weekend = "Weekend")) +
  scale_shape_manual(values = c(loading_correlation = 16, score_correlation_weighted = 17), labels = c("Loading correlation", "Weighted score correlation")) +
  scale_x_continuous(limits = c(0, 1)) + labs(x = sprintf("Correlation (%.2f gate shown dashed)", loading_gate), y = NULL, colour = NULL, shape = NULL, title = "Component stability") + supp_theme() + theme(legend.position = "top")
angles <- unique(stab13[, .(period, maximum_subspace_angle_degrees)])
p6d <- ggplot(angles, aes(maximum_subspace_angle_degrees, period, colour = period)) +
  geom_vline(xintercept = 35, colour = "#B33A3A", linetype = 2, linewidth = .45) + geom_point(size = 2.4) +
  scale_colour_manual(values = supplementary_palette[c("weekday", "weekend")], guide = "none") +
  scale_x_continuous(limits = c(0, max(55, max(angles$maximum_subspace_angle_degrees) * 1.1))) +
  labs(x = "Maximum subspace angle (degrees; 35° gate)", y = NULL, title = "Subspace stability") + supp_theme()
gate_table <- data.table(
  Metric = c("Minimum |loading correlation|", "Maximum subspace angle"),
  Criterion = c(sprintf("≥ %.2f", loading_gate), "≤ 35°"),
  Observed = c(
    sprintf("%.3f", min(abs(stab13$loading_correlation), na.rm = TRUE)),
    sprintf("%.3f°", max(stab13$maximum_subspace_angle_degrees, na.rm = TRUE))
  ),
  Status = c("FAIL", "FAIL"),
  y = c(2, 1)
)
assert_true(all(!gate_rows[severity == "scientific_stability"]$gate_pass), "S6e gate table requires the two frozen Stage 13 failures")
gate_headers <- data.table(x = c(0.72, 2.42, 3.22, 4.05), label = c("Metric", "Criterion", "Observed", "Status"))
p6e <- ggplot(gate_table, aes(y = y)) +
  geom_tile(aes(x = 4.05, fill = Status), width = .72, height = .62, colour = "#B36B00", linewidth = .35) +
  geom_hline(yintercept = c(.5, 1.5, 2.5), colour = "#D6D6D6", linewidth = .3) +
  geom_text(aes(x = .72, label = Metric), hjust = 0, size = TEXT_SIZE_MM) +
  geom_text(aes(x = 2.42, label = Criterion), size = TEXT_SIZE_MM) +
  geom_text(aes(x = 3.22, label = Observed), size = TEXT_SIZE_MM) +
  geom_text(aes(x = 4.05, label = Status), colour = "white", fontface = "bold", size = TEXT_SIZE_MM) +
  geom_text(data = gate_headers, aes(x = x, y = 2.85, label = label), inherit.aes = FALSE,
            hjust = c(0, .5, .5, .5), fontface = "bold", size = TEXT_SIZE_MM) +
  annotate("text", x = .72, y = .15, hjust = 0, size = TEXT_SIZE_MM,
           label = sprintf("Overall: REVIEW_REQUIRED   |   Paired n = %s   |   Withheld: delta_peak_time_h", comma(status13$paired_n))) +
  scale_fill_manual(values = c(FAIL = "#B36B00"), guide = "none") +
  coord_cartesian(xlim = c(.55, 4.45), ylim = c(0, 3.05), clip = "off") +
  labs(title = "Stage 13 gate decisions") + supp_theme() +
  theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(), panel.grid = element_blank())
fig6 <- (p6a | p6b) / (p6c | p6d) / p6e + plot_layout(heights = c(1, 1, .75)) +
  plot_annotation(tag_levels = "a", subtitle = "Failed stability gates are displayed as results; they are not suppressed or converted to PASS")
add_figure(fig6, "Figure_S6", 215)

# Supplementary Figure S7: exploratory nonlinear adjusted curves for secondary outcomes.
s6_contract <- read_yaml(file.path(root, "config", "stage6_covariate_mi_contract_2026-08-27.yml"))
base_rhs <- stage14_rhs(s6_contract)
specs <- list(
  bmiz = list(y = "bmi_z_cdc2000", domain = "domain_bmiz_cc", family = gaussian(), exp = FALSE),
  whtr = list(y = "whtr", domain = "domain_whtr_cc", family = gaussian(), exp = FALSE),
  obesity = list(y = "obesity_official", domain = "domain_obesity_cc", family = quasipoisson(link = "log"), exp = TRUE)
)
nonlin_tests <- fread(file.path(tab14, "secondary_nonlinearity_tests.csv"))
curve_rows <- list()
curve_i <- 0L
for (outcome in names(specs)) {
  sp <- specs[[outcome]]
  for (term in fpc_levels) {
    domain_data <- f[get(sp$domain) == TRUE]
    basis_spec <- make_nonlinear_basis_spec(domain_data[[term]], domain_data$WTMEC4YR)
    basis <- apply_nonlinear_basis(f[[term]], basis_spec, paste0(term, "_basis"))
    basis_cols <- colnames(basis)
    f[, (basis_cols) := as.data.table(basis)]
    design_all <- stage14_design(f)
    design_domain <- design_all[design_all$variables[[sp$domain]] %in% TRUE, ]
    rhs <- paste(base_rhs, paste(basis_cols, collapse = " + "), sep = " + ")
    model <- svyglm(as.formula(paste(sp$y, "~", rhs)), design_domain, family = sp$family)
    stage14_assert_model(model, paste("S7", outcome, term))
    model_data <- as.data.frame(model$survey.design$variables)
    sampling_weights <- weights(model$survey.design, type = "sampling")
    limits <- stage14_weighted_quantile(model_data[[term]], sampling_weights, c(.025, .975))
    grid <- seq(limits[1], limits[2], length.out = 61)
    coefficients <- coef(model)
    covariance <- vcov(model)
    crit <- qt(.975, model$df.residual)
    rows <- rbindlist(lapply(grid, function(value) {
      newdata <- model_data
      newdata[[term]] <- value
      new_basis <- apply_nonlinear_basis(newdata[[term]], basis_spec, paste0(term, "_basis"))
      newdata[, basis_cols] <- new_basis
      X <- model.matrix(delete.response(terms(model)), newdata, contrasts.arg = model$contrasts, xlev = model$xlevels)
      X <- X[, names(coefficients), drop = FALSE]
      eta <- as.numeric(X %*% coefficients)
      if (sp$exp) {
        mu_i <- exp(eta)
        estimate <- weighted.mean(mu_i, sampling_weights)
        gradient <- colSums((sampling_weights * mu_i) * X) / sum(sampling_weights)
      } else {
        estimate <- weighted.mean(eta, sampling_weights)
        gradient <- colSums(sampling_weights * X) / sum(sampling_weights)
      }
      se <- sqrt(as.numeric(t(gradient) %*% covariance %*% gradient))
      data.table(outcome = outcome, term = term, fpc_value = value, predicted = estimate,
                 lower_95 = estimate - crit * se, upper_95 = estimate + crit * se,
                 score_lower = limits[1], score_upper = limits[2], n_model = nrow(model_data), residual_df = model$df.residual)
    }))
    if (outcome == "whtr") rows[, c("predicted", "lower_95", "upper_95") := lapply(.SD, function(x) x * 100), .SDcols = c("predicted", "lower_95", "upper_95")]
    if (outcome == "obesity") rows[, `:=`(predicted = pmin(pmax(predicted, 0), 1), lower_95 = pmin(pmax(lower_95, 0), 1), upper_95 = pmin(pmax(upper_95, 0), 1))]
    curve_i <- curve_i + 1L
    curve_rows[[curve_i]] <- rows
  }
}
s7 <- rbindlist(curve_rows)
s7 <- merge(s7, nonlin_tests[, .(outcome, term = fpc, nonlinearity_df = numerator_df, nonlinearity_p_raw = p_raw, nonlinearity_p_fdr_bh = p_fdr_bh)], by = c("outcome", "term"), all.x = TRUE)
s7[, fpc := factor(term, levels = fpc_levels, labels = fpc_labels)]
s7[, outcome_f := factor(outcome, levels = names(outcome_labels), labels = c("BMI-z", "WHtR ×100", "Obesity prevalence"))]
assert_true(nrow(unique(s7[, .(outcome, term)])) == 12L, "S7 does not contain all 12 outcome-fPC curves")
assert_interval(s7, estimate = "predicted", label = "S7 curve intervals")
write_source_csv(s7, source_dir, "Figure_S7_curve_data.csv")
write_source_csv(nonlin_tests, source_dir, "Figure_S7_nonlinearity_tests.csv")
p7_annotation <- unique(s7[, .(
  outcome_f = outcome_f[1L], fpc = fpc[1L],
  fpc_value = score_lower,
  predicted = max(upper_95),
  label = sprintf("Nonlinearity FDR P=%s", format.pval(nonlinearity_p_fdr_bh[1L], digits = 2, eps = .001))
), by = .(outcome, term)])
p7 <- ggplot(s7, aes(fpc_value, predicted, colour = term, fill = term)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95), alpha = .14, colour = NA) + geom_line(linewidth = .6) +
  geom_text(data = p7_annotation, aes(fpc_value, predicted, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = TEXT_SIZE_MM, colour = "#303030") +
  facet_grid(outcome_f ~ fpc, scales = "free_y") + scale_colour_manual(values = supplementary_palette[fpc_levels], guide = "none") + scale_fill_manual(values = supplementary_palette[fpc_levels], guide = "none") +
  labs(x = "Frozen fPC score (survey-standardized units)", y = "Adjusted marginal prediction",
       title = "Exploratory nonlinear adjusted curves for secondary adiposity outcomes",
       subtitle = "Natural-spline models; curves span survey-weighted 2.5th–97.5th percentiles; nonlinearity tests are reported in source data") +
  supp_theme() + theme(strip.text.y = element_text(size = 7, angle = 0))
add_figure(p7, "Figure_S7", 215)

# Finalize isolated build and hash manifest.
manifest <- rbindlist(manifest_rows)
manifest[, path := sub(normalizePath(figure_dir, winslash = "/", mustWork = FALSE), normalizePath(figure_final, winslash = "/", mustWork = FALSE), path, fixed = TRUE)]
source_files <- list.files(source_dir, full.names = TRUE, recursive = TRUE)
source_manifest <- data.table(
  file = basename(source_files),
  relative_path = file.path("source_data", basename(source_files)),
  bytes = as.numeric(file.info(source_files)$size),
  sha256 = vapply(source_files, sha256_file, character(1))
)
fwrite(manifest, file.path(result_dir, "supplementary_figure_manifest.csv"))
fwrite(source_manifest, file.path(result_dir, "supplementary_source_manifest.csv"))
write_yaml(list(
  status = "BUILT_PENDING_INDEPENDENT_VALIDATION",
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  source_commit = system2("git", c("-C", root, "rev-parse", "HEAD"), stdout = TRUE),
  font_floor_pt = FONT_FLOOR_PT,
  figures = paste0("S", 1:7),
  output_formats = as.list(sub("^\\.", "", OUTPUT_FORMATS)),
  scientific_disclosures = list(
    gmm = "secondary; classification uncertainty shown",
    sex = "descriptive subgroup estimates; joint interaction inference",
    stage13 = "REVIEW_REQUIRED; delta_peak_time_h withheld",
    nonlinear = "exploratory"
  )
), file.path(result_dir, "build_manifest.yml"))
assert_true(file.rename(figure_dir, figure_final), "Could not finalize figure directory")
assert_true(file.rename(result_dir, result_final), "Could not finalize result directory")
cat("SUPPLEMENTARY_FIGURES_V3_BUILD_PASS\n")
