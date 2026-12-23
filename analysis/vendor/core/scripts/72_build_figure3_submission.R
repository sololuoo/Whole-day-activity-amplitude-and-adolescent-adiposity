#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
source(file.path(root, "scripts", "stage4_utils.R"))
options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(svglite)
  library(ragg)
  library(yaml)
})

fail <- function(...) stop(paste0(...), call. = FALSE)
assert_true <- function(ok, message) if (!isTRUE(ok)) fail(message)
ct <- read_yaml(file.path(root, "config", "submission_integration_contract_v1.yml"))

required_inputs <- c(
  "results/tables/table2_primary_fpca_models.csv",
  "results/tables/table2_primary_fpca_joint_tests.csv",
  "results/tables/sex_interaction_models.csv",
  "results/tables/sex_interaction_joint_tests.csv",
  "results/tables/sex_marginal_slopes.csv",
  "results/tables/tableS_gmm_dxa_adjusted_means.csv",
  "results/tables/tableS_gmm_dxa_global_tests.csv",
  "results/tables/tableS_gmm_dxa_pairwise_differences.csv",
  "results/tables/tableS_gmm_dxa_reference_contrasts.csv"
)
for (rel in required_inputs) {
  assert_true(identical(sha256_file(file.path(root, rel)), as.character(ct$input_sha256[[rel]])),
              paste0("Frozen input hash mismatch: ", rel))
}

primary <- fread(file.path(root, "results", "tables", "table2_primary_fpca_models.csv"))[
  analysis == "complete_case_primary"]
primary_joint <- fread(file.path(root, "results", "tables", "table2_primary_fpca_joint_tests.csv"))[
  analysis == "complete_case_primary"]
sex_slopes <- fread(file.path(root, "results", "tables", "sex_marginal_slopes.csv"))[
  analysis == "complete_case_primary_interaction"]
sex_joint <- fread(file.path(root, "results", "tables", "sex_interaction_joint_tests.csv"))[
  analysis == "complete_case_primary_interaction"]
assert_true(nrow(primary) == 8L && nrow(primary_joint) == 2L, "Primary Figure 3 input dimensions changed")
assert_true(nrow(sex_slopes) == 16L && nrow(sex_joint) == 2L, "Sex-specific Figure 3 input dimensions changed")

primary[, `:=`(
  panel = "a", fpc = term, sex = NA_character_, p_adjusted = p_fdr_bh,
  p_adjustment = "BH FDR across eight primary component tests"
)]
primary[primary_joint, on = .(outcome),
        `:=`(joint_p_raw = i.p_raw, joint_p_holm = i.p_holm)]

domain_lookup <- primary_joint[, .(outcome, n_domain)]
sex_slopes[, `:=`(
  panel = "b", p_adjusted = p_fdr_bh,
  p_adjustment = "BH FDR across 16 complete-case sex-specific slopes"
)]
sex_slopes[sex_joint, on = .(outcome),
           `:=`(joint_p_raw = i.p_raw, joint_p_holm = i.p_holm, n_model = i.n_model)]
sex_slopes[domain_lookup, on = .(outcome), n_domain := i.n_domain]

source_columns <- c("panel", "analysis", "outcome", "fpc", "sex", "estimate", "se",
                    "lower_95", "upper_95", "p_raw", "p_adjusted", "p_adjustment",
                    "joint_p_raw", "joint_p_holm", "n_domain", "n_model")
figure_source <- rbindlist(list(primary[, ..source_columns], sex_slopes[, ..source_columns]),
                           use.names = TRUE, fill = TRUE)

fpc_levels <- paste0("fpc_svy_z", 4:1)
fpc_labels <- setNames(paste0("fPC", 4:1), fpc_levels)
outcome_names <- c(total_fat = "Total fat (%)", trunk_fat = "Trunk fat (%)")
facet_labels_a <- setNames(sprintf("%s\nJoint Holm P = %.4f", outcome_names[primary_joint$outcome],
                                   primary_joint$p_holm), primary_joint$outcome)
facet_labels_b <- setNames(sprintf("%s\nSex interaction Holm P = %.3f", outcome_names[sex_joint$outcome],
                                   sex_joint$p_holm), sex_joint$outcome)

primary[, `:=`(
  fpc_label = factor(fpc, levels = fpc_levels, labels = fpc_labels[fpc_levels]),
  outcome_f = factor(outcome, levels = c("total_fat", "trunk_fat")),
  fdr_group = factor(ifelse(p_adjusted < 0.05, "BH-FDR P < 0.05", "BH-FDR P ≥ 0.05"),
                     levels = c("BH-FDR P < 0.05", "BH-FDR P ≥ 0.05")),
  fdr_label = sprintf("FDR %.3f", p_adjusted)
)]
sex_slopes[, `:=`(
  fpc_label = factor(fpc, levels = fpc_levels, labels = fpc_labels[fpc_levels]),
  outcome_f = factor(outcome, levels = c("total_fat", "trunk_fat")),
  sex = factor(sex, levels = c("Male", "Female"))
)]

palette <- c(signal_blue = "#2C7FB8", neutral_dark = "#3D4650", neutral_mid = "#8A96A3",
             female_muted = "#9C7180", reference = "#737373")
theme_submission <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.32, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.32, colour = "#222222"),
      axis.title = element_text(size = 7),
      axis.text = element_text(size = 6.5, colour = "#252525"),
      strip.background = element_blank(),
      strip.text = element_text(size = 7, face = "bold", lineheight = 1.05),
      legend.title = element_blank(),
      legend.text = element_text(size = 6),
      legend.key.height = grid::unit(3, "mm"),
      plot.title = element_text(size = 8, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 6.5, colour = "#4D4D4D"),
      plot.tag = element_text(size = 8, face = "bold"),
      panel.spacing = grid::unit(5, "mm"),
      plot.margin = margin(2.5, 4, 2.5, 3, "mm")
    )
}

p_a <- ggplot(primary, aes(x = estimate, y = fpc_label)) +
  geom_vline(xintercept = 0, colour = palette[["reference"]], linewidth = 0.35, linetype = 2) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y",
                width = 0.14, linewidth = 0.55, colour = palette[["neutral_dark"]]) +
  geom_point(aes(fill = fdr_group), shape = 21, size = 2.2, stroke = 0.65,
             colour = palette[["neutral_dark"]]) +
  geom_text(aes(x = 1.35, label = fdr_label), hjust = 0, size = 2.1,
            colour = palette[["neutral_dark"]], family = "Arial") +
  facet_wrap(~outcome_f, nrow = 1, labeller = as_labeller(facet_labels_a)) +
  scale_fill_manual(values = c("BH-FDR P < 0.05" = palette[["signal_blue"]],
                               "BH-FDR P ≥ 0.05" = "white"), drop = FALSE) +
  scale_x_continuous(breaks = seq(-2, 2, 1)) +
  coord_cartesian(xlim = c(-2.1, 2.2), clip = "off") +
  labs(x = "Adjusted percentage-point difference per 1-SD higher fPC score (95% CI)",
       y = NULL, title = "Primary continuous rest–activity associations",
       subtitle = "Complete-case survey-weighted models; all four frozen fPCs entered jointly") +
  theme_submission() +
  theme(legend.position = "top", legend.justification = "left")

p_b <- ggplot(sex_slopes, aes(x = estimate, y = fpc_label, colour = sex, shape = sex)) +
  geom_vline(xintercept = 0, colour = palette[["reference"]], linewidth = 0.32, linetype = 2) +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95), orientation = "y",
                width = 0.12, linewidth = 0.42, position = position_dodge(width = 0.42)) +
  geom_point(size = 1.7, stroke = 0.55, fill = "white", position = position_dodge(width = 0.42)) +
  facet_wrap(~outcome_f, nrow = 1, labeller = as_labeller(facet_labels_b)) +
  scale_colour_manual(values = c(Male = palette[["neutral_mid"]], Female = palette[["female_muted"]])) +
  scale_shape_manual(values = c(Male = 21, Female = 24)) +
  scale_x_continuous(breaks = seq(-2, 2, 1)) +
  coord_cartesian(xlim = c(-2.15, 1.75), clip = "off") +
  labs(x = "Sex-specific adjusted percentage-point difference (95% CI)", y = NULL,
       title = "Sex-specific estimates",
       subtitle = "Subgroup estimates are descriptive; inference rests on the pre-specified four-df joint interaction test") +
  theme_submission() +
  theme(legend.position = "top", legend.justification = "left")

figure <- (p_a / p_b) +
  plot_layout(heights = c(1.22, 1), guides = "keep") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))

outdir <- file.path(root, "results", "manuscript_integration", "v1")
figdir <- file.path(root, "figures", "manuscript_integration", "v1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
fwrite(figure_source, file.path(outdir, "figure3_source_data.csv"), na = "")
write_yaml(ct$figure_contract, file.path(outdir, "figure3_contract.yml"))

legend <- sprintf(paste0(
  "# Figure 3 | Continuous rest–activity dimensions and DXA adiposity\n\n",
  "**a,** Survey-weighted complete-case estimates for total fat (n = %s; eligible domain n = %s) ",
  "and trunk fat (n = %s; eligible domain n = %s). Points show adjusted percentage-point differences per ",
  "1-SD higher frozen fPC score and bars show 95%% confidence intervals. Filled points indicate component-level ",
  "Benjamini–Hochberg false-discovery-rate P < 0.05. Outcome-level four-degree-of-freedom joint tests were ",
  "Holm-adjusted across the two primary outcomes. **b,** Sex-specific estimates from the corresponding ",
  "complete-case interaction models; bars show 95%% confidence intervals. Joint four-degree-of-freedom ",
  "fPC-by-sex interaction tests were Holm-adjusted across outcomes and did not support clear sex heterogeneity. ",
  "All models incorporated NHANES strata, primary sampling units and 4-year MEC examination weights. ",
  "Source data are provided in `figure3_source_data.csv`."),
  primary_joint[outcome == "total_fat", n_model], primary_joint[outcome == "total_fat", n_domain],
  primary_joint[outcome == "trunk_fat", n_model], primary_joint[outcome == "trunk_fat", n_domain])
writeLines(legend, file.path(outdir, "figure3_legend.md"), useBytes = TRUE)

base <- file.path(figdir, "figure3_primary_fpc_dxa")
width_mm = 183
height_mm = 126
assert_true(identical(as.numeric(ct$figure_contract$final_width_mm), width_mm), "Figure width differs from contract")
assert_true(identical(as.numeric(ct$figure_contract$final_height_mm), height_mm), "Figure height differs from contract")
w <- width_mm / 25.4
h <- height_mm / 25.4
svglite::svglite(paste0(base, ".svg"), width = w, height = h)
print(figure)
dev.off()
grDevices::cairo_pdf(paste0(base, ".pdf"), width = w, height = h, family = "Arial")
print(figure)
dev.off()
ragg::agg_png(paste0(base, ".png"), width = w, height = h, units = "in", res = 600,
              background = "white")
print(figure)
dev.off()
ragg::agg_tiff(paste0(base, ".tiff"), width = w, height = h, units = "in", res = 600,
               background = "white", compression = "lzw")
print(figure)
dev.off()

gmm_sources <- required_inputs[grepl("tableS_gmm_dxa_", required_inputs, fixed = TRUE)]
gmm_dir <- file.path(outdir, "supplementary_gmm")
dir.create(gmm_dir, recursive = TRUE, showWarnings = FALSE)
for (rel in gmm_sources) {
  ok <- file.copy(file.path(root, rel), file.path(gmm_dir, basename(rel)), overwrite = TRUE)
  assert_true(ok, paste0("Failed to preserve GMM supplementary table: ", rel))
}
placement <- list(
  decision = "supplementary",
  main_text_removed = TRUE,
  working_title = "Supplementary Table | GMM-DXA secondary analysis",
  final_numbering = "deferred_to_global_S1_S8_assembly",
  rationale = c(
    "The frozen continuous fPC analysis is the pre-specified primary exposure representation.",
    "GMM profiles are a translation layer and their DXA associations are secondary.",
    "Moving the table preserves the main-text evidence hierarchy without changing or refitting any model."
  ),
  preserved_source_files = as.list(setNames(file.path("results", "manuscript_integration", "v1",
                                                     "supplementary_gmm", basename(gmm_sources)),
                                                 basename(gmm_sources))),
  preserved_source_sha256 = as.list(setNames(vapply(file.path(root, gmm_sources), sha256_file, character(1)),
                                               basename(gmm_sources)))
)
write_yaml(placement, file.path(outdir, "gmm_table3_placement.yml"))
cat("FIGURE3_AND_GMM_PLACEMENT_BUILD_PASS\n")
