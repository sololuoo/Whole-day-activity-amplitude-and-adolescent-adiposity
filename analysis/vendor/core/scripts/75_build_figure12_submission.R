#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[[1]] else ".", mustWork = TRUE)
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(svglite)
  library(ragg); library(yaml); library(jsonlite)
})
source(file.path(root, "scripts", "stage4_utils.R"))
source(file.path(root, "scripts", "stage5_gmm_utils.R"))
contract <- read_yaml(file.path(root, "config", "figure12_submission_contract_v1.yml"))
if (!identical(contract$backend, "R")) stop("This submission contract requires the R backend")
run_freeze_guard(root)
audit <- fromJSON(file.path(root, "results/qc/stage5_gmm_stability_v2/stage5_gmm_enhanced_audit_summary.json"))
if (!identical(audit$status, "PASS") || !isTRUE(audit$continuous_fpc_remains_primary) ||
    !identical(audit$gmm_role, contract$figure_2$gmm_role) || !isTRUE(audit$original_freeze_unchanged)) {
  stop("Frozen GMM audit guard failed")
}

out_dir <- file.path(root, "results/manuscript_integration/figure12_v1")
fig_dir <- file.path(root, "figures/manuscript_integration/figure12_v1")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(fig_dir, recursive=TRUE, showWarnings=FALSE)

blue <- "#2F6B9A"; blue_light <- "#9EC1D9"; amber <- "#D28B26"; teal <- "#2A8C82"
ink <- "#242424"; grey <- "#777777"; pale <- "#E8EDF1"; red <- "#A33A32"
profile_palette <- c(
  "Low Amplitude, Late Timed"=blue,
  "Intermediate Amplitude, Earlier Timed"=amber,
  "High Amplitude, Later Timed"=teal
)
theme_submission <- theme_classic(base_size=7.3, base_family="Arial") +
  theme(
    axis.line=element_line(linewidth=.30, colour=ink), axis.ticks=element_line(linewidth=.30, colour=ink),
    axis.text=element_text(size=6.4, colour=ink), axis.title=element_text(size=7.0, colour=ink),
    legend.text=element_text(size=6.2, colour=ink), legend.title=element_blank(),
    legend.key.height=unit(3.5,"mm"), legend.key.width=unit(8,"mm"),
    plot.title=element_text(size=7.2, face="bold", colour=ink, margin=margin(b=3)),
    strip.text=element_text(size=6.5, face="bold", colour=ink), strip.background=element_rect(fill="#F5F6F7", colour=NA),
    plot.tag=element_text(size=8, face="bold", colour=ink), plot.tag.position=c(0,1),
    panel.grid=element_blank(), plot.margin=margin(4,5,4,4)
  )
clock_scale <- scale_x_continuous(breaks=c(0,6,12,18,24), limits=c(0,24), expand=c(0,0))

export_figure <- function(plot, stem, width_mm, height_mm) {
  base <- file.path(fig_dir, stem)
  svglite::svglite(paste0(base,".svg"), width=width_mm/25.4, height=height_mm/25.4, bg="white")
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(base,".pdf"), width=width_mm/25.4, height=height_mm/25.4,
                       family="Arial", onefile=TRUE, bg="white")
  print(plot); dev.off()
  ragg::agg_png(paste0(base,".png"), width=width_mm/25.4, height=height_mm/25.4,
                units="in", res=600, background="white")
  print(plot); dev.off()
  ragg::agg_tiff(paste0(base,".tiff"), width=width_mm/25.4, height=height_mm/25.4,
                 units="in", res=600, compression="lzw", background="white")
  print(plot); dev.off()
}

# Figure 1 source data: all transformations are deterministic summaries of frozen inputs.
flow <- data.table(
  step=1:5,
  stage=c("Full MEC sample", "Aged 12–19 years", "Valid accelerometer records",
          "At least 1 valid day", "At least 4 valid days\n(frozen exposure cohort)"),
  n=c(19151L,2636L,2352L,2149L,1830L)
)
fwrite(flow, file.path(out_dir,"figure1_panel_a_flow.csv"))

fpca <- readRDS(file.path(root,"data_derived/stage4_exposure/stage4_fpca_objects.rds"))
if (nrow(fpca$Y) != 1830L || ncol(fpca$Y) != 288L) stop("Frozen fPCA matrix dimension mismatch")
mean_curve <- data.table(
  minute_of_day=seq(0, by=5, length.out=ncol(fpca$Y)),
  mean_mims=colMeans(fpca$Y),
  q05_mims=apply(fpca$Y,2,quantile,probs=.05,names=FALSE),
  q95_mims=apply(fpca$Y,2,quantile,probs=.95,names=FALSE)
)
fwrite(mean_curve, file.path(out_dir,"figure1_panel_b_mean_curve.csv"))

effects <- fread(file.path(root,"data_derived/stage4_exposure/fpca_effect_curves.csv"))
setnames(effects,"component","component_key")
variance <- fread(file.path(root,"results/qc/stage4/fpca_variance_direction.csv"))
setnames(variance,c("component","cumulative"),c("component_key","cumulative_variance"))
semantic <- data.table(
  component_order=1:4,
  semantic_label=c("Overall amplitude", "Earlier activity window", "Earlier activity peak", "Prolonged activity / reduced rest")
)
effects <- merge(effects, variance[,.(component_key,component_order,variance_explained,cumulative_variance)], by="component_key", all.x=TRUE)
effects <- merge(effects, semantic, by="component_order", all.x=TRUE)
effects[, component := paste0("fPC",component_order)]
setorder(effects, component, minute_of_day)
if (anyNA(effects)) stop("Incomplete fPCA effect metadata")
fwrite(effects, file.path(out_dir,"figure1_panel_c_fpca_effects.csv"))

flow[, y := rev(seq_len(.N))]
flow[, final := step == max(step)]
p1a <- ggplot(flow) +
  geom_segment(data=flow[step < 5], aes(x=0, xend=0, y=y-.36, yend=y-1+.36),
               linewidth=.45, colour="#AAB2B8", arrow=arrow(length=unit(1.4,"mm"), type="closed")) +
  geom_rect(aes(xmin=-1.10, xmax=1.10, ymin=y-.35, ymax=y+.35, fill=final),
            colour="#BCC4CA", linewidth=.35) +
  geom_text(aes(x=-.98, y=y+.10, label=stage), hjust=0, vjust=.5, size=2.15, colour=ink, lineheight=.92) +
  geom_text(aes(x=.98, y=y-.12, label=sprintf("n = %s", format(n,big.mark=","))),
            hjust=1, vjust=.5, size=2.20, fontface="bold", colour=ink) +
  scale_fill_manual(values=c(`FALSE`="#F4F6F7", `TRUE`="#DCEAF3"), guide="none") +
  coord_cartesian(xlim=c(-1.18,1.18), ylim=c(.55,5.45), clip="off") +
  labs(title="Frozen analytic sample") + theme_void(base_family="Arial",base_size=7.3) +
  theme(plot.title=element_text(size=7.2,face="bold",colour=ink,margin=margin(b=3)),
        plot.margin=margin(4,5,4,4))

p1b <- ggplot(mean_curve, aes(minute_of_day/60,mean_mims)) +
  geom_ribbon(aes(ymin=q05_mims,ymax=q95_mims), fill=blue_light, alpha=.48) +
  geom_line(colour=blue, linewidth=.72) + clock_scale +
  labs(x="Clock time (h)", y="MIMS", title="Overall 24-h activity pattern") + theme_submission

effects_long <- melt(effects,
  id.vars=c("component","minute_of_day","variance_explained","cumulative_variance","semantic_label"),
  measure.vars=c("curve_minus_1sd","mean_curve","curve_plus_1sd"), variable.name="curve", value.name="mims")
effects_long[, curve := factor(curve, levels=c("curve_minus_1sd","mean_curve","curve_plus_1sd"),
  labels=c("−1 SD fPC score","Mean curve","+1 SD fPC score"))]
effects_long[, facet_label := sprintf("%s · %s (%.1f%%)", component, semantic_label, 100*variance_explained)]
effects_long[, facet_label := factor(facet_label, levels=unique(facet_label))]
p1c <- ggplot(effects_long, aes(minute_of_day/60,mims,colour=curve,linetype=curve)) +
  geom_line(linewidth=.52) + facet_wrap(~facet_label,ncol=2,scales="free_y") + clock_scale +
  scale_colour_manual(values=c("−1 SD fPC score"=amber,"Mean curve"=grey,"+1 SD fPC score"=blue)) +
  scale_linetype_manual(values=c("−1 SD fPC score"="solid","Mean curve"="22","+1 SD fPC score"="solid")) +
  labs(x="Clock time (h)",y="MIMS",title="Outcome-blind functional components (82.7% cumulative variance)") +
  theme_submission + theme(legend.position="top",legend.justification="left",legend.box.margin=margin(0,0,-2,0))

figure1 <- (p1a | p1b) / p1c + plot_layout(heights=c(.78,1.55),widths=c(.82,1.58)) +
  plot_annotation(tag_levels="a", theme=theme(plot.tag=element_text(family="Arial",size=8,face="bold")))
export_figure(figure1,"Figure_1_fpca_exposure_construction",contract$figure_1$width_mm,contract$figure_1$height_mm)

# Figure 2 source data: frozen profiles, frozen survey-design CIs, and frozen bootstrap candidates.
profile_labels <- data.table(
  profile_id=1:3,
  profile_label=c("Low Amplitude, Late Timed", "Intermediate Amplitude, Earlier Timed", "High Amplitude, Later Timed")
)
profiles <- fread(file.path(root,"data_derived/stage4_exposure/gmm_profile_curves_design_ci.csv"))
profiles <- merge(profiles,profile_labels,by="profile_id",all.x=TRUE)
profiles[,profile_label:=factor(profile_label,levels=profile_labels$profile_label)]
setorder(profiles,profile_id,minute_of_day)
fwrite(profiles,file.path(out_dir,"figure2_panel_a_profiles.csv"))

profile_summary <- fread(file.path(root,"figures/source_data_stage5_gmm/panel_b_frozen_profile_summary.csv"))
profile_summary <- merge(profile_summary[,setdiff(names(profile_summary),"profile_label"),with=FALSE],profile_labels,by="profile_id",all.x=TRUE)
profile_summary[,profile_label:=factor(profile_label,levels=rev(profile_labels$profile_label))]
fwrite(profile_summary,file.path(out_dir,"figure2_panel_b_profile_summary.csv"))

bootstrap_all <- fread(file.path(root,"results/qc/stage5_gmm_stability_v2/gmm_psu_bootstrap_all_candidates_v2.csv"))
bootstrap <- bootstrap_all[candidate_key %in% c(contract$figure_2$selected_candidate,contract$figure_2$sensitivity_candidate) & success==TRUE]
bootstrap[, candidate_label := factor(candidate_key, levels=c("3_VVE","4_VVE"),
  labels=c("G=3 VVE\nselected", "G=4 VVE\nsensitivity; gate-ineligible"))]
fwrite(bootstrap,file.path(out_dir,"figure2_panel_c_bootstrap_ari.csv"))
boot_summary <- bootstrap[,.(median_ari=median(ari),q025_ari=quantile(ari,.025),q975_ari=quantile(ari,.975)),by=.(candidate_key,candidate_label)]

p2a <- ggplot(profiles,aes(minute_of_day/60,weighted_mean_mims,colour=profile_label,fill=profile_label)) +
  geom_ribbon(aes(ymin=lower_95,ymax=upper_95),alpha=.16,colour=NA) + geom_line(linewidth=.68) +
  clock_scale + scale_colour_manual(values=profile_palette) + scale_fill_manual(values=profile_palette) +
  labs(x="Clock time (h)",y="Survey-weighted mean MIMS",title="Outcome-blind 24-h profile morphologies") +
  theme_submission + theme(legend.position="top",legend.justification="left",legend.box.margin=margin(0,0,-2,0))

profile_summary[, bar_label := sprintf("n=%s  ·  Pmax=%.2f",formatC(n,format="d",big.mark=","),mean_max_posterior)]
profile_summary[, `:=`(
  label_x=ifelse(weighted_fraction>.55,weighted_fraction-.018,weighted_fraction+.018),
  label_hjust=ifelse(weighted_fraction>.55,1,0),
  label_colour=ifelse(weighted_fraction>.55,"white",ink)
)]
p2b <- ggplot(profile_summary,aes(weighted_fraction,profile_label,fill=profile_label)) +
  geom_col(width=.62) + geom_text(aes(x=label_x,label=bar_label,hjust=label_hjust,colour=label_colour),size=2.02) +
  scale_fill_manual(values=profile_palette,guide="none") +
  scale_colour_identity() +
  scale_x_continuous(labels=function(x)sprintf("%d%%",round(100*x)),breaks=seq(0,.8,.2),limits=c(0,.89),expand=c(0,0)) +
  labs(x="Survey-weighted proportion",y=NULL,title="Profile prevalence and certainty") + theme_submission

boot_cols <- c("G=3 VVE\nselected"=blue,"G=4 VVE\nsensitivity; gate-ineligible"="#AAB2B8")
p2c <- ggplot(bootstrap,aes(candidate_label,ari,fill=candidate_label)) +
  geom_violin(width=.72,linewidth=.28,alpha=.72,trim=TRUE,colour="#555555") +
  geom_boxplot(width=.16,outlier.shape=NA,linewidth=.30,fill="white") +
  geom_hline(yintercept=contract$figure_2$ari_gate,linetype="22",linewidth=.38,colour=red) +
  geom_text(data=boot_summary,aes(x=candidate_label,y=1.015,
    label=sprintf("median %.2f\n95%% interval %.2f–%.2f",median_ari,q025_ari,q975_ari)),
    inherit.aes=FALSE,size=2.02,vjust=1,colour=ink,lineheight=.93) +
  annotate("text",x=1.5,y=contract$figure_2$ari_gate+.018,label="ARI gate 0.70",hjust=.5,vjust=0,size=1.90,colour=red) +
  scale_fill_manual(values=boot_cols,guide="none") + coord_cartesian(ylim=c(0,1.03),clip="off") +
  labs(x=NULL,y="Adjusted Rand index",title="Stratified-PSU bootstrap stability") +
  theme_submission + theme(axis.text.x=element_text(size=6.0,lineheight=.9))

figure2 <- p2a / (p2b | p2c) + plot_layout(heights=c(1.12,1),widths=c(1.15,.85)) +
  plot_annotation(tag_levels="a", theme=theme(plot.tag=element_text(family="Arial",size=8,face="bold")))
export_figure(figure2,"Figure_2_gmm_profile_translation",contract$figure_2$width_mm,contract$figure_2$height_mm)

legend1 <- paste0(
  "**Fig. 1 | Construction of the outcome-blind 24-h activity exposure.** ",
  "**a,** Flow from the full 2011–2014 mobile examination centre sample to the frozen exposure cohort of adolescents with at least four valid accelerometer days (n = 1,830). ",
  "**b,** Participant-level 24-h MIMS trajectories summarized as the mean (blue line) and 5th–95th percentile band (light blue), with 288 five-minute intervals per day. ",
  "**c,** Mean activity curve and curves obtained at −1 and +1 SD of each outcome-blind functional principal-component score. ",
  "Facet headings give the prespecified semantic interpretation and variance explained; fPC1–fPC4 jointly explain 82.7% of variation. No outcome information entered exposure construction. Source data are provided as a Source Data file.\n")
writeLines(legend1,file.path(out_dir,"Figure_1_legend.md"),useBytes=TRUE)

legend2 <- paste0(
  "**Fig. 2 | Secondary profile translation of the continuous activity dimensions.** ",
  "**a,** Survey-weighted mean 24-h MIMS curves for three outcome-blind Gaussian-mixture profiles; shaded bands are design-based 95% confidence intervals. ",
  "**b,** Survey-weighted profile proportions with unweighted participant counts and mean maximum posterior classification probabilities (Pmax); total n = 1,830. ",
  "**c,** Adjusted Rand index (ARI) distributions from 200 stratified-PSU bootstrap replicates for the selected G=3 VVE model and the frozen BIC-best G=4 VVE sensitivity alternative. ",
  "Violins show replicate distributions, boxes show medians and interquartile ranges, and annotations give medians and percentile 95% intervals. The dashed line marks the prespecified median ARI gate of 0.70. ",
  "The G=4 alternative failed prespecified minimum-group gates; the broad lower tails for both candidates support retaining continuous fPC scores as primary exposures and using GMM profiles only for visualization and interpretation. Source data are provided as a Source Data file.\n")
writeLines(legend2,file.path(out_dir,"Figure_2_legend.md"),useBytes=TRUE)

write_yaml(list(
  main_text=list(Figure_1="Figure_1_fpca_exposure_construction",Figure_2="Figure_2_gmm_profile_translation",
                 Figure_3="stage14_primary_dxa_fpc_effects",Table_1="baseline_characteristics",Table_2="primary_continuous_fpc_models"),
  stage14_secondary_outcome_forest="supplementary_S8_pending",
  gmm_table_3="supplementary_material",
  rationale="The GMM layer is secondary and its bootstrap lower tail is disclosed in main Figure 2; detailed GMM estimates remain supplementary."
),file.path(out_dir,"main_figure_numbering.yml"))

cat("FIGURE12_SUBMISSION_BUILD_PASS\n")
