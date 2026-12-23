#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(svglite);library(ragg)})

tabdir<-file.path(root,"results","tables")
figdir<-file.path(root,"figures","stage11_gmm_dxa_secondary")
srcdir<-file.path(figdir,"source_data")
dir.create(srcdir,recursive=TRUE,showWarnings=FALSE)

rf<-fread(file.path(tabdir,"tableS_gmm_dxa_reference_contrasts.csv"))
gl<-fread(file.path(tabdir,"tableS_gmm_dxa_global_tests.csv"))
rf<-rf[profile_a==2L|profile_b==2L]
rf[,`:=`(
  profile=ifelse(profile_b==2L,profile_a,profile_b),
  profile_label=ifelse(profile_b==2L,label_a,label_b),
  difference_vs_reference=ifelse(profile_b==2L,estimate,-estimate),
  lower_vs_reference=ifelse(profile_b==2L,lower_95,-upper_95),
  upper_vs_reference=ifelse(profile_b==2L,upper_95,-lower_95)
)]

analysis_order<-c("modal_complete_case","modal_pmax_ge_070","posterior_probability_soft","pseudo_class_200")
analysis_labels<-c(
  modal_complete_case="Modal class (main secondary)",
  modal_pmax_ge_070="Modal class, posterior ≥0.70",
  posterior_probability_soft="Posterior-probability model",
  pseudo_class_200="Pseudo-class, 200 draws"
)
outcome_labels<-c(total_fat="Total body fat",trunk_fat="Trunk fat")
profile_labels<-c(low_amplitude_late_timed="Low amplitude–late timed",high_amplitude_later_timed="High amplitude–later timed")
rf[,analysis_label:=factor(analysis_labels[analysis],levels=rev(unname(analysis_labels)))]
rf[,outcome_label:=factor(outcome_labels[outcome],levels=unname(outcome_labels))]
rf[,profile_label_plot:=factor(profile_labels[profile_label],levels=unname(profile_labels))]
gl[,analysis_label:=factor(analysis_labels[analysis],levels=rev(unname(analysis_labels)))]
gl[,outcome_label:=factor(outcome_labels[outcome],levels=unname(outcome_labels))]

fwrite(rf[,.(analysis,outcome,profile,profile_label,difference_vs_reference,lower_vs_reference,upper_vs_reference,p_raw,p_holm,df)],file.path(srcdir,"figure_gmm_dxa_reference_contrasts.csv"))
fwrite(gl[,.(analysis,outcome,statistic,numerator_df,denominator_df,p_raw,p_holm)],file.path(srcdir,"figure_gmm_dxa_global_tests.csv"))

cols<-c("Low amplitude–late timed"="#3B6FB6","High amplitude–later timed"="#009E73")
shapes<-c("Modal class (main secondary)"=16,"Modal class, posterior ≥0.70"=17,"Posterior-probability model"=15,"Pseudo-class, 200 draws"=18)
base_theme<-theme_classic(base_size=7,base_family="sans")+theme(
  plot.title=element_text(size=8.5,face="bold",margin=margin(b=2)),
  plot.subtitle=element_text(size=6.6,colour="#333333",margin=margin(b=5)),
  plot.caption=element_text(size=5.8,colour="#444444",hjust=0,lineheight=1.1,margin=margin(t=5)),
  strip.text=element_text(size=7,face="bold"),strip.background=element_blank(),
  axis.title=element_text(size=7),axis.text=element_text(size=6.5,colour="#222222"),
  legend.title=element_blank(),legend.text=element_text(size=6.2),legend.key.height=unit(3.2,"mm"),
  panel.spacing=unit(4,"mm"),plot.margin=margin(4,4,3,4)
)

p1<-ggplot(rf,aes(x=difference_vs_reference,y=analysis_label,colour=profile_label_plot,shape=analysis_label))+
  geom_vline(xintercept=0,linewidth=.35,colour="#777777",linetype="22")+
  geom_errorbar(aes(xmin=lower_vs_reference,xmax=upper_vs_reference),orientation="y",width=0,linewidth=.55,position=position_dodge(width=.45))+
  geom_point(size=2,stroke=.35,position=position_dodge(width=.45))+
  facet_wrap(~outcome_label,nrow=1)+
  scale_colour_manual(values=cols)+scale_shape_manual(values=shapes)+
  scale_x_continuous(breaks=seq(-5,5,2),limits=c(-5,5),expand=expansion(mult=c(.02,.02)))+
  labs(x="Adjusted difference from reference profile (percentage points)",y=NULL,colour=NULL,shape=NULL)+
  guides(shape="none",colour=guide_legend(nrow=1,byrow=TRUE))+
  base_theme+theme(legend.position="top",axis.text.y=element_text(size=6.1))

p2<-ggplot(gl,aes(x=p_holm,y=analysis_label,colour=outcome_label,shape=outcome_label))+
  geom_vline(xintercept=.05,linewidth=.35,colour="#777777",linetype="22")+
  geom_point(size=1.9,stroke=.35,position=position_dodge(width=.38))+
  scale_colour_manual(values=c("Total body fat"="#6A51A3","Trunk fat"="#D95F02"))+
  scale_shape_manual(values=c("Total body fat"=16,"Trunk fat"=17))+
  scale_x_continuous(limits=c(0,1),breaks=c(0,.05,.25,.5,.75,1),labels=c("0",".05",".25",".50",".75","1"),expand=expansion(mult=c(0,.02)))+
  labs(x="Holm-adjusted global P value",y=NULL,colour=NULL,shape=NULL)+
  guides(colour=guide_legend(nrow=1),shape=guide_legend(nrow=1))+
  base_theme+theme(legend.position="top",axis.text.y=element_text(size=6.1))

fig<-(p1/p2)+plot_layout(heights=c(1.55,1),guides="keep")+
  plot_annotation(
    title="GMM rest–activity profiles and DXA adiposity",
    subtitle="Directional estimates persist, but categorical inference weakens after accounting for classification uncertainty",
    caption="Reference: intermediate amplitude–earlier timed. Points are survey-adjusted estimates; bars are unadjusted 95% CIs.\nGlobal P values are Holm-adjusted across the two co-primary DXA outcomes within each analysis. GMM analyses are secondary; continuous fPC models remain primary.",
    tag_levels="A",theme=theme(plot.tag=element_text(size=8,face="bold"),plot.title=element_text(size=9,face="bold"),plot.subtitle=element_text(size=7),plot.caption=element_text(size=5.8),plot.margin=margin(4,4,4,4))
  )

pdf_file<-file.path(figdir,"figure_gmm_dxa_secondary.pdf")
svg_file<-file.path(figdir,"figure_gmm_dxa_secondary.svg")
png_file<-file.path(figdir,"figure_gmm_dxa_secondary_preview.png")
ggsave(pdf_file,fig,width=183,height=112,units="mm",device=cairo_pdf,bg="white")
ggsave(svg_file,fig,width=183,height=112,units="mm",device=svglite::svglite,bg="white")
ggsave(png_file,fig,width=183,height=112,units="mm",device=ragg::agg_png,res=300,bg="white")
cat("GMM_DXA_FIGURE_PASS\n")
