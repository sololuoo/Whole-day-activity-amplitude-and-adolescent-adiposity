#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(if(length(args))args[[1]]else".",mustWork=TRUE)
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(svglite);library(yaml);library(jsonlite)})
source(file.path(root,"scripts","stage4_utils.R"));source(file.path(root,"scripts","stage5_gmm_utils.R"))
contract<-read_stage5_contract(root);run_freeze_guard(root);qc<-file.path(root,contract$reproducibility$output_directory)
decision<-fromJSON(file.path(qc,"stage5_gmm_enhanced_audit_summary.json"))
if(!identical(decision$status,"PASS")) stop("Profile figure suppressed because enhanced GMM audit status is ",decision$status)
gm<-readRDS(file.path(root,"data_derived","stage4_exposure","stage4_gmm_objects.rds"))
labs<-read_yaml(file.path(root,"config","stage4_profile_labels.yml"))$profile_labels
label_map<-data.table(profile_id=as.integer(names(labs)),profile_label=tools::toTitleCase(gsub("_"," ",unlist(labs,use.names=FALSE))))
curves<-merge(as.data.table(gm$profile_curves),label_map,by="profile_id")
prof<-merge(as.data.table(gm$profile_summary),label_map,by="profile_id")
curves[,profile_label:=factor(profile_label,levels=label_map$profile_label)]
prof[,profile_label:=factor(profile_label,levels=rev(label_map$profile_label))]
boot<-fread(file.path(qc,"gmm_psu_bootstrap_all_candidates_v2.csv"));best<-fread(file.path(qc,"gmm_best_eligible_by_G_v2.csv"))
best_primary<-best[G %in% c(3L,4L)];boot_plot<-boot[candidate_key %in% best_primary$candidate_key & success==TRUE]
boot_plot<-merge(boot_plot,best_primary[,.(candidate_key,median_ari)],by="candidate_key",suffixes=c("","_model"))
boot_plot[,model_label:=paste0("G=",G,"; ",modelName)]
dir.create(file.path(root,"figures"),showWarnings=FALSE,recursive=TRUE)
source_dir<-file.path(root,"figures","source_data_stage5_gmm");dir.create(source_dir,showWarnings=FALSE,recursive=TRUE)
fwrite(curves,file.path(source_dir,"panel_a_frozen_profile_curves.csv"));fwrite(prof,file.path(source_dir,"panel_b_frozen_profile_summary.csv"));fwrite(boot_plot,file.path(source_dir,"panel_c_bootstrap_ari.csv"))

palette<-setNames(c("#3B6FB6","#D8902F","#3A9D8F","#7A6FA6")[seq_len(nrow(label_map))],label_map$profile_label)
theme_stage5<-theme_classic(base_size=7,base_family="Arial")+theme(axis.line=element_line(linewidth=.32),axis.ticks=element_line(linewidth=.32),
  axis.text=element_text(size=6.5,colour="#222222"),axis.title=element_text(size=7),legend.text=element_text(size=6.3),
  legend.title=element_blank(),plot.title=element_text(size=7,face="bold"),plot.tag=element_text(size=8,face="bold"),
  panel.grid=element_blank(),plot.margin=margin(3,4,3,3))
pA<-ggplot(curves,aes(minute_of_day/60,weighted_mean_mims,colour=profile_label))+geom_line(linewidth=.65)+
  scale_colour_manual(values=palette)+scale_x_continuous(breaks=c(0,6,12,18,24),limits=c(0,24),expand=c(0,0))+
  labs(x="Clock time (h)",y="Survey-weighted mean MIMS",title="Frozen outcome-blind 24-h rest–activity profiles")+
  theme_stage5+theme(legend.position="top",legend.justification="left")
prof[,bar_label:=sprintf("n=%d | Pmax=%.2f",n,mean_max_posterior)]
pB<-ggplot(prof,aes(weighted_fraction,profile_label,fill=profile_label))+geom_col(width=.62,colour=NA)+
  geom_text(aes(x=weighted_fraction+.015,label=bar_label),hjust=0,size=2.05,colour="#222222")+
  scale_fill_manual(values=palette)+scale_x_continuous(labels=function(x)sprintf("%d%%",round(100*x)),breaks=seq(0,1,.2),limits=c(0,1.05),expand=c(0,0))+
  labs(x="Survey-weighted proportion",y=NULL,title="Profile size and classification certainty")+theme_stage5+theme(legend.position="none")
pC<-ggplot(boot_plot,aes(model_label,ari,fill=model_label))+geom_violin(width=.72,linewidth=.25,alpha=.65,trim=TRUE)+
  geom_boxplot(width=.16,outlier.shape=NA,linewidth=.3,fill="white")+geom_hline(yintercept=.70,linetype=2,linewidth=.35,colour="#B03A2E")+
  annotate("text",x=Inf,y=.71,label="ARI gate",hjust=1.1,vjust=-.35,size=2.05,colour="#B03A2E")+
  coord_cartesian(ylim=c(-.05,1.02))+labs(x=NULL,y="Adjusted Rand index",title="Stratified-PSU bootstrap stability")+
  theme_stage5+theme(legend.position="none",axis.text.x=element_text(angle=20,hjust=1))
fig<-pA/(pB|pC)+plot_layout(heights=c(1.25,1),widths=c(1,1))+plot_annotation(tag_levels="a")
base<-file.path(root,"figures","stage5_gmm_profile_stability")
svglite::svglite(paste0(base,".svg"),width=183/25.4,height=112/25.4);print(fig);dev.off()
grDevices::cairo_pdf(paste0(base,".pdf"),width=183/25.4,height=112/25.4,family="Arial");print(fig);dev.off()
grDevices::png(paste0(base,"_preview.png"),width=183/25.4,height=112/25.4,units="in",res=300,type="cairo");print(fig);dev.off()
cat("STAGE5_FIGURE_PASS\n")
