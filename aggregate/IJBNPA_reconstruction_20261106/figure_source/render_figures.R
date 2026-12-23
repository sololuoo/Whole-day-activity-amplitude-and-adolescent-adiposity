if (.Platform$OS.type == 'windows') Sys.setlocale('LC_CTYPE','English_United States.utf8')
library(grid);library(jsonlite)
root<-'.';out<-file.path(root,'IJBNPA_reconstruction_20261106');fd<-file.path(out,'figures');sd<-file.path(out,'figure_source');qd<-file.path(out,'figure_qa')
pal<-c(D='#0072B2',P='#D55E00',S='#009E73'); titles<-c(total_fat='Total fat (%)',trunk_fat='Trunk fat (%)',fmi='FMI (kg/m\u00b2)',almi='ALMI (kg/m\u00b2)');outcomes<-names(titles)
read<-function(p){d<-read.csv(file.path(root,p),check.names=FALSE);write.csv(d,file.path(sd,basename(p)),row.names=FALSE);d}
b<-read('daily_peak_share_bridge_20261104/results/all_coefficients.csv');inc<-read('daily_peak_share_bridge_20261104/results/increment_tests.csv');inc<-subset(inc,scenario=='primary');inc$q<-p.adjust(inc$p_raw,'BH')
cv<-read('daily_peak_share_bridge_20261104/results/cv/increment_summary.csv')
qr<-read('mims_fmi_quantile_20261007/results/quantile_coefficients.csv');qc<-read('mims_fmi_quantile_20261007/results/quantile_heterogeneity.csv');qr<-subset(qr,scenario=='primary');qc<-subset(qc,scenario=='primary');qr$q<-p.adjust(qr$p_raw,'BH');qc$q<-p.adjust(qc$p_raw,'BH')
mi<-read('mims_fmi_quantile_20261007/results/MI_scale_corrected/MI_quantile_coefficients.csv');mic<-read('mims_fmi_quantile_20261007/results/MI_scale_corrected/MI_quantile_heterogeneity.csv');mi$q<-p.adjust(mi$p_raw,'BH');mic$q<-p.adjust(mic$p_raw,'BH')
curves<-read('daily_peak_share_bridge_20261104/results/share_RCS_curves.csv');ct<-read('daily_peak_share_bridge_20261104/results/share_RCS_tests.csv');ct$q<-ave(ct$p_raw,ct$test,FUN=function(p)p.adjust(p,'BH'))
cy<-read('daily_peak_share_bridge_20261104/results/share_cycle_interactions.csv');cy$q<-p.adjust(cy$p_raw,'BH');cs<-read('daily_peak_share_bridge_20261104/results/share_cycle_slopes.csv')
fpc<-read('RIDRETH3_full_rebuild_20260828/results/manuscript_integration/figure12_v1/figure1_panel_c_fpca_effects.csv')
ari<-read('RIDRETH3_full_rebuild_20260828/results/manuscript_integration/figure12_v1/figure2_panel_c_bootstrap_ari.csv')
gmm<-read('RIDRETH3_full_rebuild_20260828/results/tables/tableS_gmm_dxa_global_tests.csv');gmm$q<-ave(gmm$p_raw,gmm$analysis,FUN=function(p)p.adjust(p,'BH'))
ww<-read('RIDRETH3_full_rebuild_20260828/evidence/results/stage13_weekday_weekend_metrics/survey_weighted_weekday_weekend_curves.csv');stab<-read('RIDRETH3_full_rebuild_20260828/evidence/results/stage13_weekday_weekend_metrics/weekday_weekend_fpca_stability.csv')
tx<-function(s,x,y,size=9,bold=FALSE,just='centre',col='#20262B')grid.text(s,x,y,just=just,gp=gpar(fontfamily='Arial',fontsize=size,fontface=if(bold)'bold' else 'plain',col=col))
ln<-function(x,y,col='#616B73',lwd=.7,lty=1)grid.lines(x,y,gp=gpar(col=col,lwd=lwd,lty=lty))
pt<-function(x,y,col='#20262B')grid.points(x,y,default.units='npc',pch=16,size=unit(1.7,'mm'),gp=gpar(col=col))
fmt<-function(p)ifelse(p<.001,'<.001',sprintf('%.3f',p))
panels<-list();record<-function(id,left,bottom,right,top,row,col){a<-deviceLoc(unit(left,'npc'),unit(bottom,'npc'),valueOnly=TRUE);z<-deviceLoc(unit(right,'npc'),unit(top,'npc'),valueOnly=TRUE);panels[[length(panels)+1]]<<-list(id=id,bbox_pt=c(a$x,a$y,z$x,z$y)*72,grid_id='grid',row_start=row,row_stop=row+1,col_start=col,col_stop=col+1)}
export<-function(name,draw,w=170,h=180){
  cairo_pdf(file.path(fd,paste0(name,'.pdf')),w/25.4,h/25.4,family='Arial',pointsize=10)
  panels<<-list()
  grid.newpage()
  draw()
  if(length(panels)>1){
    manifest<-file.path(qd,paste0(name,'.alignment-layout.json'))
    write_json(list(schema_version=1L,backend='r-grid-rendered-deviceLoc',
                    figure=list(width_pt=w/25.4*72,height_pt=h/25.4*72),
                    panels=panels,exemptions=list()),
               manifest,auto_unbox=TRUE,pretty=TRUE,digits=NA)
    python<-Sys.getenv('FIGURE_QA_PYTHON',Sys.which('python'))
    if(!nzchar(python))stop('Python 3 is required for the figure layout audit.')
    audit<-file.path(sd,'audit_panel_alignment.py')
    status<-system2(python,c(shQuote(audit),shQuote(manifest),'--strict','--json-out',
                            shQuote(file.path(qd,paste0(name,'.alignment.json')))),
                    stdout=TRUE,stderr=TRUE)
    code<-attr(status,'status')
    if(!is.null(code)&&code!=0L){dev.off();stop(paste(status,collapse='\n'))}
  }
  dev.off()
}

enter<-function(r,c,nr=2,nc=2){pushViewport(viewport(x=(c+.5)/nc,y=1-(r+.5)/nr,width=1/nc,height=1/nr))}
axisforest<-function(z,labs,cols,lim,ticks,ys,left=.39,right=.95,bottom=.20,top=.76,qlabel=NULL){stopifnot(all(z$lower_95>=lim[1]),all(z$upper_95<=lim[2]));xs<-function(x)left+(x-lim[1])/diff(lim)*(right-left);ln(c(xs(0),xs(0)),c(bottom,top),col='#B6BDC2',lty=2);for(i in seq_len(nrow(z))){tx(labs[i],.025,ys[i],8.5,just='left',col=cols[i]);ln(xs(c(z$lower_95[i],z$upper_95[i])),rep(ys[i],2),cols[i],1.2);pt(xs(z$estimate[i]),ys[i],cols[i]);if(!is.null(qlabel))tx(qlabel[i],.965,ys[i],8.5,just='right')};ln(c(left,right),rep(bottom,2));for(t in ticks){ln(rep(xs(t),2),c(bottom,bottom-.02));tx(format(t,trim=TRUE),xs(t),bottom-.075,8.5)};invisible(xs)}
lims<-list(total_fat=c(-4,2),trunk_fat=c(-4,3),fmi=c(-1.6,1),almi=c(-.4,.4));ticks<-list(total_fat=c(-4,-2,0,2),trunk_fat=c(-4,-2,0,2),fmi=c(-1.5,-1,-.5,0,.5),almi=c(-.4,0,.4))
draw2<-function(){for(r in 0:3){o<-outcomes[r+1];z<-subset(b,outcome==o&scenario=='primary');z<-rbind(subset(z,model=='DP'&term=='P'),subset(z,model=='DS'&term=='S'),subset(z,model=='DPS'&term=='P'),subset(z,model=='DPS'&term=='S'));enter(r,0,4,2);tx(paste0(letters[r*2+1],'  ',titles[o]),.025,.94,9.5,TRUE,'left');tx(paste0('n = ',unique(z$n)),.95,.94,8.5,just='right');axisforest(z,c('Peak | D','SHARE | D','Peak | D + S','SHARE | D + P'),pal[z$term],lims[[o]],ticks[[o]],c(.72,.57,.42,.27),bottom=.21,top=.79);tx('Difference per SD',.67,.045,8.5);record(letters[r*2+1],.39,.21,.95,.79,r,0);popViewport();enter(r,1,4,2);tx(paste0(letters[r*2+2],'  Incremental internal prediction'),.025,.94,9.5,TRUE,'left');v<-subset(cv,outcome==o&added_term%in%c('P','S'));v<-v[match(c('P','S'),v$added_term),];v$estimate<-v$mean_delta_R2;v$lower_95<-v$delta_R2_split_p025;v$upper_95<-v$delta_R2_split_p975;axisforest(v,c('Add Peak-60','Add SHARE30'),pal[v$added_term],c(-.012,.012),c(-.01,0,.01),c(.62,.38),bottom=.21,top=.79);tx('Change in out-of-fold R\u00b2',.67,.045,8.5);record(letters[r*2+2],.39,.21,.95,.79,r,1);popViewport()}}
export('Figure_2',draw2,h=165)

drawq<-function(z,cz,title,digits=3){z<-z[order(match(z$term,c('daily_mims_z','peak60_mims_z')),z$tau),];cz<-cz[match(c('daily_mims_z','peak60_mims_z'),cz$term),];a<-rbind(z[,c('term','estimate','lower_95','upper_95','q')],cz[,c('term','estimate','lower_95','upper_95','q')]);lab<-c(paste(rep(c('Daily','Peak-60'),each=3),rep(c('Q25','Q50','Q75'),2)),c('Daily Q75 - Q25','Peak-60 Q75 - Q25'));cols<-ifelse(a$term=='daily_mims_z',pal['D'],pal['P']);ys<-c(.77,.695,.62,.515,.44,.365,.22,.145);if(!is.null(title))tx(title,.025,.96,11,TRUE,'left');tx(paste0('Daily + Peak-60; n = ',unique(z$n),'; SHARE30 not included'),.025,if(is.null(title)).955 else .895,9,just='left');tx('Estimate (95% CI)',.79,.835,9,TRUE);tx('BH P',.965,.835,9,TRUE);xs<-function(x).28+(x+2.3)/4.4*.32;ln(rep(xs(0),2),c(.10,.80),'#B6BDC2',lty=2);for(i in 1:8){tx(lab[i],.025,ys[i],9,i%in%c(1,4,7),'left',cols[i]);ln(xs(c(a$lower_95[i],a$upper_95[i])),rep(ys[i],2),cols[i],1.2);pt(xs(a$estimate[i]),ys[i],cols[i]);tx(sprintf('%.2f (%.2f, %.2f)',a$estimate[i],a$lower_95[i],a$upper_95[i]),.79,ys[i],9);tx(if(digits==4)sprintf('%.4f',a$q[i])else fmt(a$q[i]),.965,ys[i],9)};tx('Direct slope differences (separate BH2 family)',.025,.29,8.5,TRUE,'left');ln(c(.28,.60),rep(.095,2));for(t in -2:2){ln(rep(xs(t),2),c(.095,.085));tx(t,xs(t),.065,8.5)};tx('FMI difference per SD (kg/m\u00b2)',.44,.018,9)}
export('Figure_3',function()drawq(qr,qc,NULL,4),h=150)
export('Figure_S2',function()drawq(mi,mic,'Conditional FMI distribution: 40-imputation sensitivity'),h=160)

box<-function(text,x,y,w,h){grid.roundrect(x,y,w,h,r=unit(1.5,'mm'),gp=gpar(fill='white',col='#6D7882',lwd=.8));tx(text,x,y,9)}
arrow<-function(x,y)grid.lines(x,y,arrow=grid::arrow(length=unit(1.6,'mm'),type='closed'),gp=gpar(col='#6D7882',lwd=.8))
# Sample counts are descriptive, not weights. The two upstream counts were
# independently checked against the retained survey-frame validation record.
flow <- read('daily_peak_share_bridge_20261104/results/sample_flow.csv')
flow <- flow[match(outcomes, flow$outcome), ]
context <- fromJSON(file.path(sd, 'sample_flow_context.json'))
stopifnot(nrow(flow)==4L, all(flow$exposure_original==1830),
          all(flow$three_metric_n==1810), all(flow$all4_common_n==1460),
          context$mec_n==19151, context$age_eligible_n==2636)
draw1<-function(){
  box(paste0('MEC participants, 2011-2014\nn = ',context$mec_n),.5,.940,.60,.09)
  arrow(c(.5,.5),c(.895,.855))
  box(paste0('Age 12-19 years at examination\nn = ',context$age_eligible_n),.5,.810,.60,.09)
  arrow(c(.5,.5),c(.765,.725))
  box(paste0('Activity and curve coverage requirements met\nn = ',flow$exposure_original[1]),.5,.680,.80,.09)
  arrow(c(.5,.5),c(.635,.595))
  box(paste0('Daily MIMS, Peak-60 and SHARE30 available\nn = ',flow$three_metric_n[1]),.5,.550,.80,.09)
  xn<-c(.125,.375,.625,.875)
  for(i in 1:4){
    arrow(c(.5,xn[i]),c(.505,.440))
    box(paste0(titles[i],'\nOutcome observed\nn = ',flow$outcome_valid[i]),xn[i],.380,.23,.12)
    arrow(c(xn[i],xn[i]),c(.320,.275))
    box(paste0('Complete covariates\nn = ',flow$cc_n[i]),xn[i],.230,.23,.09)
    record(paste0('observed_',i),xn[i]-.115,.320,xn[i]+.115,.440,0,i-1)
    record(paste0('complete_',i),xn[i]-.115,.185,xn[i]+.115,.275,1,i-1)
  }
  tx('Same participants across all eight models within each outcome',.5,.152,9)
  tx(paste0('Complete data for all four outcomes: n = ',flow$all4_common_n[1]),.5,.115,9)
  ln(c(.025,.975),c(.085,.085),'#CDD1D4')
  tx('Separate FMI quantile analysis: Daily MIMS + Peak-60, without SHARE30',.025,.055,8.5,TRUE,'left')
  tx('Complete cases n = 1494; multiple-imputation domain n = 1628',.025,.022,8.5,just='left')
}
export('Figure_1',draw1,h=175)

draws1<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;o<-outcomes[i];enter(r,c);z<-subset(inc,outcome==o);z<-z[match(c('D','P','S'),z$term),];tx(paste0(letters[i],'  ',titles[o]),.025,.94,10,TRUE,'left');tx(paste0('n = ',z$n[1],'; BH12'),.025,.84,8.5,just='left');tx('BH P',.965,.84,8.5,TRUE,'right');axisforest(z,c('Daily','Peak-60','SHARE30'),pal[z$term],lims[[o]],ticks[[o]],c(.67,.49,.31),left=.27,right=.77,bottom=.20,qlabel=fmt(z$q));tx('Difference per SD',.52,.035,8.5);record(letters[i],.27,.20,.77,.76,r,c);popViewport()}}
export('Figure_S1',draws1,h=150)

curvepanel<-function(z,ylim,xlim,xticks,yticks,id,row,col,title,xlabel,ylabel,colors,group,band=TRUE){left<-.20;right<-.96;bottom<-.21;top<-.76;xx<-function(x)left+(x-xlim[1])/diff(xlim)*(right-left);yy<-function(y)bottom+(y-ylim[1])/diff(ylim)*(top-bottom);tx(title,.025,.94,10,TRUE,'left');ln(c(left,right),rep(bottom,2));ln(rep(left,2),c(bottom,top));for(t in xticks){ln(rep(xx(t),2),c(bottom,bottom-.02));tx(format(t,trim=TRUE),xx(t),bottom-.07,8.5)};for(t in yticks){ln(c(left-.015,left),rep(yy(t),2));tx(format(t,trim=TRUE),left-.035,yy(t),8.5,just='right')};for(g in unique(group)){a<-z[group==g,];cl<-colors[g];if(band)grid.polygon(c(xx(a$x),rev(xx(a$x))),c(yy(a$lower_95),rev(yy(a$upper_95))),gp=gpar(fill=adjustcolor(cl,alpha.f=.12),col=NA));ln(xx(a$x),yy(a$estimate),cl,1.1)};tx(xlabel,(left+right)/2,.04,8.5);tx(ylabel,.025,.83,8.5,just='left');record(id,left,bottom,right,top,row,col)}
draws3<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;o<-outcomes[i];enter(r,c);z<-subset(curves,outcome==o);z$x<-z$share;lim<-range(c(z$lower_95,z$upper_95));yt<-pretty(lim,4);curvepanel(z,range(yt),range(z$x),c(.09,.12,.15),yt,letters[i],r,c,paste0(letters[i],'  ',titles[o]),'SHARE30','Difference from reference',setNames(pal['S'],'one'),rep('one',nrow(z)));p<-subset(ct,outcome==o);tx(paste0('BH: overall ',fmt(p$q[p$test=='overall']),'; nonlinear ',fmt(p$q[p$test=='nonlinear'])),.5,.88,8.5);popViewport()}}
export('Figure_S3',draws3,h=170)

draws4<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;o<-outcomes[i];enter(r,c);z<-subset(cs,outcome==o);lim<-range(pretty(range(c(z$lower_95,z$upper_95)),4));tx(paste0(letters[i],'  ',titles[o]),.025,.94,10,TRUE,'left');tx(paste0('Interaction BH4 P = ',fmt(cy$q[cy$outcome==o])),.025,.83,9,just='left');axisforest(z,z$cycle,c('#0072B2','#D55E00'),lim,pretty(lim,4),c(.62,.39),left=.30,right=.95);tx('SHARE30 coefficient per SD',.625,.035,8.5);record(letters[i],.30,.20,.95,.76,r,c);popViewport()}}
export('Figure_S4',draws4,h=150)

draws5<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;o<-outcomes[i];enter(r,c);z<-subset(b,outcome==o&scenario=='primary'&term%in%c('D','P','S'));z<-z[order(match(z$model,c('D','P','S','DP','DS','PS','DPS')),match(z$term,c('D','P','S'))),];lim<-range(pretty(range(c(z$lower_95,z$upper_95)),4));tx(paste0(letters[i],'  ',titles[o]),.025,.96,10,TRUE,'left');tx(paste0('n = ',unique(z$n),'; pointwise 95% CI'),.025,.89,8.5,just='left');labs<-paste(z$term,'|',vapply(seq_len(nrow(z)),function(j){s<-gsub(z$term[j],'',z$model[j],fixed=TRUE);if(!nzchar(s))'C only' else paste0('C + ',s)},character(1)));axisforest(z,labs,pal[z$term],lim,pretty(lim,4),seq(.81,.25,length.out=nrow(z)),left=.34,right=.96,bottom=.17,top=.835);tx('Difference per SD',.65,.035,8.5);record(letters[i],.34,.17,.96,.835,r,c);popViewport()}}
export('Figure_S5',draws5,h=185)
draws6<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;o<-outcomes[i];enter(r,c);v<-subset(cv,outcome==o);v<-v[match(c('D','P','S'),v$added_term),];v$estimate<-v$mean_delta_R2;v$lower_95<-v$delta_R2_split_p025;v$upper_95<-v$delta_R2_split_p975;tx(paste0(letters[i],'  ',titles[o]),.025,.94,10,TRUE,'left');tx('Mean and central 95% split range',.025,.84,8.5,just='left');axisforest(v,c('Add Daily','Add Peak-60','Add SHARE30'),pal[v$added_term],c(-.012,.012),c(-.01,0,.01),c(.67,.49,.31),left=.39,right=.95);tx('Change in out-of-fold R\u00b2',.67,.035,8.5);record(letters[i],.39,.20,.95,.76,r,c);popViewport()}}
export('Figure_S6',draws6,h=150)

draws7<-function(){for(i in 1:4){r<-(i-1)%/%2;c<-(i-1)%%2;enter(r,c);a<-subset(fpc,component_order==i);z<-rbind(data.frame(x=a$minute_of_day/60,estimate=a$mean_curve,g='Mean'),data.frame(x=a$minute_of_day/60,estimate=a$curve_minus_1sd,g='Minus'),data.frame(x=a$minute_of_day/60,estimate=a$curve_plus_1sd,g='Plus'));lim<-range(pretty(range(z$estimate),4));curvepanel(z,lim,c(0,24),c(0,6,12,18,24),pretty(lim,4),letters[i],r,c,paste0(letters[i],'  fPC',i,' (',sprintf('%.1f',a$variance_explained[1]*100),'%)'),'Time of day (h)','MIMS',c(Mean='#424A52',Minus='#0072B2',Plus='#D55E00'),z$g,FALSE);tx('Mean; minus / plus 1 score SD',.5,.875,8.5);popViewport()}}
export('Figure_S7',draws7,h=170)

draws8<-function(){tx('GMM associations and classification uncertainty',.025,.96,11,TRUE,'left');tx('a  Global association tests (BH across two outcomes per analysis)',.025,.88,9.5,TRUE,'left');tx('Classification analysis',.025,.80,9,TRUE,'left');tx('Total fat: BH P',.62,.80,9,TRUE);tx('Trunk fat: BH P',.86,.80,9,TRUE);an<-c('modal_complete_case','modal_pmax_ge_070','posterior_probability_soft','pseudo_class_200');labs<-c('Modal classification','Posterior probability >= 0.70','Soft posterior probabilities','200 pseudo-class draws');for(i in 1:4){y<-.73-(i-1)*.075;tx(labs[i],.025,y,9,just='left');z<-subset(gmm,analysis==an[i]);tx(sprintf('%.4f',z$q[z$outcome=='total_fat']),.62,y,9);tx(sprintf('%.4f',z$q[z$outcome=='trunk_fat']),.86,y,9)};tx('b  Selected 3-class VVE solution: bootstrap agreement',.025,.40,9.5,TRUE,'left');a<-subset(ari,candidate_key=='3_VVE'&success);hh<-hist(a$ari,breaks=seq(-.1,1.0001,.05),plot=FALSE);xs<-function(x).15+(x+.1)/1.1*.80;ys<-function(y).11+y/max(hh$counts)*.21;for(i in seq_along(hh$counts))grid.rect((xs(hh$breaks[i])+xs(hh$breaks[i+1]))/2,(ys(hh$counts[i])+.11)/2,width=xs(hh$breaks[i+1])-xs(hh$breaks[i]),height=ys(hh$counts[i])-.11,gp=gpar(fill='#B9C8D4',col='white'));ln(c(.15,.95),c(.11,.11));ln(c(.15,.15),c(.11,.32));for(v in pretty(c(0,max(hh$counts)),3)){if(v<=max(hh$counts)){ln(c(.14,.15),rep(ys(v),2));tx(v,.13,ys(v),8.5,just='right')}};tx('Count',.025,.33,8.5,just='left');for(t in c(0,.25,.5,.75,1)){ln(rep(xs(t),2),c(.11,.10));tx(t,xs(t),.075,8.5)};tx('Adjusted Rand index',.55,.025,9);tx(paste0('n = ',nrow(a),' successful bootstrap refits; median = ',sprintf('%.3f',median(a$ari))),.95,.345,8.5,just='right')}
export('Figure_S8',draws8,h=150)

draws9<-function(){pushViewport(viewport(x=.5,y=.79,width=1,height=.40));z<-subset(ww,period%in%c('weekday','weekend'));z$x<-z$time_h;curvepanel(z,c(0,30),c(0,24),c(0,6,12,18,24),c(0,10,20,30),'a',0,0,'a  Weekday and weekend activity','Time of day (h)','MIMS',c(weekday='#0072B2',weekend='#D55E00'),z$period,TRUE);tx('Weekday (blue); weekend (orange); paired n = 1,660',.5,.88,8.5);popViewport();tx('b  Stability criteria and observed results',.025,.535,10,TRUE,'left');tx('Criterion',.025,.48,9,TRUE,'left');tx('Observed',.54,.48,9,TRUE);tx('Executed reference',.79,.48,9,TRUE);tx('Status',.965,.48,9,TRUE,'right');lab<-c('Minimum loading correlation','Maximum subspace angle','Survey-score correlation (diagnostic)');ob<-c(sprintf('%.3f',min(stab$loading_correlation)),sprintf('%.2f degrees',max(stab$maximum_subspace_angle_degrees)),paste0(sprintf('%.3f',min(stab$score_correlation_weighted)),' - ',sprintf('%.3f',max(stab$score_correlation_weighted))));crit<-c('>= 0.60','<= 35 degrees','Descriptive');status<-c('Failed','Failed','Reported');for(i in 1:3){y<-.415-(i-1)*.075;tx(lab[i],.025,y,8.5,just='left');tx(ob[i],.54,y,8.5);tx(crit[i],.79,y,8.5);tx(status[i],.965,y,8.5,TRUE,'right')};tx('c  Interpretation',.025,.155,10,TRUE,'left');tx('Weekday-weekend timing translation remains uncertain.',.025,.105,9,just='left');tx('delta_peak_time_h remains withheld; original REVIEW_REQUIRED status retained.',.025,.055,8.5,just='left')}
export('Figure_S9',draws9,h=175)
capture.output(sessionInfo(),file=file.path(sd,'R_sessionInfo.txt'))




