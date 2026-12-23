suppressPackageStartupMessages({library(data.table);library(yaml);library(survey);library(splines)})

read_gmm_dxa_contract <- function(root) {
  x <- read_yaml(file.path(root,"config","stage11_gmm_dxa_secondary_contract_2026-08-27.yml"))
  if(!identical(x$status,"FROZEN_BEFORE_GMM_DXA_ASSOCIATION")) stop("GMM-DXA contract not frozen")
  x$analyses$pseudo_class$draws <- as.integer(x$analyses$pseudo_class$draws)
  x$analyses$pseudo_class$seed <- as.integer(x$analyses$pseudo_class$seed)
  x
}

run_gate_token <- function(root,script,token) {
  z <- system2("Rscript",c(file.path(root,"scripts",script),root),stdout=TRUE,stderr=TRUE)
  if(!is.null(attr(z,"status")) || !any(grepl(token,z,fixed=TRUE))) stop("Required gate failed: ",script," | ",paste(z,collapse=" | "))
  invisible(TRUE)
}

profile_levels <- c(2L,1L,3L)
profile_labels <- c("intermediate_amplitude_earlier_timed","low_amplitude_late_timed","high_amplitude_later_timed")

encode_gmm_refs <- function(d) {
  d$sex_f <- relevel(factor(d$sex_f,levels=c("Male","Female")),ref="Male")
  d$race_f <- relevel(factor(d$race_f,levels=c("Mexican American","Other Hispanic","Non-Hispanic White","Non-Hispanic Black","Non-Hispanic Asian","Other or multiracial")),ref="Non-Hispanic White")
  d$household_education_f <- relevel(factor(d$household_education_f,levels=c("Less than 9th grade","9th-11th grade","High school/GED","Some college/AA","College graduate or above")),ref="High school/GED")
  d$season_f <- relevel(factor(d$season_f,levels=c("Nov-Apr","May-Oct")),ref="Nov-Apr")
  d$cycle_f <- relevel(factor(d$cycle_f,levels=c("2011-2012","2013-2014")),ref="2011-2012")
  if(!"profile_id_analysis"%in%names(d)) d$profile_id_analysis <- d$profile_id
  d$profile_f <- factor(as.integer(d$profile_id_analysis),levels=profile_levels,labels=profile_labels)
  d
}

make_gmm_design <- function(d) survey::svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC4YR,nest=TRUE,data=encode_gmm_refs(as.data.frame(d)))

make_gmm_formula <- function(y,type,knots,bounds) {
  exposure <- switch(type,modal="profile_f",soft="posterior_1 + posterior_3",stop("Unknown exposure type"))
  as.formula(sprintf("%s ~ %s + ns(age_years_exam, knots=c(%s), Boundary.knots=c(%s))*sex_f + race_f + INDFMPIR + household_education_f + season_f + cycle_f",
    y,exposure,paste(format(knots,digits=16),collapse=","),paste(format(bounds,digits=16),collapse=",")))
}

exposure_terms <- function(model,type) {
  if(type=="modal") grep("^profile_f",names(coef(model)),value=TRUE) else c("posterior_1","posterior_3")
}

wald_block <- function(model,terms) {
  b<-coef(model)[terms];V<-vcov(model)[terms,terms,drop=FALSE];k<-length(terms)
  Fv<-as.numeric(crossprod(b,solve(V,b))/k);ddf<-model$df.residual
  data.table(statistic=Fv,numerator_df=k,denominator_df=ddf,p_raw=pf(Fv,k,ddf,lower.tail=FALSE))
}

profile_gradients <- function(model,design,type) {
  d<-design$variables;w<-weights(design,type="sampling");w<-w/sum(w)
  tt<-delete.response(terms(model));bn<-names(coef(model));out<-vector("list",3L)
  for(j in seq_along(profile_levels)) {
    nd<-d
    if(type=="modal") nd$profile_f<-factor(profile_labels[j],levels=profile_labels)
    else {nd$posterior_1<-as.numeric(profile_levels[j]==1L);nd$posterior_2<-as.numeric(profile_levels[j]==2L);nd$posterior_3<-as.numeric(profile_levels[j]==3L)}
    X<-model.matrix(tt,data=nd,contrasts.arg=model$contrasts,xlev=model$xlevels)
    if(!setequal(colnames(X),bn)) stop("Prediction matrix columns do not match coefficients")
    X<-X[,bn,drop=FALSE];g<-colSums(X*w)
    out[[j]]<-list(profile_id=profile_levels[j],profile_label=profile_labels[j],gradient=g)
  }
  out
}

extract_model_results <- function(model,design,type,analysis,outcome) {
  terms_x<-exposure_terms(model,type);global<-wald_block(model,terms_x)
  global[,`:=`(analysis=analysis,outcome=outcome,n_model=nrow(design$variables),design_df=degf(design),residual_df=model$df.residual)]
  gs<-profile_gradients(model,design,type);b<-coef(model);V<-vcov(model);df<-model$df.residual
  means<-rbindlist(lapply(gs,function(z){est<-sum(z$gradient*b);se<-sqrt(as.numeric(crossprod(z$gradient,V%*%z$gradient)));data.table(analysis=analysis,outcome=outcome,profile_id=z$profile_id,profile_label=z$profile_label,estimate=est,se=se,lower_95=est+qt(.025,df)*se,upper_95=est+qt(.975,df)*se,df=df)}))
  cmb<-t(combn(seq_along(gs),2L));pairs<-rbindlist(lapply(seq_len(nrow(cmb)),function(i){a<-gs[[cmb[i,1]]];c<-gs[[cmb[i,2]]];g<-a$gradient-c$gradient;est<-sum(g*b);se<-sqrt(as.numeric(crossprod(g,V%*%g)));data.table(analysis=analysis,outcome=outcome,profile_a=a$profile_id,label_a=a$profile_label,profile_b=c$profile_id,label_b=c$profile_label,estimate=est,se=se,lower_95=est+qt(.025,df)*se,upper_95=est+qt(.975,df)*se,p_raw=2*pt(abs(est/se),df=df,lower.tail=FALSE),df=df,is_reference_contrast=c$profile_id==2L|a$profile_id==2L)}))
  list(global=global,means=means,pairs=pairs,coef=coef(model)[terms_x],vcov=vcov(model)[terms_x,terms_x,drop=FALSE],residual_df=df)
}

pool_scalar <- function(q,u,dfcom) {
  m<-length(q);qbar<-mean(q);ubar<-mean(u);bb<-if(m>1)var(q)else 0;tv<-ubar+(1+1/m)*bb
  r<-if(ubar>0)(1+1/m)*bb/ubar else 0;vold<-if(r>0)(m-1)*(1+1/r)^2 else Inf
  lambda<-if(is.finite(vold))(r+2/(vold+3))/(r+1) else 0;vobs<-((dfcom+1)/(dfcom+3))*dfcom*(1-lambda)
  df<-if(is.finite(vold))vold*vobs/(vold+vobs) else dfcom;se<-sqrt(tv)
  list(estimate=qbar,se=se,lower_95=qbar+qt(.025,df)*se,upper_95=qbar+qt(.975,df)*se,p_raw=2*pt(abs(qbar/se),df=df,lower.tail=FALSE),df=df,within=ubar,between=bb,missing_information=lambda)
}

pool_multivariate <- function(Q,U,dfcom) {
  m<-nrow(Q);k<-ncol(Q);qbar<-colMeans(Q);ubar<-Reduce("+",U)/m;bb<-stats::cov(Q);tt<-ubar+(1+1/m)*bb
  rj<-(1+1/m)*sum(diag(solve(ubar,bb)))/k;vold<-if(rj>0)(m-1)*(1+1/rj)^2 else Inf
  lambda<-if(is.finite(vold))(rj+2/(vold+3))/(rj+1) else 0;vobs<-((dfcom+1)/(dfcom+3))*dfcom*(1-lambda)
  df<-if(is.finite(vold))vold*vobs/(vold+vobs) else dfcom;Fv<-as.numeric(crossprod(qbar,solve(tt,qbar))/k)
  data.table(statistic=Fv,numerator_df=k,denominator_df=df,p_raw=pf(Fv,k,df,lower.tail=FALSE),average_relative_increase=rj,missing_information=lambda)
}
