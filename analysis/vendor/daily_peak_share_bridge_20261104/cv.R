# Exploratory internal PSU-grouped cross-validation of fixed, historically selected features.
# No model, feature, or progression selection is based on these performance estimates.
suppressPackageStartupMessages(library(splines))

cv_metrics <- function(y, pred, w) {
  stopifnot(length(y)==length(pred), length(y)==length(w), all(is.finite(c(y,pred,w))), all(w>0))
  w <- w/sum(w)
  denominator <- sum(w*(y-sum(w*y))^2)
  if (!is.finite(denominator) || denominator<=0) stop('Nonpositive outcome variance')
  error <- pred-y
  c(RMSE=sqrt(sum(w*error^2)), MAE=sum(w*abs(error)), R2=1-sum(w*error^2)/denominator)
}

make_group_folds <- function(groups, repetitions=50L, folds=5L, seed=20261104L) {
  stopifnot(!anyDuplicated(groups$psu_key), all(groups$cycle %in% c('G','H')))
  groups <- groups[order(groups$cycle,groups$psu_key),,drop=FALSE]
  set.seed(seed)
  result <- matrix(NA_integer_, nrow(groups), repetitions,
                   dimnames=list(groups$psu_key,paste0('repeat_',seq_len(repetitions))))
  for (r in seq_len(repetitions)) for (cy in c('G','H')) {
    ix <- which(groups$cycle==cy)
    if (length(ix)<folds) stop('Fewer PSU groups than folds within cycle')
    shuffled <- sample(ix,length(ix),replace=FALSE)
    labels <- sample.int(folds,folds,replace=FALSE)
    result[shuffled,r] <- rep(labels,length.out=length(ix))
  }
  stopifnot(!anyNA(result), all(result %in% seq_len(folds)))
  list(groups=groups, assignments=result)
}

cv_self_test <- function() {
  g <- data.frame(cycle=rep(c('G','H'),each=13),psu_key=sprintf('p%02d',1:26))
  fm <- make_group_folds(g,repetitions=3)
  stopifnot(identical(fm$assignments,make_group_folds(g,repetitions=3)$assignments))
  for (r in 1:3) for (cy in c('G','H')) {
    sizes <- table(factor(fm$assignments[fm$groups$cycle==cy,r],levels=1:5))
    stopifnot(max(sizes)-min(sizes)<=1)
  }
  values <- cv_metrics(c(1,2,4),c(1,2,4),c(1,2,3))
  stopifnot(identical(unname(values),c(0,0,1)))
  y <- c(1,2,4); pr <- c(1.5,2.5,3); w <- c(1,2,3)
  stopifnot(max(abs(cv_metrics(y,pr,w)-cv_metrics(y,pr,w*17)))<1e-12)
  # A linear exposure's pre-fixed affine scaling cannot change OOF WLS predictions.
  set.seed(20261104); x <- seq(-2,2,length.out=100); z <- rnorm(100); yy <- 1+2*x-z+rnorm(100)
  ww <- seq(.3,2,length.out=100); training <- 1:75; testing <- 76:100
  X <- cbind(1,x,z); Xa <- cbind(1,(x-3)/5,z)
  b <- lm.wfit(X[training,],yy[training],ww[training])$coefficients
  ba <- lm.wfit(Xa[training,],yy[training],ww[training])$coefficients
  stopifnot(max(abs(X[testing,]%*%b-Xa[testing,]%*%ba))<1e-10)
  # Joining group-level folds to repeated people never splits a PSU.
  ix <- rep(seq_len(nrow(fm$groups)),each=3)
  ff <- fm$assignments[ix,1]
  stopifnot(all(vapply(split(ff,ix),function(v)length(unique(v))==1L,logical(1))))
  invisible(TRUE)
}

if ('--self-test' %in% commandArgs(TRUE)) {
  cv_self_test(); cat('CV synthetic checks completed: deterministic folds, balance, weight/affine invariance, PSU integrity.\n')
  quit(save='no',status=0)
}

run_cv <- function() {
  if (!requireNamespace('jsonlite',quietly=TRUE)) stop('jsonlite is required')
  cv_self_test()
  source_path <- 'private_derived/frame.rds'
  script_path <- 'cv.R'
  sha <- function(p) {
    ans <- system2('sha256sum',shQuote(p),stdout=TRUE)
    if (length(ans)!=1L || !is.null(attr(ans,'status'))) stop('Cannot hash input')
    strsplit(ans,'[[:space:]]+')[[1]][1]
  }
  hash_before <- c(frame=sha(source_path),code=sha(script_path))
  output <- 'results/cv'
  if (dir.exists(output) && length(list.files(output,all.files=TRUE,no..=TRUE)))
    stop('Existing CV outputs preserved; choose a new version for a rerun')
  if (file.exists('private_derived/cv_folds.rds'))
    stop('Existing CV mapping preserved; choose a new version for a rerun')
  obj <- readRDS(source_path); f <- obj$f
  if (nrow(f)!=19151L || anyDuplicated(paste(f$cycle,f$SEQN))) stop('Unexpected full-frame keys')
  model_names <- c('C','D','P','S','DP','DS','PS','DPS')
  stopifnot(identical(names(obj$sets),model_names),setequal(names(obj$ys),names(obj$masks)))
  stopifnot(all(vapply(obj$masks,function(m)is.logical(m)&&length(m)==nrow(f)&&!anyNA(m),logical(1))))
  union_mask <- Reduce('|',obj$masks)
  psu_all <- paste(f$cycle,f$SDMVSTRA,f$SDMVPSU,sep=':')
  groups <- unique(data.frame(cycle=as.character(f$cycle[union_mask]),psu_key=psu_all[union_mask]))
  map <- make_group_folds(groups)
  # Fixed mapping across outcomes as well as models. Identifiers stay server-side.
  saveRDS(map,'private_derived/cv_folds.rds')
  fold_ids <- map$assignments[match(psu_all[union_mask],map$groups$psu_key),,drop=FALSE]
  stopifnot(!anyNA(fold_ids))
  dir.create(output,showWarnings=FALSE)
  write.csv(data.frame(input=names(hash_before),sha256=unname(hash_before)),file.path(output,'input_hashes_before.csv'),row.names=FALSE)
  state <- new.env(parent=emptyenv());state$fold_rows<-list();state$repeat_rows<-list();state$digests<-list()
  checkpoint <- function() {
    if(length(state$fold_rows))write.csv(do.call(rbind,state$fold_rows),file.path(output,'fold_audit.csv'),row.names=FALSE)
    if(length(state$repeat_rows))write.csv(do.call(rbind,state$repeat_rows),file.path(output,'repeat_metrics.csv'),row.names=FALSE)
  }
  tryCatch({
    # Hash the mapping itself; no participant or PSU identifiers enter aggregate exports.
    for(r in 1:50) {
      tmp <- tempfile(tmpdir='private_derived')
      writeLines(paste(map$groups$psu_key,map$assignments[,r],sep='='),tmp,useBytes=TRUE)
      state$digests[[r]]<-data.frame(repeat_id=r,fold_mapping_sha256=sha(tmp))
      unlink(tmp)
    }
    write.csv(do.call(rbind,state$digests),file.path(output,'fold_mapping_digests.csv'),row.names=FALSE)
    fold_balance <- do.call(rbind,lapply(1:50,function(r) do.call(rbind,lapply(c('G','H'),function(cy)
      data.frame(repeat_id=r,cycle=cy,fold=1:5,n_psu=as.integer(table(factor(map$assignments[map$groups$cycle==cy,r],levels=1:5))))))))
    write.csv(fold_balance,file.path(output,'fold_balance.csv'),row.names=FALSE)
    for(nm in names(obj$ys)) {
      mask<-obj$masks[[nm]];d<-f[mask,,drop=FALSE];y<-as.numeric(d[[obj$ys[nm]]]);w<-as.numeric(d$WTMEC4YR)
      stopifnot(nrow(d)>0,all(is.finite(c(y,w))),all(w>0))
      row_psu<-psu_all[mask];folds<-map$assignments[match(row_psu,map$groups$psu_key),,drop=FALSE]
      # Contrasts and age spline knots come from the existing fixed specification,
      # not an outcome-aware operation; no test-set outcome informs training.
      designs <- lapply(model_names,function(id) {
        formula <- as.formula(paste('~',paste(c(obj$C,obj$sets[[id]]),collapse='+')))
        X <- model.matrix(formula,d)
        stopifnot(nrow(X)==nrow(d),all(is.finite(X)),identical(rownames(X),rownames(d)))
        X
      });names(designs)<-model_names
      predictions <- array(NA_real_,dim=c(nrow(d),8L,50L),dimnames=list(NULL,model_names,NULL))
      for(r in 1:50) {
        assigned <- integer(nrow(d))
        for(k in 1:5) {
          te<-which(folds[,r]==k);tr<-which(folds[,r]!=k)
          stopifnot(length(te)>0,length(tr)>0,length(intersect(unique(row_psu[tr]),unique(row_psu[te])))==0)
          assigned[te]<-assigned[te]+1L
          for(id in model_names) {
            X<-designs[[id]]
            fit<-lm.wfit(X[tr,,drop=FALSE],y[tr],w[tr])
            if(fit$rank!=ncol(X)||any(!is.finite(fit$coefficients)))
              stop(sprintf('Unestimable WLS: %s repeat=%d fold=%d model=%s',nm,r,k,id))
            pred<-as.vector(X[te,,drop=FALSE]%*%fit$coefficients)
            stopifnot(length(pred)==length(te),all(is.finite(pred)))
            predictions[te,id,r]<-pred
            state$fold_rows[[length(state$fold_rows)+1L]]<-data.frame(
              outcome=nm,repeat_id=r,fold=k,model=id,n_train=length(tr),n_test=length(te),
              train_psu=length(unique(row_psu[tr])),test_psu=length(unique(row_psu[te])),
              rank=fit$rank,columns=ncol(X),train_weight_sum=sum(w[tr]),test_weight_sum=sum(w[te]),
              success=TRUE)
          }
        }
        stopifnot(all(assigned==1L),all(is.finite(predictions[,,r])))
        for(id in model_names) {
          met<-cv_metrics(y,predictions[,id,r],w)
          state$repeat_rows[[length(state$repeat_rows)+1L]]<-data.frame(
            outcome=nm,repeat_id=r,model=id,n=nrow(d),RMSE=met['RMSE'],MAE=met['MAE'],R2=met['R2'])
        }
        cat('CV_COMPLETE_REPEAT',nm,r,'\n')
      }
      saveRDS(list(cycle=d$cycle,SEQN=d$SEQN,observed=y,weight=w,predictions=predictions),
              file.path('private_derived',paste0('cv_oof_',nm,'.rds')))
      checkpoint()
    }
    repeats <- do.call(rbind,state$repeat_rows);rownames(repeats)<-NULL
    summaries <- list();paired <- list();increments <- list()
    for(nm in names(obj$ys)) {
      for(id in model_names) {
        z<-repeats[repeats$outcome==nm & repeats$model==id,,drop=FALSE]
        stopifnot(nrow(z)==50L,setequal(z$repeat_id,1:50))
        row<-data.frame(outcome=nm,model=id,n=z$n[1],complete_repeats=nrow(z))
        for(metric in c('RMSE','MAE','R2')) {
          row[[paste0('mean_',metric)]]<-mean(z[[metric]])
          row[[paste0(metric,'_split_p025')]]<-unname(quantile(z[[metric]],.025,type=7))
          row[[paste0(metric,'_split_p975')]]<-unname(quantile(z[[metric]],.975,type=7))
        };summaries[[length(summaries)+1L]]<-row
      }
      for(reference in c('DP','DS','PS')) {
        a<-repeats[repeats$outcome==nm & repeats$model==reference,,drop=FALSE]
        b<-repeats[repeats$outcome==nm & repeats$model=='DPS',,drop=FALSE]
        a<-a[order(a$repeat_id),];b<-b[order(b$repeat_id),];stopifnot(identical(a$repeat_id,b$repeat_id),identical(a$n,b$n))
        zz<-data.frame(outcome=nm,repeat_id=a$repeat_id,reference=reference,candidate='DPS',
                       added_term=switch(reference,DP='S',DS='P',PS='D'),n=a$n)
        for(metric in c('RMSE','MAE','R2')) {
          zz[[paste0('reference_',metric)]]<-a[[metric]];zz[[paste0('candidate_',metric)]]<-b[[metric]]
          zz[[paste0('delta_',metric)]]<-b[[metric]]-a[[metric]]
        };paired[[length(paired)+1L]]<-zz
        row<-data.frame(outcome=nm,reference=reference,candidate='DPS',added_term=zz$added_term[1],
                         n=zz$n[1],complete_repeats=nrow(zz),rmse_improvement_fraction=mean(zz$delta_RMSE<0))
        for(metric in c('RMSE','MAE','R2')) {
          row[[paste0('mean_reference_',metric)]]<-mean(a[[metric]])
          row[[paste0('mean_candidate_',metric)]]<-mean(b[[metric]])
          row[[paste0('mean_delta_',metric)]]<-mean(zz[[paste0('delta_',metric)]])
          row[[paste0('delta_',metric,'_split_p025')]]<-unname(quantile(zz[[paste0('delta_',metric)]],.025,type=7))
          row[[paste0('delta_',metric,'_split_p975')]]<-unname(quantile(zz[[paste0('delta_',metric)]],.975,type=7))
        };increments[[length(increments)+1L]]<-row
      }
    }
    write.csv(do.call(rbind,summaries),file.path(output,'model_summary.csv'),row.names=FALSE)
    write.csv(do.call(rbind,paired),file.path(output,'paired_repeat_metrics.csv'),row.names=FALSE)
    write.csv(do.call(rbind,increments),file.path(output,'increment_summary.csv'),row.names=FALSE)
    hash_after<-c(frame=sha(source_path),code=sha(script_path));stopifnot(identical(hash_before,hash_after))
    write.csv(data.frame(input=names(hash_after),sha256=unname(hash_after)),file.path(output,'input_hashes_after.csv'),row.names=FALSE)
    stopifnot(length(state$fold_rows)==4L*50L*5L*8L,nrow(repeats)==4L*50L*8L)
    capture.output(sessionInfo(),file=file.path(output,'sessionInfo.txt'))
    jsonlite::write_json(list(completed=TRUE,seed=20261104,folds=5,repetitions=50,models=8,
      outcomes=4,training_fits=length(state$fold_rows),failed_fits=0,input_hashes_unchanged=TRUE,
      progression_threshold_used=FALSE,interpretation='Exploratory internal performance conditional on historically selected fixed features; split ranges are not population confidence intervals'),
      file.path(output,'CV_COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
  },error=function(e) {
    checkpoint()
    jsonlite::write_json(list(completed=FALSE,error=conditionMessage(e),successful_training_fits=length(state$fold_rows),
       complete_model_repeat_rows=length(state$repeat_rows),failed_fits_not_silently_removed=TRUE),
       file.path(output,'CV_FAILED.json'),auto_unbox=TRUE,pretty=TRUE)
    stop(e)
  })
}

run_cv()
