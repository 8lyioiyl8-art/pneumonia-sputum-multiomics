# Reconstructed records arrive over an anonymous pipe. Only feature-level aggregates leave this process.
stopifnot(nzchar(Sys.getenv('SLURM_JOB_ID')))
suppressPackageStartupMessages(library(lmerTest))
out<-commandArgs(TRUE)[1]
options(digits=17,warn=0)
nworkers=as.integer(Sys.getenv("SLURM_CPUS_PER_TASK"))
cat(R.version.string,as.character(packageVersion("lmerTest")),as.character(packageVersion("lme4")),as.character(packageVersion("Rcpp")),"\n")
input=file("stdin","r")
decode=function(z) strsplit(z,"\t",fixed=TRUE)[[1]]
repeat {
 hdr=readLines(input,n=1,warn=FALSE)
 if(!length(hdr))break
 g=decode(hdr)
 tag=g[1]; n=as.integer(g[2]);m=as.integer(g[3]);paired=substr(tag,1,1)=="P"
 z=do.call(rbind,strsplit(readLines(input,n=n),"\t",fixed=TRUE))
 fixed=data.frame(original_round=factor(z[,1],levels=c("R1","R2","R3")),age_years=as.numeric(z[,2]),sex=factor(z[,3],levels=c("female","male")),patient_id=z[,5],admission_id=z[,6],pair_id=z[,8],sample_site=factor(z[,9],levels=c("sputum","throat")),round_reference_group=factor(z[,10],levels=c("HDZ_control","pneumonia_R1","pneumonia_R2","pneumonia_R3")),stringsAsFactors=FALSE)
 if(paired)fixed$within_round_sampling_offset=as.numeric(z[,7])
 raw=readLines(input,n=m,warn=FALSE)
 stopifnot(length(raw)==m,nrow(fixed)==n)
 # Parse supplied 17-digit doubles using the same JSON engine as registered models.
 if(paired){
    keep=complete.cases(fixed[,c("original_round","within_round_sampling_offset","sample_site","age_years","sex")])
    ff=molecular_outcome~original_round+within_round_sampling_offset+sample_site+age_years+sex+sample_site:original_round
    form=molecular_outcome~original_round+within_round_sampling_offset+sample_site+age_years+sex+sample_site:original_round+(1|patient_id)+(1|admission_id)
    keys=c("effect_1","effect_2")
    L=diag(9)[8:9,,drop=FALSE]
 } else {
    keep=complete.cases(fixed[,c("round_reference_group","age_years","sex")])
    ff=molecular_outcome~round_reference_group+age_years+sex
    keys=c("R1_vs_HDZ","R2_vs_HDZ","R3_vs_HDZ")
    L=diag(6)[2:4,,drop=FALSE]
 }
 calc=function(ii){
   line=raw[ii]
   model_id=substr(line,1,64)
   vec=jsonlite::fromJSON(paste0("[",gsub("NA","null",chartr("\t",",",substring(line,66)),fixed=TRUE),"]"),simplifyVector=FALSE)
   y=vapply(vec,function(x)if(is.null(x))NA_real_ else x,numeric(1))
   stopifnot(length(y)==n)
   ok=keep & is.finite(y)
   d=fixed[ok,,drop=FALSE];d$molecular_outcome=y[ok]
   M=nrow(d);ng=length(unique(d$patient_id));nc=length(unique(d$admission_id))
   cols=function(reason,stat=matrix(NA_real_,nrow=length(keys),ncol=5)){
     paste(tag,paste0(model_id,":",keys),M,ng,nc,if(paired)length(unique(d$pair_id)) else M,reason,
           sprintf("%.17g",stat[,1]),sprintf("%.17g",stat[,2]),sprintf("%.17g",stat[,3]),sprintf("%.17g",stat[,4]),sprintf("%.17g",stat[,5]),sep="\t")
   }
   if(ng<2L||length(unique(d$molecular_outcome))<2L)return(cols("support"))
   X=model.matrix(ff,d)
   if(qr(X)$rank<ncol(X))return(cols("rank"))
   if(M<=ncol(X))return(cols("df"))
   if(!paired){
      return(tryCatch({
         d$weights_fit=rep(1,M)
         fit=lm(ff,d,weights=weights_fit,na.action=na.fail)
         if(fit$rank<length(coef(fit)))return(cols("rankfit"))
         v=sandwich::vcovCL(fit,cluster=d$patient_id,type="HC1",cadjust=TRUE,fix=FALSE)
         if(min(eigen(v,symmetric=TRUE,only.values=TRUE)$values)< -1e-8)return(cols("cov_psd"))
         if(any(!is.finite(coef(fit)))||any(!is.finite(v))||any(diag(v)<=0))return(cols("uncertain"))
         se=sqrt(diag(v)[2:4]);b=unname(coef(fit)[2:4]);delta=qt(.975,ng-1)*se
         cols("ESTIMATED",cbind(b,b-delta,b+delta,2*pt(abs(b/se),ng-1,lower.tail=FALSE),rep(ng-1,3)))
      },error=function(e)cols(paste0("TOOL_ERROR_",class(e)[1]))))
   }
   stopifnot(ncol(X)==9L,identical(colnames(X)[8:9],c("original_roundR2:sample_sitethroat","original_roundR3:sample_sitethroat")))
   if(ng==nc)return(cols("indistinguishable"))
   if(nc>=M||ng>=M)return(cols("intercept"))
   tryCatch({
      fit=suppressMessages(suppressWarnings(lmerTest::lmer(form,data=d,REML=TRUE,na.action=na.fail)))
      opt=fit@optinfo$conv
      if(length(opt$lme4$messages)||any(opt$opt!=0))return(cols("convergence"))
      if(lme4::isSingular(fit,tol=.0001))return(cols("singularity"))
      dd=coef(summary(fit,ddf="Satterthwaite"))[,"df"]
      if(any(!is.finite(dd)|dd<=0))return(cols("dfmissing"))
      stats=t(vapply(seq_along(keys),function(row){
         q=lmerTest::contest1D(fit,L=L[row,],rhs=0,ddf="Satterthwaite",confint=TRUE,level=.95)
         c(q$Estimate[1],q$lower[1],q$upper[1],q[[grep("^Pr",names(q))[1]]][1],q$df[1])
      },numeric(5)))
      if(!all(is.finite(stats)))return(cols("invalid_contrast"))
      cols("ESTIMATED",stats)
   },error=function(e){
       uniform=nrow(unique(d[,c("admission_id","molecular_outcome")]))==nc
       if(uniform && M>nc+ncol(X))return(cols("REML_EXACT_CONSTANT_ERROR"))
       return(cols(paste0("TOOL_ERROR_",class(e)[1])))
   })
 }
 t0=proc.time()
 start=Sys.time()
 cat("START",tag,"registered",m,"at",format(start),"\n");flush(stdout())
 ans=parallel::mclapply(seq_len(m),calc,mc.cores=nworkers,mc.preschedule=TRUE,mc.set.seed=FALSE)
 stopifnot(!any(vapply(ans,inherits,FALSE,"try-error")),all(lengths(ans)==length(keys)))
 savefile=file.path(out,paste0(tag,"_refit.tsv"))
 stopifnot(!file.exists(savefile))
 writeLines(c("scope\thypothesis_id\tn\tpatients\tadmissions\tobservations\tstatus\tbeta\tlo\thi\tp\tdf",unlist(ans)),savefile)
 cat("DONE",tag,"models",m,"seconds",as.numeric(difftime(Sys.time(),start,units="secs")),"\n");flush(stdout())
}
close(input)

