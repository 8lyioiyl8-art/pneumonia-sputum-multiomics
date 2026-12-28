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
 tag=g[1]; n=as.integer(g[2]);m=as.integer(g[3]);elapsed=tag %in% c('SE','FE')
 z=do.call(rbind,strsplit(readLines(input,n=n),"\t",fixed=TRUE))
 fixed=data.frame(original_round=factor(z[,1],levels=c("R1","R2","R3")),age_years=as.numeric(z[,2]),sex=factor(z[,3],levels=c("female","male")),elapsed_days=as.numeric(z[,4]),patient_id=z[,5],admission_id=z[,6],within_round_sampling_offset=as.numeric(z[,7]),stringsAsFactors=FALSE)
 raw=readLines(input,n=m,warn=FALSE)
 stopifnot(length(raw)==m,nrow(fixed)==n)
 # Parse supplied 17-digit doubles using the same JSON engine as registered models.
 vary=if(elapsed)c("elapsed_days","age_years","sex") else c("original_round","within_round_sampling_offset","age_years","sex")
 keep=complete.cases(fixed[,vary])
 ff=reformulate(vary,"molecular_outcome")
 form=reformulate(c(vary,"(1 | patient_id)","(1 | admission_id)"),"molecular_outcome")
 L=if(elapsed) matrix(c(0,1,0,0),nrow=1) else rbind(c(0,1,0,0,0,0),c(0,0,1,0,0,0),c(0,-1,1,0,0,0))
 keys=if(elapsed)"effect_1" else c("R2_minus_R1","R3_minus_R1","R3_minus_R2")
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
     paste(tag,paste0(model_id,":",keys),M,ng,nc,reason,
           sprintf("%.17g",stat[,1]),sprintf("%.17g",stat[,2]),sprintf("%.17g",stat[,3]),sprintf("%.17g",stat[,4]),sprintf("%.17g",stat[,5]),sep="\t")
   }
   if(ng<2L||length(unique(d$molecular_outcome))<2L)return(cols("support"))
   X=model.matrix(ff,d)
   if(qr(X)$rank<ncol(X))return(cols("rank"))
   if(M<=ncol(X))return(cols("df"))
   if(ng==nc)return(cols("indistinguishable"))
   if(nc>=M||ng>=M)return(cols("intercept"))
   tryCatch({
      fit=suppressMessages(suppressWarnings(lmerTest::lmer(form,data=d,REML=TRUE,na.action=na.fail,start=list(theta=c(1,1)))))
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
       if(FALSE)return(cols("REML_EXACT_CONSTANT_ERROR"))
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
 writeLines(c("scope\thypothesis_id\tn\tpatients\tadmissions\tstatus\tbeta\tlo\thi\tp\tdf",unlist(ans)),savefile)
 cat("DONE",tag,"models",m,"seconds",as.numeric(difftime(Sys.time(),start,units="secs")),"\n");flush(stdout())
}
close(input)

