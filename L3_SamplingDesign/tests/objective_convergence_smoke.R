#!/usr/bin/env Rscript
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
rdir<-file.path(dirname(here),"R")
source(file.path(rdir,"trait_robustness_core.R"));source(file.path(rdir,"objective_convergence_core.R"))
Rcpp::sourceCpp(file.path(rdir,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
x<-data.table(taxon=c("a","b","a","c",NA_character_),count=c(4,4,4,4,3),unit=c(1,1,2,2,2),trait=c(1,2,1,4,NA_real_))
m<-oc_masks(2);stopifnot(identical(as.numeric(m$k),c(1,1,2)))
z<-oc_site(x,x[is.finite(trait)],2,list(scale=1,cuts=c(-Inf,1,Inf)),1,m)
stopifnot(abs(z$ref["Hill_q0"]-3)<1e-10,abs(z$ref["mean_log"]-(8*log(1)+4*log(2)+4*log(4))/16)<1e-10,
 z$error["W1",3]<1e-10,z$error["W2",3]<1e-10,z$error["Hill_q0",3]<1e-10,
 is.na(z$error["SK_log",1]),z$n_count==19)
z0<-oc_site(x,x[0],2,tr_scale(numeric()),NA_real_,m)
stopifnot(!z0$ref_ok["W1"],z0$ref_ok["Hill_q0"])
s<-rbindlist(lapply(1:12,function(i){a<-oc_site_summary(z,m);a[,site:=as.character(i)];a}))
o<-oc_aggregate(s,as.character(1:12),as.character(1:12),100,1)
stopifnot(all(o[k==2 & n_ref>0,p_success]==1),all(o[n_ref==0,p_success_all]==0))
W<-oc_boot_weights(c("a","a","b"),100,2);stopifnot(all(W[1,]==W[2,]))
cat("OBJECTIVE CONVERGENCE SMOKE SUCCESS\n")
