#!/usr/bin/env Rscript
# Synthetic recovery and boundary behaviour; no project data.
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R","earthworm_detection_model.R"))
set.seed(5832)
z<-rbinom(5000,1,.65);y<-z*rbinom(5000,6,.35)
f<-worm_occ_fit(y)
stopifnot(f$status=="ok",abs(f$p_reference-.35)<.04,abs(mean(f$psi)-.65)<.05)
season<-rep(0:1,each=3000);z<-rbinom(length(season),1,plogis(-.05+.6*season))
y<-z*rbinom(length(season),6,plogis(-1+.85*season))
x<-cbind(1,season)
f<-worm_occ_fit(y,X=x,Z=x)
stopifnot(f$status=="ok",abs(f$b[4]-.85)<.15)
stopifnot(worm_occ_fit(c(rep(0,20),rep(1,5)))$status=="too_few_repeated",
          all.equal(worm_observed_recovery(1:6,1),(1:6)/6),
          all(worm_observed_recovery(1:6,6)==1),
          worm_observed_recovery(2,2)==.6)
# Regression test for mixed odd/even stratum reference medians:
# explicit casting must avoid data.table aggregation type conflicts.
suppressPackageStartupMessages(library(data.table))
d<-data.table(g=c(1,1,1,2,2),n=1:5)
stopifnot(identical(d[,.(median_n=as.numeric(median(n))),by=g]$median_n,c(2,4.5)))
set.seed(9182)
z<-rbinom(10000,1,.65);p<-rbeta(10000,2.4,5.6)
y<-z*rbinom(10000,6,p)
f<-worm_bb_fit(y)
stopifnot(f$status=="ok",abs(f$p-.30)<.07,abs(f$rho-1/9)<.07,
          abs(f$psi-.65)<.12,f$delta_aic<0,all(diff(f$cumulative)>0))
message("Earthworm detection smoke test passed")
