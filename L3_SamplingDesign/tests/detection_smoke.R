#!/usr/bin/env Rscript
# Fictional data only: check traps, model parametrisation, meta-regression.
suppressPackageStartupMessages({library(data.table);library(unmarked)})
here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R/detection_model.R"))
sites <- data.table(site=c("a","b","c"))
units <- data.table(site=c("a","a","b","b","c"),unit=c(1,2,1,3,2))
det <- data.table(site=c("a","b","c"),unit=c(1,1,2),taxon=c("x","y","x"))
y<-build_history(sites,units,det,"x")
stopifnot(y[1,1]==1,y[1,2]==0,y[2,1]==0,y[2,3]==0,is.na(y[2,2]),y[3,2]==1,all(is.na(y[,4:10])))
stopifnot(all.equal(cumulative_p(.2,1:5),1-.8^(1:5)),all(diff(cumulative_p(.2,1:10))>0))
set.seed(20261221)
N<-800;truth_p<-.24;psi<-.65
z<-rbinom(N,1,psi); yy<-matrix(rbinom(N*6,1,truth_p),nrow=N)*z
yy[1:200,5:6]<-NA
fit<-occu(~1~1,unmarkedFrameOccu(yy),engine="C")
stopifnot(abs(plogis(coef(fit,type="det")[1])-truth_p)<.05)
x<-seq(-1,1,length.out=50);se<-rep(.1,50)
y<- .4+1.2*x + rnorm(50,0,.2)
m<-meta_reml(y,se,x)
stopifnot(abs(m$b[2]-1.2)<.15,m$tau2>0,m$n==50,all(eigen(m$V,symmetric=TRUE)$values>0))
message("Detection model synthetic smoke test passed")
