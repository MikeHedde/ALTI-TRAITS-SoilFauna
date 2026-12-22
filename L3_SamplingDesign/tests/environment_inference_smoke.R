suppressPackageStartupMessages(library(data.table))
source("R/environment_inference_core.R")
x<-1:30;r<-2*x+3;M<-matrix(r,30,50)
a<-ei_effect(M,r,x);stopifnot(a$valid_draws==50,a$p_success_all==1,abs(a$beta_full-1)<1e-10)
M[1:12,]<-NA
a<-ei_effect(M,r,x);stopifnot(a$valid_draws==0,a$p_success_all==0,a$p_support==0)
s<-seq(-2,3,length.out=30);k<-s*s+2
b<-ei_skr(matrix(s,30,50),matrix(k,30,50),s,k,"log")
stopifnot(all(b$p_joint==1),all(abs(b$reference_slope-1)<1e-10),all(abs(b$reference_intercept-2)<1e-10))
message("ENVIRONMENT INFERENCE SMOKE SUCCESS")
