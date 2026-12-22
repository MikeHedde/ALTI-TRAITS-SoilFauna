#!/usr/bin/env Rscript
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
rdir<-file.path(dirname(here),"R")
source(file.path(rdir,"trait_robustness_core.R"));source(file.path(rdir,"trait_robustness_consolidated_core.R"));source(file.path(rdir,"capture_tradeoff_core.R"))
Rcpp::sourceCpp(file.path(rdir,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
# A fictional PB sample and an added GPD sample, one unmatched animal per method.
x<-data.table(method=c("PB","PB","PB","GPD","GPD","GPD"),
 taxon=c("a","b",NA,"c","b",NA),trait=c(1,2,NA,4,2,NA),count=c(4L,2L,1L,4L,1L,1L))
p<-list(PB="PB",PB_GPD=c("PB","GPD"))
sc<-tr_scale(log(c(1,2,4)))
a<-ct_rare_call(x,c("PB","GPD"),p,c(5,7,10,13,14),30,sc,101)
stopifnot(all(a[feasible==1,actual==target]),all(a[feasible==0,actual==0]),all(a$matched<=a$actual),
          all(a[portfolio=="PB"&target==7,matched]==6),
          all(a[portfolio=="PB_GPD"&target==13,matched]==11),
          all(a[portfolio=="PB_GPD"&target==13,abs(w1)<1e-12]),
          all(a[portfolio=="PB"&target>=10,feasible]==0),
          all(a[target==14,feasible]==0))
# Identical portfolios: same random ranking and exact trait recovery.
b<-ct_rare_call(x,c("PB","GPD"),list(one="PB",two="PB"),c(3,5,7),20,sc,102)
stopifnot(identical(b[portfolio=="one",w1],b[portfolio=="two",w1]))
acc<-tc_new_skr();meta<-list(group="Test",year=2025L,frame="fiction",contrast="PB -> PB_GPD",support="S3_all_captured",site="fiction")
s<-ct_pair_rare(a,"PB","PB_GPD",meta,acc)
t<-ct_aggregate_rare(s);stopifnot(all(t[target==10,n_paired]==0),all(t[target==5,n_paired]==1),all(t[target==10,n_aug_feasible]==1))
# Units and actual capture counts: include unweighed individuals.
grid<-log(c(1,2,3));v<-c(1L,2L,3L);sp<-c(1L,1L,2L);u<-c(1L,1L,2L);perm<-matrix(c(1L,2L,2L,1L),2,byrow=TRUE)
q<-as.data.table(tc_joint(grid,v,sp,u,c(1,1),perm,1:2,c(2,3),c(FALSE,FALSE),1,c(-Inf,Inf),3,2L))
q<-ct_add_counts(q,perm,1:2,c(5,4));stopifnot(all(q[k==2,captured]==9),all(q[draw==1&k==1,captured]==5),all(q[draw==2&k==1,captured]==4))
s<-ct_joint_site(q,"Earthworms",2,"fiction","monolith",9)
t<-ct_aggregate_joint(s$band,"band");stopifnot(all(t$n_sites==1),all(t$p_feasible>=0&t$p_feasible<=1))
# No trait, no false distance success; all catches retained.
u<-copy(x);u[,trait:=NA_real_];o<-ct_rare_call(u,c("PB","GPD"),p,5,5,tr_scale(numeric()),104)
stopifnot(all(o$matched==0),all(is.na(o$w1)))
# RMQS station prefix precedes year, which precedes explicit method/unit.
ids<-c("RMQS_9999_FICTIVE_2025_PB1","RMQS_9999_FICTIVE_2025_GPD4",
 "RMQS_9999_FICTIVE_2025_GPD5","OTHER_9999_FICTIVE_2025_PB1","RMQS_9999_FICTIVE_2025_PB11")
u<-ct_parse_rmqs_units(ids,c("PB","GPD","GPD","PB","PB"))
stopifnot(identical(u$unit_ok,c(TRUE,TRUE,FALSE,FALSE,FALSE)),u$site[1]==u$site[2])
cat("CAPTURE TRADEOFF SMOKE SUCCESS\n")
