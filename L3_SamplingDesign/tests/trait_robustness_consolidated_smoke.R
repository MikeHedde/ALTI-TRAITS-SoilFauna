#!/usr/bin/env Rscript
source("R/trait_robustness_core.R");source("R/trait_robustness_consolidated_core.R")
setDTthreads(2)
Rcpp::sourceCpp("R/trait_robustness_kernel.cpp",cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
# Exact enumeration and nested permutation masks.
d<-tc_design(6,6,20,1);stopifnot(length(d$a)==63,all(tabulate(d$k,6)==choose(6,1:6)),all(d$a[d$draw][d$draw_k==6]==63))
d10<-tc_design(10,6,20,2);stopifnot(length(d10$draw)==120,all(d10$a[d10$draw][d10$draw_k==6]==d10$b[d10$draw][d10$draw_k==6]))
for(b in 1:20)stopifnot(all(d10$a[d10$draw][(b-1)*6+1:6]==cumsum(2^(d10$perm[b,]-1))))
# Exact C++ kernel compared with prior R implementation for random weights,
# including weighted moment, quantile, empty, zero scale and degenerate cases.
set.seed(2);grid<-sort(unique(log(sample(1:100,40))))
for(i in 1:24){
 a<-sample(c(0,0,1:3),length(grid),TRUE);b<-sample(c(0,0,1:4),length(grid),TRUE)
 if(i==1)a[]<-0;if(i==2){a[]<-0;a[1]<-20};if(i==3)b<-a
 cuts<-c(-Inf,log(10),log(40),Inf);sc<-if(i==4)0 else 1.5
 x<-tc_eval_pairs(grid,matrix(a,ncol=1),matrix(b,ncol=1),1L,1L,sum(a),sum(b),sc,cuts,FALSE)
 y<-tr_names(tr_pair(grid,a,b,sc,cuts))
 pairs<-c(w1="w1",w2="w2",ks="ks",w1_native="w1_native",w2_native="w2_native",skew="skew",kurt="kurt",gap="gap",ref_skew="ref_skew",ref_kurt="ref_kurt",bin_weight="bin_weight_recovered",bin_inc="bin_incidence_recovered",range_weight="range_weight_recovered",low_tail="low_tail_fraction",high_tail="high_tail_fraction")
 # Different, equally valid inverse-ECDF implementations can choose
 # different quantiles on exact floating-point boundaries.
 stopifnot(isTRUE(all.equal(unname(x[1,names(pairs)]),unname(y[unname(pairs)]),tolerance=1e-8)))
}
# Station-balanced weights: station A's 3 masses must not outweigh station B's one.
pool<-data.table(block=c("held","other1","other1","other1","other2"),taxon="x",mass=c(999,1,1,1,9))
tr<-tc_train_weighted(pool,"held");stopifnot(identical(tc_train_eligible(tr,4),"x"),length(tc_train_eligible(tr,5))==0)
z<-data.table(taxon=c("x","x"),unit=1:2)
a<-tc_predict(z,tr,2,"individual");b<-tc_predict(z,tr,2,"station")
stopifnot(max(abs(exp(a$S2$grid)-3))<1e-10,max(abs(exp(b$S2$grid)-5))<1e-10,all(abs(b$S4$mat[,1]-.5)<1e-10))
# Joint budget: 2 taxa, rare species of 2 must be censused at n=3
# (vs infeasible at n=2). At full sampling all distributions equal.
g<-log(1:7);v<-1:7;tx<-c(1L,1L,2L,2L,2L,2L,2L);u<-c(1L,2L,1L,1L,2L,2L,2L)
z<-tc_joint(g,v,tx,u,c(1,1),rbind(c(1L,2L),c(2L,1L)),as.integer(c(1,2)),c(2,3,1),c(FALSE,FALSE,TRUE),1,c(-Inf,Inf),1L)
q<-as.data.table(z)
stopifnot(all(q[k==2&budget_id==1&strategy_id==4,feasible]==0),all(q[k==2&budget_id==2&strategy_id==4,feasible]==1),all(abs(q[k==2&budget_id==3,w1])<1e-10),all(q[actual>0,actual]<=q[actual>0,available]))
sm<-tc_joint_summary(z)$summary;sm[,group:="test"]
agg<-tc_summary_aggregate(sm,c("group","k","budget_id","strategy_id"));stopifnot(nrow(agg)==nrow(sm))
# Different numbers of exact vs resampled subsets can give integer or
# non-integer medians; the aggregate column must always be double.
q0<-data.table(g=c("odd","even","even"),evaluations=c(5L,5L,6L),w1=c(.1,.2,.3),p_valid=1)
q0<-tc_summary_aggregate(q0,"g");stopifnot(is.double(q0$median_evaluations),q0[g=="even",median_evaluations]==5.5)
# Streaming regressions must recover directly calculated paired slope when
# 10+ informative station distributions have variable S^2.
env<-tc_new_skr()
for(i in 1:12){
 q<-data.table(skew=i/4,kurt=1+2*(i/4)^2,ref_skew=i/3,ref_kurt=3+3*(i/3)^2)
 tc_add_skr(env,list(group="x"),q,1L,"log")
}
r<-tc_skr_output(env);stopifnot(abs(r$median_slope-2)<1e-8,abs(r$median_reference_slope-3)<1e-8,r$median_pairs==12)
cat("CONSOLIDATED SMOKE SUCCESS\n")
