#!/usr/bin/env Rscript
# Reuse validated simulation aggregates; no cost assumptions, no data leakage.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
con<-args[1];ct<-args[2];out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
rd<-function(p,f)fread(file.path(p,paste0(f,".csv")))
save_t<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
stopifnot(identical(rd(con,"INPUT_MD5"),rd(ct,"INPUT_MD5")))
# Resource dominance: minimize the recorded resource coordinates, maximize
# each success criterion and feasibility. No monetary prices or joint probabilities.
pareto<-function(M,tol=1e-10){
 stopifnot(is.matrix(M),all(is.finite(M)))
 vapply(seq_len(nrow(M)),function(i){
  delta<-sweep(M,2,M[i,],"-")
  !any(rowSums(delta<=tol)==ncol(M)&rowSums(delta< -tol)>0)
 },logical(1))
}
gs<-c("Carabidae_RMQS","Earthworms")
J<-rbindlist(lapply(gs,function(g)rd(con,paste0("07_joint_measurement_",g))))[budget_type=="absolute"]
J[, `:=`(p_SK_cond=fifelse(p_ref_moments>0,p_SK/p_ref_moments,NA_real_),p_SK_raw_cond=fifelse(p_ref_moments>0,p_SK_raw/p_ref_moments,NA_real_))]
# Same population and frame within each Pareto computation. 3 representation
# targets, all site failures included. Feasibility distinguished from success.
J[,frontier:=pareto(as.matrix(cbind(k,budget,-p_w1,-p_SK,-p_SK_raw,-p_feasible))),by=.(group,reference)]
J[,frontier_2pt_tolerance:=pareto(as.matrix(cbind(k,budget,-round(p_w1/.02)*.02,-round(p_SK/.02)*.02,-round(p_SK_raw/.02)*.02,-round(p_feasible/.02)*.02))),by=.(group,reference)]
cols<-c("group","reference","k","budget","strategy","n_sites","actual","p_feasible","p_w1","p_w2","p_ks","p_SK","p_SK_raw","p_ref_moments","p_SK_cond","p_SK_raw_cond","frontier","frontier_2pt_tolerance")
save_t(J[,..cols],"05_pareto_units_weighing")
# Separate minimum-resources solutions per target: single metric and joint
# marginal requirements. The latter is NOT P(all metrics simultaneously).
spec<-data.table(objective=c("W1","W2","KS","moments_log_all","moments_raw_all","moments_log_informative","moments_raw_informative","W1_and_log_marginal","W1_and_raw_marginal"),
 col=c("p_w1","p_w2","p_ks","p_SK","p_SK_raw","p_SK_cond","p_SK_raw_cond","min_log","min_raw"))
J[,min_log:=pmin(p_w1,p_SK)];J[,min_raw:=pmin(p_w1,p_SK_raw)]
grid<-CJ(group=gs,reference=c(6L,10L),objective=spec$objective,target=c(.6,.8,.9))
grid<-grid[group!="Earthworms"|reference==6L];ans<-list()
for(i in seq_len(nrow(grid))){
 a<-grid[i];x<-J[group==a$group&reference==a$reference];nm<-spec[objective==a$objective,col]
 x[,value:=get(nm)]
 mx<-max(x[p_feasible>=.95,value],na.rm=TRUE)
 ok<-x[is.finite(value)&value>=a$target&p_feasible>=.95]
 if(nrow(ok)){
  # Minimize field units and budget only; retain all tied strategies.
  ok<-ok[pareto(as.matrix(cbind(k,budget)))]
  # report every tied strategy to avoid choosing arbitrary winners
  r<-ok[,.(k,budget,strategy,actual,value,p_feasible,p_ref_moments,n_sites)]
  r[,status:="attained"]
 }else r<-data.table(k=NA_real_,budget=NA_real_,strategy=NA_character_,actual=NA_real_,value=NA_real_,p_feasible=NA_real_,p_ref_moments=first(x$p_ref_moments),n_sites=first(x$n_sites),status="not_attained")
 r[, `:=`(group=a$group,reference=a$reference,objective=a$objective,target=a$target,max_attained=mx)]
 ans[[i]]<-r
}
save_t(rbindlist(ans),"06_minimum_resources")
# Paired protocol case: GPD entire, 11 stations in the measured union.
a<-rd(ct,"13_protocol_capture_units_weighing")[strategy=="proportional"]
a[,gpd:=as.integer(portfolio=="PB_GPD")]
a[,frontier:=pareto(as.matrix(cbind(pb_effort,gpd,budget,-p_distribution,-p_log_moments,-p_raw_moments,-p_feasible)))]
save_t(a[,.(group,portfolio,pb_effort,gpd,budget,n_sites,median_captured,median_available,median_actual,p_feasible,p_distribution,p_log_moments,p_raw_moments,frontier)],"07_pareto_paired_protocol")
# Analysis of S4 vs S2 on identical eligible calibration support. Report each
# minimum separately; changes across minima are support changes, not predictions.
C<-rbindlist(lapply(gs,function(g)rd(con,paste0("04_calibration_fidelity_",g))))
A<-rbindlist(lapply(gs,function(g)rd(con,paste0("03_calibration_coverage_",g))))
keys<-c("group","nominal","minimum","weighting","support")
mets<-c("w1","w2","ks","skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE")
p<-merge(C[scenario=="S2_LOSO",c(keys,"n_sites","observed_shared","n_moments",mets),with=FALSE],C[scenario=="S4_LOSO",c(keys,"n_sites","observed_shared","n_moments",mets),with=FALSE],by=keys,suffixes=c("_S2","_S4"))
stopifnot(all(p$n_sites_S2==p$n_sites_S4),all(p$observed_shared_S2==p$observed_shared_S4))
for(m in mets)p[,(paste0("delta_",m)):=get(paste0(m,"_S4"))-get(paste0(m,"_S2"))]
p<-merge(p,A,by=c("group","nominal","minimum"))
save_t(p,"08_LOSO_support_tradeoff")
# Compare all strategies on same effort, budget, frame. Previous kernel's
# pair_delta columns are site medians of paired error differences, not
# differences between pooled group medians.
save_t(J[,.(group,reference,k,budget,strategy,n_sites,actual,p_feasible,p_w1,p_w2,p_ks,p_SK,p_SK_raw,p_ref_moments,p_SK_cond,p_SK_raw_cond,pair_delta_w1,pair_delta_kurt_MAE,pair_delta_skew_MAE,pair_delta_skew_raw_MAE,pair_delta_kurt_raw_MAE)],"09_strategy_comparison")
# Rank criterion disagreement on same complete actual frame, not pseudo-replication.
u<-J[k==reference&budget%in%c(20,30,50,100)]
save_t(u[,.(strategy=strategy,actual=actual,p_feasible=p_feasible,W1=p_w1,log_moments=p_SK,raw_moments=p_SK_raw,reference_moments=p_ref_moments),by=.(group,reference,budget)],"10_strategy_full_effort")
writeLines(c("Inputs: frozen consolidated 200 and capture-tradeoff 200; matching input MD5. Exact nondominance and sensitivity with rounded success probabilities (2 percentage point grid; not statistical equivalence). Resource coordinates are unit number, requested budget, and GPD addition when applicable; no costs or exchange rates inferred. Target 60/80/90%; feasibility >=95%. Marginal requirements not simultaneous event probabilities. Conditional moments denominator is informative full-reference sites/draws; unconditional and reference support shown. Different reference frames not pooled. S4 vs S2 same held-out support per threshold, weights individual vs station; no S5."),file.path(out,"DECISION_SETTINGS.txt"))
message("AUTONOMOUS DECISION SUCCESS")
