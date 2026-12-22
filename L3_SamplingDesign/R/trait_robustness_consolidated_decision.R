#!/usr/bin/env Rscript
# Descriptive Pareto combinations; no economic optimum or prescribed cutoff.
suppressPackageStartupMessages(library(data.table))
args<-commandArgs(TRUE);stopifnot(length(args)==1L)
out<-args[1]
j<-rbindlist(lapply(list.files(out,"^07_joint_measurement_.*[.]csv$",full.names=TRUE),fread))
stopifnot(nrow(j)>0)
j[,p_SK_given_reference:=fifelse(p_ref_moments>0,p_SK/p_ref_moments,NA_real_)]
# Probabilities already include infeasible designs and non-estimable candidate
# moments; conditional-reference criterion is explicitly different.
criteria<-c("p_w1","p_w2","p_ks","p_SK","p_SK_raw","p_SK_given_reference")
res<-list()
for(g in unique(j$group))for(r in unique(j[group==g,reference]))for(s in unique(j[group==g&reference==r,strategy]))for(btype in unique(j$budget_type)){
 a<-j[group==g&reference==r&strategy==s&budget_type==btype]
 for(cr in criteria)for(target in c(.5,.8)){
  z<-a[is.finite(get(cr))&get(cr)>=target]
  attained<-if(any(is.finite(a[[cr]])))max(a[[cr]],na.rm=TRUE)else NA_real_
  meta<-data.table(group=g,reference=r,strategy=s,budget_type=btype,criterion=cr,target=target,max_attained=attained)
  if(!nrow(z)){res[[length(res)+1L]]<-cbind(meta,data.table(status="not_attained",k=NA_integer_,budget=NA_real_,p_success=NA_real_,median_actual=NA_real_,p_feasible=NA_real_,n_sites=NA_integer_));next}
  ok<-vapply(seq_len(nrow(z)),function(i)!any(z$k<=z$k[i]&z$budget<=z$budget[i]&(z$k<z$k[i]|z$budget<z$budget[i])),logical(1))
  v<-z[ok,.(k,budget,p_success=get(cr),median_actual=actual,p_feasible,n_sites)]
  res[[length(res)+1L]]<-cbind(meta[rep(1L,nrow(v))],status="pareto",v)
 }
}
fwrite(rbindlist(res),file.path(out,"13_joint_pareto_illustrative.csv"),na="")
cat("JOINT DECISION GRID SUCCESS\n")
