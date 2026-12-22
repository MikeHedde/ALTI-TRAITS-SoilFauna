#!/usr/bin/env Rscript
source("R/decision_grid_core.R")
d<-data.table(group="a",metric="rich",k=1:4,reference=4,value=c(.4,.8,.95,1),n_sites=20,n_valid=c(20,5,20,20))
x<-dg_threshold(d,c("group","metric"),.8)
stopifnot(x$k_before_reference==3,x$value_at_best==.95,x$metric=="rich")
stopifnot(dg_threshold(d,c("group","metric"),1)$status=="not_attained_before_reference")
d<-data.table(group="a",year=2025L,frame="all4",combination=c("PB","PB+TM"),n_union_positive=20L,
 n_union_identified=20L,n_informative_ref=20L,n_valid_w1=20L,log_iqr=1,
 median_richness_recovery=c(.8,.8),p_ge20=c(.8,.9),p_ge2traits=c(.8,.9),p_w1_le01=c(.7,.8))
d<-dg_combinations(d)
stopifnot(all(d$PB==10L),identical(d$TM,c(0L,6L)),all(dg_screen(d,.8)$yield_pass=="pass"))
c<-dg_default_cost()
stopifnot(all(is.na(dg_cost(d,c)$total_person_min)),all(dg_pareto(d,dg_cost(d,c))$status=="unresolved"))
c[,c("field_fixed_person_min","field_per_unit_person_min","lab_per_unit_person_min"):=.(0,1,1)]
co<-dg_cost(d,c);stopifnot(identical(co$total_person_min,c(20,32)))
p<-dg_pareto(d,co)
stopifnot(p[goal=="inventory"&combination=="PB+TM",status]=="dominated",
 all(p[goal=="yield",status]=="nondominated"))
cat("Decision grid smoke test passed\n")
