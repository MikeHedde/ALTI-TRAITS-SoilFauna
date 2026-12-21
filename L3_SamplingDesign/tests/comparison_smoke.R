#!/usr/bin/env Rscript
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R","compare_groups.R"))
stopifnot(first_goal(1:6,c(.1,.3,.7,.9,.95,1),.9)==4L,
          is.na(first_goal(1:6,c(.1,.3,.5,.7,.8,1),.9)),
          is.na(first_goal(1:6,rep(NA_real_,6),.9)))
d<-data.table(cohort="fictional",k=1:6)
validate_grid(d,"cohort","k",1:6)
stopifnot(inherits(try(validate_grid(d[-1],"cohort","k",1:6),silent=TRUE),"try-error"))
raw<-data.table(project=c("RMQS","RMQS","RMQS","ORCHAMP"),yr=2024L,
 station=c("A","A","B","C"),method="pitfall",rep=1L,code_ech=c("A1","A1","B1","C1"),
 class=c("Malacostraca","Malacostraca","Diplopoda","Diplopoda"),
 order=c("Isopoda","Isopoda","Fictional","Fictional"),rank=c("S","G","S","S"),
 valid_name=c("Fictus alpha","Fictus","Testus alpha","Testus alpha"),tot_abund=c(2,1,1,99))
a<-audit_other(raw)
stopifnot(a[group=="Isopoda",individuals]==3,a[group=="Isopoda",n_positive_units]==1,
          a[group=="Isopoda",species_level_fraction]==2/3,a[group=="Diplopoda",individuals]==1)
b<-data.table(class=c("Malacostraca","Diplopoda"),order=c("Isopoda","Fictional"),
 species=c("Fictus alpha","Testus alpha"),rank="Species",raw_trait_value="Body_length",trait_value=c(5,NA_real_))
e<-audit_length(raw,b)
stopifnot(e[group=="Isopoda",n_individuals_matched]==2,e[group=="Isopoda",overall_abundance_coverage]==2/3,
          e[group=="Diplopoda",n_individuals_matched]==0)
cat("COMPARISON SMOKE SUCCESS\n")
