#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R/earthworm_units.R"))
# A: two represented units, four genuine no-record monoliths.
# B: positive unallocated record, not an observed zero.
# C: measured adult but no corresponding count (contradiction).
# D: juvenile-only count, not lack of an actual monolith.
# Q: qualitative, strictly excluded.
r<-data.table(id_station=c("A","A","B","B","C","D","D","Q"),
             methode=c(rep("quantitatif",7),"qualitatif"),
             replicat=c(1,2,1,NA,2,3,4,1),
             taxon=rep("Fictilumbricus alfa",8),etat="entier",
             stade=c("adulte","adulte","adulte","adulte","adulte","juvénile","cocon","adulte"),
             abondance=c(2,1,1,2,0,3,1,5),id_indiv=paste0("x",1:8))
m<-r[c(1,2,3,4,5,8),.(id_station,methode,replicat,taxon,etat,stade,id_indiv,biomasse=.2)]
z<-prepare_worm_units(r,m,tolower,as.numeric)
stopifnot(nrow(z$registry)==4L,!any(z$registry$site=="Q"),
          z$registry[site=="A",eligible_joint],
          z$registry[site=="A",represented_labels]==2,
          nrow(z$units[site=="A"])==6L,
          !z$registry[site=="B",eligible_joint],z$registry[site=="B",unallocated_adult]==2,
          z$registry[site=="C",eligible_joint],!z$registry[site=="C",eligible_adult_count_curve],
          z$registry[site=="C",adult_zero_with_mass]==1L,
          z$registry[site=="D",eligible_joint],z$registry[site=="D",n_all]==3,
          z$registry[site=="D",n_adult]==0,
          sum(z$records$count,na.rm=TRUE)==6, sum(is.finite(z$records$mass))==5L,
          !any(z$all_counts$stade=="cocon"))
message("Earthworm allocation synthetic smoke test passed")
