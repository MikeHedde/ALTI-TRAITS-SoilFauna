#!/usr/bin/env Rscript
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R","s3_capture_core.R"))
source(file.path(dirname(here),"R","method_complementarity_core.R"))
x<-data.table(method=c("pitfall-trap","pitfall-trap","hand-sorting","DVAC"),taxon=c("fictus a","fictus b","fictus c","fictus b"),count=c(3,1,2,4),trait=c(1,2,4,2))
d<-mc_pair(x,"pitfall-trap","hand-sorting")
stopifnot(d$species_union==3,d$species_b_only==1,d$species_a_only==2,d$matched_union==6,d$jaccard==0)
a<-mc_one(x,"pitfall-trap",c("pitfall-trap","hand-sorting"),1)
b<-mc_one(x,c("pitfall-trap","hand-sorting"),c("pitfall-trap","hand-sorting"),1)
stopifnot(a$richness_recovery==2/3,a$trait_recovery==2/3,a$informative,b$w1==0,b$w1_balanced==0)
alt<-mc_one(x,"pitfall-trap",c("pitfall-trap","hand-sorting"),0,2)
stopifnot(is.na(alt$w1),is.finite(alt$w1_raw),abs(alt$w1_species_scale-alt$w1_raw/2)<1e-10)
e<-mc_one(x[trait==2],"DVAC",c("DVAC","pitfall-trap"),1)
stopifnot(!e$informative,is.na(e$w1))
# Two groups of fictional source weights, same value quoted twice.
br<-data.table(class="Insecta",order="Coleoptera",family="Carabidae",species="Fictus (Fictus) alpha (Author, 1900)",rank="Species",raw_trait_value="Body_length",source_name=c("a","a","b"),trait_value=c(4,4,8))
ref<-mc_reference(br);stopifnot(ref$trait==6,ref$n_sources==2L,ref$taxon=="fictus alpha")
# Four valid methods; one target positive, other methods have fauna from
# other groups. These are provisional zeros, not verified group absences.
methods<-mc_methods
n<-c(10,6,4,1)
raw<-rbindlist(lapply(seq_along(methods),function(i)data.table(project="RMQS",yr=2025L,station="1",method=methods[i],rep=seq_len(n[i]),code_ech=paste0("RMQS_2025_FICTIVE_1_",methods[i],"_",seq_len(n[i])),
 class="Insecta",order="Coleoptera",family="Otheridae",phylum="Arthropoda",tot_abund=1,rank="S",valid_name="Other alpha",CD_COLLECTION=paste0("c",i,"-",seq_len(n[i])))))
g<-copy(raw[method=="pitfall-trap"&rep==1L]);g[,`:=`(family="Carabidae",valid_name="Fictus alpha",CD_COLLECTION="target",tot_abund=3)]
p<-mc_prepare(rbind(raw,g),ref)
stopifnot(length(mc_sites(p$meta,"Carabidae",2025L,methods))==1,nrow(p$records)==1)
result<-mc_run(p)
stopifnot(result$scenarios[group=="Carabidae"&frame=="all4"&combination=="PB+TM+GPD+DVAC",median_matched]==3,
          result$scenarios[group=="Carabidae"&frame=="all4"&combination=="PB+TM+GPD+DVAC",n_informative_ref]==0,
          result$scenarios[group=="Carabidae"&frame=="all4"&combination=="TM",median_matched]==0)
p2<-mc_prepare(rbind(raw,g,g),ref)
stopifnot(length(mc_sites(p2$meta,"Carabidae",2025L,methods))==0)
raw[method=="Xshape-trap"&rep==2L,phylum:="UNUSABLE"]
p3<-mc_prepare(rbind(raw,g),ref)
stopifnot(length(mc_sites(p3$meta,"Carabidae",2025L,methods))==0)
cat("METHOD COMPLEMENTARITY SMOKE SUCCESS\n")
