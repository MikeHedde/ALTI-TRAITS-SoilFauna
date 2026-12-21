#!/usr/bin/env Rscript
# All names/records are fictional. Test ID resolution and method separation.
suppressPackageStartupMessages(library(data.table))
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R","earthworm_published.R"))
num<-function(x)suppressWarnings(as.numeric(x))
key<-function(x)tolower(sub("^([A-Za-z-]+ [a-z-]+).*$","\\1",x))
fullkey<-function(x)tolower(x)
tax<-data.table(original_id_taxon=c("fictional1","fictional2","fictional3"),
                name_for_analysis=c("Fictigenus alpha minor","Fictigenus alpha major","Fictigenus beta"),
                species_for_analysis=c("alpha","alpha","beta"),
                subspecies_for_analysis=c("minor","major",NA_character_),
                abbreviated_revised_name=c("A","B","C"),
                drilobase_name=c("Fictigenus alpha","Fictigenus alpha","Fictigenus beta"),
                bouche72_name=c("Fictigenus alpha minor","Fictigenus alpha major","Fictigenus beta"),
                qiuandbouche98_name=c("Fictigenus alpha minor","Fictigenus alpha major","Fictigenus beta"),
                Misirlioglu_name=c("Fictigenus alpha minor","Fictigenus alpha major","Fictigenus beta"))
s<-data.table(id_station=c("A","B","C"),source="Vers2022",
              type=c("quantitative and qualitative","qualitative","quantitative"))
a<-data.table(id_station=c("A","A","A","A","B","C"),source="Vers2022",
              suffix=c("1","2","Q","allsix","1","Q"),sample_area=c(.0625,.0625,NA,.0625,.0625,NA),
              original_id_taxon=c("fictional1","fictional2","fictional1","fictional3","fictional1","fictional2"),
              abbreviated_revised_name=c("A","B","A","C","A","B"),development_stage="adult",
              state_of_specimen="full",abundance=c(1,1,1,2,1,1),body_mass=c(1,2,100,5,50,100))
a[,replicate_id:=paste(id_station,source,suffix,sep="_")]
af<-tempfile();sf<-tempfile();fwrite(a,af,sep=";");fwrite(s,sf,sep=";")
out<-new.env(); save_t<-function(x,n)assign(n,copy(x),envir=out)
w<-read_published_worms(af,sf,tax,num,save_t)
stopifnot(nrow(w$raw[methode=="quantitatif"])==3L,
          setequal(w$individual[methode=="quantitatif",taxon],tax$name_for_analysis[1:2]),
          nrow(w$individual[methode=="quantitatif"])==2L,
          all(w$individual[methode=="quantitatif",biomasse]<10),
          is.na(w$raw[methode=="quantitatif"&id_station=="A"&abondance==2,replicat]),
          out$earthworm_published_station_audit$n_declared_quant_without_quant_records==1L,
          out$earthworm_published_station_audit$n_quarantined_sites==1L)
b<-data.table(species=c("Fictigenus alpha","Fictigenus alpha","Fictigenus beta"),
              subspecies=c("Fictigenus alpha minor","","Fictigenus beta beta"),
              rank=c("Subspecies","Species","Subspecies"),val=c(2,3,4),
              taxon=c("fictigenus alpha","fictigenus alpha","fictigenus beta"))
m<-map_published_betsi(b,tax,fullkey,key,save_t)
stopifnot(nrow(m)==2L,setequal(m$taxon,c("Fictigenus alpha minor","Fictigenus beta")),
          out$earthworm_published_betsi_alias_audit[alias=="fictigenus alpha",match_rule]=="unresolved")
unlink(c(af,sf));message("Published earthworm smoke test passed")
