#!/usr/bin/env Rscript
# Entirely fictional fixtures: no project data, site names or observed results.
suppressPackageStartupMessages(library(data.table))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])))
module <- dirname(here)
local({
  root <- tempfile("alti-synthetic-")
  dir.create(root)
  on.exit(unlink(root, recursive=TRUE), add=TRUE)
  src <- file.path(root,"input")
  out <- file.path(root,"output")
  dirs <- c("data/external/betsi/full_dump","data/raw/carabidae","data/processed/earthworms")
  for (p in dirs) dir.create(file.path(src,p), recursive=TRUE)
  # Invented genus/species names and numerical values; eight distinct traits.
  suffix <- c("alfa","beta","gamma","delta","epsilon","zeta","eta","theta")
  beetles <- paste("Ficticarabus",suffix)
  worms <- paste("Fictilumbricus",suffix)
  traits <- rbindlist(list(
    data.table(family="Carabidae",species=beetles,raw_trait_value="Body_length",trait_value=seq(4,18,2),source_name="Synthetic only"),
    data.table(family="Carabidae",species=beetles,raw_trait_value="Fresh_body_weight",trait_value=seq(4,18,2)^3,source_name="Synthetic only"),
    data.table(family="Lumbricidae",species=worms,raw_trait_value="Fresh_body_weight",trait_value=seq(.2,1.6,.2),source_name="Lombriciens de France — synthetic fixture")
  ))
  traits[, `:=`(rank="Species",subspecies="",taxon_id=seq_len(.N))]
  betsi_dir <- file.path(src,dirs[1])
  fwrite(traits,file.path(betsi_dir,"betsi_all.csv"),sep=";")
  tax <- data.table(bouche72_name=worms,drilobase_name=worms,name_for_analysis=worms,
                    original_id_taxon=paste0("fictional_taxon_",seq_along(worms)),
                    species_for_analysis=suffix,subspecies_for_analysis=NA_character_,
                    abbreviated_revised_name=paste0("f",seq_along(worms)),
                    qiuandbouche98_name=worms,Misirlioglu_name=worms)
  fwrite(tax,file.path(betsi_dir,"VERS2022_taxonomy.csv"),sep=";")
  set.seed(42)
  car <- rbindlist(lapply(c(2024L,2025L),function(yr){
    z <- CJ(site=c("SyntheticA","SyntheticB","SyntheticC"),unit=seq_len(if(yr==2024)6L else 10L),sp=seq_along(beetles))
    # Make site compositions distinct without removing any species.
    z <- rbind(z,z[site=="SyntheticA"&sp<=3],z[site=="SyntheticC"&sp>=6])
    z[, `:=`(PROJET=paste0("RMQS_",yr),METHODE="Pitfall",NOM_STATION=site,
             ID_ECHANTILLON=paste0(site,"_PB",unit),RANG="ES",NOM_VALIDE=beetles[sp],
             ABONDANCE_TOTALE=1L,`MASSE (mg)`=(2+2*sp)^3 * exp(rnorm(.N,0,.2)))]
    z[,c("site","unit","sp"):=NULL]
    z
  }))
  # Deliberately include a captured but unweighed specimen.
  car[1,`MASSE (mg)`:=NA_real_]
  fwrite(car,file.path(src,dirs[2],"carabidae.csv"),sep=";",na="")
  w <- CJ(id_station=c("SyntheticX","SyntheticY","SyntheticZ"),replicat=1:6,sp=seq_along(worms))
  w <- rbind(w,w[id_station=="SyntheticX"&sp<=3],w[id_station=="SyntheticZ"&sp>=6])
  w[, `:=`(id_indiv=paste0("fictional",seq_len(.N)),taxon=worms[sp],methode="quantitatif",stade="adulte",etat="entier",
           abondance=1L,biomasse=(sp*.2)*exp(rnorm(.N,0,.2)))]
  w[,sp:=NULL]
  saveRDS(w,file.path(src,dirs[3],"earthworms_raw_clean.rds"))
  saveRDS(w,file.path(src,dirs[3],"earthworms_mass_individual_adult_subadult.rds"))
  # Default smoke test exercises the published-ID route. Keep an explicit
  # legacy run option for old data archives.
  if(Sys.getenv("ALTI_TEST_LEGACY")!="1"){
    pp <- file.path(src,"data/external/earthworms/published"); dir.create(pp,recursive=TRUE)
    wa <- w[,.(id_station,source="Vers2022",
               replicate_id=paste0(id_station,"_Vers2022_",replicat),
               sample_area=.0625,original_id_taxon=tax$original_id_taxon[match(taxon,worms)],
               abbreviated_revised_name=tax$abbreviated_revised_name[match(taxon,worms)],
               development_stage="adult",state_of_specimen="full",abundance=abondance,body_mass=biomasse)]
    # A Q record at a mixed-method station must never alter the quantitative mean.
    q <- copy(wa[1]);q[, `:=`(replicate_id=paste0(id_station,"_Vers2022_Q"),sample_area=NA_real_,body_mass=999)]
    ws <- unique(wa[,.(id_station,source,type="quantitative")])
    ws[id_station==q$id_station,type:="quantitative and qualitative"]
    fwrite(rbind(wa,q),file.path(pp,"VERS2022_assemblages.csv"),sep=";")
    fwrite(ws,file.path(pp,"VERS2022_stations.csv"),sep=";")
  }
  exe <- file.path(R.home("bin"),"Rscript")
  for (script in c("run.R","scale_sensitivity.R","intermediate_coverage.R")) {
    code <- system2(exe,c("--vanilla",shQuote(file.path(module,"R",script)),shQuote(src),shQuote(out)))
    stopifnot(code==0L)
  }
  tab <- function(name) fread(file.path(out,"tables",paste0(name,".csv")))
  eff <- tab("effort_curves")
  stopifnot(setequal(eff$cohort,c("Carabidae_RMQS","Earthworms")),
            setequal(eff[scope=="common",scenario],c("mass","emp","betsi")),
            all(eff[cohort=="Earthworms",n_sites]==3),all(eff[cohort=="Carabidae_RMQS",n_sites]==6),all(eff$median_w1>=0),all(eff$mean_valid_fraction==1),
            all(eff[k==6L,median_w1]<1e-10))
  if(Sys.getenv("ALTI_TEST_LEGACY")!="1"){
    stopifnot(tab("earthworm_published_station_audit")$n_quant_with_records==3L,
       tab("earthworm_published_protocol_audit")[method=="qualitatif",sum(n_mass)]==1L,
       max(tab("observed_species_coverage")[cohort=="Earthworms",emp],na.rm=TRUE)<10)
  }
  cov <- tab("coverage")
  stopifnot(all(cov$complete),all(cov$taxa_betsi==8),cov[cohort=="Carabidae_RMQS",measured]<cov[cohort=="Carabidae_RMQS",captured])
  cal <- tab("calibration_diagnostic")
  stopifnot(nrow(cal)==2L,all(is.finite(cal$slope)),all(cal$slope>0))
  ranks <- tab("site_rank_agreement")
  stopifnot(all(is.finite(ranks$rho_emp)),all(is.finite(ranks$rho_betsi)))
  sc <- tab("effort_curves_mass_scale_sensitivity")
  stopifnot(nrow(sc)==nrow(eff),all(sc$median_w1>=0),!"mean_p_w1_le_0_1" %in% names(sc),
            all(sc[scenario=="mass",factor]==1))
  stopifnot(nrow(tab("individual_curves"))>0,
            length(list.files(file.path(out,"figures"),pattern="\\.png$"))==8L,
            file.exists(file.path(out,"input_md5.txt")),file.exists(file.path(out,"sessionInfo.txt")))
  inter <- tab("intermediate_coverage_curves")
  stopifnot(all(inter[metric=="incidence_coverage"&k==1L,n_valid]==0L),
            all(inter[metric %in% c("relative_richness","reference_abundance_represented")&k==6L,median]==1),
            all(inter[is.finite(median),median>=0&median<=1]))
  ext <- tab("effort_curves_10trap_sensitivity")
  stopifnot(all(ext$cohort=="Carabidae_RMQS"),all(ext$n_sites==3L),max(ext$k)==10L,
            all(ext[k==10L,median_w1]<1e-10),
            all(tab("site_year_protocol_audit")[cohort=="Carabidae_RMQS",n_site_years]==3L))
  source(file.path(module,"R","effort_design.R"),local=TRUE)
  dr <- design_draws(10L,6L,3L)
  stopifnot(all(vapply(seq_len(100L),function(i)all(vapply(seq_len(6L),function(k)
    identical(dr[[k]][[i]]$reference,dr[[6L]][[i]]$reference)&&length(dr[[k]][[i]]$selected)==k&&
    all(dr[[k]][[i]]$selected%in%dr[[6L]][[i]]$reference),logical(1))),logical(1))))
  code<-system2(exe,c("--vanilla",shQuote(file.path(module,"R","earthworm_diagnostics.R")),shQuote(src),shQuote(out)))
  stopifnot(code==0L,
    abs(sum(tab("earthworm_log_mass_partition")$fraction)-1)<1e-10,
    all(tab("earthworm_count_effort_by_stage")[k==6L&metric=="richness_recovered",median]==1),
    tab("earthworm_unit_audit_v2")$eligible_joint==3L)
  message("Synthetic end-to-end smoke test passed")
})
