# Audit GBIF - run from the ALTI-TRAITS-SoilFauna repository root.
stopifnot(dir.exists("L1_FaunalData/scripts"), dir.exists("data"))
raw_dir <- "data/raw/GBIF"
cache_dir <- "data/processed/L1_GBIF_cache"
out_dir <- "L1_FaunalData/outputs/tables"
registry <- "data/metadata/L1_GBIF_downloads.csv"
# install.packages(c('rgbif','dplyr','tidyr','purrr','tibble','sf','ggplot2','writexl','jsonlite','knitr','scales'))
library(rgbif); library(dplyr); library(tidyr); library(purrr)
library(tibble); library(sf); library(ggplot2)

# ---- Configuration ----
groupes <- tribble(
  ~Groupe, ~Taxon, ~Rang,
  'Vers de terre','Crassiclitellata','ORDER',
  'Carabes','Carabidae','FAMILY',
  'Araignees','Araneae','ORDER',
  'Collemboles','Collembola','CLASS',
  'Diplopodes','Diplopoda','CLASS'
)

# Le rang attendu est vérifié strictement pour tous les groupes.
dep_MC <- c('03','07','11','12','15','19','21','23','30','42','43','46','48','58','63','69','71','81','82','87','89')
dep_Alpes <- c('04','05','06','26','38','73','74','83','84')
refresh_downloads <- TRUE # TRUE: nouvelle extraction; FALSE: reutilisation des cles
refresh_metadata <- TRUE
annee_recente <- 2015L
for (p in c(raw_dir, cache_dir, out_dir, 'L1_FaunalData/outputs/figures', 'data/metadata')) dir.create(p, recursive=TRUE, showWarnings=FALSE)
territoires <- c('France','France geolocalisee','Massif central','Alpes')
ratio <- function(a, b) {
  r <- 100 * a / b
  r[!is.finite(r)] <- NA_real_
  r
}
scalar <- function(x) if (length(x)) paste(as.character(x),collapse='; ') else NA_character_
min_year <- function(x) if (all(is.na(x))) NA_integer_ else min(x,na.rm=TRUE)
max_year <- function(x) if (all(is.na(x))) NA_integer_ else max(x,na.rm=TRUE)

# ---- Taxonomie: correspondance exacte, validation visible ----
tax <- map_dfr(seq_len(nrow(groupes)), function(i) {
  
  g <- groupes[i, ]
  
  t <- name_backbone(
    name = g$Taxon,
    rank = g$Rang
  )
  
  # Vérification de la correspondance taxonomique
  if (
    nrow(t) != 1 ||
    is.na(t$usageKey) ||
    t$matchType != "EXACT" ||
    !identical(t$canonicalName[[1]], g$Taxon[[1]])
  ) {
    stop("Taxon à vérifier : ", g$Taxon)
  }
  
  # Vérification du rang : erreur bloquante
  if (toupper(t$rank) != g$Rang) {
    stop(
      "Rang taxonomique incorrect : ",
      g$Taxon,
      " ; attendu : ", g$Rang,
      " ; obtenu : ", t$rank
    )
  }
  
  # Vérification du statut : simple avertissement
  if (t$status != "ACCEPTED") {
    warning(
      "Statut taxonomique à vérifier : ",
      g$Taxon, " / ", t$status
    )
  }
  
  bind_cols(
    g,
    t |> select(
      usageKey, scientificName, rank,
      status, confidence, matchType
    )
  )
})

print(tax)

# ---- Extraction nationale: aucune restriction de coordonnees ou de statut ----
get_group <- function(g) {
  keyfile <- file.path(cache_dir,paste0(g$Taxon,'_FR_all_',g$usageKey,'.rds'))
  # Reuse the published download registry before considering a new request.
  if (!refresh_downloads && file.exists(registry)) {
    reg <- read.csv(registry, colClasses = "character")
    keys <- unique(reg$Key[reg$Taxon == g$Taxon & !is.na(reg$Key) & nzchar(reg$Key)])
    if (length(keys) > 1L) stop("Multiple download keys in registry: ", g$Taxon)
    if (length(keys) == 1L) saveRDS(keys, keyfile)
  }
  if (!file.exists(keyfile) && !refresh_downloads)
    stop("Missing historical download key for ", g$Taxon,
         ". Restore cache or registry; set refresh_downloads = TRUE only for a new audit.")
  if (refresh_downloads) {
    if (!all(nzchar(Sys.getenv(c('GBIF_USER','GBIF_PWD','GBIF_EMAIL'))))) stop('Configurer les identifiants GBIF dans .Renviron')
    req <- occ_download(pred('taxonKey',g$usageKey),pred('country','FR'),format='SIMPLE_CSV')
    saveRDS(as.character(req),keyfile)
  }
  key <- readRDS(keyfile)
  m <- occ_download_meta(key)
  if (m$status %in% c('FAILED','KILLED','CANCELLED')) stop('Telechargement echoue: ',key,' ; activer refresh_downloads')
  if (m$status!='SUCCEEDED') occ_download_wait(key)
  m <- occ_download_meta(key)
  if (m$status!='SUCCEEDED') stop('Telechargement non termine: ',key)
  x <- occ_download_import(occ_download_get(key,path=raw_dir,overwrite=FALSE)) |> as_tibble()
  required <- c('gbifID','datasetKey','speciesKey','occurrenceStatus','decimalLongitude','decimalLatitude','year','issue')
  stopifnot(all(required %in% names(x)))
  x <- x |> mutate(gbifID=as.character(gbifID),datasetKey=as.character(datasetKey))
  if (any(is.na(x$gbifID)|x$gbifID==''|is.na(x$datasetKey)|x$datasetKey=='')) stop('Identifiants manquants: ',g$Taxon)
  n_raw <- nrow(x)
  x <- distinct(x,gbifID,.keep_all=TRUE)
  list(data=x, trace=tibble(Groupe=g$Groupe,Taxon=g$Taxon,Key=key,DOI=scalar(m$doi),Date=scalar(m$created),N_import=n_raw,N_uniques=nrow(x)))
}

# ---- Departements: proxy administratif, couche mise en cache ----
geo_url <- 'https://raw.githubusercontent.com/gregoiredavid/france-geojson/master/departements.geojson'
geo_file <- file.path(cache_dir, 'departements.geojson')
if (!file.exists(geo_file)) download.file(geo_url,geo_file,mode='wb')
dep <- st_read(geo_file,quiet=TRUE) |> st_make_valid() |> st_transform(2154) |> select(code,nom) |> filter(code %in% c(sprintf('%02d',1:95),'2A','2B'))
stopifnot(all(c(dep_MC,dep_Alpes) %in% dep$code),!anyDuplicated(dep$code))
# France geolocalisee: coordonnees valides, sans principaux flags bloquants,
# ET intersectant un departement de la couche. Ce n'est pas exactement hasGeospatialIssue=FALSE.
flags <- 'ZERO_COORDINATE|COORDINATE_OUT_OF_RANGE|COORDINATE_INVALID|COUNTRY_COORDINATE_MISMATCH'
spatialise <- function(x) {
  x <- x |> mutate(Statut=case_when(
    toupper(occurrenceStatus) %in% c('PRESENT','DETECTED') ~ 'Detection',
    toupper(occurrenceStatus) %in% c('ABSENT','NOT_DETECTED') ~ 'Non-detection',
    TRUE ~ 'Indetermine'),
    coord_ok=is.finite(decimalLongitude)&is.finite(decimalLatitude)&
      abs(decimalLongitude)<=180&abs(decimalLatitude)<=90&
      !(decimalLongitude==0&decimalLatitude==0)&!grepl(flags,coalesce(issue,'')),
    code=NA_character_, Ambigu=FALSE)
  idx <- which(x$coord_ok & dplyr::between(x$decimalLongitude,-7,11) & dplyr::between(x$decimalLatitude,40,53))
  if (length(idx)) {
    pts <- st_as_sf(x[idx,c('decimalLongitude','decimalLatitude')],coords=c('decimalLongitude','decimalLatitude'),crs=4326) |> st_transform(2154)
    hits <- st_intersects(pts,dep)
    x$code[idx] <- vapply(hits,function(h) if(length(h)==1) dep$code[h] else NA_character_,character(1))
    x$Ambigu[idx] <- lengths(hits)>1
  }
  x |> mutate(Geo=!is.na(code),MC=code %in% dep_MC,Alpes=code %in% dep_Alpes)
}

# ---- Statistiques par territoire, sans double comptage aux limites ----
mesures <- function(x) tibble(
  N_JDD=n_distinct(x$datasetKey),N_occ=nrow(x),
  N_det=sum(x$Statut=='Detection'),N_non_det=sum(x$Statut=='Non-detection'),
  N_indet=sum(x$Statut=='Indetermine'),
  N_especes=n_distinct(x$speciesKey[x$Statut=='Detection'],na.rm=TRUE),
  N_loc=n_distinct(x$decimalLongitude[x$Geo],x$decimalLatitude[x$Geo]),
  Debut=min_year(x$year),Fin=max_year(x$year),N_sans_annee=sum(is.na(x$year)),
  N_JDD_2000=n_distinct(x$datasetKey[!is.na(x$year)&x$year>=2000]),
  N_JDD_recents=n_distinct(x$datasetKey[!is.na(x$year)&x$year>=annee_recente]),
  Part_top1=if(nrow(x)) 100*max(table(x$datasetKey))/nrow(x) else NA_real_,
  Part_top3=if(nrow(x)) 100*sum(head(sort(table(x$datasetKey),decreasing=TRUE),3))/nrow(x) else NA_real_)
subsets <- function(x) list(France=x,'France geolocalisee'=filter(x,Geo),'Massif central'=filter(x,MC),Alpes=filter(x,Alpes))
results <- map(seq_len(nrow(tax)),function(i){
  g <- tax[i,]; message('Groupe: ',g$Groupe)
  a <- get_group(g); x <- spatialise(a$data); s <- subsets(x)
  syn <- imap_dfr(s,~mutate(mesures(.x),Territoire=.y,.before=1))
  jdd <- imap_dfr(s,function(z,territory){
    if (!nrow(z)) return(tibble())
    z |> group_by(datasetKey) |> group_modify(~mesures(mutate(.x,datasetKey=.y$datasetKey))) |>
      ungroup() |> mutate(Territoire=territory,.before=1)
  })
  temporal <- imap_dfr(s,function(z,t) z |> filter(!is.na(year)) |>
    mutate(Decennie=10L*(year %/% 10L)) |> count(Decennie,name='N_occ') |> mutate(Territoire=t))
  list(syn=mutate(syn,Groupe=g$Groupe,.before=1),
       jdd=mutate(jdd,Groupe=g$Groupe,.before=1),
       temporal=mutate(temporal,Groupe=g$Groupe,.before=1),
       trace=mutate(a$trace,N_coord_ok=sum(x$coord_ok),N_geo=sum(x$Geo),N_ambigus=sum(x$Ambigu)),
       familles=x |> count(family,sort=TRUE) |> mutate(Groupe=g$Groupe,.before=1))
})
syn <- map_dfr(results,'syn'); jdd <- map_dfr(results,'jdd'); temporal <- map_dfr(results,'temporal')
trace <- map_dfr(results,'trace'); familles <- map_dfr(results,'familles')

# Dénominateurs nationaux pour chaque groupe
metrics <- c('N_JDD','N_occ','N_especes','N_loc')
syn <- syn |> group_by(Groupe) |> mutate(across(all_of(metrics),
  list(pct_FR=~ratio(.x,.x[Territoire=='France']),pct_geo=~ratio(.x,.x[Territoire=='France geolocalisee'])))) |> ungroup()
# Les localites nationales sont par definition les localites attribuees a un departement.
# Contribution d'un JDD au territoire (et non sa proportion nationale).
jdd <- jdd |> group_by(Groupe,Territoire) |> mutate(Pct_occ_territoire=ratio(N_occ,sum(N_occ))) |> ungroup()

# ---- Métadonnées: une seule requête par JDD, avec cache et retries ----
get_meta <- function(k){
  f <- file.path(cache_dir,paste0('jdd_',k,'.rds'))
  if(file.exists(f)&&!refresh_metadata) return(readRDS(f))
  d <- NULL
  for(i in 1:3){
    d <- tryCatch(dataset_get(k),error=function(e) NULL)
    if(!is.null(d)) break
    Sys.sleep(i)
  }
  orgkey <- scalar(d$publishingOrganizationKey)
  org <- NA_character_
  if(!is.na(orgkey)){
    of <- file.path(cache_dir,paste0('org_',orgkey,'.rds'))
    if(file.exists(of)&&!refresh_metadata) org <- readRDS(of) else {
      o <- tryCatch(jsonlite::fromJSON(paste0('https://api.gbif.org/v1/organization/',orgkey)),error=function(e) NULL)
      org <- scalar(o$title); if(!is.na(org)) saveRDS(org,of)
    }
  }
  out <- tibble(datasetKey=k,Titre=scalar(d$title),Type=scalar(d$type),
    Organisation=org,OrganisationKey=orgkey,Licence=scalar(d$license),DOI=scalar(d$doi),
    Description=scalar(d$description),URL=paste0('https://www.gbif.org/dataset/',k),
    Meta_OK=!is.null(d))
  if(!is.null(d)) saveRDS(out,f)
  out
}
if (!nrow(jdd)) stop('Aucun JDD dans les extractions')
meta <- map_dfr(unique(jdd$datasetKey),get_meta)
# Une ligne par JDD et groupe, avec mesures par territoire
jdd_wide <- jdd |> select(-N_JDD,-Part_top1,-Part_top3) |>
  mutate(Territoire=recode(Territoire,'France'='FR','France geolocalisee'='Geo','Massif central'='MC','Alpes'='Alpes')) |>
  pivot_wider(names_from=Territoire,values_from= c(N_occ,N_det,N_non_det,N_indet,N_especes,N_loc,Debut,Fin,N_sans_annee,N_JDD_2000,N_JDD_recents,Pct_occ_territoire),names_glue='{.value}_{Territoire}',
    values_fill=list(N_occ=0,N_det=0,N_non_det=0,N_indet=0,N_especes=0,N_loc=0,N_sans_annee=0,N_JDD_2000=0,N_JDD_recents=0,Pct_occ_territoire=0))
for(t in c('FR','Geo','MC','Alpes')) for(m in c('N_occ','N_especes','N_loc')) {
  nm <- paste0(m,'_',t); if(!nm %in% names(jdd_wide)) jdd_wide[[nm]] <- 0L
}
jdd_wide <- jdd_wide |> mutate(Pct_JDD_MC=ratio(N_occ_MC,N_occ_FR),Pct_JDD_Alpes=ratio(N_occ_Alpes,N_occ_FR)) |>
  left_join(meta,by='datasetKey') |> relocate(Titre,Organisation,.after=Groupe) |> arrange(Groupe,desc(N_occ_FR))
multigroup <- jdd_wide |> group_by(datasetKey,Titre,Organisation) |> summarise(
  N_groupes_FR=n_distinct(Groupe),N_groupes_MC=sum(N_occ_MC>0),N_groupes_Alpes=sum(N_occ_Alpes>0),
  Groupes_MC=paste(Groupe[N_occ_MC>0],collapse='; '),Groupes_Alpes=paste(Groupe[N_occ_Alpes>0],collapse='; '),
  N_occ_FR=sum(N_occ_FR),N_occ_MC=sum(N_occ_MC),N_occ_Alpes=sum(N_occ_Alpes),.groups='drop') |> arrange(desc(N_groupes_MC+N_groupes_Alpes),desc(N_occ_FR))
# Surface des périmètres: référence métropolitaine de la couche uniquement.
area <- dep |> filter(code %in% c(sprintf('%02d',1:95),'2A','2B')) |> mutate(km2=as.numeric(st_area(geometry))/1e6) |> st_drop_geometry()
areas <- tibble(Territoire=c('France metropolitaine','Massif central','Alpes'),km2=c(sum(area$km2),sum(area$km2[area$code %in% dep_MC]),sum(area$km2[area$code %in% dep_Alpes]))) |> mutate(Pct_surface=ratio(km2,km2[1]))
# Référence surfacique indicative, pas un indice d'effort; export séparé.
# Contrôles
stopifnot(all(syn$N_occ==syn$N_det+syn$N_non_det+syn$N_indet))
stopifnot(all(syn$N_occ_pct_FR<=100,na.rm=TRUE))
write.csv(trace,file.path(out_dir,'trace.csv'),row.names=FALSE)
# Do not overwrite the historical registry automatically.
if (!file.exists(registry)) write.csv(trace,registry,row.names=FALSE)
writexl::write_xlsx(list(Synthese=syn,JDD=jdd_wide,JDD_MC=filter(jdd_wide,N_occ_MC>0),JDD_Alpes=filter(jdd_wide,N_occ_Alpes>0),Multigroupes=multigroup,Taxonomie=tax,Extractions=trace,Familles=familles,Decennies=temporal,Surfaces=areas), file.path(out_dir,'Inventaire_JDD.xlsx'))
saveRDS(list(syn=syn,jdd=jdd_wide,jdd_long=jdd,meta=meta,multi=multigroup,trace=trace,tax=tax,temporal=temporal,areas=areas,dep_MC=dep_MC,dep_Alpes=dep_Alpes,date=Sys.time(),annee_recente=annee_recente),file.path(out_dir,'audit.rds'))
message('Audit termine. Rendre L1_FaunalData/Rapport_GBIF.qmd avec Quarto.')
