#!/usr/bin/env Rscript
# Private environmental extraction; station keys and covariates kept outside Git.
suppressPackageStartupMessages({library(terra);library(data.table)})
setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
source(file.path(here,"environment_covariates_core.R"))
args<-commandArgs(TRUE);stopifnot(length(args)==4L)
src<-normalizePath(args[1]);regf<-normalizePath(args[2]);rd<-normalizePath(args[3]);out<-args[4];dir.create(out,recursive=TRUE,showWarnings=FALSE)
cf<-file.path(src,"data/raw/carabidae/carabidae.csv");wf<-file.path(src,"data/external/earthworms/published/VERS2022_stations.csv")
c<-fread(cf,sep=";",encoding="Latin-1",colClasses="character",select=c("PROJET","METHODE","NOM_STATION","ID_ECHANTILLON","X (Longitude)","Y (Latitude)","ALTITUDE","DATE"))
c<-c[PROJET%chin%c("RMQS_2024","RMQS_2025")&METHODE=="Pitfall"]
c[,year:=as.integer(sub("RMQS_","",PROJET))];c[,site:=paste(year,trimws(NOM_STATION),sep="::")]
xy<-ev_coordinates(c[["X (Longitude)"]],c[["Y (Latitude)"]]);c[,c("lon","lat","coord_valid"):=list(xy$lon,xy$lat,xy$valid)]
c[,altitude:=ev_num(ALTITUDE)];c[,doy:=as.numeric(format(as.Date(DATE,format="%d/%m/%Y"),"%j"))]
c<-cbind(c,ev_prefix(c$ID_ECHANTILLON))
c[parsed_year!=year|is.na(parsed_year),c("station_code","prefix"):=list(NA_integer_,NA_character_)]
# Each name-year must have exactly one valid coordinate pair. No averaging conflicts.
car<-c[,{
 p<-unique(.SD[coord_valid==TRUE,.(lon,lat)]);good<-nrow(p)==1L&&all(coord_valid)
 a<-unique(station_code[!is.na(station_code)]); data.table(n_records=.N,n_coord_pairs=nrow(p),coord_ok=good,
  lon=if(good)p$lon else NA_real_,lat=if(good)p$lat else NA_real_,
  altitude=ev_unique_value(altitude),doy=ev_unique_value(doy),
  station_code=if(length(a)==1)a else NA_integer_)
},by=.(year,site)]
car[,cohort:="Carabidae_RMQS"]
# Crosswalk to count register only through an exact normalized explicit sample
# prefix AND year/station number; never use city-only or CD_STATION guessing.
reg<-fread(regf,sep=";",encoding="Latin-1",colClasses="character",select=c("project","yr","station","code_ech"))
reg<-reg[project=="RMQS"];reg<-cbind(reg,ev_prefix(reg$code_ech,FALSE))
rp<-unique(reg[parsed_year==as.integer(yr)&station_code==as.integer(station),.(year=parsed_year,prefix,station_code)])
cp<-unique(c[!is.na(station_code)&!is.na(prefix),.(year,site,prefix,station_code)])
j<-unique(merge(cp,rp,by=c("year","prefix","station_code"))[,.(year,site,station_code)])
j<-j[,.(n_codes=uniqueN(station_code),station_code=first(station_code)),by=.(year,site)][n_codes==1]
amb<-j[,.(n_names=uniqueN(site)),by=.(year,station_code)][n_names!=1]
j<-j[!amb,on=.(year,station_code)]
car[,register_site:=NA_character_];car[j,on=.(year,site,station_code),register_site:=paste(i.year,i.station_code,sep="::")]
# No joining historical/qualitative observations to quantitative stations.
w<-fread(wf,sep=";",encoding="Latin-1",colClasses="character")
w<-w[source=="Vers2022" & type%chin%c("quantitative","quantitative and qualitative")]
stopifnot(!anyDuplicated(w$id_station))
w[,c("lon","lat"):=list(ev_num(longitude_wgs84),ev_num(latitude_wgs84))]
w[,coord_ok:=ev_france(lon,lat)]
w[coord_ok==FALSE,c("lon","lat"):=list(NA_real_,NA_real_)]
worm<-w[,.(cohort="Earthworms",site=id_station,year=as.integer(year),station_code=NA_integer_,
   register_site=NA_character_,n_records=NA_integer_,n_coord_pairs=as.integer(coord_ok),coord_ok,lon,lat,
   altitude=ev_num(altitude),doy=as.numeric(format(as.Date(paste(year,month,day,sep="-"),format="%Y-%m-%d"),"%j")))]
a<-rbindlist(list(car,worm),use.names=TRUE);stopifnot(!anyDuplicated(a[,.(cohort,site)]))
fwrite(a[,.(n_sites=.N,valid_coordinates=sum(coord_ok),missing_or_conflicting=sum(!coord_ok),n_conflicting=sum(n_coord_pairs>1),
 register_link=sum(!is.na(register_site)),altitude_available=sum(is.finite(altitude)),doy_available=sum(is.finite(doy))),
 by=cohort],"",quote=FALSE) # concise log only, not identifiers
fwrite(a[,.(n_sites=.N,valid_coordinates=sum(coord_ok),missing_or_conflicting=sum(!coord_ok),n_conflicting=sum(n_coord_pairs>1),
 register_link=sum(!is.na(register_site)),altitude_available=sum(is.finite(altitude)),doy_available=sum(is.finite(doy))),by=cohort],file.path(out,"coordinate_audit.csv"))
# Source manifest explicitly inventories each raster, depth, unit and hash.
b<-c(1,4,12,15,17)
meta<-data.table(product="CHELSA",var=paste0("bio",b),depth=NA_character_,name=paste0("chelsa_bio",b),
 file=paste0("CHELSA_bio",b,"_fr.tif"),unit=c("degC","degC_SD","mm/year","percent_CV","mm/driest_quarter"),
 source_url=paste0("https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/CHELSA_bio",b,"_1981-2010_V.2.1.tif"),
 source_version="2.1_1981-2010")
soil<-CJ(var=c("phh2o","soc","clay"),depth=c("0-5cm","5-15cm","15-30cm"))
soil[, `:=`(product="SoilGrids",name=paste("sg",var,gsub("-","_",depth),sep="_"),
 file=paste0(var,"_",depth,"_mean_fr.tif"),unit=fcase(var=="soc","g/kg",var=="clay","percent",default="pH"),
 source_url=paste0("https://maps.isric.org/mapserv?map=/map/",var,".map&SERVICE=WCS&VERSION=2.0.1&REQUEST=GetCoverage&COVERAGEID=",var,"_",depth,"_mean"),
 source_version="WCS_latest_mean")]
meta<-rbindlist(list(meta,soil),use.names=TRUE);files<-file.path(rd,meta$file);stopifnot(all(file.exists(files)))
meta[,md5:=unname(tools::md5sum(files))];meta[,bytes:=file.info(files)$size]
id<-which(a$coord_ok);pts<-vect(a[id,.(lon,lat)],geom=c("lon","lat"),crs="EPSG:4326")
for(i in seq_len(nrow(meta))){
 r<-rast(files[i]);stopifnot(nlyr(r)==1L,all(res(r)>0))
 if(meta$product[i]=="SoilGrids")stopifnot(all(abs(res(r)-250)<1e-8))
 if(meta$product[i]=="CHELSA")stopifnot(all(abs(res(r)-1/120)<1e-7))
 q<-project(pts,crs(r));z<-as.numeric(extract(r,q,method="simple")[[2]])
 v<-rep(NA_real_,nrow(a));v[id]<-ev_convert(z,meta$var[i]);set(a,j=meta$name[i],value=v)
 meta[i,`:=`(res_x=res(r)[1],res_y=res(r)[2],band_scale=scoff(r)[1,1],band_offset=scoff(r)[1,2],min_valid=if(any(is.finite(v)))min(v,na.rm=TRUE)else NA_real_,max_valid=if(any(is.finite(v)))max(v,na.rm=TRUE)else NA_real_)]
}
# WCS may not encode a nodata tag; negative sentinel and pH-invalid pixels
# are masked above. Require a valid pH pixel for same-depth SOC/clay.
for(dp in c("0_5cm","5_15cm","15_30cm")){
 ok<-is.finite(a[[paste0("sg_phh2o_",dp)]])
 for(v in c("soc","clay"))set(a,i=which(!ok),j=paste0("sg_",v,"_",dp),value=NA_real_)
}
covars<-c("altitude","doy",meta$name)
coverage<-melt(a,id.vars=c("cohort","site","coord_ok"),measure.vars=covars,variable.name="variable",value.name="value")
coverage<-coverage[,.(n_sites=.N,n_valid=sum(is.finite(value)),p_valid=mean(is.finite(value)),
  min=if(any(is.finite(value)))min(value,na.rm=TRUE)else NA_real_,median=if(any(is.finite(value)))median(value,na.rm=TRUE)else NA_real_,max=if(any(is.finite(value)))max(value,na.rm=TRUE)else NA_real_),by=.(cohort,variable)]
fwrite(coverage,file.path(out,"covariate_coverage.csv"));fwrite(meta,file.path(out,"raster_manifest.csv"))
# Keep private exact station keys, but no geographic coordinates in the output.
fwrite(a[,c("cohort","site","year","station_code","register_site","coord_ok",covars),with=FALSE],file.path(out,"station_covariates_PRIVATE.csv"),na="")
fwrite(data.table(input=basename(c(cf,wf,regf)),md5=unname(tools::md5sum(c(cf,wf,regf)))),file.path(out,"INPUT_MD5.csv"))
writeLines(c(paste("RMQS coordinate orientation:",xy$orientation),
 "Strict single coordinate pair per station-year; invalid/conflicting excluded; no averaging. Register bridge requires exact explicit normalized sample prefix, year and station number. No location imputation.",
 "Raster extraction at containing cell, no resampling; CHELSA 1981–2010 v2.1 and SoilGrids WCS mean depth bands. CHELSA GDAL scale/offset consumed by terra; bio4 divided by 100. SoilGrids integer conversions per ISRIC (pH/10, SOC dg/kg /10, clay g/kg /10).",
 "Raster domain fixed wide metropolitan-France envelope; no actual station coordinates transmitted. SoilGrids WCS latest version not immutable; MD5 and extracted values frozen. Predicted gridded soil is not a direct site measurement.",
 "No Bouché/formalin or unmatched qualitative stations; no new occurrence records."),file.path(out,"SETTINGS.txt"))
message("ENVIRONMENT COVARIATES SUCCESS")
