# Explicit station joins and conversion of public raster values.
ev_num<-function(x){
  # Numeric fields in legacy Latin-1 exports can contain unmarked NBSP bytes.
  z<-gsub("\\xc2\\xa0|\\xa0","",as.character(x),perl=TRUE,useBytes=TRUE)
  suppressWarnings(as.numeric(sub(",",".",z,fixed=TRUE,useBytes=TRUE)))
}
ev_france<-function(lon,lat)is.finite(lon)&is.finite(lat)&lon>=-6&lon<=10&lat>=41&lat<=52
ev_coordinates<-function(x,y){
  # Do not silently correct a mixed orientation or guess location for invalid records.
  u<-ev_num(x);v<-ev_num(y);a<-ev_france(u,v);b<-ev_france(v,u)
  direct<-any(a);swapped<-any(b)
  if(direct&&swapped)stop("Mixed coordinate orientation: verify source export")
  if(!direct&&!swapped)stop("No valid mainland/Corsica WGS84 coordinate pairs")
  if(swapped)list(lon=v,lat=u,valid=b,orientation="swapped_header")
  else list(lon=u,lat=v,valid=a,orientation="as_header")
}
ev_unique_value<-function(x){x<-unique(x[is.finite(x)]);if(length(x)==1L)x else NA_real_}
ev_prefix<-function(x,car=TRUE){
  pat<-paste0("^RMQS_(2024|2025|24|25)_(.+)_([0-9]+)_",
   if(car)"[[:space:]]*PB[0-9]+[[:space:]]*$"else"[[:space:]]*(?:pitfall-trap|hand-sorting|Xshape-trap|DVAC|soil-core)[[:space:]]*_[0-9]+[[:space:]]*$")
  p<-regmatches(trimws(x),regexec(pat,trimws(x),perl=TRUE));m<-matrix(NA_character_,length(p),3)
  ok<-lengths(p)==4L;if(any(ok))m[ok,]<-do.call(rbind,lapply(p[ok],function(z)z[-1L]))
  y<-as.integer(m[,1]);y[is.finite(y)&y<100]<-y[is.finite(y)&y<100]+2000L
  data.table::data.table(parsed_year=y,prefix=toupper(trimws(m[,2])),station_code=as.integer(m[,3]))
}
ev_convert<-function(x,var){
  # CHELSA values are already decoded by GDAL/terra, including band scale/offset.
  # SoilGrids WCS rasters are integer encodings with no scale metadata.
  if(var=="bio4")x<-x/100 # BIO4 = SD monthly temperature x100
  if(var%in%c("phh2o","soc","clay"))x<-x/10
  range<-switch(var,bio1=c(-60,60),bio4=c(0,40),bio12=c(0,15000),bio15=c(0,500),
    bio17=c(0,15000),phh2o=c(0,14),soc=c(0,1000),clay=c(0,100),stop("Unknown variable"))
  x[!is.finite(x)|x<range[1]|x>range[2]]<-NA_real_
  if(var=="phh2o")x[x<=0]<-NA_real_
  x
}
