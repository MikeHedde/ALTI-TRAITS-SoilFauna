#!/usr/bin/env Rscript
# Fast independent V3 sensitivity using only published VDT inputs + taxonomy.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
setDTthreads(2)
args<-commandArgs(TRUE);stopifnot(length(args)==2)
src<-normalizePath(args[1]);out<-normalizePath(args[2],mustWork=FALSE)
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE);dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
rdir<-dirname(normalizePath(script));source(file.path(rdir,"earthworm_detection_model.R"))
source(file.path(rdir,"earthworm_published.R"));source(file.path(rdir,"earthworm_units.R"))
num<-function(x)suppressWarnings(as.numeric(sub(",",".",trimws(as.character(x)),fixed=TRUE)))
save_t<-function(x,n)fwrite(x,file.path(out,"tables",paste0(n,".csv")),na="")
pub<-file.path(src,"data/external/earthworms/published")
tax<-fread(file.path(src,"data/external/betsi/full_dump/VERS2022_taxonomy.csv"),sep=";",encoding="Latin-1",colClasses="character")
w<-read_published_worms(file.path(pub,"VERS2022_assemblages.csv"),file.path(pub,"VERS2022_stations.csv"),tax,num,function(...)NULL)
w<-prepare_worm_units(w$raw,w$individual,as.character,num)
sites<-sort(w$registry[eligible_joint&eligible_adult_count_curve,site])
a<-unique(w$adult_counts[site%chin%sites&!is.na(taxon),.(site,taxon,unit)])
a<-a[,.(r=.N),by=.(site,taxon)]
taxa<-a[,.(n=.N),by=taxon][n>=7,taxon]
res<-list();curves<-list()
for(sp in taxa){
 y<-integer(length(sites));z<-a[taxon==sp];y[match(z$site,sites)]<-z$r
 hist<-tabulate(y+1L,nbins=7L)
 f<-worm_bb_fit(y)
 row<-data.table(taxon=sp,n_detected=sum(hist[-1]),status=f$status,p=NA_real_,psi=NA_real_,rho=NA_real_,
       p_const=NA_real_,psi_const=NA_real_,delta_aic=NA_real_)
 if(!is.null(f$p)){
   row[, `:=`(p=f$p,psi=f$psi,rho=f$rho,p_const=f$p_const,psi_const=f$psi_const,delta_aic=f$delta_aic)]
   curves[[length(curves)+1L]]<-data.table(taxon=sp,status=f$status,k=1:6,
      probability=f$cumulative,constant=-expm1((1:6)*log1p(-f$p_const)),delta_aic=f$delta_aic)
 }
 res[[length(res)+1L]]<-row
}
res<-rbindlist(res);save_t(res,"vdt_detection_heterogeneity_fits")
cv<-rbindlist(curves);save_t(cv,"vdt_detection_heterogeneity_effort")
sumf<-cv[status=="ok",.(n_taxa=.N,median_bb=median(probability),median_constant=median(constant),
                          p25_bb=quantile(probability,.25),p75_bb=quantile(probability,.75)),by=k]
save_t(sumf,"vdt_detection_heterogeneity_summary")
if(nrow(sumf)){
 p<-ggplot(sumf,aes(k,median_bb))+geom_ribbon(aes(ymin=p25_bb,ymax=p75_bb),fill="#27836B",alpha=.14)+
 geom_line(color="#27836B",linewidth=1)+geom_point(color="#27836B")+geom_line(aes(y=median_constant),color="#193E71",linewidth=1,linetype=2)+
 scale_x_continuous(breaks=1:6)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+theme_bw(base_size=12)+
 labs(x="Monoliths",y="Availability conditional on occupancy",title="Sensitivity to spatial heterogeneity",
 subtitle=paste0("Paired stable beta-binomial fits (n=",sumf$n_taxa[1],"); beta-binomial green, constant p blue dashed"))
 ggsave(file.path(out,"figures","VDT07_detection_heterogeneity.png"),p,width=9,height=5,dpi=180)
}
message("VDT HETEROGENEITY SUCCESS")
