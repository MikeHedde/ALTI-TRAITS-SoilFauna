#!/usr/bin/env Rscript
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"prepare.R"))
source(file.path(dirname(normalizePath(script)),"effort_design.R"))
# Exact W1 for empirical equally weighted distributions (all measured rows = one individual).
w1 <- function(a,b) {
 a<-sort(a); b<-sort(b); z<-sort(unique(c(a,b)))
 if(length(z)<2)return(0)
 sum(diff(z)*abs(findInterval(z[-length(z)],a)/length(a)-findInterval(z[-length(z)],b)/length(b)))
}
stats <- function(x) {
 q <- quantile(x,c(.1,.25,.5,.75,.9),names=FALSE,type=8)
 c(mean=mean(x),median=q[3],q10=q[1],q90=q[5],iqr=q[4]-q[2])
}
w1_factory <- function(x) {
 grid <- sort(unique(x)); p <- findInterval(head(grid,-1),sort(x))/length(x); dx <- diff(grid)
 function(a) sum(dx*abs(findInterval(head(grid,-1),sort(a))/length(a)-p))
}
set.seed(20261221)
result <- list(); fidelity <- list(); individuals <- list(); pool <- list()
for(g in unique(d$cohort)) {
 message("Resampling ",g)
 for(scope in c("measured","common")){
  z <- d[cohort==g&complete&is.finite(mass)&is.finite(emp)]
  if(scope=="common") z <- z[common==TRUE]
  scen <- if(scope=="common") c("mass","emp","betsi") else c("mass","emp")
  # Constant group-scale IQR of log observations per scenario (not site-specific).
  scales <- sapply(scen,function(s)IQR(log(z[[s]]),type=8))
  centers <- sapply(scen,function(s)median(log(z[[s]])))
  if(any(!is.finite(scales)|scales<=0))stop("Invalid group scale: ",g," ",scope)
  site_meta <- complete[cohort==g]
  st <- site_meta$site
  pool[[paste(g,scope)]] <- data.table(cohort=g,scope=scope,n_complete=length(st),n_with_trait=uniqueN(z$site),n_measured=nrow(z),n_species=uniqueN(z$taxon))
  for(i in seq_along(st)){
   sub <- z[site==st[i]]
   if(!nrow(sub))next
   X <- lapply(scen,function(s)log(sub[[s]])); names(X)<-scen
   nom <- site_meta$nominal[i]; yr <- site_meta$year[i]
   # Full-reference fidelity: same individuals, log scale; standardized mass vs length.
   if(scope=="common"){
    v <- (X$mass-centers[["mass"]])/scales[["mass"]]
    fidelity[[length(fidelity)+1L]] <- rbindlist(lapply(scen,function(s){
     t <- (X[[s]]-centers[[s]])/scales[[s]]
     data.table(cohort=g,site_id=i,scenario=s,n=nrow(sub),median_native=median(exp(X[[s]])),median_std=median(t),iqr_std=IQR(t,type=8),w1_std_vs_mass=w1(v,t))
    }))
   }
   # Primary pooled reference has exactly six units per site-year. The 2025
   # ten-unit protocol is retained in a separate conditional sensitivity.
   for(reference in if(nom==10L)c(6L,10L)else 6L){
    design <- if(reference==6L)"common6"else"extended10"
    draws <- design_draws(nom,reference,site_seed(g,i,reference))
    for(k in seq_len(reference)){
     pairs <- lapply(draws[[k]],function(a)list(idx=which(sub$unit %in% a$selected),ref=which(sub$unit %in% a$reference)))
     for(s in scen){
      x <- X[[s]]
      fixed_ref <- if(nom==reference)stats(x)else NULL
      fixed_dist <- if(nom==reference)w1_factory(x)else NULL
      mat <- vapply(pairs,function(a){
       idx<-a$idx; ridx<-a$ref
       if(!length(idx)||!length(ridx))return(c(n=length(idx),n_ref=length(ridx),rep(NA_real_,6)))
       q<-stats(x[idx]); ref<-if(is.null(fixed_ref))stats(x[ridx])else fixed_ref
       wd<-if(is.null(fixed_dist))w1(x[idx],x[ridx])else fixed_dist(x[idx])
       c(n=length(idx),n_ref=length(ridx),w1=wd/scales[s],median_err=abs(q["median"]-ref["median"])/scales[s],mean_err=abs(q["mean"]-ref["mean"])/scales[s],q10_err=abs(q["q10"]-ref["q10"])/scales[s],q90_err=abs(q["q90"]-ref["q90"])/scales[s],iqr_err=abs(q["iqr"]-ref["iqr"])/scales[s])
      },numeric(8))
      qmed<-apply(mat[-c(1,2),,drop=FALSE],1,function(v)if(all(is.na(v)))NA_real_ else median(v,na.rm=TRUE))
      result[[length(result)+1L]]<-data.table(cohort=g,design=design,scope=scope,site_id=i,year=yr,k=k,scenario=s,n_full=median(mat[2,]),n_draws=ncol(mat),valid_reference_fraction=mean(mat[2,]>0),valid_fraction=mean(mat[1,]>0&mat[2,]>0),median_n=median(mat[1,]),p_ge_20=mean(mat[1,]>=20),w1=qmed[1],median_err=qmed[2],mean_err=qmed[3],q10_err=qmed[4],q90_err=qmed[5],iqr_err=qmed[6],p_w1_le_0_1=mean(!is.na(mat[3,])&mat[3,]<=.1))
     }
    }
   }
   if(nrow(sub)>=30L){
    for(k in c(5,10,15,20,25,30)){
     inds<-replicate(100,sample.int(nrow(sub),k),simplify=FALSE)
     for(s in scen){
      x<-X[[s]]; dist_ref <- w1_factory(x)
      wd<-vapply(inds,function(idx)dist_ref(x[idx])/scales[s],numeric(1))
      individuals[[length(individuals)+1L]]<-data.table(cohort=g,scope=scope,site_id=i,scenario=s,n=k,w1=median(wd),p_w1_le_0_1=mean(wd<=.1))
     }
    }
   }
  }
 }
}
r<-rbindlist(result); f<-rbindlist(fidelity); ind<-rbindlist(individuals)
safe_med<-function(x)if(all(is.na(x)))NA_real_ else median(x,na.rm=TRUE)
safe_quant <- function(x,p)if(all(is.na(x)))NA_real_ else unname(quantile(x,p,na.rm=TRUE))
summ <- r[,.(n_sites=.N,n_sites_valid=sum(is.finite(w1)),mean_valid_fraction=mean(valid_fraction),mean_valid_reference_fraction=mean(valid_reference_fraction),median_n=safe_med(median_n),mean_p_ge_20=mean(p_ge_20),
 median_w1=safe_med(w1),p25_w1=safe_quant(w1,.25),p75_w1=safe_quant(w1,.75),median_median_error=safe_med(median_err),median_mean_log_error=safe_med(mean_err),median_q10_error=safe_med(q10_err),median_q90_error=safe_med(q90_err),median_iqr_error=safe_med(iqr_err),mean_p_w1_le_0_1=mean(p_w1_le_0_1)),by=.(cohort,design,scope,scenario,k)]
save_t(rbindlist(pool),"analysis_pool");save_t(summ[design=="common6"],"effort_curves")
save_t(summ[design=="extended10"],"effort_curves_10trap_sensitivity")
save_t(r[n_full>=20&design=="common6",.(n_sites=.N,median_w1=safe_med(w1),p25_w1=safe_quant(w1,.25),p75_w1=safe_quant(w1,.75),mean_p_w1_le_0_1=mean(p_w1_le_0_1),mean_valid_fraction=mean(valid_fraction)),by=.(cohort,scope,scenario,k)],"effort_curves_min20")

save_t(ind[,.(n_sites=.N,median_w1=median(w1),p25_w1=quantile(w1,.25),p75_w1=quantile(w1,.75),mean_p_w1_le_0_1=mean(p_w1_le_0_1)),by=.(cohort,scope,scenario,n)],"individual_curves")
# Pair site summaries and rank agreement. Model scales separate, not mass units.
wide <- dcast(f,cohort+site_id~scenario,value.var="median_native")
rank_agree <- wide[,.(n_sites=.N,rho_emp=cor(mass,emp,method="spearman"),rho_betsi=cor(mass,betsi,method="spearman")),by=cohort]
save_t(rank_agree,"site_rank_agreement")
save_t(f[,.(n_sites=.N,median_w1_std_vs_mass=median(w1_std_vs_mass),median_iqr_std=median(iqr_std)),by=.(cohort,scenario)],"distribution_fidelity")
stopifnot(all(summ[k==ifelse(design=="extended10",10L,6L),median_w1]<1e-10),all(summ$mean_valid_fraction>=0&summ$mean_valid_fraction<=1))
p<-ggplot(summ[scope=="common"&design=="common6"],aes(k,median_w1,color=scenario,fill=scenario))+geom_ribbon(aes(ymin=p25_w1,ymax=p75_w1),alpha=.12,colour=NA)+geom_line(linewidth=.9)+geom_point(size=1.7)+geom_hline(yintercept=.1,linetype=2,colour="grey45")+facet_wrap(~cohort,scales="free_x")+scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 Individual mass",emp="S2 Empirical species mean",betsi="S3 BETSI"))+scale_fill_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 Individual mass",emp="S2 Empirical species mean",betsi="S3 BETSI"))+labs(x="Number of sampling units",y="Wasserstein distance / pooled log-trait IQR",color=NULL,fill=NULL,title="Convergence with sampling effort",subtitle="Pooled RMQS; six-unit paired reference; site medians and interquartile ranges")+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","01_effort_common.png"),p,width=11,height=5.1,dpi=180)
p10<-p %+% summ[scope=="common"&design=="extended10"] + labs(title="Additional effort: ten-trap protocol",subtitle="Conditional 2025 sensitivity; shared pooled trait references and scales")
ggsave(file.path(out,"figures","07_effort_10trap_sensitivity.png"),p10,width=7.5,height=5.1,dpi=180)
ip<-fread(file.path(out,"tables","individual_curves.csv"))
p2<-ggplot(ip[scope=="common"],aes(n,median_w1,color=scenario))+geom_line(linewidth=.9)+geom_point(size=1.7)+geom_hline(yintercept=.1,linetype=2,colour="grey45")+facet_wrap(~cohort)+scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 Individual mass",emp="S2 Empirical species mean",betsi="S3 BETSI"))+labs(x="Measured individuals randomly selected",y="Wasserstein distance / pooled log-trait IQR",color=NULL,title="Convergence with measurement effort",subtitle="Fixed pool with at least 30 measured individuals at full available extent (6 or 10 units)")+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","02_individuals_common.png"),p2,width=11,height=5.1,dpi=180)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
files<-c(cf,worm_input_files,bf,tf);writeLines(paste(tools::md5sum(files),substring(files,nchar(src)+2)),file.path(out,"input_md5.txt"))
message("SUCCESS")
