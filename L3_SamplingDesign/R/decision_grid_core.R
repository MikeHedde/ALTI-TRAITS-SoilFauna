# Decision support from private aggregate tables: no imputation or field inference.
suppressPackageStartupMessages(library(data.table))
dg_read <- function(root, path) {
 f <- file.path(root,path); if(!file.exists(f)) stop("Missing input: ",f)
 fread(f,na.strings=c("","NA","NaN"))
}
dg_threshold <- function(d, by, target, min_n=10L) {
 # Full observed reference never qualifies as evidence for reduction.
 d <- copy(d)
 d[,{
   valid <- is.finite(value)&is.finite(n_valid)&n_valid>=min_n
   hit <- k[valid & k<reference & value>=target]
   .(target=target,min_valid_sites=min_n,reference=first(reference),
     n_sites=n_sites[k==reference][1],
     k_before_reference=if(length(hit))min(hit)else NA_integer_,
     value_at_best=if(length(hit))value[match(min(hit),k)]else NA_real_,
     n_valid_at_best=if(length(hit))as.numeric(n_valid[match(min(hit),k)])else NA_real_,
     value_at_reference=value[k==reference][1],
     status=if(length(hit))"attained_before_reference" else if(!any(valid&k<reference))"insufficient_support" else "not_attained_before_reference")
 },by=by]
}
dg_capture <- function(root) {
 cv <- "comparative_v1"; ew <- "earthworm_v3_published/tables"; s3 <- "s3_capture_v1/s3"
 c <- rbindlist(list(dg_read(root,file.path(cv,"01_community_recovery.csv")),
   dg_read(root,file.path(ew,"intermediate_coverage_10trap_sensitivity.csv"))),fill=TRUE)
 c <- c[metric %chin% c("relative_richness","reference_abundance_represented","incidence_coverage")]
 c[,reference:=max(k),by=.(cohort,design,metric)]
 c <- c[,.(group=cohort,frame=design,scope="counts",scenario="inventory",reference,k,metric,value=median,n_sites,n_valid)]
 e <- rbindlist(list(dg_read(root,file.path(cv,"02_distribution_effort_native.csv")),
   dg_read(root,file.path(ew,"effort_curves_10trap_sensitivity.csv"))),fill=TRUE)
 e <- e[scope=="common"]
 e[,reference:=max(k),by=.(cohort,design,scope,scenario)]
 e <- e[,.(group=cohort,frame=design,scope,scenario=fcase(scenario=="mass","S1_mass",
   scenario=="emp","S2_species_mean_mass",scenario=="betsi","S3_BETSI"),reference,k,
   metric="p_W1_le_0.10",value=mean_p_w1_le_0_1,n_sites,n_valid=n_sites_valid)]
 s <- dg_read(root,file.path(s3,"05_capture_curves.csv"))
 # Separate count-register S3 from matched S1/S2/S3.
 sl <- melt(s,id.vars=c("group","method","frame","reference","k","n_sites","n_valid_w1"),
      measure.vars=c("median_richness","median_reference_abundance","median_coverage",
                     "median_trait_fraction","median_matched","p_ge20","p_success"),
      variable.name="metric",value.name="value",variable.factor=FALSE)
 sl <- sl[,.(group,frame=paste(frame,method,reference,sep=":"),scope="count_register",
          scenario="S3_BETSI",reference,k,metric,value,n_sites,
          n_valid=fifelse(metric=="p_success",n_valid_w1,NA_integer_))]
 # Register metrics without explicit comparable denominators remain descriptive.
 rbindlist(list(c,e,sl),use.names=TRUE)
}
dg_combinations <- function(d) {
 stopifnot(!anyDuplicated(d[,.(group,year,frame,combination)]))
 d <- copy(d)
 for(m in c("PB","TM","GPD","DVAC")) {
   flag <- vapply(strsplit(d$combination,"+",fixed=TRUE),function(x)m %in% x,logical(1))
   d[,(m):=as.integer(flag)*if(m=="PB")ifelse(year==2024L,6L,10L)else if(m=="TM")6L else 1L]
 }
 d[,reference_protocol:=fifelse(frame=="all4","PB+TM+GPD+DVAC","PB+TM")]
 d[,is_reference:=combination==reference_protocol]
 d[,informative_fraction:=fifelse(n_union_positive>0,n_informative_ref/n_union_positive,NA_real_)]
 d[,fidelity_status:=fcase(n_informative_ref<10L,"insufficient_informative_references",
   !is.finite(log_iqr)|log_iqr<=0,"primary_scale_degenerate",
   n_valid_w1<10L,"insufficient_valid_distances",default="exploratory")]
 d[]
}
dg_screen <- function(d, targets=c(.6,.8,.9)) {
 rbindlist(lapply(targets,function(t) {
   x<-copy(d)
   x[,target:=t]
   x[,richness_pass:=fcase(n_union_identified<10L|!is.finite(median_richness_recovery),"unresolved",
        median_richness_recovery>=t,"pass",default="fail")]
   x[,yield_pass:=fcase(n_union_positive<10L|!is.finite(p_ge20)|!is.finite(p_ge2traits),"unresolved",
        p_ge20>=t & p_ge2traits>=t,"pass",default="fail")]
   x[,fidelity_pass:=fcase(fidelity_status!="exploratory"|!is.finite(p_w1_le01),"unresolved",
        p_w1_le01>=t,"pass",default="fail")]
   x[,.(group,year,frame,combination,is_reference,target,richness_pass,yield_pass,fidelity_pass)]
 }))
}
dg_default_cost <- function() data.table(method=c("PB","TM","GPD","DVAC","monolith"),
    unit=c("trap","sorting unit","whole directional trap (4 arms)","whole suction protocol","25 x 25 cm monolith"),
    field_fixed_person_min=NA_real_,field_per_unit_person_min=NA_real_,
    lab_per_unit_person_min=NA_real_)
dg_cost <- function(d, cost) {
 m <- c("PB","TM","GPD","DVAC")
 fields <- c("field_fixed_person_min","field_per_unit_person_min","lab_per_unit_person_min")
 stopifnot(all(c("method",fields)%in%names(cost)),!anyDuplicated(cost$method),all(m%in%cost$method))
 cost<-copy(cost)
 for(f in fields) {
   cost[,(f):=as.numeric(get(f))]
   if(any(!is.na(cost[[f]])&(!is.finite(cost[[f]])|cost[[f]]<0)))stop("Invalid cost: ",f)
 }
 z<-unique(d[,.(year,frame,combination,PB,TM,GPD,DVAC)])
 z[,field_person_min:=NA_real_]; z[,lab_person_min:=NA_real_]
 for(i in seq_len(nrow(z))) {
   q<-as.numeric(z[i,..m]); ix<-q>0
   a<-cost[match(m[ix],method)]
   z[i,field_person_min:=sum(a$field_fixed_person_min + q[ix]*a$field_per_unit_person_min)]
   z[i,lab_person_min:=sum(q[ix]*a$lab_per_unit_person_min)]
 }
 z[,total_person_min:=field_person_min+lab_person_min]
 z[]
}
dg_pareto <- function(d,cost) {
 # Pareto within group/year/frame; separate inventory and yield objectives.
 d<-merge(d,cost[,.(year,frame,combination,total_person_min)],by=c("year","frame","combination"),all.x=TRUE)
 rbindlist(lapply(c("inventory","yield"),function(goal) {
   metrics<-if(goal=="inventory")"median_richness_recovery"else c("p_ge20","p_ge2traits")
   d[,{
     vals<-as.matrix(.SD[,metrics,with=FALSE]); cost<-total_person_min
     ok<-is.finite(cost)&apply(is.finite(vals),1,all)&
        (if(goal=="inventory")n_union_identified>=10L else n_union_positive>=10L)
     status<-rep("unresolved",.N)
     for(i in which(ok)){
       dom<-vapply(which(ok),function(j)cost[j]<=cost[i]&&all(vals[j,]>=vals[i,])&&
              (cost[j]<cost[i]||any(vals[j,]>vals[i,])),logical(1))
       status[i]<-if(any(dom))"dominated"else"nondominated"
     }
     .(combination,total_person_min,goal=goal,status)
   },by=.(group,year,frame),.SDcols=c(metrics,"combination","total_person_min","n_union_identified","n_union_positive")]
 }))
}
dg_repeat_cost <- function(cap,cost) {
 z<-unique(cap[scope=="counts",.(group,frame,k,reference)])
 z[,method:=fifelse(group=="Earthworms","monolith","PB")]
 z<-merge(z,cost,by="method",all.x=TRUE)
 z[,field_person_min:=field_fixed_person_min+k*field_per_unit_person_min]
 z[,lab_person_min:=k*lab_per_unit_person_min]
 z[,total_person_min:=field_person_min+lab_person_min]
 z[]
}
