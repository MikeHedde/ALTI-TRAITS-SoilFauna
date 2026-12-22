# Capture-number x protocol x weighing extension. Aggregate outputs only.
# Reuses the frozen S1/S3 measured/count supports and C++ empirical kernel.
ct_bins<-function(g)if(g=="Earthworms")c(0,5,10,20,30,Inf)else c(0,10,20,40,80,160,Inf)
ct_band<-function(n,g){
  br<-ct_bins(g); idx<-findInterval(n,br,all.inside=TRUE)
  data.table(capture_low=br[idx],capture_high=br[idx+1L])
}
ct_add_counts<-function(q,perm,efforts,count){
  # tc_joint traverses draw, nested effort, budget, strategy; join counts
  # by draw and effort, not by implicit row order.
  stopifnot(length(count)==ncol(perm),all(is.finite(count)),all(count>=0))
  cum<-t(apply(matrix(count[perm],nrow=nrow(perm),ncol=ncol(perm)),1,cumsum))
  cs<-data.table(draw=rep(seq_len(nrow(perm)),each=length(efforts)),k=rep(efforts,nrow(perm)),
      captured=as.vector(t(cum[,efforts,drop=FALSE])))
  q[cs,on=.(draw,k),captured:=i.captured]
  stopifnot(all(!is.na(q$captured)),all(q$captured>=q$available),all(q$actual<=q$available))
  q
}
ct_joint_site<-function(q,group,nominal,site,portfolio="PB",count_total,protocol_offset=0L){
  d<-tc_metrics(as.data.table(q)); d[,pb_effort:=k-protocol_offset]
  if(group=="Earthworms")d[,pb_effort:=k]
  d[,c("capture_low","capture_high"):=ct_band(captured,group)]
  d[, `:=`(distribution_ok=is.finite(w1)&w1<=.1,
     log_moments_ok=is.finite(skew_error)&abs(skew_error)<=.25&is.finite(kurt_error)&abs(kurt_error)<=.5,
     raw_moments_ok=is.finite(skew_raw_error)&abs(skew_raw_error)<=.25&is.finite(kurt_raw_error)&abs(kurt_raw_error)<=.5)]
  # by band: condition on observed captured N even if different unit subsets
  # and efforts; within station each evaluated draw/effort has equal weight,
  # across stations each contributing station gets equal weight.
  f<-function(x,by){
   x[,.(draw_effort_evaluations=.N,median_captured=tr_median(captured),median_available=tr_median(available),
      median_actual=tr_median(actual),median_units=tr_median(pb_effort),median_w1=tr_median(w1),
      p_feasible=mean(feasible==1),p_full_budget=mean(feasible==1&actual==requested),
      p_distribution=mean(distribution_ok),p_log_moments=mean(log_moments_ok),p_raw_moments=mean(raw_moments_ok),
      p_ref_moments=mean(is.finite(ref_skew)&is.finite(ref_kurt)),
      p_census=mean(feasible==1&actual==available)),by=by]
  }
  tag<-function(x){x[, `:=`(group=group,nominal=nominal,site=site,portfolio=portfolio,reference_captured=count_total)];x}
  key<-c("budget_id","strategy_id")
  list(band=tag(f(d,c(key,"capture_low","capture_high"))),
       effort=tag(f(d,c(key,"pb_effort"))),
       draws=d)
}
ct_aggregate_joint<-function(x,which){
 keys<-c("group","nominal","portfolio","budget_id","strategy_id",
          if(which=="band")c("capture_low","capture_high")else"pb_effort")
 p<-grep("^p_",names(x),value=TRUE);m<-grep("^median_",names(x),value=TRUE)
 x[,c(list(n_sites=.N,draw_effort_evaluations=sum(draw_effort_evaluations),median_reference_captured=tr_median(reference_captured)),
         lapply(.SD[,m,with=FALSE],tr_median),lapply(.SD[,p,with=FALSE],tr_mean)),by=keys,.SDcols=c(m,p,"draw_effort_evaluations","reference_captured")]
}
ct_rare_call<-function(x,methods,portfolios,targets,B,sc,seed){
  trait_ok<-is.finite(x$trait)&x$trait>0
  grid<-sort(unique(log(x$trait[trait_ok])));v<-integer(nrow(x));v[trait_ok]<-match(log(x$trait[trait_ok]),grid)
  taxa<-sort(unique(x$taxon[!is.na(x$taxon)&x$taxon!=""]))
  s<-match(x$taxon,taxa);s[is.na(s)]<-0L
  inc<-t(vapply(portfolios,function(p)as.integer(methods%chin%p),integer(length(methods))))
  stopifnot(all(x$count==floor(x$count)),all(x$count>=0),all(x$method%chin%methods),all(rowSums(inc)>0))
  q<-tc_metrics(as.data.table(tc_equal_capture(grid,as.integer(v),as.integer(s),match(x$method,methods),as.integer(x$count),inc,as.integer(targets),B,sc$scale,sc$cuts,seed)))
  q[,portfolio:=names(portfolios)[portfolio_id]]
  q[,weighting:=ifelse(balanced==1,"method_equal","capture_count")]
  q[,scale_defined:=is.finite(sc$scale)&&sc$scale>0]
  q[, `:=`(species_recovery=fifelse(ref_species>0,species/ref_species,NA_real_),
           trait_recovery=fifelse(ref_traits>0,levels/ref_traits,NA_real_),
           coverage=fifelse(actual>0,matched/actual,NA_real_))]
  # W1 to a reference with only one BETSI trait value is degenerate.
  # Do not reward such a design as a successful distribution.
  q[ref_traits<2,w1:=NA_real_]
  q[ref_traits<2,w1_native:=NA_real_]
  q[ref_traits<2,w2:=NA_real_]
  q[ref_traits<2,ks:=NA_real_]
  q[feasible==0,`:=`(species_recovery=NA_real_,trait_recovery=NA_real_,coverage=NA_real_)]
  q
}
ct_pair_rare<-function(q,base,aug,meta,acc){
  mcols<-c("draw","target","weighting")
  take<-c(mcols,"feasible","available","matched","species_recovery","trait_recovery","coverage","w1","w1_native","ref_traits","scale_defined","skew","kurt","ref_skew","ref_kurt","skew_raw","kurt_raw","ref_skew_raw","ref_kurt_raw")
  a<-q[portfolio==base,..take];b<-q[portfolio==aug,..take]
  z<-merge(a,b,by=mcols,suffixes=c("_base","_aug"))
  stopifnot(nrow(z)==nrow(a),nrow(z)==nrow(b),all(z$ref_traits_base==z$ref_traits_aug))
  z[,both:=feasible_base==1&feasible_aug==1]
  z[,ref_informative:=ref_traits_base>=2]
  z[,ref_moments:=is.finite(ref_skew_base)&is.finite(ref_kurt_base)]
  z[,w1_pair:=both&is.finite(w1_base)&is.finite(w1_aug)]
  z[,delta_w1:=w1_aug-w1_base];z[,delta_native:=w1_native_aug-w1_native_base]
  z[, `:=`(log_base=is.finite(skew_base-ref_skew_base)&abs(skew_base-ref_skew_base)<=.25&is.finite(kurt_base-ref_kurt_base)&abs(kurt_base-ref_kurt_base)<=.5,
           log_aug=is.finite(skew_aug-ref_skew_aug)&abs(skew_aug-ref_skew_aug)<=.25&is.finite(kurt_aug-ref_kurt_aug)&abs(kurt_aug-ref_kurt_aug)<=.5,
           raw_base=is.finite(skew_raw_base-ref_skew_raw_base)&abs(skew_raw_base-ref_skew_raw_base)<=.25&is.finite(kurt_raw_base-ref_kurt_raw_base)&abs(kurt_raw_base-ref_kurt_raw_base)<=.5,
           raw_aug=is.finite(skew_raw_aug-ref_skew_raw_aug)&abs(skew_raw_aug-ref_skew_raw_aug)<=.25&is.finite(kurt_raw_aug-ref_kurt_raw_aug)&abs(kurt_raw_aug-ref_kurt_raw_aug)<=.5)]
  # Fixed target on a paired set of stations: same N, same reference, same
  # replicate rankings. Report eligibility separately; no smaller-N substitution.
  s<-z[,.(n_draws=.N,base_feasible=all(feasible_base==1),aug_feasible=all(feasible_aug==1),paired=all(both),
        informative_ref=all(ref_informative),moment_ref=all(ref_moments),
        available_base=first(available_base),available_aug=first(available_aug),
        matched_base=tr_median(matched_base[both]),matched_aug=tr_median(matched_aug[both]),
        species_recovery_base=tr_median(species_recovery_base[both]),species_recovery_aug=tr_median(species_recovery_aug[both]),
        trait_recovery_base=tr_median(trait_recovery_base[both]),trait_recovery_aug=tr_median(trait_recovery_aug[both]),
        p_species_gain=tr_mean((species_recovery_aug>species_recovery_base)[both]),
        p_trait_gain=tr_mean((trait_recovery_aug>trait_recovery_base)[both]),
        w1_base=tr_median(w1_base[w1_pair]),w1_aug=tr_median(w1_aug[w1_pair]),
        delta_w1=tr_median(delta_w1[w1_pair]),delta_native=tr_median(delta_native[both]),
        p_w1_aug_better=tr_mean((delta_w1< -1e-12)[w1_pair]),
        p_w1_both_valid=tr_mean(w1_pair[both]),
        p_w1_base=if(all(both&ref_informative&scale_defined_base))mean(is.finite(w1_base)&w1_base<=.1)else NA_real_,
        p_w1_aug=if(all(both&ref_informative&scale_defined_aug))mean(is.finite(w1_aug)&w1_aug<=.1)else NA_real_,
        p_log_base=if(all(both))mean(log_base)else NA_real_,p_log_aug=if(all(both))mean(log_aug)else NA_real_,
        p_raw_base=if(all(both))mean(raw_base)else NA_real_,p_raw_aug=if(all(both))mean(raw_aug)else NA_real_),
      by=.(target,weighting)]
  for(nm in names(meta))s[,(nm):=meta[[nm]]]
  # Stream paired SKR only on common moment-valid stations, both candidates.
  for(n in unique(z$target))for(w in unique(z$weighting)){
    t<-z[target==n&weighting==w][order(draw)]
    md<-c(meta[setdiff(names(meta),"site")],list(target=n,weighting=w))
    for(sc in c("log","raw")){
      v<-if(sc=="log")c("skew","kurt","ref_skew","ref_kurt")else c("skew_raw","kurt_raw","ref_skew_raw","ref_kurt_raw")
      valid<-t$both&Reduce(`&`,lapply(c(paste0(v,"_base"),paste0(v,"_aug")),function(k)is.finite(t[[k]])))
      for(a in c("base","aug")){
        k<-paste0(v,"_",a);h<-copy(t[,..k]);setnames(h,v);h[!valid,(v[1:2]):=NA_real_];h[!t$both,(v[3:4]):=NA_real_]
        tc_add_skr(acc,c(md,list(candidate=a)),h,rep(as.integer(n),nrow(h)),sc)
      }
    }
  }
  s
}
ct_aggregate_rare<-function(x){
 keys<-c("group","year","frame","contrast","target","weighting","support")
 vals<-c("matched_base","matched_aug","species_recovery_base","species_recovery_aug","trait_recovery_base","trait_recovery_aug","w1_base","w1_aug","delta_w1","delta_native")
 probs<-grep("^p_",names(x),value=TRUE)
 x[,c(list(n_sites_frame=.N,n_base_feasible=sum(base_feasible),n_aug_feasible=sum(aug_feasible),n_paired=sum(paired),
         n_paired_informative=sum(paired&informative_ref),n_paired_moment_ref=sum(paired&moment_ref),
         n_w1_paired=sum(is.finite(delta_w1)),median_available_base=tr_median(available_base),
         median_available_aug=tr_median(available_aug)),lapply(.SD[,vals,with=FALSE],tr_median),lapply(.SD[,probs,with=FALSE],tr_mean)),by=keys,.SDcols=c(vals,probs,"base_feasible","aug_feasible","paired","informative_ref","moment_ref","available_base","available_aug")]
}

# Explicit canonical sample-prefix parser, used only inside RMQS 2025.
ct_parse_rmqs_units<-function(sample,method){
  sample<-trimws(sample)
  suffix<-toupper(gsub("[[:space:]\u00a0]","",sub(".*_","",sample)))
  site<-trimws(sub("_[^_]+$","",sample))
  unit<-suppressWarnings(as.integer(sub("^(PB|GPD)","",suffix)))
  ok<-!is.na(unit)&((method=="PB"&grepl("^PB[0-9]+$",suffix)&unit%in%1:10)|
    (method=="GPD"&grepl("^GPD[0-9]+$",suffix)&unit%in%1:4))&!is.na(site)&grepl("^RMQS_[0-9]+_.+_[0-9]+$",site)
  data.table(suffix=suffix,site=site,unit=unit,unit_ok=ok)
}
