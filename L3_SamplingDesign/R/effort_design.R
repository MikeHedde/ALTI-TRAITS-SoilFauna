# A fixed six-unit reference is the primary design for pooled RMQS and worms.
# Ten-unit sensitivity is conditional on complete ten-unit site-years only.
design_draws <- function(nominal, reference, seed, max_draws=100L){
 stopifnot(reference<=nominal)
 set.seed(seed)
 if(nominal==reference){
  return(lapply(seq_len(reference),function(k){
   a<-combn(nominal,k,simplify=FALSE)
   if(length(a)>max_draws)a<-a[sample.int(length(a),max_draws)]
   lapply(a,function(x)list(selected=x,reference=seq_len(nominal)))
  }))
 }
 # Independently sampled full permutations, shared across every k.
 # The first six constitute a uniform reference; first k a nested subset.
 perms<-replicate(max_draws,sample.int(nominal,reference),simplify=FALSE)
 lapply(seq_len(reference),function(k)lapply(perms,function(r)
   list(selected=sort(head(r,k)),reference=sort(r))))
}
site_seed <- function(group,i,reference) 20261222L+10000L*match(group,c("Carabidae_RMQS","Earthworms"))+10L*i+reference
