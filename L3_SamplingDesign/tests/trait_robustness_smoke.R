#!/usr/bin/env Rscript
source("R/trait_robustness_core.R")
# W1 and W2 exact on simple discrete examples, KS retains dimensionless scale.
x<-c(0,2);a<-c(1,1);b<-c(0,2)
v<-tr_dist(x,a,b,1)
stopifnot(abs(v["w1"]-1)<1e-10,abs(v["w2"]-sqrt(2))<1e-10,abs(v["ks"]-.5)<1e-10)
stopifnot(all(tr_dist(x,a,a,1)==0),is.na(tr_dist(x,c(0,0),b,1)["w1"]))
stopifnot(is.na(tr_dist(x,a,b,0)["w1"]),is.finite(tr_dist(x,a,b,0)["w1_native"]))
m<-tr_mom(c(-1,0,1),c(5,10,5),20)
stopifnot(abs(m["skew"])<1e-10,abs(m["kurt"]-2)<1e-10,abs(m["gap"]-1)<1e-10)
stopifnot(is.na(tr_mom(x,a,30)["skew"]),is.na(tr_mom(c(0,1,2),c(1,1,1),3)["skew"]))
# Exclude all site-year records sharing a spatial block.
pool<-data.table(block=c("held","held","train","other"),taxon="x",mass=c(100,200,2,4))
train<-tr_train(pool,"held");stopifnot(identical(sort(train$x),c(2,4)))
site<-data.table(taxon=c("x","x"),unit=1:2)
m<-tr_s4_matrix(site,train,2);stopifnot(all(colSums(m$mat)==1),all(abs(m$grid-log(c(2,4)))<1e-10))
q<-tr_curve(m,m,tr_draws(2,2,5,1),1,c(-Inf,Inf))
stopifnot(all(q[k==2,w1]==0),all(q[k==2,w2]==0),all(q[k==2,ks]==0))
empty<-tr_matrix(numeric(),integer(),numeric(),2)
q<-tr_curve(empty,empty,tr_draws(2,2,5,1),NA_real_,c(-Inf,Inf))
stopifnot(nrow(q)==10,all(is.na(q$w1)))
stopifnot(is.null(tr_allocate(c(3,3,3),2,c(1,1,1))),sum(tr_allocate(c(3,5,9),9,c(3,5,9)))==9)
g<-data.table(taxon=rep(c("a","b","c"),each=10),mass=seq_len(30))
r<-tr_measure(g,list(a=1:10,b=11:20,c=21:30),n_draws=2,scale=1,cuts=c(-Inf,Inf))
stopifnot(nrow(r)==24,all(abs(r[n==30,w1])<1e-10))
# Cached nested subsets must agree with direct computations and preserve
# predictions on unequal fractional S4 weights irrespective of unit order.
x<-tr_matrix(c(0,1,1,3,4),c(1,1,2,2,3),c(.3,.7,1,2,1),3)
y<-tr_matrix(c(0,2,4,5),c(1,2,3,3),c(1,1,1,1),3)
perm<-rbind(c(1,2,3),c(2,1,3),c(3,2,1))
q<-tr_curve(x,y,perm,1,c(-Inf,1,3,Inf))
aa<-tr_align(x,y)
for(i in seq_len(nrow(q))){
 j<-q$draw[i];k<-q$k[i]
 v<-tr_names(tr_pair(aa$grid,rowSums(aa$a[,perm[j,seq_len(k)],drop=FALSE]),
 rowSums(aa$b[,perm[j,],drop=FALSE]),1,c(-Inf,1,3,Inf)))
 names_v<-names(v)
 stopifnot(isTRUE(all.equal(unname(unlist(q[i,..names_v])),unname(v),tolerance=1e-10)))
}
set.seed(12);y<-rbinom(200,6,.45);y<-y[y>0];p<-tr_detection_fit(y,rep(6,length(y)))
stopifnot(abs(p["p"]-.45)<.15)
cat("TRAIT ROBUSTNESS SMOKE SUCCESS\n")
