#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
#include <random>
#include <unordered_map>
#include <numeric>
#include <climits>
// [[Rcpp::plugins(cpp17)]]
using namespace Rcpp;
using std::vector;
static constexpr int N_MET=30;
const char* MET[N_MET]={"n","n_ref","levels","ref_levels","w1","w2","ks",
 "bin_weight","bin_inc","range_weight","low_tail","high_tail",
 "skew","kurt","gap","ref_skew","ref_kurt","ref_gap",
 "skew_raw","kurt_raw","ref_skew_raw","ref_kurt_raw",
 "w1_native","w2_native","med_error","iqr_error","q10_error","q90_error","q05_error","q95_error"};
struct Context {
 vector<double> x,raw;vector<int> bin;int nb;double scale;
 Context(NumericVector xx,NumericVector cuts,double sc):x(xx.begin(),xx.end()),scale(sc){
  raw.resize(x.size());bin.resize(x.size());nb=cuts.size()-1;
  for(size_t i=0;i<x.size();++i){raw[i]=std::exp(x[i]);int j=std::upper_bound(cuts.begin(),cuts.end(),x[i])-cuts.begin()-1;bin[i]=std::max(0,std::min(j,nb-1));}
 }
};
struct Dist {
 vector<int> idx;vector<double> p,cum;vector<unsigned char> occ;
 double n=0,s=NA_REAL,k=NA_REAL,sr=NA_REAL,kr=NA_REAL;
 double q[7]={NA_REAL,NA_REAL,NA_REAL,NA_REAL,NA_REAL,NA_REAL,NA_REAL};
};
static void moments(const vector<double>& x,const Dist& d,double& s,double& k){
 if(d.idx.size()<3||d.n<10-1e-8)return;
 double mu=0,var=0,m3=0,m4=0;
 for(size_t i=0;i<d.idx.size();++i)mu+=d.p[i]*x[d.idx[i]];
 for(size_t i=0;i<d.idx.size();++i){double z=x[d.idx[i]]-mu;var+=d.p[i]*z*z;}
 if(!(var>0)||!std::isfinite(var))return;
 double sd=std::sqrt(var);
 for(size_t i=0;i<d.idx.size();++i){double z=(x[d.idx[i]]-mu)/sd,z2=z*z;m3+=d.p[i]*z2*z;m4+=d.p[i]*z2*z2;}
 s=m3;k=m4;
}
static Dist make_dist(const Context& c,const vector<double>& w,double n){
 Dist d;d.n=n;d.occ.assign(c.nb,0);
 double total=0;for(size_t i=0;i<w.size();++i)if(w[i]>0)total+=w[i];
 if(!(total>0))return d;
 double cum=0;
 for(size_t i=0;i<w.size();++i)if(w[i]>0){d.idx.push_back(i);double p=w[i]/total;d.p.push_back(p);cum+=p;d.cum.push_back(std::min(1.0,cum));d.occ[c.bin[i]]=1;}
 d.cum.back()=1.0;
 moments(c.x,d,d.s,d.k);moments(c.raw,d,d.sr,d.kr);
 double probs[]={0.05,0.10,0.25,0.50,0.75,0.90,0.95};
 for(int j=0;j<7;++j){auto it=std::lower_bound(d.cum.begin(),d.cum.end(),probs[j]);size_t k=it-d.cum.begin();d.q[j]=c.x[d.idx[std::min(k,d.idx.size()-1)]];}
 return d;
}
static vector<double> compare(const Context& c,const Dist& a,const Dist& b){
 vector<double> r(N_MET,NA_REAL);
 r[0]=a.n;r[1]=b.n;r[2]=a.idx.size();r[3]=b.idx.size();
 r[12]=a.s;r[13]=a.k;if(std::isfinite(a.k))r[14]=std::max(0.0,a.k-a.s*a.s-1);
 r[15]=b.s;r[16]=b.k;if(std::isfinite(b.k))r[17]=std::max(0.0,b.k-b.s*b.s-1);
 r[18]=a.sr;r[19]=a.kr;r[20]=b.sr;r[21]=b.kr;
 if(a.idx.empty()||b.idx.empty())return r;
 size_t i=0,j=0;double prev=0,w1=0,w2=0,ks=0;
 while(i<a.idx.size()&&j<b.idx.size()){
  double end=std::min(a.cum[i],b.cum[j]),delta=std::max(0.0,end-prev),dif=c.x[a.idx[i]]-c.x[b.idx[j]];
  w1+=delta*std::abs(dif);w2+=delta*dif*dif;prev=end;
  if(a.cum[i]<=end)i++;if(b.cum[j]<=end)j++;
 }
 i=0;j=0;double ca=0,cb=0;
 while(i<a.idx.size()||j<b.idx.size()){
  int ai=i<a.idx.size()?a.idx[i]:INT_MAX,bi=j<b.idx.size()?b.idx[j]:INT_MAX,idx=std::min(ai,bi);
  if(ai==idx){ca=a.cum[i];i++;}if(bi==idx){cb=b.cum[j];j++;}
  ks=std::max(ks,std::abs(ca-cb));
 }
 r[22]=w1;r[23]=std::sqrt(w2);r[6]=ks;
 if(std::isfinite(c.scale)&&c.scale>0){r[4]=w1/c.scale;r[5]=r[23]/c.scale;}
 double bw=0,range=0,low=0,high=0;int inter=0,occ=0;
 for(int k=0;k<c.nb;++k)if(b.occ[k]){occ++;if(a.occ[k])inter++;}
 for(size_t k=0;k<b.idx.size();++k){int h=b.idx[k];double p=b.p[k];if(a.occ[c.bin[h]])bw+=p;if(h<a.idx.front())low+=p;else if(h>a.idx.back())high+=p;else range+=p;}
 r[7]=std::min(1.0,bw);r[8]=occ?double(inter)/occ:NA_REAL;r[9]=std::min(1.0,range);r[10]=low;r[11]=high;
 r[24]=std::abs(a.q[3]-b.q[3]);r[25]=std::abs((a.q[4]-a.q[2])-(b.q[4]-b.q[2]));
 r[26]=std::abs(a.q[1]-b.q[1]);r[27]=std::abs(a.q[5]-b.q[5]);r[28]=std::abs(a.q[0]-b.q[0]);r[29]=std::abs(a.q[6]-b.q[6]);
 return r;
}
static Dist mask_dist(const Context& c,NumericMatrix M,NumericVector counts,int mask){
 vector<double>w(c.x.size(),0.0);double n=0;
 for(int j=0;j<M.ncol();++j)if(mask&(1<<j)){n+=counts[j];for(int i=0;i<M.nrow();++i)w[i]+=M(i,j);}
 return make_dist(c,w,n);
}
// [[Rcpp::export]]
NumericMatrix tc_eval_pairs(NumericVector grid,NumericMatrix A,NumericMatrix B,IntegerVector masksA,IntegerVector masksB,NumericVector countsA,NumericVector countsB,double scale,NumericVector cuts,bool same=false){
 if(A.nrow()!=grid.size()||B.nrow()!=grid.size()||A.ncol()!=countsA.size()||B.ncol()!=countsB.size()||masksA.size()!=masksB.size()||A.ncol()>20||B.ncol()>20||cuts.size()<2)stop("invalid matrix dimensions");
 Context c(grid,cuts,scale);std::unordered_map<int,Dist> da,db;
 NumericMatrix ans(masksA.size(),N_MET);
 for(int i=0;i<masksA.size();++i){
  if((i&1023)==0)checkUserInterrupt();
  int ma=masksA[i],mb=masksB[i];if(!da.count(ma))da.emplace(ma,mask_dist(c,A,countsA,ma));
  auto& cache=same?da:db;if(!cache.count(mb))cache.emplace(mb,mask_dist(c,same?A:B,same?countsA:countsB,mb));
  auto r=compare(c,da.at(ma),cache.at(mb));for(int j=0;j<N_MET;++j)ans(i,j)=r[j];
 }
 CharacterVector cols(N_MET);for(int j=0;j<N_MET;++j)cols[j]=MET[j];colnames(ans)=cols;return ans;
}
static vector<int> allocate(const vector<vector<int>>& groups,const vector<double>& sd,int budget,int strategy){
 // 1 proportional; 2 training SD; 3..5 exact census when N <= 2/3/5.
 vector<int> a(groups.size(),0);int min_req=0;int cap=strategy==3?2:(strategy==4?3:(strategy==5?5:0));
 for(size_t s=0;s<groups.size();++s)if(!groups[s].empty()){int N=groups[s].size();a[s]=(cap>0&&N<=cap)?N:1;min_req+=a[s];}
 if(min_req>budget)return {};
 for(int rem=budget-min_req;rem>0;--rem){
  int best=-1;double pr=-1;
  for(size_t s=0;s<groups.size();++s){int N=groups[s].size();if(a[s]>=N)continue;double p=double(N)/(a[s]+1);if(strategy==2)p*=sd[s];if(p>pr){best=s;pr=p;}}
  if(best<0)return {};a[best]++;
 }
 return a;
}
static void sample_add(vector<double>& w,const vector<int>& ids,int n,double weight,const IntegerVector& value,std::mt19937_64& rng){
 if(n==(int)ids.size()){for(int id:ids)w[value[id]-1]+=weight;return;}
 vector<int> v=ids;for(int j=0;j<n;++j){std::uniform_int_distribution<int>d(j,v.size()-1);int h=d(rng);std::swap(v[j],v[h]);w[value[v[j]]-1]+=weight;}
}
// [[Rcpp::export]]
NumericMatrix tc_joint(NumericVector grid,IntegerVector value,IntegerVector species,IntegerVector unit,NumericVector sd,IntegerMatrix permutations,IntegerVector efforts,NumericVector budgets,LogicalVector fractional,double scale,NumericVector cuts,int seed,int nstrategies=6){
 if(value.size()!=species.size()||value.size()!=unit.size()||budgets.size()!=fractional.size()||sd.size()<1||nstrategies<1||nstrategies>6)stop("invalid joint design");
 int N=value.size(),G=sd.size(),B=permutations.nrow(),K=efforts.size(),L=budgets.size(),maxK=permutations.ncol();
 Context c(grid,cuts,scale);vector<vector<int>> units(maxK);vector<double> w0(grid.size(),0.0),sdp(sd.begin(),sd.end());
 for(int i=0;i<N;++i){if(unit[i]<1||unit[i]>maxK||species[i]<1||species[i]>G||value[i]<1||value[i]>grid.size())stop("invalid observed index");units[unit[i]-1].push_back(i);w0[value[i]-1]++;}
 for(auto& d:sdp)if(!std::isfinite(d)||d<=0)d=1;
 Dist reference=make_dist(c,w0,N);int nrow=B*K*L*nstrategies;
 NumericMatrix ans(nrow,N_MET+9);int row=0;
 std::mt19937_64 rng{uint64_t(seed)};
 for(int b=0;b<B;++b){
  if((b&15)==0)checkUserInterrupt();vector<int> all;vector<vector<int>> groups(G);int prev=0;
  for(int kidx=0;kidx<K;++kidx){
   int k=efforts[kidx];if(k<prev||k>maxK)stop("effort not nested");
   for(int j=prev;j<k;++j){int u=permutations(b,j)-1;if(u<0||u>=maxK)stop("invalid unit");for(int id:units[u]){all.push_back(id);groups[species[id]-1].push_back(id);}}
   prev=k;int available=all.size(),n_taxa=0;for(auto& x:groups)if(!x.empty())n_taxa++;
   std::unordered_map<int,vector<double>> cache;
   for(int l=0;l<L;++l){
    int requested=fractional[l]?int(std::ceil(budgets[l]*available-1e-12)):int(budgets[l]);int n=std::min(available,requested);
    for(int s=0;s<nstrategies;++s){
     int key=n==available?0:n*10+s+1;bool feasible=true;
     if(!cache.count(key)){
      vector<double> w(grid.size(),0.0);int actual=n;
      if(n==0){feasible=false;actual=0;}
      else if(n==available){for(int id:all)w[value[id]-1]++;}
      else if(s==0)sample_add(w,all,n,double(available)/n,value,rng);
      else {
       vector<int> a=allocate(groups,sdp,n,s);if(a.empty()){feasible=false;actual=0;}
       else for(int t=0;t<G;++t)if(a[t]>0)sample_add(w,groups[t],a[t],double(groups[t].size())/a[t],value,rng);
      }
      auto r=compare(c,make_dist(c,w,actual),reference);r.push_back(feasible?1.0:0.0);cache.emplace(key,r);
     }
     const auto& r=cache.at(key);feasible=r[N_MET]>0;
     ans(row,0)=b+1;ans(row,1)=k;ans(row,2)=l+1;ans(row,3)=s+1;ans(row,4)=available;ans(row,5)=requested;ans(row,6)=feasible?n:0;ans(row,7)=n_taxa;ans(row,8)=feasible?1:0;
     for(int j=0;j<N_MET;++j)ans(row,j+9)=r[j];row++;
    }
   }
  }
 }
 CharacterVector cols(N_MET+9);const char* names[]={"draw","k","budget_id","strategy_id","available","requested","actual","taxa","feasible"};for(int j=0;j<9;++j)cols[j]=names[j];for(int j=0;j<N_MET;++j)cols[j+9]=MET[j];colnames(ans)=cols;return ans;
}

// Rarefy entire documented protocol portfolios at the SAME number of collected
// individuals (including unidentified/unmatched ones). A common random ranking
// of the full observed union couples all portfolios and nested exact-size draws.
// The balanced output gives equal weight to represented methods with matched
// traits; it is a sensitivity target, NOT an ecological abundance correction.
// [[Rcpp::export]]
NumericMatrix tc_equal_capture(NumericVector grid,IntegerVector value,IntegerVector species,
    IntegerVector method,IntegerVector count,IntegerMatrix portfolios,IntegerVector targets,
    int B,double scale,NumericVector cuts,int seed){
  int nr=value.size(),M=portfolios.ncol(),P=portfolios.nrow(),L=targets.size();
  if(species.size()!=nr||method.size()!=nr||count.size()!=nr||M<1||P<1||L<1||B<1||cuts.size()<2)
    stop("invalid rarefaction design");
  if(targets[0]<1)stop("nonpositive target");
  for(int l=1;l<L;++l)if(targets[l]<=targets[l-1])stop("targets must increase");
  Context c(grid,cuts,scale);
  int maxsp=0;
  vector<int> universe;
  vector<vector<double>> full_m(M,vector<double>(grid.size(),0.0));
  vector<int> full_n(M,0),avail(P,0);vector<double> full_w(grid.size(),0.0),full_bal(grid.size(),0.0);
  for(int i=0;i<nr;++i){
    if(method[i]<1||method[i]>M||count[i]<0||value[i]<0||value[i]>grid.size()||species[i]<0)
      stop("invalid record");
    maxsp=std::max(maxsp,species[i]);
    if(count[i]==0)continue;
    int m=method[i]-1;for(int j=0;j<count[i];++j)universe.push_back(i);
    if(value[i]>0){full_m[m][value[i]-1]+=count[i];full_w[value[i]-1]+=count[i];full_n[m]+=count[i];}
    for(int p=0;p<P;++p)if(portfolios(p,m))avail[p]+=count[i];
  }
  vector<unsigned char> full_sp(maxsp+1,0);int nref_sp=0;
  for(int i:universe){int s=species[i];if(s>0&&!full_sp[s]){full_sp[s]=1;nref_sp++;}}
  int ref_n=std::accumulate(full_n.begin(),full_n.end(),0);
  for(int m=0;m<M;++m)if(full_n[m]>0)for(size_t v=0;v<grid.size();++v)full_bal[v]+=full_m[m][v]/full_n[m];
  Dist ref=make_dist(c,full_w,ref_n),ref_bal=make_dist(c,full_bal,ref_n);
  const int EXTRA=13;NumericMatrix ans(B*P*L*2,N_MET+EXTRA);
  std::mt19937_64 rng{uint64_t(seed)};int row=0;
  for(int b=0;b<B;++b){
    if((b&15)==0)checkUserInterrupt();
    std::shuffle(universe.begin(),universe.end(),rng);
    for(int p=0;p<P;++p){
      vector<int> order;order.reserve(avail[p]);for(int i:universe)if(portfolios(p,method[i]-1))order.push_back(i);
      vector<unsigned char> sp(maxsp+1,0),meth(M,0);
      vector<double> w(grid.size(),0.0);vector<vector<double>> wm(M,vector<double>(grid.size(),0.0));
      vector<int> nm(M,0);int used=0,matched=0,nsp=0,nmeth=0;
      for(int l=0;l<L;++l){
        int n=targets[l];bool ok=n<=avail[p];
        if(ok)while(used<n){
          int i=order[used++],m=method[i]-1,s=species[i],v=value[i]-1;
          if(!meth[m]){meth[m]=1;++nmeth;}
          if(s>0&&!sp[s]){sp[s]=1;++nsp;}
          if(v>=0){w[v]++;wm[m][v]++;nm[m]++;matched++;}
        }
        vector<double> bal(grid.size(),0.0);
        if(ok)for(int m=0;m<M;++m)if(nm[m]>0)for(size_t v=0;v<grid.size();++v)bal[v]+=wm[m][v]/nm[m];
        for(int balanced=0;balanced<2;++balanced){
          Dist a=make_dist(c,ok?(balanced?bal:w):vector<double>(grid.size(),0.0),ok?matched:0);
          auto q=compare(c,a,balanced?ref_bal:ref);
          double ex[EXTRA]={double(b+1),double(p+1),double(n),double(balanced),double(ok),double(avail[p]),
            double(ok?n:0),double(ok?matched:0),double(ok?nsp:0),double(ok?nmeth:0),
            double(universe.size()),double(nref_sp),double(ref.idx.size())};
          for(int j=0;j<EXTRA;++j)ans(row,j)=ex[j];
          for(int j=0;j<N_MET;++j)ans(row,EXTRA+j)=q[j];
          ++row;
        }
      }
    }
  }
  CharacterVector cols(EXTRA+N_MET);
  const char* names[]={"draw","portfolio_id","target","balanced","feasible","available","actual","matched","species","methods_sampled","ref_captured","ref_species","ref_traits"};
  for(int j=0;j<EXTRA;++j)cols[j]=names[j];for(int j=0;j<N_MET;++j)cols[EXTRA+j]=MET[j];colnames(ans)=cols;return ans;
}
