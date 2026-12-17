// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
using namespace Rcpp;
// Louvain-type maximisation of sum_c ||sum_{i in c} U_i||^2, i.e. modularity with
// null model = MP-noise part of C (B = C_signal = U U^T). U: K x p (columns = genes)
static bool local_move(const arma::mat& U, arma::uvec& c){
  int n=U.n_cols; arma::mat S(U.n_rows,n,arma::fill::zeros); std::vector<int> sz(n,0);
  for(int i=0;i<n;i++){S.col(c[i])+=U.col(i); sz[c[i]]++;}
  bool any=false; 
  for(int pass=0;pass<100;pass++){ int moved=0; IntegerVector ord=sample(n,n,false);
    std::vector<int> act; for(int k=0;k<n;k++) if(sz[k]) act.push_back(k);
    for(int q=0;q<n;q++){ int i=ord[q]-1, c0=c[i]; const double* u=U.colptr(i);
      S.col(c0)-=U.col(i); sz[c0]--; 
      double best=0, cur=0; int bc=-1; 
      for(int k: act) if(sz[k]){ const double* s=S.colptr(k); double d=0; for(unsigned r=0;r<U.n_rows;r++) d+=u[r]*s[r];
        if(k==c0) cur=d; if(d>best){best=d;bc=k;} }
      if(cur>=best-1e-10 && (cur>0 || bc<0)) bc=c0;   // stay (c0 empty => singleton)
      if(bc<0){ for(int k=0;k<n;k++) if(sz[k]==0){bc=k;break;}  // no positive gain: own community
        if(std::find(act.begin(),act.end(),bc)==act.end()) act.push_back(bc); }
      S.col(bc)+=U.col(i); sz[bc]++; c[i]=bc; if(bc!=c0){moved++;any=true;} }
    if(moved==0) break; }
  return any; }
// [[Rcpp::export]]
List rmt_louvain(arma::mat U){ int p=U.n_cols; arma::uvec memb=arma::regspace<arma::uvec>(0,p-1); arma::mat W=U;
  while(true){ arma::uvec c=arma::regspace<arma::uvec>(0,W.n_cols-1); if(!local_move(W,c)) break;
    arma::uvec u=arma::unique(c); arma::uvec map(W.n_cols); for(unsigned k=0;k<u.n_elem;k++) map[u[k]]=k;
    arma::mat N(W.n_rows,u.n_elem,arma::fill::zeros); for(unsigned i=0;i<W.n_cols;i++) N.col(map[c[i]])+=W.col(i);
    for(int i=0;i<p;i++) memb[i]=map[c[memb[i]]]; W=N; }
  return List::create(_["memb"]=IntegerVector(memb.begin(),memb.end()), _["Q"]=arma::accu(W%W)); }
