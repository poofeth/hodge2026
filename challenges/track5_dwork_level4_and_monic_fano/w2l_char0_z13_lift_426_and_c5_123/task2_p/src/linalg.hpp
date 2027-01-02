// linalg.hpp : dense exact linear algebra over F_{p^2}, row-major flat storage.
#pragma once
#include "fq.hpp"
#include <vector>
#include <thread>
#include <atomic>

namespace la {

struct Mat {
  int nr=0, nc=0;
  std::vector<ff::F> a;
  Mat(){}
  Mat(int r,int c):nr(r),nc(c),a((size_t)r*c, ff::mk()){}
  ff::F& at(int r,int c){ return a[(size_t)r*nc+c]; }
  const ff::F& at(int r,int c) const { return a[(size_t)r*nc+c]; }
  ff::F* row(int r){ return &a[(size_t)r*nc]; }
};

inline int NTHREADS = 1;

// in-place reduced row echelon form; returns rank, fills pivot column list
inline int rref(Mat& M, std::vector<int>& pivcol){
  pivcol.clear();
  int r=0;
  for(int c=0;c<M.nc && r<M.nr;++c){
    int piv=-1;
    for(int i=r;i<M.nr;++i) if(!ff::iszero(M.at(i,c))){ piv=i; break; }
    if(piv<0) continue;
    if(piv!=r) for(int j=c;j<M.nc;++j) std::swap(M.at(r,j),M.at(piv,j));
    ff::F ic=ff::inv(M.at(r,c));
    { ff::F* rr=M.row(r); for(int j=c;j<M.nc;++j) rr[j]=ff::mul(rr[j],ic); }
    const ff::F* rr=M.row(r);
    auto work=[&](int lo,int hi){
      for(int i=lo;i<hi;++i){
        if(i==r) continue;
        ff::F f=M.at(i,c); if(ff::iszero(f)) continue;
        ff::F nf=ff::neg(f);
        ff::F* ri=M.row(i);
        for(int j=c;j<M.nc;++j) if(!ff::iszero(rr[j])) ri[j]=ff::add(ri[j],ff::mul(nf,rr[j]));
      }
    };
    int nt = NTHREADS;
    if(nt<=1 || (long long)M.nr*(M.nc-c) < 200000) work(0,M.nr);
    else{
      std::vector<std::thread> th;
      int chunk=(M.nr+nt-1)/nt;
      for(int t=0;t<nt;++t){ int lo=t*chunk, hi=std::min(M.nr,lo+chunk); if(lo<hi) th.emplace_back(work,lo,hi); }
      for(auto&x:th) x.join();
    }
    pivcol.push_back(c); ++r;
  }
  return r;
}

// basis of { y : M y = 0 }, each basis vector has length M.nc
inline std::vector<std::vector<ff::F>> nullspace(Mat M){
  std::vector<int> piv; int rk=rref(M,piv);
  std::vector<char> ispiv(M.nc,0); for(int c:piv) ispiv[c]=1;
  std::vector<std::vector<ff::F>> out;
  for(int c=0;c<M.nc;++c){
    if(ispiv[c]) continue;
    std::vector<ff::F> v(M.nc, ff::mk());
    v[c]=ff::fi(1);
    for(int i=0;i<rk;++i) v[piv[i]] = ff::neg(M.at(i,c));
    out.push_back(v);
  }
  return out;
}

// is the vector b in the column span of A (A: nr x nc)?  also returns a solution x
inline bool solve(const Mat& A, const std::vector<ff::F>& b, std::vector<ff::F>* xout){
  Mat M(A.nr, A.nc+1);
  for(int i=0;i<A.nr;++i){ for(int j=0;j<A.nc;++j) M.at(i,j)=A.at(i,j); M.at(i,A.nc)=b[i]; }
  std::vector<int> piv; int rk=rref(M,piv);
  for(int i=0;i<rk;++i) if(piv[i]==A.nc) return false;       // pivot in the rhs column
  if(xout){
    xout->assign(A.nc, ff::mk());
    for(int i=0;i<rk;++i) (*xout)[piv[i]] = M.at(i,A.nc);
  }
  return true;
}

inline int rank_of(Mat M){ std::vector<int> piv; return rref(M,piv); }

} // namespace la
