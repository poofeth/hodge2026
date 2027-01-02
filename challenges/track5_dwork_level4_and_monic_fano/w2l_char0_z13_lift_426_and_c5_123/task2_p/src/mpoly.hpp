// mpoly.hpp : sparse multivariate polynomials over F_{p^2} (<= 8 variables)
// plus a small Buchberger Groebner engine (grevlex and lex).
#pragma once
#include "fq.hpp"
#include <map>
#include <vector>
#include <array>
#include <string>
#include <algorithm>

namespace mp {

static const int MAXV = 8;
typedef std::array<int,MAXV> Mon;
inline Mon mon0(){ Mon m{}; m.fill(0); return m; }
inline int tdeg(const Mon&m){ int s=0; for(int i=0;i<MAXV;++i) s+=m[i]; return s; }
inline Mon monmul(const Mon&a,const Mon&b){ Mon r; for(int i=0;i<MAXV;++i) r[i]=a[i]+b[i]; return r; }
inline bool mondiv(const Mon&a,const Mon&b){ for(int i=0;i<MAXV;++i) if(b[i]<a[i]) return false; return true; } // a | b
inline Mon monsub(const Mon&a,const Mon&b){ Mon r; for(int i=0;i<MAXV;++i) r[i]=a[i]-b[i]; return r; }
inline Mon monlcm(const Mon&a,const Mon&b){ Mon r; for(int i=0;i<MAXV;++i) r[i]=std::max(a[i],b[i]); return r; }

enum Order { GREVLEX=0, LEX=1 };
inline Order ORD = GREVLEX;
inline int NVARS = 4;

// returns >0 if a > b
inline int moncmp(const Mon&a,const Mon&b){
  if(ORD==GREVLEX){
    int da=tdeg(a), db=tdeg(b);
    if(da!=db) return da<db?-1:1;
    for(int i=NVARS-1;i>=0;--i){ if(a[i]!=b[i]) return a[i]>b[i]? -1 : 1; }
    return 0;
  } else {
    for(int i=0;i<NVARS;++i){ if(a[i]!=b[i]) return a[i]>b[i]? 1 : -1; }
    return 0;
  }
}
struct MonLess { bool operator()(const Mon&a,const Mon&b) const { return moncmp(a,b)>0; } };

// polynomial = terms sorted descending by the active order
typedef std::vector<std::pair<Mon,ff::F>> Poly;

inline void normalize(Poly&p){
  std::sort(p.begin(),p.end(),[](const std::pair<Mon,ff::F>&x,const std::pair<Mon,ff::F>&y){
    return moncmp(x.first,y.first)>0; });
  Poly out;
  for(auto&t:p){
    if(!out.empty() && out.back().first==t.first) out.back().second=ff::add(out.back().second,t.second);
    else out.push_back(t);
    if(ff::iszero(out.back().second)) out.pop_back();
  }
  p.swap(out);
}
inline Poly padd(const Poly&a,const Poly&b){ Poly r=a; r.insert(r.end(),b.begin(),b.end()); normalize(r); return r; }
inline Poly pscal(const Poly&a,ff::F c){ Poly r; if(ff::iszero(c)) return r; for(auto&t:a) r.push_back({t.first,ff::mul(t.second,c)}); return r; }
inline Poly pmonmul(const Poly&a,const Mon&m,ff::F c){ Poly r; if(ff::iszero(c)) return r; for(auto&t:a) r.push_back({monmul(t.first,m),ff::mul(t.second,c)}); return r; }
inline Poly pmul(const Poly&a,const Poly&b){
  Poly r; for(auto&t:a) for(auto&s:b) r.push_back({monmul(t.first,s.first),ff::mul(t.second,s.second)});
  normalize(r); return r;
}
inline bool isconstpoly(const Poly&p){ return p.size()==1 && tdeg(p[0].first)==0; }

inline std::string pstr(const Poly&p, const std::vector<std::string>& vn){
  if(p.empty()) return "0";
  std::string s;
  for(size_t i=0;i<p.size();++i){
    if(i) s += " + ";
    s += ff::str(p[i].second);
    for(int v=0;v<NVARS;++v) if(p[i].first[v]){
      s += "*"+vn[v]; if(p[i].first[v]>1) s += "^"+std::to_string(p[i].first[v]);
    }
  }
  return s;
}

// full normal form of f modulo the list G
inline Poly nform(Poly f, const std::vector<Poly>& G){
  Poly rem;
  while(!f.empty()){
    bool red=false;
    for(const auto& g : G){
      if(g.empty()) continue;
      if(mondiv(g[0].first, f[0].first)){
        Mon q = monsub(f[0].first, g[0].first);
        ff::F c = ff::mul(f[0].second, ff::inv(g[0].second));
        f = padd(f, pmonmul(g,q,ff::neg(c)));
        red=true; break;
      }
    }
    if(!red){ rem.push_back(f[0]); f.erase(f.begin()); }
  }
  normalize(rem); return rem;
}

inline Poly spoly(const Poly&a,const Poly&b){
  Mon L = monlcm(a[0].first,b[0].first);
  Poly t1 = pmonmul(a, monsub(L,a[0].first), ff::inv(a[0].second));
  Poly t2 = pmonmul(b, monsub(L,b[0].first), ff::inv(b[0].second));
  return padd(t1, pscal(t2, ff::fi(-1)));
}

struct GBStats { long long spairs=0, reductions=0, nonzero=0; };

inline std::vector<Poly> buchberger(std::vector<Poly> G, GBStats* st=nullptr, long long cap=400000){
  std::vector<Poly> B;
  for(auto&g:G){ Poly h=g; normalize(h); if(!h.empty()) B.push_back(h); }
  for(auto&g:B){ ff::F ic=ff::inv(g[0].second); g=pscal(g,ic); }
  std::vector<std::pair<int,int>> pairs;
  for(size_t i=0;i<B.size();++i) for(size_t j=i+1;j<B.size();++j) pairs.push_back({(int)i,(int)j});
  long long work=0;
  while(!pairs.empty()){
    // pick the pair with the smallest lcm (normal strategy)
    size_t best=0; Mon bl=monlcm(B[pairs[0].first][0].first,B[pairs[0].second][0].first);
    for(size_t k=1;k<pairs.size();++k){
      Mon l=monlcm(B[pairs[k].first][0].first,B[pairs[k].second][0].first);
      if(moncmp(l,bl)<0){ bl=l; best=k; }
    }
    auto pr=pairs[best]; pairs.erase(pairs.begin()+best);
    const Poly&f=B[pr.first]; const Poly&g=B[pr.second];
    // Buchberger first criterion: coprime leading monomials
    bool coprime=true; for(int v=0;v<NVARS;++v) if(f[0].first[v]>0 && g[0].first[v]>0){ coprime=false; break; }
    if(st) st->spairs++;
    if(coprime) continue;
    Poly s = spoly(f,g);
    Poly r = nform(s,B);
    if(st) st->reductions++;
    if(!r.empty()){
      if(st) st->nonzero++;
      r = pscal(r, ff::inv(r[0].second));
      if(isconstpoly(r)) return std::vector<Poly>{ Poly{{mon0(),ff::fi(1)}} };
      B.push_back(r);
      int n=(int)B.size()-1;
      for(int i=0;i<n;++i) pairs.push_back({i,n});
    }
    if(++work>cap) break;
  }
  // minimalize: keep a subset whose leading monomials are pairwise non-dividing
  std::sort(B.begin(),B.end(),[](const Poly&a,const Poly&b){ return moncmp(a[0].first,b[0].first)<0; });
  std::vector<Poly> Min;
  for(auto&g:B){
    bool red=false;
    for(auto&h:Min) if(mondiv(h[0].first,g[0].first)){ red=true; break; }
    if(!red) Min.push_back(g);
  }
  // reduce each tail against the other minimal generators (leading terms are preserved)
  std::vector<Poly> out;
  for(size_t i=0;i<Min.size();++i){
    std::vector<Poly> others;
    for(size_t j=0;j<Min.size();++j) if(j!=i) others.push_back(Min[j]);
    Poly head; head.push_back(Min[i][0]);
    Poly tail(Min[i].begin()+1, Min[i].end());
    Poly rt = nform(tail,others);
    Poly h = padd(head,rt);
    if(!h.empty()) out.push_back(pscal(h,ff::inv(h[0].second)));
    else out.push_back(Min[i]);
  }
  std::sort(out.begin(),out.end(),[](const Poly&a,const Poly&b){ return moncmp(a[0].first,b[0].first)>0; });
  return out;
}

inline bool gb_is_unit(const std::vector<Poly>&G){
  for(auto&g:G) if(isconstpoly(g)) return true;
  return false;
}

} // namespace mp
