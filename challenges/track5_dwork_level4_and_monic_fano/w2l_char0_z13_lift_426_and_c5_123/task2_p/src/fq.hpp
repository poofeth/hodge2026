// fq.hpp : exact arithmetic in F_p and F_{p^2} = F_p[T]/(T^2 - NQR).
// Portable C++20, no intrinsics.  p^2 < 2^63 for every prime used here.
#pragma once
#include <cstdint>
#include <cstdio>
#include <vector>
#include <string>
#include <array>
#include <algorithm>

typedef uint64_t u64;
typedef int64_t  i64;

namespace ff {

inline u64 PP  = 11;   // prime
inline u64 NQR = 2;    // fixed quadratic non-residue, T^2 = NQR

inline u64 pmod(i64 x){ i64 m=(i64)PP; i64 r=x%m; if(r<0)r+=m; return (u64)r; }
inline u64 padd(u64 a,u64 b){ u64 c=a+b; return c>=PP?c-PP:c; }
inline u64 psub(u64 a,u64 b){ return a>=b?a-b:a+PP-b; }
// p < 2^31 is enforced at start-up, so a*b < 2^62 and plain 64-bit arithmetic is exact.
inline u64 pmul(u64 a,u64 b){ return (a*b) % PP; }
inline u64 ppow(u64 a,u64 e){ u64 r=1; a%=PP; while(e){ if(e&1) r=pmul(r,a); a=pmul(a,a); e>>=1;} return r; }
inline u64 pinv(u64 a){ return ppow(a, PP-2); }

struct F { u64 a,b; };                       // a + b*T
inline F    mk(u64 a=0,u64 b=0){ return F{a,b}; }
inline F    fi(i64 v){ return F{ pmod(v), 0 }; }
inline bool iszero(const F&x){ return x.a==0 && x.b==0; }
inline bool eq(const F&x,const F&y){ return x.a==y.a && x.b==y.b; }
inline F    add(F x,F y){ return F{padd(x.a,y.a),padd(x.b,y.b)}; }
inline F    sub(F x,F y){ return F{psub(x.a,y.a),psub(x.b,y.b)}; }
inline F    neg(F x){ return F{psub(0,x.a),psub(0,x.b)}; }
inline F    mul(F x,F y){
  u64 ac=pmul(x.a,y.a), bd=pmul(x.b,y.b);
  return F{ padd(ac, pmul(bd,NQR)), padd(pmul(x.a,y.b), pmul(x.b,y.a)) };
}
inline F inv(F x){
  u64 den = psub(pmul(x.a,x.a), pmul(NQR,pmul(x.b,x.b)));
  u64 id  = pinv(den);
  return F{ pmul(x.a,id), pmul(psub(0,x.b), id) };
}
inline F pw(F x,u64 e){ F r=mk(1,0); while(e){ if(e&1) r=mul(r,x); x=mul(x,x); e>>=1;} return r; }
inline bool inprime(const F&x){ return x.b==0; }
inline std::string str(const F&x){
  char buf[64];
  if(x.b==0) snprintf(buf,sizeof buf,"%llu",(unsigned long long)x.a);
  else       snprintf(buf,sizeof buf,"%llu+%lluT",(unsigned long long)x.a,(unsigned long long)x.b);
  return std::string(buf);
}

inline bool is_prime_u64(u64 n){
  if(n<2) return false;
  for(u64 d=2; d*d<=n; ++d) if(n%d==0) return false;
  return true;
}
// smallest positive quadratic non-residue mod p (p odd prime)
inline u64 smallest_nqr(){
  for(u64 n=2;n<PP;++n) if(ppow(n,(PP-1)/2)==PP-1) return n;
  return 0;
}

// ---------- univariate polynomials over F_{p^2}, for root finding ----------
typedef std::vector<F> UP;                    // coefficient i = x^i, trimmed
inline void trim(UP&p){ while(!p.empty() && iszero(p.back())) p.pop_back(); }
inline int  deg(const UP&p){ return (int)p.size()-1; }
inline UP   upadd(const UP&a,const UP&b){
  UP r(std::max(a.size(),b.size()),mk());
  for(size_t i=0;i<a.size();++i) r[i]=add(r[i],a[i]);
  for(size_t i=0;i<b.size();++i) r[i]=add(r[i],b[i]);
  trim(r); return r;
}
inline UP upmul(const UP&a,const UP&b){
  if(a.empty()||b.empty()) return UP();
  UP r(a.size()+b.size()-1,mk());
  for(size_t i=0;i<a.size();++i){ if(iszero(a[i]))continue;
    for(size_t j=0;j<b.size();++j) r[i+j]=add(r[i+j],mul(a[i],b[j])); }
  trim(r); return r;
}
inline UP upmod(UP a,const UP&m){
  int dm=deg(m); F lc=inv(m.back());
  while(deg(a)>=dm && !a.empty()){
    int sh=deg(a)-dm; F c=mul(a.back(),lc);
    for(int i=0;i<=dm;++i) a[sh+i]=sub(a[sh+i],mul(c,m[i]));
    trim(a);
  }
  return a;
}
inline UP upgcd(UP a,UP b){
  trim(a); trim(b);
  while(!b.empty()){ UP r=upmod(a,b); a=b; b=r; }
  if(!a.empty()){ F ic=inv(a.back()); for(auto&c:a) c=mul(c,ic); }
  return a;
}
inline UP uppowmod(UP base,u64 e,const UP&m){
  UP r{mk(1,0)}; base=upmod(base,m);
  while(e){ if(e&1) r=upmod(upmul(r,base),m); base=upmod(upmul(base,base),m); e>>=1; }
  return r;
}
inline F upeval(const UP&p,const F&x){ F r=mk(); for(int i=deg(p);i>=0;--i) r=add(mul(r,x),p[i]); return r; }

// deterministic LCG used for Cantor-Zassenhaus splitting; seed printed by caller
struct Rng { u64 s; explicit Rng(u64 seed):s(seed?seed:1){}
  u64 next(){ s = s*6364136223846793005ULL + 1442695040888963407ULL; return s>>17; }
  F   elt(){ return F{ next()%PP, next()%PP }; } };

// all roots of p in F_{p^2} (p squarefree or not; returns distinct roots)
inline std::vector<F> roots_fq(UP p, Rng& rng){
  std::vector<F> out; trim(p);
  if(deg(p)<1) return out;
  // g = gcd(p, x^{q} - x), q = PP^2
  UP x{mk(0,0),mk(1,0)};
  UP xq = uppowmod(x, PP, p);        // x^p
  xq    = uppowmod(xq, PP, p);       // x^{p^2}  (compose by repeating: (x^p)^p)
  UP t  = upadd(xq, UP{mk(0,0),neg(mk(1,0))});
  UP g  = upgcd(p,t);
  if(deg(g)<1) return out;
  // split g into linear factors
  std::vector<UP> stack{g};
  u64 q = PP*PP;
  while(!stack.empty()){
    UP h=stack.back(); stack.pop_back();
    if(deg(h)<1) continue;
    if(deg(h)==1){ out.push_back(mul(neg(h[0]),inv(h[1]))); continue; }
    for(int tries=0;tries<200;++tries){
      F a=rng.elt();
      UP shifted{a,mk(1,0)};                       // x + a
      UP pw1 = uppowmod(shifted,(q-1)/2,h);
      UP d   = upgcd(h, upadd(pw1, UP{neg(mk(1,0))}));
      if(deg(d)>=1 && deg(d)<deg(h)){
        UP other = h; // h / d
        // divide
        UP quo(deg(h)-deg(d)+1, mk()); UP rem=h; F lcd=inv(d.back());
        while(deg(rem)>=deg(d) && !rem.empty()){
          int sh=deg(rem)-deg(d); F c=mul(rem.back(),lcd); quo[sh]=c;
          for(int i=0;i<=deg(d);++i) rem[sh+i]=sub(rem[sh+i],mul(c,d[i]));
          trim(rem);
        }
        trim(quo);
        stack.push_back(d); stack.push_back(quo); other=UP(); break;
      }
    }
  }
  std::sort(out.begin(),out.end(),[](const F&u,const F&v){ return u.a<v.a||(u.a==v.a&&u.b<v.b); });
  out.erase(std::unique(out.begin(),out.end(),[](const F&u,const F&v){return eq(u,v);}),out.end());
  return out;
}

} // namespace ff
