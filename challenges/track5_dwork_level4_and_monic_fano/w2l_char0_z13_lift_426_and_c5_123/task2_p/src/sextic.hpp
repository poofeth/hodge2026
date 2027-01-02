// sextic.hpp : the Dwork-pencil member F_{5/3} in Fourier coordinates, exactly.
//
// Coordinates (index order): 0 = x_5, 1 = u_0, 2 = u_1, 3 = u_2, 4 = u_3, 5 = u_4
// C_5 weights              : ( 0    ,     0 ,     1 ,     2 ,     3 ,     4 )
//
// u_k = sum_{j<5} zeta^{-jk} x_j  so  5 x_j = sum_k zeta^{jk} u_k  and therefore
//   5^5 * prod_{j<5} x_j = det Circ(u_0,...,u_4)          (circulant determinant)
//   5^5 * sum_{j<5} x_j^6 = sum_{w(alpha) = 0 mod 5} multinom(6;alpha) u^alpha
// hence the fully integral identity
//   3125 * F = 3125 x_5^6 + sum_{w(alpha)=0 (5)} C(6;alpha) u^alpha - 10 x_5 det Circ(u).
#pragma once
#include "fq.hpp"
#include <map>
#include <vector>
#include <array>
#include <numeric>

namespace sx {

typedef std::array<int,6> Mon6;
static const int WT6[6] = {0,0,1,2,3,4};
struct Mon6Less { bool operator()(const Mon6&a,const Mon6&b) const { return a<b; } };
typedef std::map<Mon6, ff::F, Mon6Less> P6;

inline int wt(const Mon6&m){ int s=0; for(int i=0;i<6;++i) s+=WT6[i]*m[i]; return s%5; }
inline int dg(const Mon6&m){ int s=0; for(int i=0;i<6;++i) s+=m[i]; return s; }

inline void addterm(P6&p,const Mon6&m,ff::F c){
  if(ff::iszero(c)) return;
  auto it=p.find(m);
  if(it==p.end()) p[m]=c; else { it->second=ff::add(it->second,c); if(ff::iszero(it->second)) p.erase(it); }
}
inline P6 p6add(const P6&a,const P6&b){ P6 r=a; for(auto&t:b) addterm(r,t.first,t.second); return r; }
inline P6 p6mul(const P6&a,const P6&b){
  P6 r; for(auto&s:a) for(auto&t:b){ Mon6 m; for(int i=0;i<6;++i) m[i]=s.first[i]+t.first[i]; addterm(r,m,ff::mul(s.second,t.second)); }
  return r;
}
inline P6 p6scal(const P6&a,ff::F c){ P6 r; for(auto&t:a) addterm(r,t.first,ff::mul(t.second,c)); return r; }
inline P6 mono(int i0,int i1,int i2,int i3,int i4,int i5,ff::F c){ P6 r; Mon6 m{i0,i1,i2,i3,i4,i5}; addterm(r,m,c); return r; }

// all exponent vectors of degree d in 6 variables
inline std::vector<Mon6> mons6(int d){
  std::vector<Mon6> out;
  for(int a=0;a<=d;++a)for(int b=0;a+b<=d;++b)for(int c=0;a+b+c<=d;++c)
  for(int e=0;a+b+c+e<=d;++e)for(int f=0;a+b+c+e+f<=d;++f){
    int g=d-a-b-c-e-f; out.push_back(Mon6{a,b,c,e,f,g});
  }
  return out;
}
inline std::vector<Mon6> mons6w(int d,int w){
  std::vector<Mon6> out; for(auto&m:mons6(d)) if(wt(m)==w) out.push_back(m);
  std::sort(out.begin(),out.end()); return out;
}

// circulant determinant det( C[i][j] = u_{(j-i) mod 5} ), integer coefficients
inline P6 detCirc(){
  P6 r; std::array<int,5> perm{0,1,2,3,4};
  do{
    // sign of perm
    int inv=0; for(int i=0;i<5;++i) for(int j=i+1;j<5;++j) if(perm[i]>perm[j]) inv++;
    Mon6 m{0,0,0,0,0,0};
    for(int i=0;i<5;++i){ int k=((perm[i]-i)%5+5)%5; m[1+k]++; }
    addterm(r,m, ff::fi( (inv%2==0)? 1 : -1 ));
  } while(std::next_permutation(perm.begin(),perm.end()));
  return r;
}

inline long long multinom6(int a0,int a1,int a2,int a3,int a4){
  static long long fact[8]={1,1,2,6,24,120,720,5040};
  long long t=fact[a0+a1+a2+a3+a4];
  return t/(fact[a0]*fact[a1]*fact[a2]*fact[a3]*fact[a4]);
}

// 3125 * F_{5/3} in Fourier coordinates, reduced mod p
inline P6 build_3125F(){
  P6 r;
  addterm(r, Mon6{6,0,0,0,0,0}, ff::fi(3125));
  for(int a0=0;a0<=6;++a0)for(int a1=0;a0+a1<=6;++a1)for(int a2=0;a0+a1+a2<=6;++a2)
  for(int a3=0;a0+a1+a2+a3<=6;++a3){
    int a4=6-a0-a1-a2-a3;
    if((a1+2*a2+3*a3+4*a4)%5) continue;
    addterm(r, Mon6{0,a0,a1,a2,a3,a4}, ff::fi(multinom6(a0,a1,a2,a3,a4)));
  }
  P6 dc = detCirc();
  for(auto&t:dc){ Mon6 m=t.first; m[0]+=1; addterm(r,m, ff::mul(ff::fi(-10), t.second)); }
  return r;
}

inline ff::F eval6(const P6&p, const std::array<ff::F,6>& v){
  ff::F s=ff::mk();
  for(auto&t:p){ ff::F c=t.second; for(int i=0;i<6;++i) for(int e=0;e<t.first[i];++e) c=ff::mul(c,v[i]); s=ff::add(s,c); }
  return s;
}
// restriction: set the listed variables to zero
inline P6 restrict_zero(const P6&p, const std::vector<int>& zeros){
  P6 r; for(auto&t:p){ bool keep=true; for(int z:zeros) if(t.first[z]>0){ keep=false; break; } if(keep) addterm(r,t.first,t.second); }
  return r;
}

} // namespace sx
