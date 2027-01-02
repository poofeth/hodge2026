#!/usr/bin/env python3
"""A six-site spinor contraction. Use --python to skip the optional C++ accelerator."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations, combinations_with_replacement, permutations
from math import comb, prod, factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
cache=lru_cache(None)
r8=range(8)


def tr(a):
    return list(map(list,zip(*a)))


def mm(a,b):
    v=tr(b)
    return [[sum(x*y for x,y in zip(row,col)) for col in v] for row in a]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def word(w):
    m=[[1]]
    for z in w:
        a={'I':eye(2),'X':[[0,1],[1,0]],'J':[[0,1],[-1,0]]}[z]
        m=[[x*y for x in r for y in v] for r in m for v in a]
    return m


def pf(a):
    if not a:return 1
    return sum((-1)**(j+1)*a[0][j]*pf([[x for i,x in enumerate(row) if i and i!=j]
               for k,row in enumerate(a) if k and k!=j]) for j in range(1,len(a)) if a[0][j])


def octonions():
    y=[eye(8)]+[[[0]*8 for _ in r8] for _ in range(7)]
    for i in range(1,8):
        y[i][i][0]=1
        y[i][0][i]=-1
    for u,v,w in [(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]:
        for i,j,k in ((u,v,w),(v,w,u),(w,u,v)):
            y[i][k][j]=1
            y[j][k][i]=-1
    for i,u in enumerate(y):
        assert mm(u,tr(u))==eye(8)
        for v in y[:i]:
            x=mm(u,tr(v))
            assert not any(x[k][j]+x[j][k] for k,j in product(r8,repeat=2))
    assert pf(mm(mm(word('XJI'),tr(word('JII'))),word('JXJ')))==1 and pf(y[1])==-1
    ans=[]
    for i in r8:
        row=[]
        for j in r8:
            a=[(k,x[i][j]) for k,x in enumerate(y) if x[i][j]]
            assert len(a)==1
            row.append(a[0])
        ans.append(row)
    return ans


def parity(v):
    return (-1)**sum(i>j for i,j in combinations(v,2))


def mask(a):
    return sum(1<<i for i in a)


def table():
    # Rows and columns are the spin coordinates used within the site.
    g=octonions()
    m=[[0]*256 for _ in range(256)]
    m[0][0]=m[255][255]=14
    m[0][255]=m[255][0]=2
    for k in [2,4]:
        x=list(combinations(r8,k))
        a1={j:[(parity(r),r) for r in permutations(j)] for j in x}
        for a,b in product(x,repeat=2):
            z=0
            for sign,v in a1[b]:
                w=0
                for i,j in zip(a,v):
                    l,s=g[i][j]
                    sign*=s
                    w^=1<<l
                if w:continue
                if k==4 and len({g[i][j][0] for i,j in zip(a,v)})==1:sign*=3
                z+=sign
            if k==4:
                assert z%12==0
                z//=12
            u,v=mask(a),mask(b)
            m[u][v]=z
            if k==2:m[255-u][255-v]=(-1)**(sum(a)+sum(b))*z
    assert sum(bool(h) for row in m for h in row)==704
    return m


from tempfile import TemporaryDirectory
from struct import iter_unpack
import sys,shutil,subprocess

SOURCE=r"""
#include <array>
#include <iostream>
#include <fstream>
#include <map>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
using namespace std;
using I=int64_t;
using U=uint64_t;
const int M=6;
using Code=array<int,8>;
const int ALL=(1<<M)-1;
vector<int> modes;
int cid[64];
int a[256][256],sg[64][64];
U bits[6][256];
vector<int> choices[256];
vector<unordered_map<int,int64_t>> ans;
vector<Code> patterns;
unordered_map<U,int> lut;
int bc(int x){return __builtin_popcount(x);}
U enc(const Code&r){
 U z=0;
 for(int j=0;j<8;j++)z=(z<<6)+r[j];
 return z;
}
void init(){
 ifstream in("site8.txt");
 for(int x=0;x<256;x++) for (int y=0;y<256;y++){
  in>>a[x][y];if(a[x][y])choices[x].push_back(y);
 }
 for(int j=0;j<6;j++) for(int x=0;x<256;x++){
   U p=0;for(int i=0;i<8;i++)if(!(x>>i&1))p|=U(1)<<(6*i+j);
   bits[j][x]=p;
 }
 for(int i=0;i<=ALL;i++){
   cid[i]=-1;
   if(bc(i&7)==bc(i>>3)){
    cid[i]=modes.size();modes.push_back(i);
   }
   for(int j=0;j<=ALL;j++){
    int u=0;
    for(int l=0;l<M;l++)if(j>>l&1)u+=bc(i>>(l+1));
    sg[i][j]=u&1?-1:1;
   }
 }
}
void seq(Code &r,int k,int start,int o){
 if(k==8){
  if(o)return;
  lut[enc(r)]=patterns.size();patterns.push_back(r);
  return;
 }
 if(k==7){
  if(cid[o]>=start){r[7]=o;seq(r,8,0,0);}
  return;
 }
 for(int w=start;w<(int)modes.size();w++){
  r[k]=modes[w];seq(r,k+1,w,o^r[k]);
 }
}
int sgn(const Code&r){
 int h=1;
 for(int i=0;i<8;i++)for(int j=0;j<i;j++)h*=sg[r[j]][r[i]];
 return h;
}
struct Comp{
 int p,C[M],order[M];
 void add(U w,int h){
    Code y;
    for(int i=0;i<8;++i){
     y[i]=(w>>(i*6))&63;if(cid[y[i]]<0)return;
    }
    h*=sgn(y);
    for(int i=0;i<8;++i)if(bc(y[i])>=4)h=-h;
    sort(y.begin(),y.end());
    auto it=lut.find(enc(y));
    if(it==lut.end())abort();
    ans[p][it->second]+=h;
 }
 void scan(int j,int l,U w,int h){
    int i=order[j],k=C[i];
    if(j==M-1){
      if(a[k][l])add(w+bits[i][l],h*a[k][l]);return;
    }
    for(int b:choices[k])scan(j+1,l^b,w+bits[i][b],h*a[k][b]);
 }
 void run(int p0){
    p=p0;
    auto&r=patterns[p];
    int h=sgn(r)*40320;
    for(int i=0;i<8;i++){
     int v=1;
     for(int j=0;j<i;j++)if(r[j]==r[i])v++;
     h/=v;
     if(bc(r[i])>=4)h=-h;
    }
    for(int i=0;i<M;i++){
      order[i]=i;
      C[i]=0;
      for(int j=0;j<8;j++)if(!(r[j]>>i&1))C[i]|=1<<j;
    }
    sort(order,order+M,[&](int i,int j){return choices[C[i]].size()<choices[C[j]].size();});
    scan(0,0,0,1); // normalize in 64 bit below
    for(auto &x:ans[p])x.second*=h;
 }
};
int main(){
 init();Code r;seq(r,0,0,0);
 ans.resize(patterns.size());
 for(int i=0;i<(int)patterns.size();i++){
   Comp t;t.run(i);
 }
 vector<array<I,3>> data;
 for(int i=0;i<(int)patterns.size();i++)for(auto &x:ans[i])if(x.second)data.push_back({I(i),I(x.first),x.second});
 sort(data.begin(),data.end());
 ofstream out("g6.bin",ios::binary);
 out.write((char*)data.data(),data.size()*24);
 ofstream pat("g6p.bin",ios::binary);
 pat.write((char*)patterns.data(),patterns.size()*32);
}
"""


def accelerated(m,cxx):
    with TemporaryDirectory() as name:
        d=Path(name)
        (d/'site8.txt').write_text('\n'.join(' '.join(map(str,row)) for row in m))
        (d/'main.cpp').write_text(SOURCE)
        subprocess.run([cxx,'-std=c++17','-O3','main.cpp','-o','main'],cwd=d,check=True)
        subprocess.run([str(d/'main')],cwd=d,check=True)
        p=(d/'g6p.bin').read_bytes()
        a=(d/'g6.bin').read_bytes()
    return list(iter_unpack('=8i',p)),iter_unpack('=3q',a)


@cache
def cross(a,b):
    return sum((a>>(i+1)).bit_count() for i in range(6) if b>>i&1)


def shuffle(x):
    return (-1)**(sum(cross(a,b) for a,b in combinations(x,2))+
                  sum(a.bit_count()>=4 for a in x))


def use_python(m):
    modes=[x for x in range(64) if (x&7).bit_count()==(x>>3).bit_count()]
    patterns=[]
    for seq in combinations_with_replacement(modes,7):
        y=0
        for x in seq:y^=x
        if y>=seq[-1] and y in modes:patterns.append(seq+(y,))
    lut=dict(zip(patterns,range(len(patterns))))
    cols=[[sum((1-((z>>i)&1))<<(6*i+j) for i in r8) for z in range(256)] for j in range(6)]
    ns=[[i for i,x in enumerate(row) if x] for row in m]

    def run():
        for k,r in enumerate(patterns):
            a=shuffle(r)*factorial(8)//prod(factorial(h) for h in Counter(r).values())
            T=[255^sum(((s>>i)&1)<<l for l,s in enumerate(r)) for i in range(6)]
            p=max(range(6),key=lambda j:len(ns[T[j]]))
            z=[j for j in range(6) if j!=p]
            c=Counter()
            for v in product(*(ns[T[j]] for j in z)):
                b=v[0]^v[1]^v[2]^v[3]^v[4]
                w=m[T[p]][b]
                if not w:continue
                t=cols[p][b]
                for j,h in zip(z,v):
                    t+=cols[j][h]
                    w*=m[T[j]][h]
                if any(((t>>i)&7).bit_count()!=((t>>(i+3))&7).bit_count() for i in range(0,48,6)):continue
                y=[(t>>i)&63 for i in range(0,48,6)]
                c[lut[tuple(sorted(y))]]+=w*shuffle(y)
            for j,w in c.items():
                if w:yield k,j,a*w
    return patterns,run()


# Arithmetic in 1 and omega, omega^2+omega+1=0.
O=(0,0)
U=(1,0)
omega=(U,(0,1),(-1,-1))
phase=(U,(1,1),(0,1),(-1,0),(-1,-1),(0,-1))


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c-b*d


def ca(x,y):
    return x[0]+y[0],x[1]+y[1]


def sc(a,x):
    return a*x[0],a*x[1]


def cc(x):
    return x[0]-x[1],-x[1]


@cache
def minor(z):
    p=[i for i in range(3) if z>>i&1]
    q=[i for i in range(3) if z>>(i+3)&1]
    assert len(p)==len(q)
    a=b=O
    h=3**(3-len(p))
    for t in permutations(q):
        x=y=(parity(t)*h,0)
        for i,j in zip(p,t):
            r=3*(i==j)-2
            x=sc(r,x)
            y=mul(y,ca((r,0),omega[(i-j)%3]))
        a=ca(a,x)
        b=ca(b,y)
    assert not a[1]
    return a[0],ca(b,sc(-1,a))


@cache
def compute(x):
    if not x:return 1,O,O
    h,j=minor(x[-1])
    f,g,k=compute(x[:-1])
    return h*f,ca(sc(h,g),sc(f,j)),ca(sc(h,k),mul(j,g))


def row_phase(x):
    z=(3,5,1,0,4,2)
    return sum(z[i] for r in x for i in range(6) if r>>i&1)


def exact(p,edges):
    # Components of D and E use both holomorphic entries in each unordered product.
    v=[compute(x) for x in p]
    angle=[row_phase(x) for x in p]
    r=Counter()
    points=0
    lift=[int(all((k&7)==(k>>3) for k in x)) for x in p]
    factored=0
    for i,j,c in edges:
        points+=1
        factored+=c*lift[i]*lift[j]
        f,g,h=v[i]
        a,b,d=v[j]
        z=angle[i]-angle[j]
        assert z%8==0
        t=(z//8)%6
        n=2*c
        for u,k,w in [(0,t,(a*f*c,0)),(1,t,sc(c*a,g)),(1,-t,sc(c*f,b)),
                      (2,t,sc(n*a,h)),(2,-t,sc(n*f,d)),(3,t,sc(n,mul(g,cc(b))))]:
            r[u,k%6]=ca(r.get((u,k%6),O),w)
    assert Q(factored,14**6)==Q(464,49)**3
    data=[]
    for s in [0,1,-1]:
        out=[]
        for u in range(4):
            a=O
            for i in range(6):a=ca(a,mul(r.get((u,i),O),phase[s*i%6]))
            assert a[1]==0,(u,a)
            out.append(Q(a[0],14**6*3**48))
        f,g,h,c=out
        assert g==8*f
        m=16*(c+h-56*f)-2*c
        w=m/10752
        a=3+(c-h-(c+h-56*f))/224/w
        data.append(dict(phase=s,F=str(f),D=str(g),E=str(h),C=str(c),
                         w=str(w/f),a=str(a),decimal=str(round(float(a),12))))
    return dict(patterns=len(p),terms=points,separated=str(Q(factored,14**6)),results=data)



# A second contraction on a rational unitary and rank-one marked change.
def ring_six(p,edges):
    from math import lcm
    c=Q(3,5)
    d=c**3
    u=[]
    v=[]
    for i in range(3):
        for j in range(3):
            x=(1-c*c)*c**(2+i-j)/(1+d*d)
            u.append((c*(i==j)-((1-c*c)*c**(i-j-1) if i>j else 0)+d*x,-x))
            v.append((2*d*x/(1-d*d),-x))
    N=lcm(*(h.denominator for pair in u+v for h in pair))
    u,v=([[int(h*N)for h in pair]for pair in row]for row in (u,v))

    def cm(a,b):
        return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]

    def inner(a,b):return a[0]*b[0]+a[1]*b[1]

    @cache
    def minor0(m):
        rr=[i for i in range(3) if m>>i&1]
        ss=[i for i in range(3) if m>>(3+i)&1]
        x=y=O
        for order in permutations(ss):
            a=b=(parity(order)*N**(3-len(rr)),0)
            for i,j in zip(rr,order):
                k=3*i+j
                a=cm(a,u[k])
                b=cm(b,ca(u[k],v[k]))
            x=ca(x,a)
            y=ca(y,b)
        # Every subminor is affine in the marked parameter.
        return x,ca(y,sc(-1,x))

    @cache
    def poly(t):
        if not t:return U,O,O
        a,b=minor0(t[-1])
        x,y,z=poly(t[:-1])
        return cm(x,a),ca(cm(y,a),cm(x,b)),ca(cm(z,a),cm(y,b))

    tab=[poly(t) for t in p]
    F=R=I=E=C=0
    for i,j,k in edges:
        x,y,z=tab[i]
        q,r,t=tab[j]
        F+=k*inner(x,q)
        R+=k*(inner(y,q)+inner(x,r))
        I+=k*(y[1]*q[0]-y[0]*q[1]+r[1]*x[0]-r[0]*x[1])
        E+=2*k*(inner(z,q)+inner(t,x))
        C+=2*k*inner(y,r)
    assert R==8*F
    den=16*(C+E-56*F)-2*C
    f=Q(F,14**6*N**48)
    w=Q(den,10752*F)
    a=3+48*Q((56*F-2*E)*8*F-7*I*I,8*F*den)
    bad=3+48*Q(56*F-2*E,den)
    assert w>0 and a!=bad
    return dict(F=str(f),w=str(w),a=str(a))


def main():
    m=table()
    c=shutil.which('c++')
    p,edges=accelerated(m,c) if c and '--python' not in sys.argv else use_python(m)
    edges=list(edges)
    y=exact(p,edges)
    y['ring']=ring_six(p,edges)
    assert y['ring']['a']==('163898128919650471154927283077456336450548774195284938309740067785/'
                             '220701081050794942680362412529543276443966090317872969700421429127')
    assert y['patterns']==71435 and y['terms']==604325
    r,s,b=y['results']
    assert (r['a'],s['a'],b['a'])==('963672719/709816569','15540111560/11377207149','76106853224/56629558689')
    # A wrong row orientation leaves the mass unchanged and corrupts both derivatives.
    assert b['F']==s['F'] and b['C']!=s['C'] and b['E']!=s['E']
    assert r['F']!=s['F'] and r['a']!=s['a']
    assert 14**6<2**31 and 8**5*14**6*40320<2**63
    y['rejected']=['reverse the site phases','omit the site phases','omit ring centering']
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/51_six_sites.json').write_text(json.dumps(y,indent=2)+'\n')
    print(y['patterns'],s['a'],y['rejected'])


if __name__=='__main__':main()
