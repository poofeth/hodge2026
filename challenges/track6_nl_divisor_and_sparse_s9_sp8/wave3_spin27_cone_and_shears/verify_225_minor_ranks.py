#!/usr/bin/env python3
"""Odd projection, matrix ranks and two planted errors."""
from fractions import Fraction as F
from itertools import permutations,combinations
from math import gcd,lcm,factorial,comb
from pathlib import Path
import json

O=[[1]*4,[1,F(5,3),F(7,3),3],[1,F(7,3),F(24,5),F(42,5)],[1,3,F(42,5),F(231,10)]]
def trim(a):
    while len(a)>1 and a[-1]==0:a.pop()
    return a
def add(*a):
    r=[F(0)]*max(map(len,a))
    for v in a:
        for j,x in enumerate(v):r[j]+=x
    return trim(r)
def scale(a,x):
    return trim([u*x for u in a])
def mul(*a):
    v=[F(1)]
    for b in a:
        w=[F(0)]*(len(v)+len(b)-1)
        for i,x in enumerate(v):
            for j,y in enumerate(b):w[i+j]+=x*y
        v=trim(w)
    return v
def ev(a,t):
    r=0
    for u in a[::-1]:r=r*t+u
    return r
def det(a):
    n=len(a)
    return add(*(scale(mul(*(a[i][p[i]]for i in range(n))),(-1)**sum(i>j for i,j in combinations(p,2)))
                 for p in permutations(range(n))))
def sturm(f):
    r=[f,[i*v for i,v in enumerate(f)if i]]
    while True:
        q,p=r[-2].copy(),r[-1]
        while len(q)>=len(p)and any(q):
            q=add(q,scale([F(0)]*(len(q)-len(p))+p,-F(q[-1])/p[-1]))
        if not any(q):break
        r.append(scale(q,-1))
    assert len(r[-1])==1
    return r
def changes(s,y):
    a=[ev(p,y)if y is not None else p[-1]for p in s]
    a=[x>0 for x in a if x]
    return sum(i!=j for i,j in zip(a,a[1:]))
def primitive(p):
    n=lcm(*(x.denominator for x in p))
    a=[int(x*n)for x in p]
    g=gcd(*a)
    return [x//g for x in a],str(F(g,n))
def coeffs(r):
    s=[[F(2)],[F(1)]]
    c=[F(1,2),F(-3,r)]
    for j in range(2,9):s.append(add(s[-1],scale(mul(s[-2],c),-1)))
    C=[[F(1)]]+[scale(s[j],F(2*factorial(j)*r**(j-1),factorial(2*j)))for j in range(1,9)]
    assert C[:3]==[[1],[1],[0,1]]
    assert C[4]==[F(-r**3,1680),F(12*r*r,1680),F(36*r,1680)]
    return C
def odd():
    C=coeffs(5)
    M=[[scale(C[i+j+1],O[i][j])for j in range(4)]for i in range(4)]
    assert M[0][0]==[1]
    ds=[det([row[:k]for row in M[:k]])for k in range(2,5)]
    pts=[F(29,50),F(2,3),F(37,50)]
    cert=[]
    for p in ds:
        t=sturm(p)
        v=[changes(t,y)for y in pts]
        assert len(set(v))==1 and all(ev(p,y)>0 for y in pts)
        v0,s=primitive(p)
        cert.append(dict(ascending=v0,factor=s,changes=v,central=str(ev(p,pts[1]))))
    assert [len(p)-1 for p in ds]==[2,4,8]
    bad=F(7,8)
    assert ev(ds[0],bad)<0
    return dict(interval=[str(pts[j])for j in (0,2)],certificates=cert,
                planted_h=str(bad),planted_minor=str(ev(ds[0],bad)))
def dimensions():
    K=range(9)
    lists=[list(combinations(range(8),k))for k in K]
    D=[]
    M=0
    for k,L in enumerate(lists):
        s=set()
        for a in L:
            for b in L:
                if any(i>j for i,j in zip(a,b)):continue
                # diagonal is the unique largest initial weight for every
                # standard pair, by strict two-column exchange
                assert all(a[u]*b[u]+a[v]*b[v]>a[u]*b[v]+a[v]*b[u]
                           for u,v in combinations(range(k),2))
                m=tuple(sorted(zip(a,b)))
                assert m not in s
                s.add(m)
        d=comb(8,k)**2-(comb(8,k-1)if k else 0)*comb(8,k+1)
        D.append(d)
        assert len(s)==d
        M+=len(L)**2
    T=[sum(D[j::2])for j in range(2)]
    assert M==comb(16,8)==12870 and T==[2438,2424] and sum(T)==M-comb(16,6)==4862
    low=[362+7*296,346+3*296+4*293]
    assert low==[2434,2406] and sum(low)==4840 and all(x<y for x,y in zip(low,T))
    # A single orientation chosen by numerical order on masks fails to
    # impose the linear Pluecker relations, starting in minor size two.
    counts=[len(v)*(len(v)+1)//2 for v in lists]
    assert counts[2]==406>D[2] and sum(counts)==6563>sum(D)
    return dict(standard=D,by_parity=T,full=sum(T),minimum=sum(low),
                planted_unordered=counts,overcount=sum(counts)-sum(D))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(odd=odd(),ranks=dimensions())
    f=Path(__file__).resolve().parent/'receipts/225_minor_ranks.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('225 passed',out['ranks'])
