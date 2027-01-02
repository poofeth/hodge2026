#!/usr/bin/env python3
"""Truncated Chow data. Use exact sparse polynomials and a missing-degree test."""
from math import factorial
from itertools import product
from pathlib import Path
import json

zero=(0,0,0,0)
def const(u):
    return {zero:u} if u else {}
def var(i):
    return {tuple(int(k==i) for k in range(4)):1}
def add(*ps):
    r={}
    for p in ps:
        for k,u in p.items():r[k]=r.get(k,0)+u
    return {k:u for k,u in r.items()if u}
def mul(*ps):
    r=const(1)
    for p in ps:
        c={}
        for a,u in r.items():
            for b,v in p.items():
                k=tuple(i+j for i,j in zip(a,b))
                c[k]=c.get(k,0)+u*v
        r={k:v for k,v in c.items()if v}
    return r
def scale(p,u):
    return {k:v*u for k,v in p.items()if v*u}
def divide(p,u):
    assert all(v%u==0 for v in p.values())
    return {k:v//u for k,v in p.items()}
def sub(p,q):
    return add(p,scale(q,-1))
def der(p,*js):
    for j in js:
        r={}
        for k,u in p.items():
            if k[j]:
                a=list(k);a[j]-=1;r[tuple(a)]=u*k[j]
        p=r
    return p
def power(p,n):return mul(*([p]*n))
def deg(p):return max((a+b for a,b,_,_ in p),default=-1)

x,T,v,w=map(var,range(4))
def reconstruct(c):
    D=len(c)-1
    F=add(*(mul(p,power(T,D-i))for i,p in enumerate(c)))
    s=[const(D)]
    for n in range(1,D+2):
        q=add(*(mul(s[n-i],c[i])for i in range(1,min(n,D+1))))
        if n<=D:q=add(q,scale(c[n],n))
        s.append(scale(q,-1))
        assert deg(s[n])<=n
    def P(js):
        B=[divide(der(s[k+len(js)],*js),factorial(k+len(js))//factorial(k))for k in range(D)]
        U=add(*(mul(c[i-k],B[k],power(T,D-1-i)) for i in range(D)for k in range(i+1)))
        assert deg(U)<=D-1+len(js)
        return U
    return F,P,s

def residue(F,P,j,k):
    G=P((j,k))
    lhs=sub(mul(F,der(F,j,k)),mul(der(F,j),der(F,k)))
    rhs=sub(mul(F,der(G,1)),mul(G,der(F,1)))
    return sub(lhs,rhs)
def split_test(D):
    f=[add(const(i+1),scale(x,i+1))for i in range(D)]
    g=[add(const(1),scale(x,i))for i in range(D)]
    roots=[add(mul(v,a),mul(w,b))for a,b in zip(f,g)]
    prod=mul(*(sub(T,r)for r in roots))
    c=[{(a,0,j,k):u for (a,b,j,k),u in prod.items() if b==D-i}for i in range(D+1)]
    F,P,s=reconstruct(c)
    assert F==prod
    for n in range(D+2):
        assert s[n]==add(*(power(r,n)for r in roots))
    for j,k in product([2,3],repeat=2):assert not residue(F,P,j,k)
    # All points lie on f-g-x=constant depending on i, so use a direct product test.
    direct=add(*(mul(f[i],g[i],*(sub(T,r)for j,r in enumerate(roots)if i!=j))for i in range(D)))
    assert P((2,3))==direct
    assert sub(der(F,3),scale(P((3,)),-1))=={}
    assert residue(F,lambda js:scale(P(js),-1),2,3)
    return [D,len(prod),len(direct),deg(direct)]
def missing():
    # F=T^2-(1+x^2)v^2-2x^2vw has two linear-factor roots mod x^4.
    x2=power(x,2)
    Q=add(mul(add(const(1),x2),v,v),scale(mul(x2,v,w),2))
    F,P,_=reconstruct([const(1),{},scale(Q,-1)])
    twice=add(mul(add(const(2),x2),v),scale(mul(x2,w),2))
    bad=sub(power(twice,2),scale(Q,4))
    assert bad and all(k[0]==4 for k in bad)
    a=residue(F,P,3,3)
    assert a=={(4,0,2,0):-4}
    for j,k in product([2,3],repeat=2):
        assert all(key[0]>=4 for key in residue(F,P,j,k))
    return dict(D=2,last_power=4,residue_coefficient=next(iter(a.values())))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(split=[split_test(d) for d in (1,2,3,5,7)],missing=missing())
    f=Path(__file__).resolve().parent/'receipts/216_finite_points.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('216 passed',out)
