#!/usr/bin/env python3
"""Test the two fourth-trace coefficients using exact weights and operator norms."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def trpow(v,k):
    return Q(sum(x**k for x in v),len(v))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def indices(r,spectrum):
    x=[1,1,-2]+[0]*(r-3)
    y=[1,-1]+[0]*(r-2)
    u=trpow(spectrum(x),2)/trpow(x,2)
    v=trpow(spectrum(x),3)/trpow(x,3)
    h=trpow(spectrum(x),4)/trpow(x,4)
    # x and y have the same ratio of fourth to squared second moments.
    z=[1,1,-1,-1]+[0]*(r-4)
    g=trpow(spectrum(z),4)/trpow(z,4)
    b=(g-h)*r/6
    a=h-6*b/r
    for t in [x,y,z,[r-1]+[-1]*(r-1),[3,-2,4,-5]+[0]*(r-4)]:
        w=spectrum(t)
        assert not sum(w)
        assert trpow(w,2)==u*trpow(t,2)
        assert trpow(w,3)==v*trpow(t,3)
        assert trpow(w,4)==a*trpow(t,4)+3*b*trpow(t,2)**2
    return u,v,a,b


def calib(r,k,sgn):
    h=[Q(prod(k-i for i in range(j)),prod(r+sgn*i for i in range(j))) for j in range(5)]
    u=r*(h[1]+sgn*h[2])
    v=r*(h[1]+3*sgn*h[2]+2*h[3])
    a=r*(h[1]+7*sgn*h[2]+12*h[3]+6*sgn*h[4])
    b=r*r*(h[2]+2*sgn*h[3]+h[4])
    assert u==Q(k*(r+sgn*k),r+sgn)
    assert v==u*Q(r+2*sgn*k,r+2*sgn)
    assert u*u-a-b==-2*sgn*b/(r+sgn)
    assert a-v*v/u==2*sgn*b/(r+2*sgn)
    return u,v,a,b


def halves(r,u,v,a,b):
    slopes=[]
    for s in [1,-1]:
        i,j,k,m=calib(r,2,s)
        slopes.append((k-i)/m)
    assert slopes[0]>slopes[1]
    p=(a-u-slopes[1]*b)/(slopes[0]-slopes[1])
    n=b-p
    assert p>=0 and n>=0 and u>0
    assert u*u==a+b-2*p/(r+1)+2*n/(r-1)
    j=a-2*p/(r+2)+2*n/(r-2)
    assert u*j>=v*v
    return p,n,j


def weights(r,k,sgn):
    grid=combinations_with_replacement if sgn==1 else combinations
    return [tuple(g.count(i) for i in range(r)) for g in grid(range(r),k)]


def action(n,i,j,sgn):
    # Polynomial monomials or increasing exterior basis, no normalization.
    if not n[j] or (sgn==-1 and n[i]):
        return 0,n
    m=list(n)
    m[i]+=1
    m[j]-=1
    return n[j]*sgn**sum(n[min(i,j)+1:max(i,j)]),tuple(m)


def test_calib(r,k,s):
    wt=weights(r,k,s)
    u,v,a,b=indices(r,lambda x:[dot(x,n) for n in wt])
    assert (u,v,a,b)==calib(r,k,s)
    p,m,j=halves(r,u,v,a,b)
    assert (p,m)==((b,0) if s==1 else (0,b))
    assert u*j==v*v
    x=[2*i-r+1 for i in range(r)]
    positive=[False,False]
    for n in wt:
        c=sum(xx*(y-Q(k,r))**2 for xx,y in zip(x,n))
        for i,l in combinations(range(r),2):
            for q,z in [(i,l),(l,i)]:
                av,w=action(n,z,q,s)
                bv,y=action(w,q,z,s)
                if av*bv:assert n==y
                c+=Q(x[q]+x[z],2)*av*bv
        assert Q(2*r,r*r-4)*c==v*dot(n,x)/u
        def step(i,j,l,q):
            a,n1=action(n,l,q,s)
            b,n2=action(n1,i,j,s)
            return a*b,n2
        if step(0,r-1,0,r-1)[0]:
            positive[0]=True
        l,y=step(0,r-1,1,r-2)
        t,z=step(0,r-2,1,r-1)
        if l*t:assert y==z
        positive[1]|=bool(l-t)
    assert positive==[s==1 and k>=2,s==-1 and 2<=k<=r-2]
    return len(wt)


def mixed_rep(r,kind):
    # Two examples using actual weights, including the self-dual adjoint.
    if kind=='adj':
        def spectrum(x):
            return [p-q for i,p in enumerate(x) for j,q in enumerate(x) if i!=j]+[0]*(r-1)
    elif kind=='hook':
        def spectrum(x):
            a=[x[i]+x[j]+x[l] for i in range(r)
               for j,l in combinations_with_replacement(range(r),2)]
            for g in combinations_with_replacement(range(r),3):
                a.remove(sum(x[i]for i in g))
            return a
    u,v,a,b=indices(r,spectrum)
    p,n,j=halves(r,u,v,a,b)
    assert p>0 and n>0 and j*u>v*v
    if kind=='adj':assert not v
    return dict(r=r,representation=kind,u=u,v=v,a=a,b=b,b_plus=p,b_minus=n,J=j)


def main():
    num=0
    for r in [4,5,6,7,8]:
        for k in range(1,5):num+=test_calib(r,k,1)
        for k in range(1,r):num+=test_calib(r,k,-1)
    for r in range(4,33):
        for s in (-1,1):
            for k in [1,2,3,r-1] + ([r,3*r+1] if s==1 else []):
                halves(r,*calib(r,k,s))
    mixed=[mixed_rep(r,k) for r in (4,6,8,12,36) for k in ['adj','hook']]
    floor=Q(9744)-Q(2*56*48**2,37)
    assert floor>2700
    u,v,a,b=calib(36,2,1)
    assert u*u!=a+b and a-v*v/u!=-2*b/34
    u,v,a,b=calib(36,18,-1)
    assert v==0 and a<0 and halves(36,u,v,a,b)[1]>0
    # Forgetting -tr(X)^2 in the polarization destroys the Schur identity.
    assert u*u!=a+b
    out=dict(weights_checked=num,mixed=mixed,strict_lower_bound=floor,
             middle_exterior_36=dict(u=u,v=v,a=a,b=b),
             rejected=['ignore the trace correction','swap the quadratic tests',
                       'assume the fourth trace index is nonnegative'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/58_schur.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
    print(num,floor,out['middle_exterior_36'])


if __name__=='__main__':
    main()
