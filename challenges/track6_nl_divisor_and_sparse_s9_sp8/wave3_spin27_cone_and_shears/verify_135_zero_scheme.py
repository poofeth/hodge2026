#!/usr/bin/env python3
"""Second syzygy correction, Koszul surfaces, and alternating matrices with residual zeros."""
from fractions import Fraction as F
from itertools import product,combinations
from math import factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def exp(a):return [F(a**j,factorial(j)) for j in range(5)]


def mul(a,b):return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(5)]


def sub(a,b):return [x-y for x,y in zip(a,b,strict=True)]


def koszul(ds):
    p=exp(0)
    for d in ds:p=mul(p,sub(exp(0),exp(-d)))
    return p


def cycles():
    curves=points=surfaces=0
    for a,b,c,d in product((1,2,5),repeat=4):
        z=koszul([a,b]);zd=mul(z,exp(a+b))
        assert z[2]==a*b and (zd[3]-z[3])==a*b*(a+b)>0
        assert zd==[(-1)**j*x for j,x in enumerate(z)]
        surfaces+=1
        assert koszul([a,b,c])[3]==a*b*c>0
        curves+=1
        assert koszul([a,b,c,d])[4]==a*b*c*d>0
        points+=1
    # On two independent elliptic factors the diagonal classes square to zero.
    def prod(u,v):
        ans=[0]*4
        for i,x in enumerate(u):
            for j,y in enumerate(v):
                if not (i&j):ans[i|j]+=x*y
        return ans
    z=prod([0,1,0,0],[0,0,1,0])
    assert z==[0,0,0,1] and prod(z,[1,1,1,1])==z
    return dict(curve_errors=curves,point_errors=points,polar_surface_errors=surfaces,
                coordinate_surface=z)


def pf(a):
    return a[0][1]*a[2][3]-a[0][2]*a[1][3]+a[0][3]*a[1][2]


def pf5(a):
    return [(-1)**k*pf([[v for j,v in enumerate(r) if j!=k]
                          for i,r in enumerate(a) if i!=k]) for k in range(5)]


def test():
    # At a point where alpha, beta, lambda are the first three covectors,
    # the bivector dual to their exterior product is e_3 wedge e_4.
    n=zero=hit=fail=0
    for x,y,p,q in product((-2,-1,0,1,2),repeat=4):
        nu=[x,y,0,0,0]
        a=[[0]*5 for _ in range(5)]
        a[3][4]=1;a[4][3]=-1
        for i,j,k in combinations(range(5),3):
            z=(i+1)*p+(j-k)*q
            for r,s,t in ((i,j,k),(j,k,i),(k,i,j)):
                a[s][t]+=nu[r]*z;a[t][s]-=nu[r]*z
        assert not any(sum(u*v for u,v in zip(r,nu)) for r in a)
        v=pf5(a)
        if not any(nu):
            assert v==[0]*5 and a[3][4]==1
            zero+=1
        else:
            i=next(i for i,j in enumerate(nu) if j)
            f=F(v[i],nu[i])
            assert f.denominator==1 and v==[f*w for w in nu]
            if f:hit+=1
            # A change outside the annihilator spoils the relation.
            b=[r[:] for r in a];b[0][1]+=1;b[1][0]-=1
            assert any(sum(u*w for u,w in zip(r,nu)) for r in b)
            fail+=1
        n+=1
    assert hit
    return dict(points=n,on_surface=zero,nonzero_pfaffians=hit,wrong_contractions=fail)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(classes=cycles(),local_form=test())
    p=HERE/'receipts/135_zero_scheme.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('135 passed',out)
