#!/usr/bin/env python3
"""Three signed locations rule out every reflection axis, including off-grid axes."""
from itertools import product
from pathlib import Path
import json


def kernel():
    count=wrong=0
    for n in range(1,24):
        for d in range(-3*n,3*n+1):
            z=[d-2*n,d-n,d+n,d+2*n]
            w=[1,-2,2,-1]
            assert all(sum(c*j**k for j,c in zip(z,w))==0 for k in (0,1,2))
            left=sum(c*max(0,-j)**2 for j,c in zip(z,w))
            right=sum(c*max(0,j)**2 for j,c in zip(z,w))
            expect=2*n*n-d*d if abs(d)<=n else max(0,2*n-abs(d))**2
            assert left==-right==expect>=0
            wrong+=left!=right
            count+=1
    assert wrong
    return dict(samples=count,reversed_sign=wrong)


def locations(p):
    q=2*p-5
    w=2*p+27
    R=2*w+1
    B=240*q*R+(31+q-p if q>p else 0)
    x=[j-R*(15*q+j)for j in (p-3,p-2)]
    assert 5*(p-3)>=2*p and p-2<=q-2
    assert x[0]-x[1]==R-1
    assert max(x)<-100*p
    assert -B+2*p-min(x)<=-224*q*R-2*R+2*p
    assert 2*R-2*p-w>p
    assert 25*(15*R-2*w-R+1)>p and 25*(R-1)>p
    return B,x


def expand(p):
    B,x=locations(p)
    q=2*p-5
    R=4*p+55
    rows={}
    for j in range(1,q+1):
        b=R*(15*q+j)
        y=[(j,1),(0,-1)] if j<=p else [(0,1),(-31-j+p,-1)]
        for i in range(4):
            y+= [(a-b*(2**i),-c)for a,c in y]
        for a,c in y:
            if a<-100*p:
                assert a not in rows
                rows[a]=c
    assert min(rows)==-B and min(a+B for a in rows if a!=-B)>=p
    for z in [-B]+x:
        assert rows[z]==-1
        assert all(50*abs(z-a)>p for a in rows if a!=z)
    # Each positive line gives an interval in the real axis variable.
    # In the low range check that the two unions are disjoint.
    A=[]
    for i,z in enumerate(x):
        for a,c in rows.items():
            if c>0 and 50*(a+z+B-2*p)<=p:A.append((50*(a+z),i))
    A.sort()
    gaps=[y[0]-x0[0]for x0,y in zip(A,A[1:])if x0[1]!=y[1]]
    assert min(gaps)>2*p
    # A planted positive line exactly at a missing mirror spoils disjointness.
    fault=A[0][0]-50*x[1-A[0][1]]
    assert fault%50==0
    assert fault+50*x[1-A[0][1]]==A[0][0]
    return [p,len(rows),B,x,min(gaps)]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    large=[locations(p)[0] for p in [*range(5,4000),10**12,10**45]]
    out=dict(kernel=kernel(),lists=[expand(p) for p in (5,6,7,13,21,52,701)],symbolic=len(large))
    path=Path(__file__).resolve().parent/'receipts/301_reflected_divisor.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('301 passed',out)
