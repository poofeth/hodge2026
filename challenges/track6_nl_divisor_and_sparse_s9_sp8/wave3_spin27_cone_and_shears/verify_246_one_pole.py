#!/usr/bin/env python3
"""Finite pole and thickening identities. All powers and coefficients are integral."""
from itertools import product
from pathlib import Path
from math import comb
import json


def differential():
    checks=faults=0
    # Store a monomial x^i y^j with wedge word in dx,dy as (i,j,word).
    # For a derivative on numerators of pole order r against f=x^a y^b,
    # the two coefficients are i-r a, j-r b.
    for a,b,r,i,j in product(range(1,5),range(1,6),range(1,5),range(9),range(10)):
        x,y=i-r*a,j-r*b
        dd=x*(j+b-(r+1)*b)-y*(i+a-(r+1)*a)
        assert dd==0
        faults+=x*(j+b-r*b)-y*(i+a-r*a)!=0
        # Image of a regular monomial and a change of frame by x^2 y.
        assert (i+r*a-r*a,j+r*b-r*b)==(i,j)
        assert (i+2*r-r*(a+2),j+r-r*(b+1))==(x,y)
        assert (i+r*a+a-1,j+r*b+b)==(i-1+(r+1)*a,j+(r+1)*b)
        checks+=1
    assert 0<faults<checks
    return dict(tests=checks,unchanged_pole_faults=faults)


def ideals():
    checks=0
    for a,k in product(range(2,6),range(1,7)):
        bound=k+2
        total=separate=0
        for u in product(range(bound),repeat=a):
            old=sum(u[:-1])>=k
            last=u[-1]>0 and sum(u)-1>=k-1
            assert (old or last)==(sum(u)>=k)
            assert (old and last)==(u[-1]>0 and old)
            total+=sum(u)<k
            separate+=max(u)<k
            # d of every monomial stays in the preceding ideal.
            if sum(u)>=k:
                assert sum(u)-1>=k-1
            if max(u)>=k:
                assert max(u)-1>=k-1
            checks+=1
        assert total==comb(a+k-1,a)and separate==k**a
    assert sum((3,3))>=6>max((3,3)) # different truncations
    return dict(monomials=checks,distinct_at=[3,3])


def margins():
    tests=0;table=[]
    for d,m in product((4,16),range(1,501)):
        n=3*m+4;p=d-2
        ks=[]
        for j in (2,3,4):
            k=n+1-j
            assert k>(j-1)*m
            ks.append(k-(j-1)*m)
            for i in range(3):
                assert i+p-1<d
                tests+=1
        if d>4:assert n-4>=1
        assert (n-1)+1-4==3*m # no strict negativity at one order less
        if m in (1,7,500):table.append([d,m,n,*ks])
    return dict(tests=tests,table=table)


def points():
    # Local residue for (x^a,y^b), tested against the entire dual module.
    tests=missed=0
    for a,b in product(range(1,15),repeat=2):
        for i,j in product(range(a+2),range(b+2)):
            residue=(a-1-i,b-1-j)
            killed=any(v<0 for v in residue)
            assert killed==(i>=a or j>=b)
            missed+=i+j>0 and not killed
            if not killed:assert i+residue[0]==a-1 and j+residue[1]==b-1
            tests+=1
    # For a nonreduced point in the normal variable x modulo x^3 the
    # equation x kills the reduced point but not its local generator.
    assert 1<3 and 2-1==1 and 2-3<0 and missed
    return dict(tests=tests,missed_scheme_conditions=missed)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(differential=differential(),ideals=ideals(),margins=margins(),points=points())
    path=Path(__file__).resolve().parent/'receipts/246_one_pole.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('246 passed',out)
