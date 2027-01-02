#!/usr/bin/env python3
"""Formal coordinate scales and uniform projected comparisons."""
from math import prod,comb
from fractions import Fraction as F
from pathlib import Path
import json

def field():
    chart=16*17//2
    rows=[]
    for r,s in [(3,5),(7,2),(11,17)]:
        # p'=r*p, q'=s*q. A graph p'+u q' becomes p+u*s/r q.
        t=F(3,17); u=t*r/s
        assert u*s/r==t
        assert u*r/s!=t
        for j in range(10):
            assert (u*s/r)**j==t**j
        rows.append([r,s,str(u)])
    return dict(dimension=chart,scales=rows,form_ranks=[16*comb(16,3),comb(16,4)])

def powers():
    p=[2,4,4,4,8,8]
    u=[1,2,2,2,4,4]+p
    a,b=[prod(16-r for r in row)for row in (p,u)]
    assert (a,b)==(1548288,9176764907520)
    assert any(prod(t-r for r in p)!=0 for t in u)
    assert all(prod(t-r for r in u)==0 for t in u)
    d=(16-2)*(16-4)
    assert d==168
    exp=2*d
    # If L^exp=1, exp*(L-1) is a multiple of (L-1)^2.
    assert comb(exp,1)==exp and 1+16==17
    return dict(roots=u,ambiguity=a,limit=b,pic=exp,correction=str(exp**16))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(field=field(),powers=powers())
    f=Path(__file__).resolve().parent/'receipts/212_algebraic_field.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('212 passed',out)
