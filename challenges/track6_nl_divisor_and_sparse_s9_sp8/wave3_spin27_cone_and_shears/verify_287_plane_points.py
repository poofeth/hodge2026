#!/usr/bin/env python3
"""Orders of point ideals, displayed slope constants and the conormal rank."""
from itertools import product,combinations_with_replacement
from math import comb
from pathlib import Path
import json


def minors():
    # T=direct sum k[u,v]/(u^a,v^a). Complementary 2 by 1 columns (-v^a,u^a).
    tests=wrong=0
    for b in range(1,6):
        for A in combinations_with_replacement(range(1,8),b):
            a=sum(A)
            rank=2*b
            length=sum(i*i for i in A)
            # complementary minors agree term by term as pairs of monomial degrees
            f={sum(x) for x in product(*[(0,i)for i in A])}
            g={a-s for s in f}
            assert g==f
            ann=max(A)
            assert b*ann>=a
            wrong+=ann<a
            assert a*a<=2*rank**3*length
            assert comb((a+b-1)//b+1,2)<=b*length
            tests+=1
    return dict(tests=tests,no_power_faults=wrong)


def bound():
    tests=negative=missing=0
    for r,d,U in product(range(1,17),[1,2,9,34,991],[1,23,1001]):
        k=8*r*r*d+3
        assert (4*r**4)*d<=k*k/16
        assert k*k-d>k*k/2
        for m in (-k**2,-k,-1,0,1,r*U):
            assert 4*k*m+k*(2*r*U+abs(m))<=8*k*r*U
            assert 2*r**3*(r+1)<=4*r**4
            tests+=1
            negative+=m<0
            missing+=int(m<0 and 2*r*r*(2*r*U+abs(m))>2*k*r*U)
        assert r*r*(4*k*r*U)**2+2*(k*k-d)*(r*r+2*r)*U*U<r*(9*r*r*k*U)**2
    assert missing
    return dict(tests=tests,negative=negative,ignored_degree=missing)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(minors=minors(),slopes=bound())
    p=Path(__file__).resolve().parent/'receipts/287_plane_points.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('287 passed',out)
