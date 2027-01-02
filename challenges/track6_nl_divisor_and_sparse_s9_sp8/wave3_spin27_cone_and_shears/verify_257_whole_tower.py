#!/usr/bin/env python3
"""Check the conormal contribution, Milnor product and integral correction."""
from itertools import product
from math import prod
from pathlib import Path
from collections import Counter
import json


def row(a):
    # Cohomological shifts of O, conormal, base differential and relative form.
    return sorted([d-j+k for d in (a-1,a)for j,k in ((0,0),(0,0),(1,0),(1,1))])


def polynomial():
    r=[row(a)for a in (2,3)]
    roots=[2**v for a in r for v in a]
    assert Counter(roots)=={1:1,2:5,4:7,8:3}
    # A bidiagonal extension of all graded terms by the high weight.
    diagonal=roots+[16]
    def apply(v,p):
        for f in p:
            v=[(z-f)*x+y for z,x,y in zip(diagonal,v,v[1:]+[0])]
        return v
    n=len(roots)
    top=[0]*n+[1];rel=[0]*(n-1)+[1,0]
    projected=apply(top,roots)
    scale=prod(16-f for f in roots)
    assert projected[-1]==scale and scale>0
    assert not any(apply(projected,[16]))
    assert apply(projected,roots)==[scale*x for x in projected]
    assert not any(apply(rel,roots))
    failures=sum(any(apply(rel,roots[:k]+roots[k+1:]))for k in range(n))
    assert failures==n
    assert any(apply(rel,roots[:8]))and any(apply(rel,roots[8:]))
    return dict(rows=r,scale=scale,dropped_factor=failures,high_vector=projected)


def determinant():
    n=wrong=0
    for rank in range(1,8):
        for step in range(-3,4):
            line=[(i+1)*(i-2)+step for i in range(rank)]
            sym=sum(x+y for i,x in enumerate(line)for y in line[i:])
            ext=sum(x+y for i,x in enumerate(line)for y in line[i+1:])
            assert sym-ext==2*sum(line)
            wrong+=sym-ext!=sum(line)
            assert sum((2*x)**2-2*x*x for x in line)==2*sum(x*x for x in line)
            n+=1
    assert wrong
    return dict(tests=n,wrong_coefficient=wrong)


def integral():
    count=bad=0
    # One discrepancy in Z plus a finite group, evaluated under many maps.
    for s,q,a in product(range(2,16),range(1,8),range(1,9)):
        for h in (1,2,7,13,101,1009):
            # residual class a/s in Q/Z under multiplication by h
            assert ((a*h)*s)%s==0
            bad+=(a*h)%s!=0
            assert 2*s*q*h==s*q*(4-2)*h
            count+=1
    assert bad
    # Similar individual denominators need not admit one bound in an infinite product.
    assert all((2**m)%(2**(m+1))for m in range(48))
    return dict(tests=count,uncleared=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(milnor=polynomial(),determinant=determinant(),torsion=integral())
    target=Path(__file__).resolve().parent/'receipts/257_whole_tower.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('257 passed',out)
