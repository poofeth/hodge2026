#!/usr/bin/env python3
"""Canonical shift, averaging across zero and the first cohomology tail."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json


def shift():
    pos=lambda x:max(x,0)
    tests=broken=0
    for mu,u in product(range(-137,138),range(-41,42)):
        # x is twice an argument, v twice a deviation
        v=2*u+1
        z=pos(mu+v)**2+pos(mu-v)**2-2*pos(mu)**2
        assert 0<=z<=2*v*v
        broken+=pos(mu+v)**2-pos(mu)**2>v*v
        tests+=1
    assert broken
    for a in [*range(-60,60),10**12,10**64]:
        h=pos(a+1)*pos(a+2)//2
        assert abs(8*h-pos(2*a+3)**2)<=1
        if a>1:assert abs(8*h-pos(2*a+2)**2)>a
    return dict(tests=tests,nonzero_mean=broken)


def constants():
    tests=bad=0
    for e,k,m,D in product([1,3,7],[0,36,100],[-41,0,44,10**19],[0,1,121,10**8]):
        c=(Q(k,e)+5)/2
        assert c==(Q(k+e,e)+4)/2==(Q(k+2*e,e)+3)/2
        assert Q(m,e)-c+Q(3,2)==Q(2*m-k-2*e,2*e)
        steps=(16*(D+1)+e-1)//e
        assert steps*(D+1)<=16*(D+1)**2
        bad+=(steps-1)*e<16*(D+1)
        tests+=1
    assert tests==bad
    return dict(tests=tests,premature_cutoff=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(shift=shift(),constants=constants())
    path=Path(__file__).resolve().parent/'receipts/300_surface_profile.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('300 passed',out)
