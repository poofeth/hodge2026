#!/usr/bin/env python3
"""Affine slopes on the blowup, the energy estimate and the restriction scale."""
from itertools import product
from pathlib import Path
import json


def vertices():
    tests=lows=0
    for b,U,R in product(range(1,8),[1,4,12],[2,8,22]):
        for z in range(-2*b*U-b*R-3,b*R+1):
            a=b*R-z
            if 2*z+a >= -2*b*U:
                assert z>=-2*b*U-b*R
                tests+=1
            else:
                lows+=1
                assert 2*z+a<-2*b*U
    return dict(checked=tests,under_vertices=lows)


def differential():
    tests=fault=missing=0
    # t=q/24; L=24*lambda. The quadratic step is pointwise.
    for u,v in product(range(-30,31),repeat=2):
        for q in range(13):
            L=24*u+q*v
            assert 24**2*(2*u*u-v*v)<=4*L*L
            tests+=1
        q=18;L=24*u+q*v
        fault+=24**2*(2*u*u-v*v)>4*L*L
        missing+=2*u+v!=0 and 2*u+v!=u+v
    assert fault and missing
    return dict(tests=tests,over_range=fault,lost_scaling=missing)


def constants():
    rows=[]
    for r in [2,3,5,17,10**6,10**58]:
        # exp(1)<3
        cap=16*9*r*(r+1)+6*(r+2)
        assert cap<(24*(r+1)-2)**2
        rows.append([r,cap,24*(r+1)])
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(vertices=vertices(),derivative=differential(),bounds=constants())
    p=Path(__file__).resolve().parent/'receipts/290_conic_slope.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('290 passed',out)
