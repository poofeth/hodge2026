#!/usr/bin/env python3
"""Indices and layers for the pencil over a fixed test surface."""
from math import comb
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import json

def sym(n,j):return comb(j+n-1,n-1)
def layers(d):
    p=d-2
    indices=[i+1 for i in range(1,p+1)]
    assert max(indices)==d-1
    assert max(i+1 for i in range(1,p+2))==d
    assert d-(p-1)==3 and d-p==2
    for j in range(18):
        assert sum(sym(7,j-i)*sym(p,i) for i in range(j+1))==sym(7+p,j)
        assert sum(sym(p,k) for k in range(j+1))==comb(j+p,p)
        # H^0(P^{p-1},O(j)), with the wrong relative sign as a fault.
        if j>0:assert sym(p,j)>0==max(0,-j)
    return dict(d=d,p=p,vanish=indices,curve_fault=p+2,
                exceptional=[sym(p,j) for j in range(5)],
                full_order_6=sum(sym(7+p,j) for j in range(6)))

def cofinal():
    checks=bad=0
    for h,a in product(range(1,18),repeat=2):
        for u,v in product(range(h+1),range(a+1)):
            if u+v>=h+a-1:assert u>=h or v>=a
            if u>=h or v>=a:assert u+v>=min(h,a)
            if u+v==h+a-2 and u<h and v<a:bad+=1
            checks+=1
    assert bad==17**2
    return dict(tests=checks,one_short=bad)

def primitive():
    s=F(-8,5); n=F(176,65)
    # P0=5Z+8 theta^2 restricts to degree zero on S.
    assert 5*s+8==0
    val=25*n+80*s+64
    assert val==F(48,13)>0
    return dict(degree=0,squared_norm=str(val))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(layers=[layers(d) for d in (4,16)],cofinal=cofinal(),lost=primitive())
    f=Path(__file__).resolve().parent/'receipts/205_surface_tube.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('205 passed',out)
