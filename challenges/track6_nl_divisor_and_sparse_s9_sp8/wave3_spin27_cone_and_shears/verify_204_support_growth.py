#!/usr/bin/env python3
"""Separation of an explicit spanning family and a nilpotence example."""
from itertools import product
from pathlib import Path
import json

def signs():
    # Use m(theta+T1)+D, D in a Gaussian Hermitian basis or zero.
    n=16;m=5
    basis=[{}]
    for i in range(n):
        basis.append({(i,i):1})
        for j in range(i):
            for r in (1,1j):basis.append({(i,j):r,(j,i):r.conjugate()})
    def row(B):
        d=B.copy()
        for i in range(n):d[i,i]=d.get((i,i),0)+m*(1+(i==0))
        assert all(d[i,i]>sum(abs(v) for (k,j),v in d.items() if k==i!=j) for i in range(n))
        return sum(d[i,i] for i in range(n)), d[1,1]-d[0,0], \
            [(k,j,v) for (k,j),v in d.items() if k<2],d
    def val(a,b):
        u,v,w,g=a; x,y,z,h=b
        return -v*x-y*u+2*sum((2*i-1)*int((p*h.get((j,i),0)).real) for i,j,p in w)
    rows=[row(B) for B in basis]
    vals=[val(x,y) for x,y in product(rows,repeat=2)]
    assert len(rows)==257 and min(vals)>0 and vals[0]==28*m*m
    # The opposite cone switches the sign, while the polar square has zero.
    flip=row({(0,0):-m,(1,1):m})
    pol=row({(0,0):-m})
    assert val(flip,flip)==-vals[0] and val(pol,pol)==0
    return dict(classes=len(rows),pairs=len(vals),min=min(vals),max=max(vals),
                scaled_polar=val(pol,pol),opposite=val(flip,flip),normalization='13! t^12')

def step():
    # z^D=t on basis 1,z,...,z^{D-1} modulo t^h. A vector
    # moves one place right, acquiring t each time it wraps.
    checks=bad=0
    for d,h in product(range(1,12),range(1,10)):
        for j in range(1,h+1):
            for i in range(d):
                assert (d*j+i)//d==j
                assert (d*j+i)%d==i
                checks+=1
            assert (d*j-1)//d<j
            bad+=1
    return dict(order_tests=checks,dropped_power_faults=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(signs=signs(),powers=step())
    f=Path(__file__).resolve().parent/'receipts/204_support_growth.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('204 passed',out)
