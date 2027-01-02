#!/usr/bin/env python3
"""Depth, restriction and retained order in the open criterion."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import json


def depth():
    # Top Koszul residue for a regular coordinate sequence: first support degree c.
    # H^i vanishes on the kernel if i<c; surjection requires i+1<c too.
    out=[]
    for c in range(1,7):
        a=[comb(c,j)for j in range(c+1)]
        rank=[comb(c-1,j) if j<c else 0 for j in range(c+1)]
        assert all(a[j]==rank[j]+(rank[j-1]if j else 0) for j in range(c+1))
        top=c
        out.append([c,int(2<top),int(3<top)])
    assert out[2]==[3,1,0]and out[3]==[4,1,1]
    return out


def restriction():
    tests=bad=0
    for r,m,d in product(range(2,18),range(1,11),range(1,9)):
        D=Q(d,11)
        a=(r*m)**2
        for _ in range(2):a=r*a+4*D
        assert a==r**4*m*m+4*(r+1)*D
        bad+=a>r**3*m*m+4*D
        tests+=1
    assert bad
    return dict(tests=tests,omitted_restriction=bad)


def order():
    tests=loss=0
    # Use binary logarithms via exact powers. If t>=1, 1+c t<=2^(c t).
    for c,m,b in product((1,2,4),range(6),(1,3,7)):
        t=(1+m)**4
        L=c*t
        h=2**((b+c)*t+1)
        kept=(h+L)//(1+L)
        assert (L+1)<=2**L and kept>2**(b*t)
        low=2**(b*t)+1
        loss+=(low+L)//(L+1)<=2**(b*t)
        tests+=1
    assert tests==loss
    return dict(tests=tests,ignored_loss=loss)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(depth=depth(),restriction=restriction(),order=order())
    target=Path(__file__).resolve().parent/'receipts/263_open_rate.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('263 passed',out)
