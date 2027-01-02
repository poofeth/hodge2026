#!/usr/bin/env python3
"""The two surface choices, conductor signs and projective-bundle twist."""
from math import comb,isqrt
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import json


def bound(d,r,U,k):
    M=10*r*r*U if d<=U**2 else (2*r+4)*(U+Q(U*U,k))
    n=1 if d<=U**2 else (d*k+k*k+U*U-1)//(k*k+U*U)
    val=lambda l:l*k*(U*U+r*M*M)+Q((2*r+1)*d*d+2*k*k*d+4*k,2*k*l)
    C=10000*(r+1)**7
    assert n>=1 and val(n)<=C*U*U*d
    return int(val(1)>C*U*U*d)


def counts():
    low=high=missed=0
    for r,U in product([1,2,5,31,511],[1,3,43,99,10**5]):
        for d in [1,U,U**2]:
            k=8*r*r*d+3
            assert k<= (8*r*r+3)*d
            bound(d,r,U,k);low+=1
        for d in [U*U+1,12*U*U,10**23,10**48]:
            j=isqrt(9*d-1)+1
            assert comb(j+3,3)>d*j+1 and j*j<=16*d
            for k in [1,2,isqrt(d),j]:
                missed+=bound(d,r,U,k)
                high+=1
    assert missed
    return dict(small=low,large=high,unscaled_large=missed)


def exceptional():
    good=bad=0
    for m,n,r in product(range(-12,13),range(-12,13),range(2,8)):
        if -r*m+n>=0 and m-r*n>=0:
            assert max(m,n)<=0
            good+=1
        if -r*m+n<=0 and m-r*n<=0:bad+=max(m,n)>0
    assert bad
    return dict(tested=good,sign_reversal=bad)


def shifts():
    n=wrong=0
    for r,m,x in product(range(2,19),[1,11,124],range(-20,20)):
        # pi_* O(1)=G(m), and det G(m) has degree x+r*m.
        j=m+(x+r*m)-4
        assert j==(r+1)*m+x-4 and -r+(r+1)==1
        wrong+=j!=r*m+x-4;n+=1
    return [n,wrong]


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(counts=counts(),exceptional=exceptional(),shifts=shifts())
    p=Path(__file__).resolve().parent/'receipts/288_three_space_nef.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('288 passed',out)
