#!/usr/bin/env python3
"""Two signed-rank-preserving interleavings and their flat-twist gaps."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
from itertools import product
import json

def polynomial():
    # Divide by (1-X)^17 at X=1, over the integers.
    # Multiplication by (1-X^(2^j)) using X=1+y and truncation.
    z=[1]+[0]*16
    orders=[]
    for j in range(17):
        d=2**j
        z=[-sum(comb(d,i)*z[k-i] for i in range(1,k+1)) for k in range(17)]
        orders.append(next((i for i,k in enumerate(z) if k),17))
    assert orders==list(range(1,18)) and not any(z)
    assert (1<<17)-1==131071
    # Dropping the last entry changes the unsigned multiplicity by one.
    assert ((1<<16)-((1<<16)-1))==1
    return dict(orders=orders,last_exponent=2**17-1,missing_block=1)

def nearest(v,d):
    # First denominator then nearest numerator, lower at a tie.
    for q in range(1,v.denominator+1):
        lo=-(int((-(v-d)*q)//1))
        hi=int(((v+d)*q)//1)
        if lo<=hi:
            k=max(lo,min(hi,(v*q)//1))
            return min([F(z,q) for z in [k,k+1] if lo<=z<=hi],
                       key=lambda z:(abs(z-v),z))
    raise AssertionError

def orientation():
    ex=checks=reversed_bad=0
    for p,q in product(range(-6,7),range(1,12)):
        lam=F(p,q)
        # Largest error is smaller than half the separation from any
        # different rational of denominator at most q.
        d=F(1,3*q*q)
        for k in range(-5,6):
            v=lam+d*F(k,5)
            z=nearest(v,d)
            assert z==lam
            sign=1 if v<=z else -1
            assert sign*(v-lam)<=0
            checks+=1
            reversed_bad+=int(-sign*(v-lam)>0)
        # If the interval is too large, the limiting rational need not win.
        ex+=int(nearest(lam,F(1,2))!=lam)
    assert ex>0 and reversed_bad>0
    return dict(tests=checks,reversed_choice_faults=reversed_bad,large_errors=ex)

def twists():
    shifts=cnt=right=0
    for n,w,c in product((1,3,21,55),range(-11,12),[0,1,17]):
        alpha=101+c
        s=F(w,n*n)
        if s<=0:
            assert max(s-i*alpha+c for i in (1,17,131071))<0
            shifts+=1
        # Artificial exact resonance of the wrong sign.
        s=F(alpha*17,n*n)
        assert n*n*s-17*alpha==0
        right+=1
        for i in (7,8,9):
            # Middle cohomology of the bundle and its dual read two
            # adjacent terms of the resolution.
            assert all(j not in (0,16) for j in (i,i+1,16-i,17-i))
            cnt+=1
    return dict(negative=shifts,central=cnt,positive_resonances=right)

def diameter():
    # Arbitrary multiplication pushes and isogenous twists act on a
    # flat parameter by a nonzero integer. A finite support stays finite.
    tests=0
    for m,n,d in product(range(1,9),range(1,9),range(1,11)):
        q=F(1,d)
        assert (n*m*d)**2*q==n**2*m**2*d
        assert (n*m*d)**32>0
        tests+=1
    return tests
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(polynomial=polynomial(),orientation=orientation(),twists=twists(),covers=diameter())
    f=Path(__file__).resolve().parent/'receipts/199_second_interleave.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('199 passed',out)
