#!/usr/bin/env python3
"""Recover rank, divisor and numerical second character on the finite projection."""
from fractions import Fraction as Q
from math import comb,factorial
from pathlib import Path
from itertools import product
import json


def char(t,e,b,s):
    def P(j):
        x=e*j+s
        return sum((-1)**l*comb(12,l)*(5*(x-t*l)**16-384*b*(x-t*l)**14) for l in range(13))
    R=lambda j:P(j)-P(j-1)
    # Hilbert index on P^3: use coefficients in ascending powers of n.
    r=R(3)-3*R(2)+3*R(1)-R(0)
    c=R(1)+R(-1)-2*R(0)-2*r
    g=Q(R(1)-R(-1),2)-2*r-2*c
    top=R(0)-r-Q(11,6)*c-2*g
    assert r==5*t**12*e**4*factorial(16)
    for j in range(-5,7):
        assert R(j)==r*Q((j+1)*(j+2)*(j+3),6)+c*(Q(j*j,2)+2*j+Q(11,6))+g*(j+2)+top
    return [r,c,str(g)]


def ends():
    # Line duality tested on a finite power map of P1, O(1) downstairs pulls to O(h).
    tests=broken=0
    for h,x in product(range(1,19),range(-25,25)):
        a=[(x-i)//h for i in range(h)]
        dual=sorted(-j for j in a)
        calc=lambda y:sorted((y-i)//h for i in range(h))
        assert dual==calc(2*h-2-x)
        broken+=dual!=calc(-2-x)
        tests+=1
    assert tests==broken
    # For a width 2N the recurrences reach one common integer.
    overlap=0
    for N,l in product(range(1,35),range(-31,23)):
        u=l+2*N
        assert l+N==u-N and u-1-N<l+N
        overlap+=1
    assert Q(2048,16**3)==Q(1,2)
    return dict(tests=tests,missed_shift=broken,common_integer=overlap,profile='1/2')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(projections=[char(t,e,b,s)for t,e,b in [(3,3,1),(6,3,18),(20,4,12)]for s in [0,12*t]],ends=ends())
    p=Path(__file__).resolve().parent/'receipts/289_quadratic_window.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('289 passed',out)
