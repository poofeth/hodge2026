#!/usr/bin/env python3
"""Recover the three leading terms from Hilbert polynomials in dimensions 4 and 16."""
from fractions import Fraction as Q
from math import comb,factorial
from pathlib import Path
from itertools import product
import json


def push(k,t,e,b):
    d=16-k
    r=d+1
    l=t**k*e**d*factorial(16)
    s=r*l
    kap=Q(k*t,e)
    deg=-s*(kap+d+1)/2
    td=Q((3*k*k+k)*t*t,24*e*e)
    char=-Q(8*b,5*e*e)
    gamma=l*(char+r*td)-Q(d+1,2)*deg-Q(s*(d+1)*(3*d+2),24)
    poly=[sum((-1)**i*comb(k,i)*(r*(e*j-i*t)**16-384*b*(e*j-i*t)**14)
              for i in range(k+1)) for j in range(d+1)]
    # Leading terms via forward differences. Binomial basis polynomials.
    coeff=[Q(0)]*(d+1)
    fall=[Q(1)]
    for i in range(d+1):
        for j,x in enumerate(fall):
            coeff[j]+=poly[0]*x
        poly=[v-u for u,v in zip(poly,poly[1:])]
        fall=[(v-i*u)/(i+1) for v,u in zip([Q(0)]+fall,fall+[Q(0)])]
    rank=factorial(d)*coeff[d]
    c=factorial(d-1)*coeff[d-1]-Q(d+1,2)*rank
    g=factorial(d-2)*coeff[d-2]-Q(d+1,2)*c-Q((d+1)*(3*d+2),24)*rank
    assert (rank,c,g)==(s,deg,gamma)
    assert g-s*Q(d+1,24)!=gamma
    # Minimum possible average line summand uses exactly half the shift.
    assert -2*deg==s*(kap+d+1) and -2*deg!=s*(kap+d-1)
    return dict(dim=d,rank=s,c1=str(c),second=str(g),bad_todd=True,missed_shift=True)


def spread():
    total=small=0
    for d,r,M,delta in product([2,3,4,16],[2,5,17], [1,7,19,10**8], [0,1,16,10**6]):
        spread=(r*M)**2
        for _ in range(d-1):spread=r*spread+Q(2*delta,r)
        assert spread==r**(d+1)*M*M+Q(2*delta,r)*sum(r**i for i in range(d-1))
        if d==4 and r==5:assert spread==3125*M*M+Q(62*delta,5)
        A=(1+M)**2
        assert A**2==(1+M)**4
        small+=A**2>(1+M)**3
        total+=1
    assert small==total
    return dict(cases=total,bad_exponent=small)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(push=[push(k,t,e,b) for k in (0,12) for t,e,b in [(3,3,1),(7,4,28),(16,3,1987)]],
             spread=spread())
    p=Path(__file__).resolve().parent/'receipts/292_quadratic_regularity.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('292 passed',out)
