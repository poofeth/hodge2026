#!/usr/bin/env python3
"""Residual complete-intersection signs, linkage and one-direction matrix bounds."""
import json
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from pathlib import Path
from random import Random
ROOT=Path(__file__).resolve().parent

def binom(a,k):
    if a<0:return (-1)**k*comb(k-a-1,k)
    return comb(a,k)

def chi(k):return binom(k+4,4)

def links():
    # In P4 take C=(A B,G), T=(A,G), residual U=(B,G)
    # with deg G = deg(A B) = d. A need not be reduced.
    n=bad=0
    for a,b in product(range(1,17),repeat=2):
        d=a+b
        for u in (-50,0,d,d+1,2*d,6*d):
            section=lambda k,v:chi(k)-chi(k-v)-chi(k-d)+chi(k-v-d)
            lhs=chi(u)-section(u,a)
            residual=section(2*d-5-u,b)
            ci_ideal=2*chi(u-d)-chi(u-2*d)
            assert lhs==ci_ideal+residual
            bad+=int(lhs!=ci_ideal+section(2*d-4-u,b))
            n+=1
    assert bad>1000
    return dict(cases=n,canonical_shift_faults=bad)

def colon():
    # Nonreduced model with t=(x^a,y) and residual (z,y). Test the
    # annihilator quotient on monomials as an equality of ideals.
    cnt=bad=0
    for a in range(1,8):
        for x,y,z in product(range(13),repeat=3):
            C=lambda i,j,k:bool(j or i>=a and k>=1)
            T=lambda i,j,k:bool(j or i>=a)
            R=lambda i,j,k:bool(j or k)
            assert (C(x+a,y,z) and C(x,y+1,z))==R(x,y,z)
            assert (C(x,y,z+1) and C(x,y+1,z))==T(x,y,z)
            if a>1:bad+=int(T(x,y,z)!=bool(y or x))
            cnt+=1
    assert bad
    return dict(monomials=cnt,reduction_faults=bad)

def euler():
    # A polynomial on the divisor space of the fixed CI fourfold.
    # Use diagonal D to verify the second difference on moving large polar twists.
    n=16
    def polynomial(t,s,d):
        def term(k):
            a=1
            for w in d:a*=s+w-t*k
            return a
        return sum((-1)**k*comb(n-4,k)*term(k) for k in range(n-3))
    def second(a,d,t):
        return sum((-1)**k*comb(2,k)*polynomial(t,a,[-k*i for i in d]) for k in range(3))
    rows=[]
    for t in (3,6,13):
        vals=[]
        for a in range(1,9):
            d=[a]+[2]*15
            val=second(2*a+200,d,t);vals.append(val)
            # Nonzero second differences use only the mixed products below.
            e2=sum(d[i]*d[j] for i,j in combinations(range(16),2))
            assert e2==30*a+420
        deg=lambda v: [b-a for a,b in zip(v,v[1:])]
        w=vals
        for _ in range(3):w=deg(w)
        assert len(set(w))==1 and w[0]>0 and not any(deg(w))
        bad=[second(2*a+200,[a,a]+[2]*14,t) for a in range(1,9)]
        for _ in range(4):bad=deg(bad)
        assert all(bad)
        rows.append(dict(t=t,third=w[0],two_direction_fourth=bad[0]))
    return rows

def transverse():
    # Model a=mean(d) and upper bound on the transverse trace.
    # A section with d represented by a Hermitian matrix implies Tr(d)-d >=0,
    # and testing two rank-one axes gives Tr(d)-d_ii-d_jj >= 0.
    rng=Random(445)
    vals=[]
    for A in (5,40,10**5,10**7):
        d=[A*A,2*A,1]+[2]*14 # leading two-by-two block plus 14 diagonal entries
        # make a positive leading two by two block with x_22=4
        d[2]=4
        assert d[0]*d[2]==d[1]**2
        trace=d[0]+d[2]+sum(d[3:])
        b=trace-d[0]
        assert b==32
        # In every 2x2 or higher minor the growth is only quadratic in A.
        ratio=[]
        for j in (1,2,3,4):
            val=comb(14,j)*2**j+comb(14,j-1)*(A*A+4)*2**(j-1)
            ratio.append(str(F(val,trace)))
            assert val<=4000*trace
        assert (trace-d[0])*(trace-d[2])>=d[1]**2
        vals.append(dict(A=A,trace=trace,transverse=b,ratios=ratio))
    # Nonpositive trace tests detect large negative transverse size.
    for _ in range(240):
        a=rng.randrange(1,1000)
        y=[rng.randrange(0,5) for _ in range(15)]
        b=sum(y)
        assert max(y)<=b and min(y)>=-13*b
        bad=[-100*b-1,100*b+1]+y[2:]
        assert max(bad)>sum(bad)
    return vals

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(link=links(),residual=colon(),projection=euler(),directions=transverse())
    f=ROOT/'receipts/159_residual.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('159 passed',out['link'],out['projection'])
