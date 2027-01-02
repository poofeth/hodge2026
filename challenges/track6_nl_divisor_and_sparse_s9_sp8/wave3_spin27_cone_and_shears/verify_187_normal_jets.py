#!/usr/bin/env python3
"""Exact normal and point jet comparison, weights and divided powers."""
from fractions import Fraction as F
from math import comb,prod
from itertools import product
from random import Random
from pathlib import Path
import json

def weights():
    def row(j):
        a=3-j
        return [a-2,a-1,a-1,a-1,a,a]
    roots=[2**a for j in [1,0] for a in row(j)]
    high=[2**a for a in range(4,33)]
    c=prod(16-x for x in roots)
    assert c==9176764907520 and len(set(roots))==4
    assert row(-1)[:4]==[2,3,3,3] and row(-1)[4:]==[4,4]
    # Interpolate V=U*W with U*W=1 on the 29 distinct high roots.
    # Newton forms for W also give first derivatives at low repeated roots.
    coeff=[]
    def U(t):return F(prod(t-x for x in roots),c)
    def W(t):
        v=F(0)
        for i in range(len(coeff)-1,-1,-1):v=v*(t-high[i])+coeff[i]
        return v
    for i,x in enumerate(high):
        coeff.append((1/U(x)-W(x))/prod(x-y for y in high[:i]))
    assert all(U(x)*W(x)==1 for x in high)
    last=coeff.pop()
    assert U(high[-1])*W(high[-1])!=1
    coeff.append(last)
    assert all(U(x)==0 for x in roots)
    assert 16*comb(16,3)+comb(16,4)==10780
    return dict(ambiguity=[row(1),row(0)],obstruction=row(-1),Uden=c,
                newton_degree=len(coeff)-1,missing_root_fault=high[-1],relative_rank=10780)

def polynomial():
    # Matrix of a -> 2a in the binomial basis.
    n=33
    D=[[comb(i,j-i)*2**(2*i-j) if i<=j<=2*i else 0
        for j in range(n)] for i in range(n)]
    # ((1+x)^2-1)^i gives the same coefficients by powers of x.
    tests=0
    for a,j in product([0,1,2,13,100,257,10**20+7],range(n)):
        assert sum(comb(a,i)*D[i][j] for i in range(n))==comb(2*a,j)
        tests+=1
    A=[[int(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        A=[[sum(A[j][k]*D[k][l] for k in range(j,l+1))-2**i*A[j][l] for l in range(n)]
           for j in range(n)]
        if i==31:assert A[-1][-1]!=0
    assert not any(x for row in A for x in row)
    return dict(roots=n,tests=tests,deleted_largest_fault=True)

def normal():
    rng=Random(187);tests=lost=0;maximum=0
    for _ in range(380):
        p=rng.randrange(0,8)
        tang=[rng.randrange(26 if _%5 else 2) for i in range(6)]
        n=p+sum(tang)+1
        assert p<n and p+sum(tang)<n
        assert not p+sum(tang)<n-1
        if p<8 and n>8:lost+=1
        maximum=max(maximum,n)
        tests+=1
    assert 0<lost<tests
    return dict(samples=tests,missed_by_eight=lost,max_first_visible_order=maximum)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(weights=weights(),polynomial=polynomial(),normal=normal())
    f=Path(__file__).resolve().parent/'receipts/187_normal_jets.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('187 passed',out)
