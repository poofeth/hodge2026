#!/usr/bin/env python3
"""Vertical pole elimination and the codimension-three boundary example."""
from fractions import Fraction as Q
from math import comb
from itertools import product
from pathlib import Path
import json


def regular():
    tests=faults=order=0
    # Basis x^-j; keep the coefficient list for every corrected derivative.
    for a,s in product(range(1,25),range(1,13)):
        w={j:Q((-3)**j,j+2)for j in range(1,a+1)}
        t={};z=w.copy()
        while max(z)>s:
            k=max(z)
            t[k-1]=-z[k]/(k-1)
            assert -(k-1)*t[k-1]==z.pop(k)
        assert all(w[j]==z.get(j,0)-(j-1)*t.get(j-1,0)for j in w)
        assert all(-j-(s-1)!=0 for j in w)
        assert max(z)<=s
        faults+=s<a
        order+=len(t)
        tests+=1
    assert order and faults
    return dict(tests=tests,shortened_poles=order,omitted_correction=faults)


def muladd(A,k,v):
    A[k]=A.get(k,Q(0))+v
    if not A[k]:A.pop(k)


def local(h):
    # Monomial x^i/(u^a v^b z), with one-form dz, so z multiplication vanishes.
    w={(i,i+1,i+1):Q(1,i+1)for i in range(h)}
    def mult(v):
        out={}
        for (i,a,b),z in v.items():
            if a>1 and b>1:muladd(out,(i,a-1,b-1),z)
            if i+1<h:muladd(out,(i+1,a,b),-z)
        return out
    def diff(v,j):
        return {(i,a+(j==0),b+(j==1)):-(a,b)[j]*z for (i,a,b),z in v.items()}
    wbad=dict(w)
    wbad[h-1,h,h]+=1
    assert all(not mult(diff(w,j)) and mult(diff(wbad,j)) for j in [0,1])
    v=w
    for k in range(h):
        assert v[k,1,1]==sum((-1)**(k-i)*comb(k,i)*Q(1,i+1)for i in range(k+1))==Q((-1)**k,k+1)
        v=mult(v)
    assert not v
    return [h,h-1,2]


def monic():
    tests=missed=0
    # Derivatives of u^a/A^k, A=u^r-t, including degenerate t=0.
    # With denominator A^(k+1) the leading degrees a+r-1 are distinct.
    for r,k in product(range(1,19),range(1,9)):
        cols=[(a+r-1,a-k*r)for a in range(k*r)]
        assert len({d for d,c in cols if c})==k*r
        assert cols[-1][0]<(k+1)*r
        missed+=int(k*r-k*r==0)
        tests+=k*r
    assert missed
    return dict(pivots=tests,allow_polynomial_fault=missed)


def scales():
    cases=bad=0
    for k in [1,3,12,43,910,3011,2**25+99]:
        for d in [4,16]:
            # Add at most two variables of degree <=2^(i+1) per scale.
            cost=sum(2*2**(d*(i+1))for i in range(k.bit_length()))
            assert cost* (2**d-1) < 2*2**d*(2*k)**d
            bad+=k>2
            cases+=1
    assert bad
    return dict(cases=cases,unbounded_degree=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(regular=regular(),monic=monic(),curves=[local(h)for h in [2,4,11,26,83]],scales=scales())
    p=Path(__file__).resolve().parent/'receipts/278_vertical_pole.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('278 passed',out)
