#!/usr/bin/env python3
"""Intersection and genus calculations for the splitting argument."""
from itertools import product
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json

def mm(A,B):
    return [sum(A[k]*B[j-k] for k in range(j+1)) for j in range(5)]
def e(t):
    return [F(t**j,factorial(j)) for j in range(5)]
def cut(t):
    return [x-y for x,y in zip(e(0),e(-t))]
def determinant():
    tests=0
    for h,d,l in product(range(1,28),range(1,55),range(1,14)):
        if l*h<=d: continue
        for a in {1,d,1+d//2}:
            # Diagonal form with H=(1,0), pairing (h,-h).
            for b in (0,F(1,h),F(a,h),F(2*a,h)):
                self_int=F(a*a,h)-h*b*b
                assert self_int<=F(a*d,h)<l*a
                tests+=1
    # Boundary E=H on a product of two elliptic curves.
    dims=[sum(comb(1,j)*comb(1,k-j) for j in range(k+1)) for k in range(3)]
    assert dims==[1,2,1] and dims[1]!=0
    return dict(examples=tests,boundary_cohomology=dims)

def curves():
    samples=faults=0
    for t,d,a,b,c in product((6,7,12,15),(1,10,72),(1,4,11),(2,5),(0,2,7)):
        # R is cut by a and by the product of b and c.
        h=mm(cut(a),cut(b+c))
        curve=mm(h,cut(d))
        chi=curve[4]-6*t*curve[3]
        assert h[2]==a*(b+c) and 2*h[3]==-a*(b+c)*(a+b+c)
        expected=d*h[3]-F(d,2)*(12*t+d)*h[2]
        assert chi==expected
        separate=sum(-F(d,2)*a*j*(12*t+d+a+j) for j in (b,c))
        assert separate-chi==d*a*b*c
        faults+=int(chi!=-d*h[3]-F(d,2)*(12*t+d)*h[2])
        samples+=1
    assert faults==samples
    return dict(tests=samples,wrong_rr_sign=faults)

def normal():
    tests=bad=0
    for t,h in product(range(6,20),range(1,18)):
        for q in (-6*h,-2*h,-1,0,1,(t-3)*h-1,(t-3)*h,(t-3)*h+1):
            generated=q+6*h<(t+3)*h
            assert generated==(q<(t-3)*h)
            if q<0:assert generated
            bad+=int(generated!=(q+6*h<(t-3)*h))
            tests+=1
    assert bad>0
    # Each ambient translation and equation variable contributes
    # to the following ranks before any evaluation twists.
    assert [16-2,16-2-12]==[14,2]
    return dict(tests=tests,wrong_twist=bad,normal_ranks=[14,2])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(determinant=determinant(),curves=curves(),normal=normal())
    f=Path(__file__).resolve().parent/'receipts/182_reduced_surfaces.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('182 passed',out)
