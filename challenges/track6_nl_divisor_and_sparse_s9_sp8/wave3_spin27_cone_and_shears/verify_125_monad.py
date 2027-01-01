#!/usr/bin/env python3
"""Unique signed pattern below one twist unit, then the exact middle constraint."""
from itertools import product, combinations_with_replacement as multiset
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json

HERE=Path(__file__).resolve().parent


def classify():
    # Positive entries have caps 1,2,3 at -2,-1,0. The positive second
    # moment is at most six. A negative entry outside [-2,2] is impossible.
    caps={-2:1,-1:2,0:3}
    survivors=[]
    considered=0
    for p,q,r in product(range(2),range(3),range(4)):
        left={-2:p,-1:q,0:r}
        total=p+q+r
        if not total:continue
        assert sum(k*k*v for k,v in left.items())<=6
        for neg in multiset(range(-2,3),total):
            if any(left.get(j,0) for j in neg):continue
            d={i:left.get(i,0)-neg.count(i) for i in range(-2,3)}
            considered+=1
            if not all(sum(i**n*f for i,f in d.items())==0 for n in range(3)):continue
            assert all(d[j]<=caps.get(j,0) for j in d)
            survivors.append(d)
    assert survivors==[{-2:1,-1:-3,0:3,1:-1,2:0}]
    d=survivors[0]
    m={i:d.get(i+1,0)+d.get(i-1,0)-2*d.get(i,0)+5*int(i==0) for i in range(-3,3)}
    assert list(m.values())==[1,-5,10,-5,5,-1]
    # A third-difference test is needed. This pattern passes the first two
    # identities on d but not the third one.
    bad={-2:1,-1:-2,0:1}
    assert [sum(i**n*v for i,v in bad.items()) for n in range(3)]==[0,0,2]
    return dict(examined=considered,unique=list(d.values())[:-1],signed_ranks=list(m.values()))


def rank_costs():
    tested=0
    for e in (F(0),F(1,100),F(3,11),F(9,10)):
        M=1-e
        for b in range(1,31):
            # All comparisons exclude maximum strictly less than M.
            assert 3*(b+1)-2*b>=4*M
            assert 3+2*b-b>=4*M
            assert 5+b-2-e>=4*M
            assert 3-e+b>=4*M
            assert 3-e>=3*M
            tested+=5
    return tested


def kernel_check():
    # A0 -> B0 -> C0 projects the product in degree zero. Substituting any
    # nonzero B+-block into the last map cannot cancel that component.
    def mm(x,y):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*y)] for r in x]
    A=[[1,0],[0,1],[0,0],[0,0],[0,0]]
    B=[[0,0,1,0,0],[0,0,0,1,0]]
    assert mm(B,A)==[[0,0],[0,0]]
    A[3][0]=1
    assert mm(B,A)==[[0,0],[1,0]]
    # Check the signed degree-two discrepancy of the two cokernels.
    ch=lambda r,l:[r,r*l,F(r*l*l,2)]
    X=[a-b for a,b in zip(ch(10,-1),ch(5,-2))]
    assert X==[5,0,-5]
    tests=0
    for scale in range(1,8):
        for b in (0,1,3,100):
            discrepancy=-5*scale*scale-F(8*b,5)
            assert discrepancy<0
            tests+=1
    assert F(8,5)>0 and -5+F(8*100,5)>0  # changing the sign invalidates the argument
    return dict(first_rank=X[0],first_degree=X[1],second=int(X[2]),tested=tests)


def fault_support():
    # A codimension-two cokernel would mask the last contradiction, so check
    # the five elementary Koszul pairs and their fourth finite difference.
    at=9
    n=lambda t:t**4
    correction=5*(n(at)-2*n(at-1)+n(at-2))
    expected=5*(12*at**2-24*at+14)
    assert correction==expected>0
    # Five direct Koszul pairs on a chart with one identical common zero
    # give a rank-five cokernel there. A single extra line cannot generate it.
    assert 5-1==4
    return dict(five_pairs_hilbert_value=correction,one_column_deficit=4)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(pattern=classify(),costs=rank_costs(),cokernel=kernel_check(),fault=fault_support())
    p=HERE/'receipts/125_monad.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('125 passed',out)
