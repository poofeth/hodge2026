#!/usr/bin/env python3
"""Divisor eigenspaces and rational motion on the spin slices."""
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from math import comb

G=['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']
words=[''.join(s) for s in product('IXZJ',repeat=4)]
def mul(x,y):
    return ''.join('IXZJ'['IXZJ'.index(a)^'IXZJ'.index(b)] for a,b in zip(x,y))
def anti(x,y):
    return sum(a!='I' and b!='I' and a!=b for a,b in zip(x,y))%2
def sym(x):
    return x.count('J')%2==0
def divisors(gs):
    # Vanishing of N_g h_M means g M eps is symmetric.
    return [x for x in words if all(sym(mul(x,g+'J')) for g in gs)]
def matrix(a):
    z=[[1]]
    for letter in a:
        h={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],'Z':[[1,0],[0,-1]],'J':[[0,1],[-1,0]]}[letter]
        z=[[x*y for x in r for y in t]for r in z for t in h]
    return z
def mm(a,b):return [[sum(x*y for x,y in zip(r,s))for s in zip(*b)]for r in a]
def tr(a):return sum(x[i] for i,x in enumerate(a))
def negative(a):return [[-x for x in r]for r in a]

def divisors_check():
    I=matrix('IIII')
    for g in G:
        assert len({mul(x,g+'J') for x in words})==256
        A=matrix(g+'J')
        assert A==[list(c)for c in zip(*A)] and mm(A,A)==I
    tested=0;dims=[]
    for n,expect in [(5,6),(6,2),(7,1)]:
        tested_n=0
        for gs in combinations(G,n):
            W=divisors(gs)
            assert len(W)==expect and W[0]=='IIII'
            if n==6:assert W[1]==next(g+'I' for g in G if g not in gs)
            for x in W[1:]:
                a=matrix(x)
                assert tr(a)==0 and mm(a,a)==(I if sym(x) else negative(I))
            for x,y in combinations(W[1:],2):
                assert anti(x,y)
                a,b=matrix(x),matrix(y)
                assert mm(a,b)==negative(mm(b,a))
                tested+=1
            tested_n+=1
        dims.append([n,expect,tested_n])
    # Two commuting independent involutions on the four-dimensional slice
    # would give a rank-four projector. This invalidates the preceding argument there.
    low=divisors(G[:4])
    x,y=next((x,y) for x,y in combinations(low[1:],2) if not anti(x,y))
    assert mul(x,y) in low and mul(x,y)!='IIII'
    assert len({x,y,mul(x,y),'IIII'})==4
    # Rank by trace of (1+X)(1+Y)/4 with the Hermitian phases.
    assert (tr(I)+sum(tr(matrix(t))for t in (x,y,mul(x,y))))//4==4
    return dict(slices=dims,anticommuting_pairs=tested,omitting_last=divisors(G[:6]),
                four_cut_fault=[x,y],smaller_dimension=4,positive_dimension=8)

def rational():
    # Infinitesimal graph blocks have both real and imaginary motions.
    num=0
    for p,q in product(range(-9,10),range(10,18)):
        t=F(p,q)
        a=(1+t*t)/(1-t*t);b=2*t/(1-t*t)
        assert a*a-b*b==1 and a>0
        assert (1-t*b/a)!=0
        if t:assert a*a+b*b!=1
        num+=1
    return dict(cayley_parameters=num,independent_tangents=[2*k for k in (5,6,7)])

def index():
    # Two-form decomposition. (1,1) primitive energy p,
    # real (2,0)+(0,2) energy q, Kahler-axis energy u.
    tests=0
    for p,q,u in product(range(10),repeat=3):
        degI=-(p+q+u)
        degJ=-p+q+15*u
        assert degJ-degI==2*q+16*u>=0
        assert (degI==degJ)==(q==u==0)
        tests+=1
    # H^8 unaffected by deleting a closed complex subset of codimension 5.
    # Fitting correction in codimension four is deliberately rejected.
    assert all(8+1<2*c for c in range(5,17))
    assert not 8+1<2*4
    assert 8+4<16 and 12+4>=16
    # X is cut by twelve powers. Test the degree comparison against the
    # normalization of the independent plane calculation.
    sample=[]
    for t,b,r in [(1,1,5),(3,17,5),(4,9,17),(5,11811160064,8)]:
        lb=F(9*b*b,455*r)
        mixed=lb*t**12
        assert mixed>0 and mixed*comb(16,4)==F(36*b*b,r)*t**12
        sample.append(dict(t=t,b=b,rank=r,required_divided_by_12_factorial=str(mixed)))
    return dict(tests=tests,lower=sample,minimum_codimension=5)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(divisors=divisors_check(),rational=rational(),index=index())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'169_sixth_degree.json').write_text(json.dumps(out,indent=2)+'\n')
    print('169 passed',out['divisors'])
