#!/usr/bin/env python3
"""Integral eigenspaces, restriction ranges and the determinant alternatives."""
from itertools import product
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for t in s:
        c={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[p*q for p in r for q in u] for r in a for u in c]
    return a
def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def tr(a):return sum(r[i] for i,r in enumerate(a))
def adj(a):return [[z.conjugate() for z in r] for r in zip(*a)]
def scale(a,m):return [[m*x for x in r]for r in a]
def plus(a,b):return [[x+y for x,y in zip(r,s)]for r,s in zip(a,b)]

def halves():
    I=word('IIII')
    words=['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']
    ms=[scale(word(s+'I'),1j)for s in words]
    tests=0
    for j,A in enumerate(ms):
        assert A==adj(A) and mm(A,A)==I and tr(A)==0
        assert set(x for r in A for x in r)=={0,1j,-1j}
        for k,B in enumerate(ms):
            if j!=k:assert mm(A,B)==scale(mm(B,A),-1)
        for sign in (-1,1):
            p=plus(I,scale(A,sign))
            assert mm(p,p)==scale(p,2) and tr(p)==2*8
            assert mm(A,p)==scale(p,sign)
            for m,n in [(1,0),(1,-2),(2,10),(3,3),(17,-103)]:
                h=plus(scale(I,m),scale(A,n))
                assert mm(h,p)==scale(p,m+sign*n)
                assert tr(h)==16*m
                if n:assert mm(h,p)!=scale(p,m-sign*n)
                tests+=1
    return dict(halves=2*len(ms),rank=8,divisor_checks=tests)

def restriction():
    shifts=[16-l+j-i for l,i,j in product(range(1,13),range(-1,2),range(-1,2))]
    assert min(shifts)==2 and min(shifts)-1>=1
    assert min(16-l+j-i for l,i,j in product(range(1,13),range(-1,3),range(-1,3)))<2
    assert min(16-l for l in range(1,13))==4
    assert 15-12-2<2
    assert all(5-k>=3 for k in (1,2)) and 3-2<2
    assert all(11+d<16 for d in range(1,5)) and 11+5>=16
    # A quadratic error between the outside terms goes unnoticed by rank checks.
    a=[[1],[0],[0],[0],[0],[0],[0]]
    b=[[0,1,0,0,0,0,0]]
    assert mm(b,a)==[[0]] and len(a)-len(a[0])-len(b)==5
    b[0][0]=1
    assert mm(b,a)!=[[0]] and len(a)-len(a[0])-len(b)==5
    return dict(tests=len(shifts),hom_cone_min=4,end_cone_min=min(shifts),
                support_min=5-2,curve_or_slice_max=4)

def determinants():
    ranks=[]
    for a in range(1,5):
        k=min(a,5-a)
        assert k in (1,2)
        ranks.append([a,k,int(k!=a)])
    assert min(3,6-3)>2
    fixed_fault=0;counts=[]
    for d in (0,1,2,3,10,35):
        cnt=0
        for m,n in product(range(1,d+3),range(-2*d-2,2*d+3)):
            high=max(m+n,m-n)
            assert high==m+abs(n)>=1
            if high<=d:cnt+=1
            if m+n<=0:fixed_fault+=1
        assert cnt==d*d
        counts.append([d,cnt])
    assert fixed_fault>0
    return dict(rank_wedge_dual=ranks,pair_counts=counts,wrong_half_missed=fixed_fault)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(halves=halves(),restriction=restriction(),determinants=determinants())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'170_halves.json').write_text(json.dumps(out,indent=2)+'\n')
    print('170 passed',out)
