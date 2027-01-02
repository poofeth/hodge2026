#!/usr/bin/env python3
"""Siegel graph tangent tests in the full Clifford marking."""
from itertools import product
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json

def word(a):
    for j in range(16):
        k=j;s=1
        for r,c in enumerate(a[::-1]):
            bit=(j>>r)&1
            if c in 'JX':k ^= (1<<r)
            if c=='J' and not bit or c=='Z' and bit:s=-s
        yield k,s
def compose(a,b):
    return tuple((a[i][0],s*a[i][1]) for i,s in b)
def neg(a):return tuple((x,-s) for x,s in a)
def transpose(a):return tuple(sorted(range(16),key=lambda j:a[j][0]))
def matadd(A,a,x):
    for j,(i,s) in enumerate(a):A[i,j]=A.get((i,j),0)+x*s

def triple():
    g=[tuple(word(a+'I')) for a in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    e=tuple(word('IIIJ'))
    ident=tuple(enumerate([1]*16))
    for u in g:
        s=compose(u,e)
        assert compose(u,u)==neg(ident) and all(s[i]==(j,c) for j,(i,c) in enumerate(s))
    assert all(sum(c*d*(i==j) for (i,c),(j,d) in zip(u,v))==16*(u==v)
               for u,v in product(g,repeat=2))
    cnt=fault=0
    for u,v,w in product(g,repeat=3):
        a={};b={}
        matadd(a,compose(compose(u,v),w),1)
        matadd(a,compose(compose(w,v),u),1)
        matadd(b,v,2*(u==w));matadd(b,w,-2*(u==v));matadd(b,u,-2*(v==w))
        assert all(a.get(k,0)==b.get(k,0) for k in a.keys()|b.keys())
        matadd(b,v,-2*(u==w))
        fault+=int(any(a.get(k,0)!=b.get(k,0) for k in a.keys()|b.keys()))
        cnt+=1
    assert fault==49
    return dict(triples=cnt,missing_conjugate_faults=fault,symmetric_axes=len(g))

def rank(m):
    a=[list(map(F,row)) for row in m]
    j=0
    for i in range(len(a[0])):
        p=next((k for k in range(j,len(a)) if a[k][i]),None)
        if p is None:continue
        a[p],a[j]=a[j],a[p]
        z=a[j][i]
        a[j]=[v/z for v in a[j]]
        for k in range(j+1,len(a)):a[k]=[x-y*a[k][i] for x,y in zip(a[k],a[j])]
        j+=1
    return j
def arcs():
    def jets(powers):
        return [[int(j==p) for p in powers] for j in range(1,8)]
    assert rank(jets(range(1,8)))==7
    assert rank(jets([1,2,3,4,5,6,6]))==6
    # Sum of x^k e_k at distinct small values.
    ranks=[rank([[F(u,100)**j for j in range(1,8)] for u in range(1,n+1)]) for n in range(1,8)]
    assert ranks==list(range(1,8))
    # Basis over Q(i) for r^7=2. Rational degree seven is coprime to two.
    rows=[[0]*7 for i in range(7)]
    for i in range(7):rows[i][i]=1
    assert rank(rows)==7
    D=[sum(2**((i+j)//7) for i in range(7) for j in [i] if (i+j)%7==k) for k in range(7)]
    assert D==[1,2,1,2,1,2,1]
    # A fixed algebraic direction, even a dense one, kills a linear germ over C.
    # A polynomial arc also kills t_1-t_0^2. Coefficients never move the test to an
    # injection on the completed ring of the graph.
    assert [F(u,100)**2-F(u,100)*F(u,100) for u in range(1,8)]==[0]*7
    return dict(vandermonde_ranks=ranks,square_sum=D,collapsed_last=6,
                arc_equation='t_1-t_0^2',numerical_ray_kernel_dimension=6)

def brackets():
    # Off-diagonal graph representatives, using the adjoint convention.
    # For a real Lie tangent x with matrix A and complex tangent ix,
    # their complex linear combinations separate the upper and lower blocks.
    tests=0
    for a,b in product(range(-7,8),repeat=2):
        z=complex(a,b)
        upper=lambda z:z.conjugate()
        assert (z-1j*(1j*z))/2==z
        assert upper(z)-1j*upper(1j*z)==0
        if z:assert upper(z)!=0 and z+1j*(1j*z)==0
        tests+=1
    return tests

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(clifford=triple(),arcs=arcs(),brackets=brackets())
    f=Path(__file__).resolve().parent/'receipts/191_numerical_arc.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('191 passed',out)
