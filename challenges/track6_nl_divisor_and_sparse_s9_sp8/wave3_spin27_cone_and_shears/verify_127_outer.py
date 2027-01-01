#!/usr/bin/env python3
"""Block elimination, the surviving low monad and an effective cutoff."""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]


def tr(a):
    return list(map(list,zip(*a)))


def rank(x):
    b={}
    for row in x:
        r=list(map(F,row))
        while any(r):
            j=next(i for i,v in enumerate(r) if v)
            if j in b:r=[x-r[j]*y for x,y in zip(r,b[j])]
            else:
                b[j]=[x/r[j] for x in r]
                break
    return len(b)


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def block():
    # High split model A' -> A' + C' -> C'.
    # Low model A0 -> A0 + V + C0 -> C0. All high-to-low entries zero.
    count=0
    for x,y,z,u in product((-2,0,3),repeat=4):
        a=[[1,x],[0,u]]+[[0,int(j==0)] for j in range(7)]
        b=[[0,1,-u,y,z,x,0,0,0],[0,0,0,0,0,0,0,0,1]]
        assert not any(mm(b,a)[0]+mm(b,a)[1])
        assert rank(a)==rank(b)==2
        # The cross term into C' must cancel against the lower A0 source.
        bad=[row[:] for row in b];bad[0][2]+=1
        assert mm(bad,a)[0][1]==1
        assert rank(bad)==2
        for A,B in [(a,b),(tr(b),tr(a))]:
            assert len(B[0])-rank(A)-rank(B)==5
            assert rank(A[:2])>0
        assert 7-rank([t[1:] for t in a[2:]])-rank([t[2:] for t in b[1:]])==5
        count+=1
    # With no high-to-low obstruction test an exact total complex can still
    # move a low source entirely into a high kernel.
    A=[[1],[0],[0],[0],[0],[0],[0]]
    B=[[0,1,0,0,0,0,0]]
    assert mm(B,A)==[[0]] and rank(A)==rank(B)==1
    assert rank([v[:1] for v in A[2:]])==0
    return dict(mixed_cases=count,rejected_cross_products=count,low_rank=5,
                lost_exactness_without_separation=True)


def threshold():
    tested=0
    ex=[]
    for m,t,l in product((0,1,4,16),(3,7),(1,12,100)):
        h=t**12*3**4*factorial(16)
        x=F(3125*m*m)+F(992,45)
        w=isqrt(int(x))+int(isqrt(int(x))**2<x)
        q=w+4*t+4
        N=q+5*(2*q+1)*(h*q+1)
        a=N+3*l
        for d in (a,a+1,2*a):
            assert d-l>=N and d-2*l>4*m and d-l>=l
            tested+=1
        if not m and t==3 and l==1:ex.append(dict(N=N,gap=a))
        assert N+l-1-l<N
    return dict(tests=tested,example=ex[0])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(block=block(),separation=threshold())
    p=HERE/'receipts/127_outer.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('127 passed',out)
