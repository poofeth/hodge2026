#!/usr/bin/env python3
"""Cofactors, endpoint ranks and the slope maps over truncated polynomial rings."""
from itertools import permutations,product
from pathlib import Path
from random import Random
from math import prod
import json


def test_ring(h):
    # Characteristic zero. No floating point or evaluation of formal coefficients.
    rng=Random(401+h)
    zero=(0,)*h
    def const(x):return (x,)+(0,)*(h-1)
    def neg(a):return tuple(-x for x in a)
    def add(*args):return tuple(map(sum,zip(*args)))
    def mul(a,b):return tuple(sum(a[j]*b[i-j]for j in range(i+1))for i in range(h))
    def dot(r,v):return add(*(mul(x,y)for x,y in zip(r,v)))
    def lin(a,b,r,s):return [add(mul(a,x),mul(b,y))for x,y in zip(r,s)]
    def f(x=None):return (rng.randint(-3,3) if x is None else x,)+tuple(rng.randint(-3,3)for _ in range(h-1))
    def det(A):
        out=[]
        for p in permutations(range(4)):
            v=const((-1)**sum(x>y for i,x in enumerate(p)for y in p[i+1:]))
            for i,j in enumerate(p):v=mul(v,A[i][j])
            out.append(v)
        return add(*out)
    count=hidden=missed=wrong=generic=0
    for _ in range(3):
        for rank,sp0,sm0 in product([3,4],[0,1],[0,1]):
            R=[[f(int(i==j and i<rank))for j in range(5)]for i in range(4)]
            T=[f(1),f(),f(),f()]
            cof=[mul(const((-1)**j),det([[x for k,x in enumerate(r)if k!=j]for r in R]))for j in range(5)]
            assert all(dot(r,cof)==zero for r in R)
            u=[dot(T,c) for c in zip(*R)]
            v=[f(int(i==0))for i in range(5)]
            sp,sm=f(sp0),f(sm0)
            V=lin(const(1),sp,cof,v)
            A=V+[neg(dot(u,v)),sm]
            B=u+[sp,zero]
            assert dot(A,B)==zero
            assert any(x[0]for x in A) and any(x[0]for x in B)
            if not sp0 and not sm0 and rank==3:
                assert all(x[0]==0 for x in V) and A[5][0]!=0
                missed+=1
            # An error supported at the last jet order is invisible on the reduction.
            broken=A[:];broken[0]=add(broken[0],(0,)*(h-1)+(1,))
            assert dot(broken,B)==(0,)*(h-1)+(1,)
            hidden+=1
            wrong+=int(dot(V+[dot(u,v),sm],B)!=zero)
            X=[f()for i in range(5)]
            J=[mul(sp,x)for x in X]+[neg(dot(u,X)),zero]
            assert dot(J,B)==zero
            F=lambda w:lin(sm,neg(w[6]),w[:5],V)
            assert F(A)==[zero]*5
            assert F(J)==[mul(mul(sp,sm),x)for x in X]
            w=lin(f(),f(),J,A)
            assert dot(w,B)==zero
            # J F(w) and s+ s- w differ by a column; here J is the same linear rule.
            Y=F(w);JF=[mul(sp,x)for x in Y]+[neg(dot(u,Y)),zero]
            assert JF==lin(mul(sp,sm),neg(mul(sp,w[6])),w,A)
            generic+=int(sp0==sm0==1)
            count+=1
    assert count==hidden and missed and wrong
    return [h,count,hidden,missed,wrong,generic]


def strata():
    # Expected dimensions for bad events, all incidence tests on fixed strata.
    ranks=lambda r:(4-r)*(5-r)
    dim3=3-ranks(3)
    dim2=2-ranks(3)
    assert (dim3,dim2)==(1,0)
    failure=[3-ranks(2),3-4,dim3-3,3-5,dim2-1]
    assert all(d<0 for d in failure)
    # Fault: insisting on the first 5 entries alone along S.
    assert dim2==0
    return dict(three=dim3,surface=dim2,forbidden=failure)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(strata=strata(),jets=[test_ring(h)for h in (2,3,7,14,19)])
    p=Path(__file__).resolve().parent/'receipts/283_cofactor_monad.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('283 passed',out)
