#!/usr/bin/env python3
"""Pfaffian divisor change: local frames, vanishing orders and classes."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c,strict=True)) for c in zip(*b,strict=True)] for r in a]


def skew(n,vals):
    r=[[0]*n for _ in range(n)]
    for (i,j),x in zip(combinations(range(n),2),vals,strict=True):
        r[i][j]=x;r[j][i]=-x
    return r


def det(m):
    n=len(m);s=0
    for a in permutations(range(n)):
        v=1
        for i,j in enumerate(a):
            v*=m[i][j]*(-1)**sum(k>j for k in a[:i])
        s+=v
    return s


def rank(m):
    b={}
    for r in m:
        r=list(map(F,r))
        while any(r):
            i=next(k for k,x in enumerate(r) if x)
            if i in b:r=[x-r[i]*y for x,y in zip(r,b[i])]
            else:
                b[i]=[x/r[i] for x in r]
                break
    return len(b)


def pf4(a):
    return a[0][1]*a[2][3]-a[0][2]*a[1][3]+a[0][3]*a[1][2]


def test4():
    counts=[0]*3
    for z in product((-1,0,1),repeat=6):
        a,b,c,d,e,f=z
        m=skew(4,z);p=pf4(m)
        comp=skew(4,(-f,e,-d,-c,b,-a))
        assert mm(m,comp)==mm(comp,m)==[[p*int(i==j) for j in range(4)] for i in range(4)]
        assert det(m)==p*p
        r=rank(m)
        assert r in (0,2,4)
        counts[r//2]+=1
        if not p and r:
            assert rank(comp)==2
            # Include the fifth column, the injection of the dual line.
            a5=[row+[0] for row in m]+[[1,2,3,4,1]]
            assert rank(a5)==3
        elif not p:assert rank(comp)==0
    return dict(ranks_0_2_4=counts,rank_zero_rejected=counts[0])


def pf5(m):
    return [(-1)**k*pf4([[x for j,x in enumerate(row) if j!=k]
                         for i,row in enumerate(m) if i!=k]) for k in range(5)]


def test5():
    # The signed vector of submaximal Pfaffians annihilates the matrix.
    # Every entry in this product is multilinear in the ten coordinates.
    n=bad=0
    for z in product((0,1),repeat=10):
        a=skew(5,z);k=pf5(a)
        assert not any(v[0] for v in mm(a,[[x] for x in k]))
        if k[1]:
            k[1]*=-1
            if any(v[0] for v in mm(a,[[x] for x in k])):bad+=1
        n+=1
    assert bad
    return dict(boolean_vertices=n,rejected_signs=bad)


def algebra():
    # Formal twists of the identities U=V-L and E=U^vee+L^(-1).
    def exp(n):return [F(n**j,factorial(j)) for j in range(5)]
    def prod(a,b):return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(5)]
    def add(a,b,c=1):return [x+c*y for x,y in zip(a,b)]
    count=0
    for u,b in product((1,3,71),(0,1,11)):
        v=list(map(F,[5,0,-F(8*b,5),0,0]))
        ker=add(v,exp(u),-1)
        dual=[(-1)**i*x for i,x in enumerate(ker)]
        e=add(dual,exp(-u))
        assert e==v and ker[0]==4 and ker[1]==-u
        q=add(dual,prod(ker,exp(-2*u)),-1)
        assert q==add(v,prod(e,exp(-2*u)),-1)
        assert q[1]==10*u and 2*2*u-ker[1]==5*u
        assert add(dual,prod(ker,exp(-u)),-1)!=q
        count+=1
    return dict(cases=count,output_rank=5,rank_two_change=True,normalizing_multiple=2,divisor_multiple=5)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(even=test4(),odd=test5(),classes=algebra())
    p=HERE/'receipts/134_pfaffian.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('134 passed',out)
