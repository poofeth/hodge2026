#!/usr/bin/env python3
"""Cyclic coinvariant chains for a variable killed by an ideal and the twist rule."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def word_basis(A,B,n,w):
    # A=Q[y]/y^A, B=Q[y]/y^B.  (d,j) denotes t^d y^j.
    def gen(length,w,has_i=False):
        if length==0:
            if not w and has_i:yield ()
            return
        for d in range(w+1):
            for j in range(B if d else A):
                for rest in gen(length-1,w-d,has_i or j>=B):yield ((d,j),)+rest
    for v in gen(n+1,w):
        u,sgn=canon(v)
        if sgn and u==v:yield u


@lru_cache(None)
def canon(v):
    n=len(v)
    sign=(-1)**(n-1)
    m=min(v[i:]+v[:i] for i in range(n))
    signs={sign**i for i in range(n) if v[i:]+v[:i]==m}
    if len(signs)==2:return m,0
    return m,signs.pop()


def boundary(A,B,v,flip=False):
    out={}
    n=len(v)-1
    for i in range(n+1):
        t,y=v[i]
        u,z=v[(i+1)%(n+1)]
        if y+z>=(B if t+u else A):continue
        a=(t+u,y+z)
        w=(a,)+v[1:n] if i==n else v[:i]+(a,)+v[i+2:]
        w,s=canon(w)
        s*=(-1)**i
        if flip and i==n:s*=-1
        if s:out[w]=out.get(w,0)+s
    return {a:b for a,b in out.items() if b}


def rank(rows):
    pivots={}
    for q in rows:
        a={x:F(v) for x,v in q.items()}
        while a:
            i=min(a)
            z=a[i]
            if i not in pivots:
                pivots[i]={x:t/z for x,t in a.items()}
                break
            for j,t in pivots[i].items():
                a[j]=a.get(j,0)-t*z
                if a[j]==0:del a[j]
    return len(pivots)


def compute(A,B,w,top):
    W=[list(word_basis(A,B,n,w)) for n in range(top+2)]
    assert not W[0]
    rk=[0];prev={}
    faults=0
    for n in range(1,top+2):
        q={a:boundary(A,B,a) for a in W[n]}
        for a,d in q.items():
            assert set(d)<=prev.keys()
            for bad in [False,True] if n>=3 else [False]:
                r={}
                for v,b in (boundary(A,B,a,True) if bad else d).items():
                    for v0,c in prev[v].items():r[v0]=r.get(v0,0)+b*c
                if bad:faults+=int(any(r.values()))
                else:assert not any(r.values())
        rk.append(rank(q.values()))
        prev=q
    h=[len(W[n])-rk[n]-rk[n+1] for n in range(top+1)]
    assert min(h)>=0 and not h[0]
    if w>1:assert not any(h[:3])
    return dict(A=A,B=B,weight=w,chains=list(map(len,W)),ranks=rk,homology=h,wrong_sign=faults)


def expansion():
    # x=H^{-1}-1. For x times a class invisible on both pieces,
    # multiplying by n is the same as a change of the scalar parameter.
    def binom(n,i):
        z=1
        for j in range(i):
            z,r=divmod(z*(n-j),j+1)
            assert not r
        return z
    rows=[]
    for u in (-111,-1,0,1,9,10**20+17):
        # Check central and both possible weights. Weight two can only survive at x^0.
        x=[binom(u,j) for j in range(5)]
        assert x[0]==1 and x[1]==u
        def coeff(i):return sum(x[j]*(-1)**(j-i)*comb(j,i) for j in range(i,5))
        terms=[coeff(i) for i in range(5)]
        assert all(sum(terms[i]*binom(i,j) for i in range(5))==x[j] for j in range(5))
        assert x[2]==u*(u-1)//2
        # With weight-two scaling on the first power, the small residual
        # class would acquire u^2 rather than u.
        if u not in (0,1):assert u*u!=x[1]
        # The truncated twist times its inverse is the identity through degree four.
        assert [sum(binom(-u,i)*x[j-i] for i in range(j+1)) for j in range(5)]==[1,0,0,0,0]
        rows.append(dict(u=u,first=x[1],second=x[2]))
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    examples=[compute(a,b,w,3 if (a,b)==(2,1) else 2)
              for a,b in ((2,1),(3,1),(3,2),(4,2)) for w in range(1,5)]
    assert sum(x['wrong_sign'] for x in examples)>0
    assert examples[0]['homology'][1]>0
    assert examples[1]['homology'][3]>0
    data=dict(cases=examples,twists=expansion(),weight_two_first_chain_degree=3)
    f=ROOT/'receipts/148_crossing.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('148 passed',len(examples),[q['homology'] for q in examples[:4]])
