#!/usr/bin/env python3
"""Integral alternating coefficients of the two-frame Cech and derivative identities."""
from itertools import permutations,product
from pathlib import Path
from random import Random
import json


def mat(A,B):
    return [[sum(x*y for x,y in zip(row,col))for col in zip(*B)]for row in A]


def add(*A):
    return [[[sum(c)for c in zip(*rows)]for rows in zip(*items)]for items in zip(*A)]


def alt(*A):
    m=len(A);r=len(A[0][0])
    def term(p):
        M=A[0][p[0]]
        for i in range(1,m):M=mat(M,A[i][p[i]])
        sign=(-1)**sum(i>j for t,i in enumerate(p) for j in p[t+1:])
        return sign*sum(M[i][i]for i in range(r))
    return sum(term(p)for p in permutations(range(m)))


def V(a):
    v=alt(a,a,a)
    assert v%3==0
    return v//3


def neg(a):
    return [[[-x for x in row]for row in M]for M in a]


def cech():
    rng=Random(7979)
    tests=missing=dmissing=0
    def du(a,b):return -alt(a,a,b)-alt(a,b,b)
    def W(a,b,p,q):return alt(a,q)-alt(p,b)
    for n in (1,2,3,5):
        def gen():return [[[rng.randrange(-7,8)for _ in range(n)]for _ in range(n)]for _ in range(3)]
        for _ in range(24):
            # Work at identity values using constant frames.
            # a+q=p+b and c+z=q+d are differential product rules.
            a,b,c,d,z=gen(),gen(),gen(),gen(),gen()
            q=add(c,z,neg(d))
            p=add(a,q,neg(b))
            target=alt(a,c)-alt(b,d)
            assert W(c,d,q,z)-W(add(a,c),add(b,d),p,z)+W(a,b,p,q)==target
            assert du(a,q)-du(p,b)==V(a)-V(b)+V(q)-V(p)
            missing+=alt(c,z)-alt(add(a,c),z)+alt(a,q)!=target
            dmissing+=du(a,q)!=V(a)-V(b)+V(q)-V(p)
            tests+=1
    assert min(missing,dmissing)>0
    return dict(tests=tests,forgot_source=missing,forgot_derivative=dmissing)


def columns():
    rows=[]
    for q in (37,101,10**8,10**70):
        cols=[-q,-q+1,0,q+2,q+5]
        m=sum(cols)
        assert m==8 and all(m<j for j in (q,sum(map(abs,cols))))
        assert sum(x*x for x in cols)==4*q*q+12*q+30
        assert sum(x*x for x in cols)!=m*m
        rows.append([q,m,3*m+4,sum(x*x for x in cols)])
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cech=cech(),columns=columns())
    path=Path(__file__).resolve().parent/'receipts/295_mixed_frame.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('295 passed',out['cech'])
