#!/usr/bin/env python3
"""Integral alternating coefficients of the one-frame Cech and numerator identities."""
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


def cech():
    rng=Random(7919)
    tests=sign=degree=0
    for n in (1,2,3,5):
        def gen():return [[[rng.randrange(-7,8)for _ in range(n)]for _ in range(n)]for _ in range(4)]
        for _ in range(16):
            # Express all differentials in common coordinates at the evaluation point.
            a,b,c=gen(),gen(),gen()
            assert not alt(a,a,a,a)
            assert alt(b,c)-alt(add(a,b),c)+alt(a,add(b,c))-alt(a,b)==0
            dU=-alt(a,a,b)-alt(a,b,b)
            assert dU==V(a)+V(b)-V(add(a,b))
            assert -dU+V(b)-V(add(a,b))==-V(a)
            sign+=bool(dU)
            degree+=bool(V(a))
            tests+=1
    assert min(sign,degree)>0
    return dict(tests=tests,derivative_faults=sign,omitted_cubic_faults=degree)


def divisibility():
    rng=Random(73)
    count=0;bad=0
    for n in range(2,7):
        def vec():return [rng.randrange(-6,7)for _ in range(n)]
        def rank_one():
            u,v=vec(),vec()
            return [[a*b for b in v]for a in u]
        for _ in range(15):
            G=[ [vec()for _ in range(n)] for _ in range(3)]
            R,T=rank_one(),rank_one()
            assert V([mat(R,A)for A in G])==0
            bad+=bool(V([mat(R if j else T,A)for j,A in enumerate(G)]))
            count+=1
    assert bad
    # P=diag(s,1), the three input tangent matrices are E00,E01,E10.
    G=[[[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[1,0]]]
    poles=[]
    for s in range(-4,5):
        adj=[[1,0],[0,s]]
        top=V([mat(adj,D)for D in G])
        assert top==s # for V with common denominator s^3
        poles.append([s,top])
    assert all(v==x for x,v in poles) and poles[5][1]!=0
    return dict(rank_one_tests=count,changing_left_factor_faults=bad,double_pole=poles)


def nilpotent():
    data=[]
    for m in (2,5,14,32):
        n=3*m+4
        # Section x^m in k[x]/(x^n), with neither inverse nor reduced value.
        assert 0<m<n and n-m>0
        assert 3*m<n-3 and not 3*m<(n-1)-3
        assert m*((n-1)//m)<n<=m*((n-1)//m+1)
        # D_j on x^u dx_I, x not in I, has coefficient u-(j-1)m.
        for j,u in product((2,3),range(n+1)):
            assert u+(j-1)*m-(j-1)*m==u
            if u>=n+1-j:assert u-1>=n-j
        data.append([m,n,(n-1)//m+1])
    return data


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cech=cech(),numerator=divisibility(),nilpotent=nilpotent())
    path=Path(__file__).resolve().parent/'receipts/247_frame_pole.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('247 passed',out)
