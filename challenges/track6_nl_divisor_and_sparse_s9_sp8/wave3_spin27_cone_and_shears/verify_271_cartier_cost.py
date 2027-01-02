#!/usr/bin/env python3
"""Exact local connection identities for a contracted four-term complex."""
from itertools import combinations, product
from pathlib import Path
from random import Random
import json

N=8
deg=(0,1,1,2,2,3,1,2)


def matrix(fn):return tuple(tuple(fn(i,j)for j in range(N))for i in range(N))
def plus(a,b):return matrix(lambda i,j:a[i][j]+b[i][j])
def minus(a,b):return matrix(lambda i,j:a[i][j]-b[i][j])
def mul(a,b):
    bt=list(zip(*b))
    return tuple(tuple(sum(x*y for x,y in zip(v,w))for w in bt)for v in a)
def comm(a,b):return minus(mul(a,b),mul(b,a))
def supertrace(a):return sum((-1)**d*a[i][i]for i,d in enumerate(deg))
def pair(a,b):return supertrace(mul(a,b))


def main():
    rng=Random(1785)
    ident=matrix(lambda i,j:int(i==j))
    D=matrix(lambda i,j:int(j%2==0 and i==j+1))
    zero=matrix(lambda i,j:0)
    assert mul(D,D)==zero
    bad=bad_order=t=sq=0
    def connection():
        return matrix(lambda i,j:rng.randrange(-5,6) if deg[i]==deg[j] else 0)
    for a in range(-4,5):
        H=matrix(lambda i,j:D[j][i]+a*(i==1 and j==4))
        assert plus(mul(D,H),mul(H,D))==ident
        sq+=mul(H,H)!=zero
        for _ in range(13):
            A=[connection()for __ in range(4)]
            x=[comm(B,D)for B in A]
            for B,b in zip(A,x):
                assert plus(mul(D,b),mul(b,D))==zero
                bad_order+=comm(plus(B,mul(b,H)),D)!=zero
            P=[plus(B,mul(H,b))for B,b in zip(A,x)]
            assert all(comm(p,D)==zero for p in P)
            R=[comm(P[i],P[j])for i,j in combinations(range(4),2)]
            assert all(comm(r,D)==zero for r in R)
            for i in range(3):
                assert pair(R[i],R[5-i])==0
                bad+=sum(mul(R[i],R[5-i])[j][j]for j in range(N))!=0
            # On an oriented simplex dt_1 wedge A, dt_2 wedge B
            # give -A wedge B + B wedge A in curvature squared.
            J,K,L,M=A
            ab=pair(J,M)-pair(K,L)
            ba=pair(L,K)-pair(M,J)
            assert (-ab+ba)==-2*ab and pair(J,K)-pair(K,J)==0
            t+=1
    assert bad and bad_order and sq==8
    return dict(trials=t,nonsquare_zero=sq,ordinary_trace_faults=bad,order_faults=bad_order)


def poles():
    # (number of simplex differentials, number of relative ones, maximal pole)
    data={'K':[(0,1,1)], 'R':[(0,2,0),(1,1,0)],
          'nablaK':[(0,2,2),(1,1,1)]}
    cases=short=0;out=[]
    for factors in [('K','R'),('K','nablaK'),('K','K','K')]:
        for v in product(*(data[x] for x in factors)):
            i,j,p=map(sum,zip(*v))
            assert i+j==3 and j>=2 and p<=2*(j-1)
            short+=p>j-1
            out.append([i,j,p]);cases+=1
    assert short==3
    return dict(tests=cases,rows=out,unproved_smaller_bound=short)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(connection=main(),pole=poles())
    target=Path(__file__).resolve().parent/'receipts/271_cartier_cost.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('271 passed',out)
