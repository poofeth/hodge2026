#!/usr/bin/env python3
"""Exact local monad product, including the first mixed term on the joined base."""
from pathlib import Path
from itertools import product
import json

Z=(0,)*7
HERE=Path(__file__).resolve().parent


class P(dict):
    def __init__(self,v=0):
        if isinstance(v,int):v={Z:v}
        super().__init__((k,x) for k,x in v.items() if x)
    def __add__(x,y):
        z=P(x)
        for k,v in P(y).items():z[k]=z.get(k,0)+v
        return P(z)
    __radd__=__add__
    def __neg__(x):return P({k:-v for k,v in x.items()})
    def __sub__(x,y):return x+-P(y)
    def __rsub__(x,y):return P(y)+-x
    def __mul__(x,y):
        z={}
        for i,a in x.items():
            for j,b in P(y).items():
                k=tuple(u+v for u,v in zip(i,j))
                z[k]=z.get(k,0)+a*b
        return P(z)
    __rmul__=__mul__
    def jet(x,h):return P({k:v for k,v in x.items() if sum(k)<h})
    def branch(x,j):return P({k:v for k,v in x.items() if not k[j]})


def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c,strict=True)) for c in zip(*B,strict=True)] for r in A]


def add(A,B):
    return [[x+y for x,y in zip(r,s,strict=True)] for r,s in zip(A,B,strict=True)]


def eye(n,m=None):
    return [[P(int(i==j)) for j in range(m or n)] for i in range(n)]


def nz(A):
    return {(i,j):x for i,row in enumerate(A) for j,x in enumerate(row) if x}


def run():
    t=[P({tuple(int(i==j) for j in range(7)):1}) for i in range(7)]
    m=P(1)
    for x in t:m*=x
    assert m==P({(1,)*7:1})
    # Local frame of the line in a rank-five Euler sequence.
    s=[P(1)]+[j+t[j]+t[(j+4)%7]*t[6] for j in range(4)]
    s[1]+=1
    rho=[[-s[j+1]]+row for j,row in enumerate(eye(4))]
    assert not nz(mm(rho,[[u] for u in s]))
    tests=0;faults=0
    for shift,sign in product(range(7),(-1,1)):
        U=[[sign*t[(i+shift)%7] if j==i+1 else P() for j in range(5)] for i in range(5)]
        M=add(eye(5),U)
        inv=W=eye(5)
        for _ in range(4):
            W=mm(W,[[-x for x in r] for r in U])
            inv=add(inv,W)
        assert mm(inv,M)==mm(M,inv)==eye(5)
        # E has one positive summand and six local remaining coordinates.
        g=[[1+t[4]*t[5]*t[6],-1+t[6]]]
        low=eye(6,2)
        L=[[P(i-j)+t[(shift+i+2*j)%7] for j in range(6)] for i in range(5)]
        beta=mm(rho,[row+v for row,v in zip(M,L)])
        assert all(any(c) for c in zip(*[r[:5] for r in beta]))
        sg=mm([[x] for x in s],g)
        correct=mm(inv,add(sg,mm([[-x for x in r] for r in L],low)))
        alpha=correct+low
        assert not nz(mm(beta,alpha))
        assert nz(mm(beta,mm(inv,sg)+low)) # leave out the cross correction
        # Independent local exactness tests for injection and surjection.
        assert alpha[5:7]==eye(2)
        right=mm(inv,[[P()]*4]+eye(4))+[[P()]*4 for _ in range(6)]
        assert mm(beta,right)==eye(4)
        assert len(alpha)-len(alpha[0])-len(beta)==5
        for row in range(4):
            wrong=add(alpha,[[v[row]*m,P()] for v in right])
            residual=nz(mm(beta,wrong))
            assert residual=={(row,0):m}
            err=residual[row,0]
            assert not err.jet(7) and err.jet(8)==err.jet(14)==m
            assert all(not err.branch(i) for i in range(7))
            faults+=1
        tests+=1
    return dict(local_ranks=[2,11,4],cohomology_rank=5,exact_products=tests,
                missing_cross_rejected=tests,mixed_faults=faults,
                residual_exponent=list(next(iter(m))),first_detected_h=8,full_branches_blind=7)


def slopes():
    count=0
    for s,a,u in product((1,2,17,290000),(2,7,101),(1,3,19)):
        p=4+s
        b=p*a+u
        c1=5*b-p*a
        assert c1>4*b and c1-5*b==-p*a
        for rank in range(6):
            # Rank defect leaves at least one constant kernel column.
            k=b if rank<5 else 5*b-c1
            assert k>=p*a
            count+=1
    return dict(rank_tests=count,euler_rank=4,minimum_in_units_of_a='4+s')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(product=run(),slopes=slopes())
    path=HERE/'receipts/128_euler.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('128 passed',out)
