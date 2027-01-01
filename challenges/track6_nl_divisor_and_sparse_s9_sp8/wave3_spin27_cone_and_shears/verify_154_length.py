#!/usr/bin/env python3
"""Submaximal minors, four-term resolution, postulation length and Chern sign."""
from itertools import product,permutations
from fractions import Fraction as F
from random import Random
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def mtx(n,f):return [[f(i,j) for j in range(n)] for i in range(n)]
def mul(A,B):
    n=len(A)
    return mtx(n,lambda i,j:sum(A[i][k]*B[k][j] for k in range(n)))
def tr(A):return sum(row[i] for i,row in enumerate(A))
def sub(A,B):return mtx(len(A),lambda i,j:A[i][j]-B[i][j])
def proj(A):
    n=len(A)
    return mtx(n,lambda i,j:n*A[i][j]-(tr(A) if i==j else 0))
def det(A):
    n=len(A);s=0
    for p in permutations(range(n)):
        z=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i in range(n):z*=A[i][p[i]]
        s+=z
    return s
def adj(A):
    return mtx(len(A),lambda i,j:(-1)**(i+j)*det([a[:i]+a[i+1:] for k,a in enumerate(A) if k!=j]))


def rank(cols):
    piv={}
    for C in cols:
        v={j:F(z) for j,z in enumerate(C) if z}
        while v:
            i=min(v);w=v[i]
            if i not in piv:
                piv[i]={j:z/w for j,z in v.items()};break
            for j,a in piv[i].items():
                v[j]=v.get(j,0)-w*a
                if not v[j]:del v[j]
    return len(piv)


def resolutions():
    rng=Random(145);rows=[]
    failures=0
    for n in (2,3,4,5):
        base=[mtx(n,lambda i,j:int(i==a and j==b)) for a,b in product(range(n),repeat=2)]
        flatten=lambda A:[x for row in A for x in row]
        for case in range(4):
            if case<3:A=mtx(n,lambda i,j:int(i==j and i<n-case))
            else:A=mtx(n,lambda i,j:rng.randrange(-2,3))
            J=adj(A)
            assert mul(A,J)==mul(J,A)==mtx(n,lambda i,j:(i==j)*det(A))
            d1=lambda M:tr(mul(J,M))
            d2=lambda X,Y:sub(mul(A,X),mul(Y,A))
            d3=lambda M:(proj(mul(M,A)),proj(mul(A,M)))
            assert not any(flatten(d3(J)[0])+flatten(d3(J)[1]))
            for M in base:
                assert not any(flatten(d2(*d3(M))))
                assert d1(mul(A,proj(M)))==0 and d1(mul(proj(M),A))==0
                failures+=int(d1(mul(A,M))!=0)
            r1=int(any(flatten(J)))
            r2=rank([flatten(mul(A,proj(M))) for M in base]+[flatten(mul(proj(M),A)) for M in base])
            r3=rank([flatten(d3(M)[0])+flatten(d3(M)[1]) for M in base])
            exact=(r1+r2==n*n and r2+r3==2*n*n-2 and r3+r1==n*n and r1==1)
            assert exact==bool(r1)
            if case<3:assert exact==(case<2)
            rows.append(dict(n=n,case=case,ranks=[r1,r2,r3,r1]))
    assert failures
    return dict(examples=rows,unprojected_faults=failures)


def lengths():
    rows=[]
    for q in (1,2,3,12,21,53,100,500):
        D=q+1;T=2*q+1
        b=[min(j+1,T+1-j) for j in range(T+1)]
        assert sum(b)==(q+1)*(q+2)
        assert all(b[j]>b[j+1] for j in range(D,T))
        # The tensor-product monomial model via diagonal lengths.
        if q<100:
            tab=[0]*(T+1)
            for i,j in product(range(q+1),range(q+2)):tab[i+j]+=1
            assert tab==b
        # A long row meets only the relation test, with no control on generators.
        assert 2*q+2<(q+1)*(q+2)
        longrow=[1]*(T+1)
        assert longrow[T]>0 and any(longrow[j]==longrow[j+1] for j in range(D,T))
        rows.append(dict(q=q,D=D,last=T,weak=2*q+2,quadratic=sum(b)))
    return rows


def chern():
    num=0
    for d,a,b in product(range(1,15),range(-5,6),range(-6,7)):
        c2=F(d*d,2)-a
        c3=2*b-F(d**3,3)+d*c2
        assert 12*(c2*c2-d*c3)==d**4+12*a*a-24*d*b
        # The value vanishes for a single line difference.
        x=a;y=a-d
        s=F(x*x-y*y,2);t=F(x**3-y**3,6)
        assert d**4+12*s*s-24*d*t==0
        num+=1
    return num


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(resolution=resolutions(),lengths=lengths(),characters=chern())
    f=ROOT/'receipts/154_length.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('154 passed',out['characters'],out['lengths'][-1])
