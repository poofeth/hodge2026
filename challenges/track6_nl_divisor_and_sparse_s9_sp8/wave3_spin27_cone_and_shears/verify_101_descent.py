#!/usr/bin/env python3
"""Check codimension two, fiber weights, and the projection on the relative term."""
from fractions import Fraction as Q
from math import prod, comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def factors(p):
    # H^p([O -> Omega^1_absolute]) has the three listed possible
    # multiplication weights. Base forms contribute weight p-1.
    return [p-1,p,p]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def mm(a,b):
    return [[sum(x*y for x,y in zip(u,v)) for v in zip(*b)] for u in a]


def pencil(F,d):
    return [[x-d*(i==j) for j,x in enumerate(row)] for i,row in enumerate(F)]


def polynomial(M,roots):
    m=eye(len(M))
    for c in roots:m=mm(pencil(M,c),m)
    return m


def jordan(weights):
    # Upper triangular with every adjacent extension, so a repeated
    # weight cannot be removed just once.
    return [[2**w*(i==j)+int(i+1==j) for j in range(len(weights))] for i,w in enumerate(weights)]


def test():
    assert (2*1-(-1),2*1-(-2))==(3,4)
    w0=factors(2)+factors(3)
    wminus=factors(3)+factors(4)
    assert w0==[1,2,2,2,3,3] and wminus==[2,3,3,3,4,4]
    assert 4 not in factors(3) and factors(4)[0]==3
    roots=[2**w for w in w0]
    d=prod(16-v for v in roots)
    assert d>0
    K=jordan(w0)
    O=jordan(wminus)
    assert all(x==0 for row in polynomial(K,roots) for x in row)
    # On the kernel of projection to the relative degree-four groups
    # all possible weights are strictly smaller than four.
    B=[v[:4] for v in O[:4]]
    assert all(x==0 for row in polynomial(B,[4,8,8,8]) for x in row)
    assert any(x for row in polynomial(B,roots) for x in row)
    for j in range(6):
        wrong=polynomial(K,roots[:j]+roots[j+1:])
        assert any(x for row in wrong for x in row)
    # A map into a larger space that retains the correct weight cannot
    # be proved zero by this argument.
    out=polynomial(jordan(w0+[4]),roots)
    assert out[-1][-1]==d and any(any(r) for r in out)
    vals=[]
    for m in range(7):
        vals.append(Q(prod(2**m-v for v in roots),d))
    assert vals[1:5]==[0,0,0,1]
    return dict(ambiguity_weights=w0,obstruction_weights=wminus,projection_roots=roots,
                normalization=d,sample_values=vals,missed_factor_controls=len(roots),
                relative_rows=[comb(16,3)*16,comb(16,4)])


def adams():
    # Use ranks and Chern terms in SIX before any transport.
    R=124554051584
    k=14
    m=2**15
    z=11*2**30
    h2=-28*2**30
    assert h2+2*k*m*m==0 and h2+2*(k-1)*m*m!=0
    # Test a polynomial Adams projection without a claim about the
    # dimensions of the flag spaces used to project arbitrary bundles.
    p=list(range(23))
    f=lambda x:prod(Q(x-2**j,4-2**j) for j in p if j!=2)
    for j in p:assert f(2**j)==(j==2)
    r=sum(f(2**j)*(R+2*k if j==0 else z if j==2 else 11+j) for j in p)
    assert r==z
    assert f(2**23)!=0
    return dict(central_rank=R+2*k,central_Z=z,primitive_coefficient=Q(z,5),
                lifted_adams_weight=2,multiplication_eigenvalue=2**4,
                example_projection_maximum=max(p))


def main():
    r=dict(relative=test(),input=adams())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/101_descent.json').write_text(json.dumps(r,indent=2,default=str)+'\n')
    print(r)


if __name__=='__main__':
    main()
