#!/usr/bin/env python3
"""A universal exchange of plane measures by four pairs of balanced ray lists."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def scale(x,k):
    return tuple(k*z for z in x)


def plus(x,y,sign=1):
    return tuple(a+sign*b for a,b in zip(x,y,strict=True))


def wedge(x,y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i,j in combinations(range(len(x)),2))


def atom(x):
    if not any(x):return {}
    a=next(z for z in x if z)
    k=int((a*a.conjugate()).real)
    # Exact rational real and imaginary coordinates modulo Gaussian scale.
    key=tuple((Q(int((z*a.conjugate()).real),k),Q(int((z*a.conjugate()).imag),k)) for z in x)
    return {key:k}


def combine(*args):
    z=Counter()
    for k,t in args:
        for u,v in t.items():z[u]+=k*v
    return {u:v for u,v in z.items() if v}


def n(x,y):
    return [(1,plus(x,y)),(1,plus(x,y,-1)),(-2,x),(-2,y)]


def combine_raw(x,y):
    return combine(*[(a*b,atom(wedge(i,j))) for a,i in x for b,j in y])


def moment(X):
    dim=len(X[0][1])
    return [[sum(a*v[i]*v[j].conjugate() for a,v in X) for j in range(dim)] for i in range(dim)]


def basic(x,y,z):
    A=n(x,y)
    B=n(x,z)+[(-c,t) for c,t in n(y,z)]
    assert not any(any(w) for w in moment(A)) and not any(any(w) for w in moment(B))
    # Twice the difference of defects.
    return combine_raw(A,B)


def trial(x,y,z):
    d=combine_raw([(1,x)],n(y,z))
    h=combine_raw([(1,y)],n(x,z))
    a=basic(x,y,z)
    b=basic(x,scale(y,2),z)
    c=basic(x,z,scale(y,2))
    e=basic(x,scale(z,2),scale(y,2))
    assert a==combine((2,d),(-2,h))
    assert combine((24,d))==combine((16,a),(-4,b),(4,c),(-1,e))
    wrong=combine((16,a),(-4,b),(-4,c),(-1,e))
    return len(d),wrong!=combine((24,d))


def positive():
    # Exact positive completion of the four actual products in 24 D.
    x,y,z=[tuple(int(i==j) for i in range(3)) for j in range(3)]
    words=[(16,x,y,z),(-4,x,scale(y,2),z),(4,x,z,scale(y,2)),(-1,x,scale(z,2),scale(y,2))]
    triples=[]
    omega=Counter()
    for k,p,q,r in words:
        A=n(p,q)
        B=n(p,r)+[(-a,v) for a,v in n(q,r)]
        triples.append((k,A,B))
        # Add the positive and negative coordinate mirrors and all permutations
        # needed to give a scalar covariance without omitting an input ray.
        for c,v in A+B:
            for j in range(3):
                for signs in product((-1,1),repeat=3):
                    h=tuple(v[(i+j)%3]*signs[i] for i in range(3))
                    if any(h):omega[h]+=abs(c)
    star=[(m,u) for u,m in omega.items()]
    T=moment(star)
    p=T[0][0]
    assert p>0 and T==[[p*int(i==j) for i in range(3)] for j in range(3)]
    def perturb(A,t):
        h=omega.copy()
        for c,v in A:h[v]+=c*t
        assert min(h.values())>0
        out=[(m,u) for u,m in h.items()]
        assert moment(out)==T
        return out
    base=combine_raw(star,star)
    actual={}
    for k,A,B in triples:
        for s in [-1,1]:
            Y=perturb(A,s)
            Z=perturb(B,s*(1 if k>0 else -1))
            actual=combine((1,actual),(abs(k),combine_raw(Y,Z)))
    target=combine_raw([(1,x)],n(y,z))
    assert actual==combine((50,base),(48,target))
    assert min(actual.values())>0
    return dict(signed_pairs=len(triples),positive_pairs=2*len(triples),rays=len(star),
                covariance=p,planes=len(actual),least_mass=min(actual.values()),
                base_copies=50,defect_copies=48)


def main():
    unit=lambda t:tuple(int(i==t) for i in range(3))
    D,bad=trial(*map(unit,range(3)))
    assert D==4 and bad
    tests=0
    hist=Counter()
    for a,b,c in product([0,1,-1,1j,-1j],repeat=3):
        X=[(1,a,b),(c,1,a),(b,c,1)]
        d,w=trial(*X)
        hist[d]+=1
        tests+=w
    assert tests>0 and hist[0]>0
    # A genuine zero input and dependent cases as well.
    assert trial((0,0,0),unit(1),unit(2))[0]==0
    assert trial(unit(0),unit(1),unit(0))[0]==0
    # Polarization on Hermitian matrices and alternation. Killing the
    # repeated variable in either holomorphic pair leaves (n choose 2)^2.
    n=16
    pairs=list(combinations(range(n),2))
    p=len(pairs)
    assert p*p==14400
    # At bidegree (1,1) in each input the complexified coefficient
    # space for symmetric functions has dimension d(d+1)/2.
    d=n*n
    assert d*(d+1)//2-p*p==(n*(n+1)//2)**2
    out=dict(gaussian_tests=sum(hist.values()),defect_support=dict(sorted(hist.items())),
             wrong_sign_detected=tests,positive_completion=positive(),
             hermitian_dimension=d,plane_tensor_dimension=p*p)
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/93_exchange.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    main()
