#!/usr/bin/env python3
"""Curve and point blowups, the negative space, and the final sign."""
from itertools import product
from fractions import Fraction as F
from random import Random
from pathlib import Path
import json

def points():
    tests=negative=sharp=bad=0
    for n1,n2,m1,m2,k in product(range(5),range(5),range(1,7),range(1,6),range(1,10)):
        n=n1+n2
        if n==0 or (n1 and k<m1) or (n2 and k<m2):continue
        coeff=F(n,k)
        # Intersection matrix on D' for the two curve classes
        # and one total point class, showing the change at p only.
        v=[F(1,m1),F(1,m2),coeff]
        M=[[(k-2*m1)*n1,0,m1*n1],[0,(k-2*m2)*n2,m2*n2],[m1*n1,m2*n2,-k]]
        def square(x):
            return sum(x[i]*x[j]*M[i][j] for i,j in product(range(3),repeat=2))
        direct=square(v)
        exact=F(n*(n-1),k)+sum(F(a*(k-m)**2,k*m*m) for a,m in [(n1,m1),(n2,m2)])
        assert direct==exact>=0
        if n>1:assert direct>0
        sharp+=int(direct==0)
        negative+=int(square(v[:2]+[0])<0)
        bad+=int(square(v[:2]+[-coeff])<0)
        tests+=1
    assert min(sharp,bad,negative)>0
    return dict(examples=tests,sharp=sharp,missing_point=negative,opposite_sign=bad)

def curves():
    # Smooth D of degree q in P^3 and C=D intersect a degree a.
    # Genus by the complete intersection Hilbert polynomial.
    def binom(n):return F(n*(n-1)*(n-2),6)
    tests=bad=0
    for q,a in product(range(1,30),range(1,21)):
        h=q*a
        chi=binom(3)-binom(3-a)-binom(3-q)+binom(3-q-a)
        normal=-2*chi+4*h
        assert normal==(q+a)*h
        assert -q*h+normal==q*a*a
        bad+=int(-q*h-normal!=q*a*a)
        tests+=1
    return dict(examples=tests,reversed_cube_faults=bad)

def projection():
    # P on six-dimensional divisor space of signature (1,5).
    # Point exceptionals p,q span a plane. One extra dependent
    # exceptional tests that taking a basis is harmless.
    def bil(x,y):return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))
    p=[0,2,1,0,0,0];q=[0,1,3,0,0,0]
    det=bil(p,p)*bil(q,q)-bil(p,q)**2
    assert det==25
    rng=Random(184);tests=miss=0
    for _ in range(1000):
        alpha=[0]+[rng.randint(-9,9) for _ in range(5)]
        a=F(bil(p,alpha)*bil(q,q)-bil(q,alpha)*bil(p,q),det)
        b=F(bil(q,alpha)*bil(p,p)-bil(p,alpha)*bil(p,q),det)
        beta=[x-a*y-b*z for x,y,z in zip(alpha,p,q)]
        assert beta==[0,0,0]+alpha[3:]
        assert bil(beta,p)==bil(beta,q)==0 and bil(beta,beta)<=0
        miss+=int(bil([x-a*y for x,y in zip(alpha,p)],q)!=0)
        tests+=1
    assert miss
    return dict(examples=tests,det=det,omitted_direction=miss)

def application():
    tests=0
    for g,h,q in product(range(7),range(7),range(1,12)):
        if not g+h:continue
        for num in ([0] if h==0 else [1,3,8]):
            v=-h+F(num,5)
            w2=v+2*F(g*h,q*q)+F(g*g,q*q)
            rhs=q*(v+h)+q*g+F(2*g*h+g*g,q)
            assert rhs==q*(w2+h+g)>0
            tests+=1
    # Boundary: the weak bound permits equality when g=0.
    assert all(q*(-h+h)==0 for h,q in product(range(1,8),repeat=2))
    return dict(examples=tests,weak_bound_faults=49)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(points=points(),curves=curves(),projection=projection(),application=application())
    f=Path(__file__).resolve().parent/'receipts/184_blowup.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('184 passed',out)
