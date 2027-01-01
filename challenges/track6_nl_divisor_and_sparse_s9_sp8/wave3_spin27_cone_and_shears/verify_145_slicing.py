#!/usr/bin/env python3
"""Thick surfaces, moving equations, exceptional incidences and transverse slices."""
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
P=101


def rank(matrix,prime=P):
    basis={}
    for v in matrix:
        a=dict(v)
        while a:
            i=min(a)
            if i not in basis:
                u=pow(a[i],-1,prime)
                basis[i]={j:(c*u)%prime for j,c in a.items()}
                break
            w=a[i]
            for j,c in basis[i].items():
                a[j]=(a.get(j,0)-c*w)%prime
                if not a[j]:del a[j]
    return len(basis)


def mult(p,q,coef):
    # Multiplication on k[x,y]/(x^p,y^q).
    basis=list(product(range(p),range(q)))
    cols=[]
    for i,j in basis:
        col={}
        for (a,b),z in coef.items():
            if i+a<p and j+b<q and z%P:col[i+a,j+b]=z%P
        cols.append(col)
    return rank(cols)


def transverse():
    good=bad=0
    for p,q in product((2,4,6,9),(2,3,8)):
        for a,b in product(range(p),range(q)):
            res=(p-a)*(q-b)
            # F=z*x^a*y^b, with z a parameter on the reduced support.
            # An arbitrary normal expansion for z is harmless if the value is a unit.
            for z in (1,3,100,0):
                f={(a,b):z,(a+1,b):3,(a,b+1):11,(a+2,b+1):-2}
                actual=mult(p,q,f)
                if z:
                    assert actual==res
                    good+=1
                else:
                    assert actual<res
                    bad+=1
    # Moving slice z=c+x, w=e+y. Away from the two axes the leading
    # linear form has two nonzero coefficients; its cokernel has length min(p,q).
    mixed=0
    for p,q,c,e in product((2,4,7),(3,5,9),(1,2,100),(2,17)):
        f={(1,0):c,(0,1):e,(2,0):1,(0,2):1}
        assert mult(p,q,f)==p*q-min(p,q)
        mixed+=1
    # Retaining only the reduced generic length would lose large residuals.
    f={(3,1):1}
    assert mult(9,8,f)==42 and mult(1,1,f)==0
    return dict(good_points=good,exceptional_points=bad,mixed=mixed,reduced_fault=42)


def incidence():
    cases=[]
    for dim in (0,2,9,38,100,536):
        r=dim+1
        N=max(r,2)
        ambient=2*(comb(N+4,4)-1)
        # r marked points on a curve, then two sets of r evaluations.
        excess=dim+r+ambient-2*r-ambient
        assert excess==-1 and dim+(r-1)-2*(r-1)==0
        cases.append(dict(parameter_dimension=dim,number=r,N=N,excess=excess))
    # Arbitrary distinct points: products of separating hyperplanes.
    # Specialize to a line to show why the power must permit interpolation.
    for n in range(2,15):
        matrix=[{i:pow(x,i,P) for i in range(n-1) if pow(x,i,P)} for x in range(n)]
        assert rank(matrix)==n-1
        for x,row in enumerate(matrix):
            if x:row[n-1]=pow(x,n-1,P)
        assert rank(matrix)==n
    return cases


def weighted():
    tests=0
    for n,s,r in product((3,5,20),range(1,6),range(1,8)):
        # s components, degrees 1,...,s. Use at most r-1 exceptional points.
        if n*n<2*(r-1):continue
        degree=sum(j*(s+1-j) for j in range(1,s+1))
        kept=sum((j*n*n-r+1)*(s+1-j) for j in range(1,s+1))
        assert 2*kept>=n*n*degree
        tests+=1
    return tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(slices=transverse(),incidence=incidence(),weighted=weighted())
    f=ROOT/'receipts/145_slicing.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('145 passed',data['slices'],data['weighted'])
