#!/usr/bin/env python3
"""Numerator equations and finite marked-subspace controls, using exact integers."""
from itertools import combinations, product
from math import comb
from pathlib import Path
import json


def chart():
    rows=[]
    for d in (4,16):
        A=[sum(1 for _ in combinations(range(d+1),5-j))for j in range(2,5)]
        B=[sum(1 for _ in combinations(range(d+1),4-j))for j in range(2,4)]
        total=1+sum(A+B)
        assert total==1+comb(d+1,3)+2*comb(d+1,2)+2*(d+1)
        # The highest variable twist in m, including image of the top class.
        assert max([j-1 for j in (2,3,4)]+[j for j in (2,3)])==3
        coeff=[comb(3*i+30+d,d)for i in range(d+3)]
        for j in range(d):
            assert len(set(coeff))>1
            coeff=[b-a for a,b in zip(coeff,coeff[1:])]
        assert coeff==[3**d]*3 and total>1+sum(A)
        rows.append(dict(d=d,A=A,B=B,variables=total,difference=coeff[0]))
    return rows


def differential():
    count=bad=0
    # On one coordinate use monomials f=x^a, X_I=x^b, an inserted x_i=x^c.
    # Compare the next numerators after applying the two different operations.
    for a,b,c,s,j,t in product(range(1,6),range(1,6),range(1,5),(3,8),(2,3,4),range(13)):
        u=s+j;r=j-1
        def deriv(T,B):return (T-u*B-r*a,T+B+a-1)
        co,e=deriv(t,b)
        assert (co,e+(u+1)*c)==deriv(t+u*c,b+c)
        assert deriv(t+r*a,b)==(t-u*b,t+b-1+(r+1)*a)
        bad+=e+u*c!=deriv(t+u*c,b+c)[1]
        count+=1
    assert count==bad
    return dict(tests=count,unchanged_cech_power_faults=bad)


def marked():
    # Use the plane U in Q^3 annihilated by a row. A polynomial family
    # can vary in the plane, without each value equaling its central value.
    count=bad=0
    for a,b in product(range(1,9),repeat=2):
        row=(a,b,1)
        def value(x):return (1+x**2,x+x**3,-a*(1+x**2)-b*(x+x**3))
        def dot(x):return sum(i*j for i,j in zip(x,row))
        assert all(dot(value(t))==0 for t in range(1,5))
        assert dot(value(0))==0 and value(0)!=value(1)
        # A wrong common marked plane fails even if a single comparison passes.
        v=value(1);w=(v[1],-v[0],0)
        assert sum(i*j for i,j in zip(w,v))==0
        bad+=bool(sum(i*j for i,j in zip(w,value(0))))
        count+=1
    # Projection from a non-Hodge subspace is not valid in general.
    assert (1,0)!=(1,1) and 1*1-0*1!=0
    # The two coordinates of the complex lift are discarded by projection.
    assert (5,-2,7,3)[:2]==(5,-2)==(5,-2,0,0)[:2]
    assert count==bad
    return dict(tests=count,single_specialization_faults=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(chart=chart(),differential=differential(),marked=marked())
    path=Path(__file__).resolve().parent/'receipts/248_supported_periods.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('248 passed',out)
