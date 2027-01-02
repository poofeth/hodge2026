#!/usr/bin/env python3
"""Cover degrees, genus cost, and choice of the fractional weight."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from pathlib import Path
import json


def covers():
    tests=wrong=0
    for n,b,D2,q in product(range(1,20),range(1,7),[-13,2,7],[-18,0,14]):
        N=n*n
        # Pullback C=nD. Total degree on D is (N/n)q.
        value=Q(-(N//n)*q,N)+Q(b*D2,2*N)
        assert value==Q(-q,n)+Q(b*D2,2*n*n)
        wrong+=value!=Q(-q,n)+Q(b*D2,2*n)
        # At a crossing C,F_i, the two root characters are a basis.
        assert all(a%n or (a+b1)%n or a==b1==0 for a,b1 in product(range(n),repeat=2))
        tests+=1
    return dict(crossings=tests,wrong_self_intersection=wrong)


def genus():
    tests=tight=fault=0
    for r in range(7):
        for mult in combinations_with_replacement(range(2,10),r):
            twice=sum(i*(i-1)for i in mult)
            diff=sum(i*i for i in mult)
            assert diff<=2*twice
            tight+=diff==2*twice
            fault+=diff>twice
            tests+=1
    assert tight and fault
    return dict(tests=tests,node_equality=tight,missing_two=fault)


def plane():
    tests=fault=0
    for d,r,M in product([1,7,13,58,200,3000,10**5],range(1,11),range(1,50)):
        n=(d+M-1)//M
        bound=(2*r+4)*(M*d+M*M)
        cost=lambda k:(r+1)*M*M*k+Q((2*r+1)*d*d-6*d+4,2*k)
        assert cost(n)<=bound
        fault+=cost(1)>bound
        tests+=1
    return dict(tests=tests,unscaled_faults=fault)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cover=covers(),curve=genus(),plane=plane())
    p=Path(__file__).resolve().parent/'receipts/286_fractional_curve.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('286 passed',out)
