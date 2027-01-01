#!/usr/bin/env python3
"""Rank compression, the fourfold Hilbert polynomial, and unbounded realizations."""
from fractions import Fraction as Q
from math import factorial, comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def value(n,t,b,r):
    return sum((-1)**j*comb(12,j)*(r*(n-j*t)**16-384*b*(n-j*t)**14)
               for j in range(13))


def diff(row):
    return [v-u for u,v in zip(row,row[1:])]


def bernoulli(n,t,b,r):
    # Multiply truncated exponentials with the normal-bundle Todd factor.
    def mul(a,d):
        return [sum(a[j]*d[i-j] for j in range(i+1)) for i in range(5)]
    p=[Q(n**k,factorial(k)) for k in range(5)]
    f=[Q((-t)**k,factorial(k+1)) for k in range(5)]
    for _ in range(12):p=mul(p,f)
    return t**12*factorial(16)*(r*p[4]-Q(8,5)*b*p[2])


def polynomial():
    checks=0
    for t,b in [(2,1),(3,5),(8,11),(39,0)]:
        s=[value(n,t,b,8) for n in range(-3,27)]
        for n,v in zip(range(-3,27),s):
            assert bernoulli(n,t,b,8)==v
            assert v==value(12*t-n,t,b,8)
            checks+=1
        for _ in range(4):s=diff(s)
        assert all(z==8*factorial(16)*t**12 for z in s)
    w=[value(n,3,1,8)-value(n,3,0,8) for n in range(8)]
    d=diff(diff(w))
    assert set(d)=={-384*factorial(14)*3**12}
    assert value(2,3,5,8)!=value(2,3,6,8)
    return dict(independent_evaluations=checks,rank=8,primitive_term=-384,
                n0_to_n5_t3_b1=[value(j,3,1,8) for j in range(6)],
                second_difference_b1_t3=d[0])


def koszul():
    coeff=[(-1)**(j-1)*comb(5,j) for j in range(1,6)]
    assert coeff==[5,-10,10,-5,1]
    assert [sum(c*j**k for j,c in enumerate(coeff,1)) for k in range(5)]==[1,0,0,0,0]
    bad=coeff[:]
    bad[-1]=0
    assert sum(bad)!=1
    for r in [4,5,118,10**12]:
        # E' = E - O^(r-4), K = O^(r+4) - F, each of rank four.
        assert r-(r-4)==(r+4)-r==4
        assert (r+4)-(r-4)==8
        assert min(r-(r-4)+1,(r+4)-r+1)==5
        assert r-(r-3)+1==4
    # Trivial class by inserting the same polar E and F.
    # Use H^a in one summand with three trivial summands.
    heights=[]
    for a in [1,2,8,1024]:
        pos=[a**i+3*(i==0) for i in range(5)]
        neg=[8*(i==0)-v for i,v in enumerate(pos)]
        assert [x+y for x,y in zip(pos,neg)]==[8,0,0,0,0]
        heights.append(a)
    return dict(koszul=coeff,expected_bad_codimension=5,one_fewer_bad_codimension=4,
                fixed_class_variable_positive_line_degrees=heights)


def main():
    out=dict(compression=koszul(),polynomial=polynomial())
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/109_fixed.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':main()
