#!/usr/bin/env python3
"""Majorization and defect in extensions by high polar lines."""
from fractions import Fraction as F
from math import factorial, floor
from itertools import combinations_with_replacement, product, accumulate
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def ss(x):return sum(i*i for i in x)


def prefixes(x):return tuple(accumulate(x))


def maj(x,y):
    return sum(x)==sum(y) and all(a<=b for a,b in zip(prefixes(x),prefixes(y),strict=True))


def enumeration():
    # Units of the least nonzero divisor degree. The integral lists only
    # test the majorization proof. HN slopes in the theorem may be rational.
    pairs=tight=uncapped=0
    for r in range(1,5):
        bysum={}
        for v in combinations_with_replacement(range(-2,8),r+1):
            bysum.setdefault(sum(v),[]).append(v[::-1])
        for row in combinations_with_replacement(range(-2,3),r):
            v=row[::-1]
            for n in range(v[0]+2,8):
                a=(n,)+v
                cap=(n-1,v[0]+1)+v[1:]
                diff=2*(n-v[0]-1)
                assert ss(a)-ss(cap)==diff
                assert maj(cap,a) and not maj(a,cap)
                assert not ss(a)<=ss(a)-diff
                uncapped+=1
                for b in bysum[sum(a)]:
                    if b[0]>n-1 or not maj(b,a):continue
                    assert maj(b,cap) and ss(a)-ss(b)>=diff
                    if ss(a)-ss(b)==diff:
                        assert b==cap
                        tight+=1
                    pairs+=1
    assert tight==uncapped
    return dict(majorized_lists=pairs,sharp_lists=tight,split_false_conclusions=uncapped)


def gaussian():
    cases=0
    for t,e in product((1,3,12,23),(1,3,4,5)):
        # Intersection of one coordinate divisor with (e theta)^3
        # and the twelve cuts, divided by H^4.
        d=F(t**12*e**3*factorial(15),t**12*e**4*factorial(16))
        assert d==F(1,16*e) and d<F(1,e)
        assert 16*d*e==1
        cases+=1
    return dict(tests=cases,divisor_denominator_factor=16)


def rank_five():
    cases=[]
    for e,b,m in ((3,1,F(0)),(3,1,F(1,2)),(3,4,F(1)),(5,7,F(7,3)),
                  (4,11811160064,F(3)),(7,0,F(5))):
        unit=F(1,16*e)
        primal=(m,)*4+(-4*m,)
        dual=tuple(-x for x in primal[::-1])
        d=ss(primal)/2+F(8*b,5*e**2)
        assert d==ss(dual)/2+F(8*b,5*e**2)==10*m*m+F(8*b,5*e**2)
        n=floor(max(4*m+2*unit,4*m+unit+d/unit))+1
        for v in primal,dual:
            cap=(n-unit,v[0]+unit)+v[1:]
            assert all(a>=b for a,b in zip(cap,cap[1:]))
            assert ss(cap)<n*n-F(16*b,5*e**2)
            assert unit*(n-v[0]-unit)>d
        # One less fails the dual test for these values.
        assert n-1<=4*m+2*unit or unit*(n-1-4*m-unit)<=d
        cases.append(dict(e=e,b=b,M=str(m),defect_cap=str(d),first_sufficient=n))
    return cases


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(enumeration=enumeration(),gaussian=gaussian(),examples=rank_five())
    p=HERE/'receipts/129_defect.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('129 passed',out)
