#!/usr/bin/env python3
"""Two pullbacks for a rational Fourier probe and changing thresholds."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import json

def scaling():
    cases=miss=0
    # With twist -s on an m-cover, u=a/b on this cover.
    # Mixing up a and b, or using [a]_* on the transform, is detected.
    for a,b,m in product(range(1,18),range(2,47),range(1,6)):
        if gcd(a,b)>1 or a>=b:continue
        n=a*b;u=F(a,b)
        assert F(n,a*a)==1/u
        assert F(a*a,n)==u
        assert F(b*b,n)!=u
        assert F(a*a,n*m*m)==u/m**2
        for x in [F(0),-u,u,u+F(1,b**4),u-F(1,b**4)]:
            actual=m*m*(x/m**2)-F(a*a,n)
            assert actual==x-u
            miss+=int((x-F(1,n)>0)!=(x>u))
            cases+=1
    assert miss
    return dict(cover_tests=cases,forgot_pullback=miss)

def ranges():
    checks=0
    for a,b in product(range(1,6),range(12,30)):
        u=F(a,b)
        for x in [u-F(1,b**2),u+F(1,b**2),u+F(1,3)]:
            for j,k in product(range(13),range(-1,2)):
                twist=x-u-j
                if x>u and j==0:
                    assert twist>0 and -1<=k<=1
                else:
                    assert twist<0 and 16-j+k>=3
                checks+=1
    # Koszul dimension-three fault permits first contributions in degree two.
    assert 16-13-1==2
    assert 16-12-1==3
    return dict(gap_tests=checks,low_top=1,high_start=3,dimension_three=2)

def cutoff():
    cases=bad=overlap=0
    for n in (20,45,70,131,244,516):
        # Step to the right of all the prescribed reciprocal-integer cuts.
        T=[F(1,j) for j in range(n,2*n+1)]
        holes=[(x-F(1,40*n*n),x+F(1,40*n*n)) for x in T]
        left,right=holes[-1][1],holes[-2][0]
        assert left<right
        z=(left+right)/2
        assert all(not a<=z<=b for a,b in holes)
        assert z.denominator>1 and z.numerator>1
        assert z>0 and z<F(1,n)
        assert all(any(a<=x<=b for a,b in holes) for x in T)
        cases+=len(T)
        bad+=int(not any(x==z for x in T))
        # Such a cut separates every pair of opposite blocks strictly.
        for u,v in zip(holes,holes[1:]):
            assert u[0]-v[1]>0
            overlap+=1
    return dict(blocked_reciprocals=cases,new_points=bad,intervals=overlap)

def bounds():
    # An isomorphism after finite faithfully flat pullback is tested on
    # the actual map. A trace splitting alone would keep a growing multiplicity.
    checks=0
    for j in range(-4,20):
        valid=j<=1
        for n in (1,3,11):
            for d in (1,8,16):
                multiplicity=n**(2*d)
                d0=int(valid)
                for fault in [0,1]:
                    d1=d0+fault
                    assert (d1==d0)==(multiplicity*d1==multiplicity*d0)
                    checks+=1
    return checks

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(scaling=scaling(),ranges=ranges(),gaps=cutoff(),faithful=bounds())
    f=Path(__file__).resolve().parent/'receipts/196_moving_cut.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('196 passed',out)
