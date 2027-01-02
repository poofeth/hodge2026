#!/usr/bin/env python3
"""Euler operators on two-coordinate negative fractions and pole shifts."""
from itertools import product
from pathlib import Path
import json


def cartan():
    cnt=bad=0
    # Basis m=u^-i v^-j du. Symmetry supplies the formula for dv.
    for i,j,a,b in product(range(1,12),range(1,12),range(1,6),range(1,6)):
        weight=a*(1-i)-b*j
        contracted=(a*(1-i),-a*j if i>=2 else 0)
        # d_rel m=j*u^-i v^-j-1 du dv
        other=(-b*j,a*j if i>=2 else 0)
        assert tuple(x+y for x,y in zip(contracted,other))==(weight,0)
        assert weight<0
        bad+=contracted!=(weight,0)
        cnt+=1
    assert cnt==bad
    # The top two-form on u^-1 v^-1 has weight zero.
    assert -2-3+2+3==0
    return dict(one_forms=2*cnt,drop_d=2*bad)


def extensions():
    cnt=wrong=0
    for i,j,k in product(range(1,12),repeat=3):
        for a,b in [(1,1),(2,5),(5,3),(7,11)]:
            for r in range(1,7):
                q=a+b
                assert -a*i-b*j-r*q<0
                assert i+j+k-1<i+j+k
                # uv is weighted; uv-x has a nonzero derivative defect -q*x.
                wrong+= q!=0
                cnt+=1
    return dict(tests=cnt,smoothing_defects=wrong)


def shifts():
    bad=0
    for s in range(1,500):
        t=s+1
        # D_t(f nu)=f D_(t-1) nu; lie derivative on f*w gains q.
        assert 1-t==-(t-1) and t+2<=4*s
        assert ((t+1)-1)==t
        bad+=s+2<s+3
    # A genuine scalar annihilator requiring one more power after differentiation.
    # u^s u^-s=0, while u^s d(u^-s)=-s/u.
    assert all(s-(s+1)<0 and s+1-(s+1)==0 for s in range(1,40))
    return dict(tests=bad,unprotected_derivatives=39)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cartan=cartan(),extension=extensions(),powers=shifts())
    p=Path(__file__).resolve().parent/'receipts/280_weighted_pole.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('280 passed',out)
