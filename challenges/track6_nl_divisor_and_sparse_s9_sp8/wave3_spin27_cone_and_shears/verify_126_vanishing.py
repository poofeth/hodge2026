#!/usr/bin/env python3
"""Numerical ingredients of a rank-five bound for H^1 in negative twists."""
from fractions import Fraction as F
from math import ceil, comb, factorial, isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def ceilroot(z):
    n=isqrt(int(z))
    return n+int(n*n<z)


def rr(t,e,b,n):
    return sum((-1)**(i+j)*comb(12,i)*comb(2,j)*(
        5*(e*(n-j)-t*i)**16-384*b*(e*(n-j)-t*i)**14)
        for i in range(13) for j in range(3))


def example(t,e,b,m):
    h=t**12*e**4*factorial(16)
    k=F(12*t,e)
    D=F(16*b,e**2)
    width=25*m*m
    for i in range(3):
        width=5*width+2*D/5
    expected=3125*m*m+F(992*b,5*e**2)
    assert width==expected
    assert b==0 or width>3125*m*m+F(991*b,5*e**2)
    w=ceilroot(width)
    assert w*w>=expected and (w==0 or (w-1)**2<expected)
    q=w+ceil(k)+4
    assert q>w+3 and q>k+w
    assert F(5,2)*(q-2)**2>=F(8*b,5*e**2)
    chi0=rr(t,e,0,0)//5
    assert chi0>0
    # Dualize using K_S = (k+2)H.
    n=q-2
    chi=5*chi0+F(5*h,2)*n*(n+2+k)-F(8*b*h,5*e**2)
    assert chi==rr(t,e,b,-n) and chi>0
    cap=5*(2*q+1)*(h*q+1)
    assert cap==5*(h*q*(2*q+1)+(2*q+1))
    if q<200:
        assert cap==sum(5*(h*(j+q)+1) for j in range(-q,q+1))
    assert cap>=chi
    return dict(t=t,e=e,b=b,M=str(m),volume=h,width_squared=str(width),
                w=w,q=q,surface_index=int(chi),upper=cap+q,
                after_subtraction=cap+q-int(chi))


def descent():
    # A simulated history with every nonzero step a strict drop.
    cases=0
    for n in range(37):
        a=list(range(n,-1,-1))+[0]*4
        assert all(x>y or x==y==0 for x,y in zip(a,a[1:]))
        assert a[n]==0
        if n:
            bad=[n]+a
            assert any(x==y>0 for x,y in zip(bad,bad[1:])) and bad[n]!=0
        cases+=1
    return cases


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    r=[example(*z) for z in [(3,3,1,0),(3,3,1,F(1,2)),(5,3,4,1),
                             (11,5,7,F(7,3)),(3,4,11811160064,3),(37,7,0,5)]]
    assert r[1]['upper']>r[0]['upper']
    out=dict(restriction=[3125,'992/5'],examples=r,drop_tests=descent())
    p=HERE/'receipts/126_vanishing.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('126 passed',r[0])
