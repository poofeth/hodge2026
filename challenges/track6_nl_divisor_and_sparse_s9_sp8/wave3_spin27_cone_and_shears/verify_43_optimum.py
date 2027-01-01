#!/usr/bin/env python3
"""Determine the unique best axial shift for the independent Gaussian input."""
from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def trim(v):
    while v and v[-1]==0:
        v.pop()
    return v


def plus(a,b,c=1):
    z=a[:]+[0]*max(0,len(b)-len(a))
    for i,v in enumerate(b):z[i]+=v*c
    return trim(z)


def scale(a,c):
    return trim([x*c for x in a])


def mul(a,b):
    x=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):x[i+j]+=u*v
    return trim(x)


def der(x):
    return [v*i for i,v in enumerate(x)][1:]


def val(p,u):
    x=0
    for k in p[::-1]:x=x*u+k
    return x


def gaussian():
    f=[Q(0)]*9
    g=[Q(0)]*7
    for i in range(9):
        m=prod(Q(2*(12-j),15-2*j) for j in range(i))
        h=Q(m*factorial(16),factorial(16-2*i))
        w=h*(2*i)*(16-2*i)/10752
        for j in range(9-i):
            r=Q(-14,11)**j/(factorial(i)*factorial(j))
            f[8-i-j]+=r*h*Q(factorial(16-2*i),factorial(16-2*i-2*j))
            if i+j<=7 and i:
                g[7-i-j]+=r*w*Q(factorial(14-2*i),factorial(14-2*i-2*j))
    return f,g


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    f,g=gaussian()
    assert min(f)>0 and min(g)>0 and f[8]==g[6]==1
    t=plus(scale(der(f),2),[0]+scale(der(der(f)),4))
    h=plus(scale(mul(f,t),4),[0]+mul(der(f),der(f)),-15)
    k=scale(mul(f,g),960)
    y=plus(h,k,-Q(1,5))
    slope=plus(mul(der(y),k),mul(y,der(k)),-1)
    assert len(slope)==27
    assert min(slope[:18])>0 and max(slope[18:])<0
    a,b=Q(50),Q(51)
    assert val(slope,a)>0 and val(slope,b)<0
    for _ in range(96):
        x=(a+b)/2
        if val(slope,x)>0:a=x
        else:b=x
    assert val(slope,a)>0 and val(slope,b)<0
    assert min(y)>0
    lo=val(y,a)/val(k,b)
    hi=val(y,b)/val(k,a)
    earlier=Q(3538487,500000)**2
    v=val(y,earlier)/val(k,earlier)
    score=lambda x:4*(x+17)**2/(5*((x+6)**2+14*(x+6)+113))
    assert v<lo<hi<Q(179846513595,10**11)
    assert 0<hi-v<Q(1,10**13)
    assert score(hi)<Q(998979707613,10**12)<Q(99897970949,10**11)
    assert val(y,49)/val(k,49)<v and val(y,0)/val(k,0)<v
    wrong=plus(scale(mul(f,t),4),k,-Q(1,5))
    assert val(wrong,a)/val(k,a)>3
    data=dict(gaussian_mass=f,base_numerator=g,derivative_numerator=slope,
              positive_roots=1,squared_shift_bracket=[a,b],maximum_bracket=[lo,hi],
              old_value=v,maximum_projection_upper='0.998979707613',
              faults=['round shift to seven','drop centering'])
    p=ROOT/'receipts/43_optimum.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(data,default=str,indent=2)+'\n')
    print('43 axial Gaussian maximum passed',float(a),float(lo),float(score(hi)))


if __name__=='__main__':main()
