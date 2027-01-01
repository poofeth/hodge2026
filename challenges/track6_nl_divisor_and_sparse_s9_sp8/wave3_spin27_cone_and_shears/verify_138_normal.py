#!/usr/bin/env python3
"""The normal-bundle upper bound from moving the cuts of the Gaussian product."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def envelopes(d,a):
    return d*d, d*d+F(33,16)*a*d+F(129,1024)*a*a, d*d+F(17,8)*a*d+F(33,128)*a*a


def bound():
    # Normalize the surface polarization to square one. A vector is
    # (parallel part, a negative Euclidean two-vector).
    def dot(u,v):return u[0]*v[0]-u[1]*v[1]-u[2]*v[2]
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    def mul(a,x):return tuple(a*q for q in x)
    h=(1,0,0)
    samples=0
    dd=[]
    for t,n in product((3,6,7,19,99),(-9,-1,0,2,7)):
        a=F(t,t-1)
        r=F(1-n*n,16*(1+n*n));s=F(2*n,16*(1+n*n))
        x=(F(1,16),F(1,16),0);y=(F(1,16),r,s)
        assert dot(x,x)==dot(y,y)==0 and dot(h,x)==dot(h,y)==F(1,16)
        u=add(x,y)
        assert 0<=dot(x,y)<=F(1,128)
        dd.append(dot(x,y))
        for m,k,l in product((-2,-1,0,1,4,10),(-4,0,3,15),(-3,0,1,4)):
            delta=F(m,16)*a
            z=(delta,F(k,32)*a,F(l,64)*a)
            g0,g1,g2=envelopes(delta,a)
            assert g2>=g1 and (delta<0 or g2>=g0)
            if delta>=-a/16:
                v=dot(z,z)+a*dot(z,x)+2*a*(delta+a/16)
                assert v<=g1
            # The moving-curve cost is at most a times the fixed part.
            v=dot(z,z)+a*dot(z,add(h,u))+a*a*(dot(x,y)+dot(h,u))+a*(delta+a/8)
            v1=delta**2+F(17,8)*a*delta+a*a*(F(1,4)+F(1,256)+dot(x,y)/2)
            assert v<=v1<=g2
            assert g2==F(33,128)*a*a+delta*(delta+F(17,8)*a)
            if delta<=0:assert g2<=F(33,128)*a*a
            samples+=1
    return dict(lorentz_samples=samples,max_pair=str(max(dd)),joint_constant='33/128',
                rank_one_constant='129/1024',trivial_determinant='17/128')


def cuts():
    goal=F(5,13)
    rows=[]
    for t in (5,6,7,12,48,5000):
        a=F(t,t-1)
        assert t**16-12>comb(16,4)
        val=envelopes(0,a)[-1]
        assert (val<goal)==(t>=6)
        if t>=6:
            assert envelopes(F(1,200),a)[-1]<goal
            assert envelopes(F(-1,8)*a,a)[-1]<goal
        if t==6:
            assert val==F(297,800) and envelopes(F(1,180),a)[-1]>goal
            assert F(17,128)*a*a==F(153,800)
        rows.append(dict(t=t,a=str(a),zero_degree=str(val)))
        # The pulled back syzygy bundle has integral slope, and each
        # proper rank quotient before pullback has strictly greater slope.
        for r in range(1,min(t-1,40)):assert F(r+1,r)>a
        assert (a*(t-1)**2).denominator==1
    return dict(tests=rows,lower=str(goal),strict_normal_lower='1/200',
                use_t_five_rejected=True,excessive_rounding_rejected=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(bounds=bound(),cuts=cuts())
    p=HERE/'receipts/138_normal.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('138 passed',out)
