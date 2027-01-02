#!/usr/bin/env python3
"""Corank Euler correction and explicit complete intersection matrices."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import json


def exp(a):return [F(a**i,factorial(i))for i in range(5)]
def sign(v):return [x*(-1)**i for i,x in enumerate(v)]
def mul(v,w):return [sum(v[i]*w[j-i]for i in range(j+1))for j in range(5)]
def sub(v,w):return [a-b for a,b in zip(v,w)]


def formula(delta):
    m=delta[1]
    assert delta[0]==0
    a=sub(exp(m),exp(0))
    b=sub(exp(-m),exp(0))
    res=[x+y+z for x,y,z in zip(a,b,mul(sign(delta),delta))]
    assert not any(res[:4])
    assert res[-1]==m**4/12+delta[2]**2-2*m*delta[3]
    M,c,d=delta[1:4]
    c2=M*M/2-c
    c3=M**3/6-M*c+2*d
    assert res[-1]==c2*c2-M*c3
    return res[-1]


def curves():
    count=bad=0;sample=[]
    for b in range(1,26):
        for a in range(1,2*b):
            c=2*b-a
            # O(-a)+O(-b) -> O+O(b-a), off-diagonal both degree b.
            x=sub(exp(0),exp(-a))
            y=sub(exp(b-a),exp(-b))
            p=formula([u+v for u,v in zip(x,y)])
            d=a*b*c;m=2*b
            chi2=(5-a-b-c)*d
            assert chi2%2==0
            assert p==chi2+(2*m-5)*d==b*d
            bad+=p!=(2*m-5)*d-chi2
            count+=1
            if (a,b)in ((1,1),(2,3),(5,4)):sample.append([a,b,c,d,chi2//2,int(p)])
    assert bad
    return dict(tests=count,euler_sign_faults=bad,examples=sample)


def bounds():
    checks=bad=0
    for a in product(range(-3,3),repeat=5):
        m=-sum(a)
        if m<=0:continue
        s=sum(j*j for j in a)
        v=sum(j**3 for j in a)
        assert v*v<=s**3
        # Use the virtual polar part and add the two terms containing Z.
        delta=[v0-sum(F(z**k,factorial(k))for z in a) for k,v0 in enumerate((5,0,0,0,0))]
        a0=formula(delta)
        assert a0==F(m**4,12)+F(s*s,4)+F(m*v,3)>=0
        correction=F(8*s,5)+F(176,65)
        assert a0+correction>0
        if s>=4*m*m:
            assert (a0+correction)*12>=s*s
        bad+=a0!=F(m**4,12)+F(s*s,4)-F(m*v,3)
        checks+=1
    assert bad
    return dict(tests=checks,cubic_sign_faults=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(curves=curves(),bounds=bounds())
    path=Path(__file__).resolve().parent/'receipts/252_corank_curve.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('252 passed',out)
