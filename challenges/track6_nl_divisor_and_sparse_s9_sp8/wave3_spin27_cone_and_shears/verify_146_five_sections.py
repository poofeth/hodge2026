#!/usr/bin/env python3
"""Numerical character and residual calculations for the five-section criterion."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def line(k):return [F(k**j,factorial(j)) for j in range(5)]
def mul(a,b):return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(5)]
def add(a,b,c=1):return [x+c*y for x,y in zip(a,b)]


def fixture(s,k,b,e):
    z=-F(8*b,5*e**2)
    v=[5,0,z,0,0]
    L=s+5*k
    dual=add(mul(v,line(-k)),line(s),-1)
    j=add([5,0,0,0,0],dual,-1)
    assert j[:2]==[1,L]
    scheme=add(line(0),mul(j,line(-L)),-1)
    assert scheme[:2]==[0,0]
    assert scheme[2]==5*k*s+15*k*k+z
    assert scheme[3]==-F(5,2)*k*s*s-F(55,2)*k*k*s-55*k**3-z*(s+6*k)
    assert scheme[2]>0
    # The expected ch of the quotient on the divisor after no residual remains.
    q=add(j,line(s),-1)
    assert q==add([5,0,0,0,0],mul(v,line(-k)),-1)
    assert q[:3]==[0,5*k,-z-F(5,2)*k**2]
    assert add([5,0,0,0,0],q,-1)==add(dual,line(s))
    wrong=add(j,line(s-1),-1)
    assert wrong[2]-q[2]==s-F(1,2)
    return scheme


def slice():
    count=0
    for k,b,e,N in product((1,2,8),(0,1,7),(1,5),(1,3,11)):
        rows=[]
        for d in (121,122,123,124):
            s=d*N+(N-1)
            w=fixture(s,k,b,e)
            sample=mul(w,add(line(0),line(-N),-1))
            K=12*6
            chi=sample[4]-F(K,2*e)*sample[3]
            n=N*sample[3]
            assert n==N*N*w[2]
            rows.append([n,chi,w[4]])
            count+=1
        delta=5*k*N**3
        assert all(b[0]-a[0]==delta for a,b in zip(rows,rows[1:]))
        assert all(a[1]-2*b[1]+c[1]==-delta for a,b,c in zip(rows,rows[1:],rows[2:]))
        assert rows[3][2]-3*rows[2][2]+3*rows[1][2]-rows[0][2]==delta
    return dict(characters=count,slice_factor=5)


def residual():
    tests=0
    for degree in range(1,61):
        # Fixed ch_3(O_R(s)) after restriction to a curve gives
        # a fixed Euler characteristic of O_curve(s).
        genus_upper=(degree-1)*(degree-2)//2
        moment=sum(range(degree))
        assert 1-degree+moment==genus_upper
        for fixed_chi in (-100,0,1,1000):
            cap=(fixed_chi+genus_upper-1)//degree
            assert 1-fixed_chi+cap*degree<=genus_upper
            assert 1-fixed_chi+(cap+1)*degree>genus_upper
            tests+=1
    # A wrong sign in twisting gives no contradiction at large s.
    assert 1-500*10<(10-1)*(10-2)//2
    return dict(tests=tests,wrong_twist_admitted=True)


def divisor_model():
    out=[]
    for u,k in [(43,1),(273,3),(2901,12)]:
        s=u-k;L=s+5*k
        # Generic resolution when b=0. Five sections of O(k)^5
        # have determinant degree 5k. Account also for a column of degree -s.
        terms=[L-5*k]+[L+k]*5
        assert terms[0]==s and min(terms[1:])>L
        # Q is the difference of two five-tuples and has no s dependence.
        Q=add([5,0,0,0,0],[5*z for z in line(-k)],-1)
        I=add(mul(Q,line(-L)),line(-5*k))
        assert add(line(0),I,-1)==fixture(s,k,0,1)
        out.append(dict(u=u,k=k,line=s,fixed_divisor=5*k,rank=5))
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertion checks')
    data=dict(slices=slice(),residual=residual(),models=divisor_model())
    f=ROOT/'receipts/146_five_sections.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('146 passed',data)
