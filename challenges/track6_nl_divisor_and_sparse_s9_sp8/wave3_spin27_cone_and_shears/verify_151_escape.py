#!/usr/bin/env python3
"""Chern identities, the large transverse eigenvalue, and the bounded line test."""
import json
from fractions import Fraction as F
from itertools import product
from math import factorial,comb
from pathlib import Path
from random import Random

ROOT=Path(__file__).resolve().parent


def elementary(x,n=4):
    e=[1]+[0]*n
    for a in x:
        for j in range(n,0,-1):e[j]+=a*e[j-1]
    return [F(v,comb(len(x),i)) for i,v in enumerate(e)]


def multiply(x,y):
    return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(5)]


def invert(z):
    assert z[0]==1
    v=[1]
    for i in range(1,5):v.append(-sum(v[j]*z[i-j] for j in range(i)))
    return v


def exp(a):return [F(a**i,factorial(i)) for i in range(5)]


def chern(ch):
    v=[F(1)]
    for j in range(1,5):
        v.append(sum((-1)**(i-1)*factorial(i)*ch[i]*v[j-i] for i in range(1,j+1))/j)
    return v


def line(j):return [1,j,0,0,0]


def characters():
    tests=0
    for r,k,q,z,w in product((1,32,153),(1,2,10),(1,8,100),(0,3,-1),(-7,0,1,25,137)):
        R=r-k;U=R+q
        original=[5,0,z,0,0]
        ct=[x-y for x,y in zip([8,0,0,0,0],multiply(original,exp(-k)))]
        c=chern(ct)
        assert c==[1,5*k,15*k*k+z,35*k**3+7*k*z,70*k**4+28*k*k*z+F(z*z,2)]
        d=[a+b+c0-e for a,b,c0,e in zip(ct,exp(U),exp(R-w),exp(U-w))]
        D=chern(d)
        assert D==multiply(c,multiply(multiply(line(U),line(R-w)),invert(line(U-w))))
        alpha=U-w
        assert D[1]==r+4*k
        assert D[2]==c[2]+5*k*R-q*w
        assert D[3]==c[3]+R*c[2]+q*w*(alpha-5*k)
        assert D[4]==c[4]+R*c[3]-q*w*(alpha**2-5*k*alpha+c[2])
        if w:
            assert D[2]!=c[2]+5*k*R+q*w
        tests+=1
    return tests


def directional():
    rng=Random(126)
    checks=0
    for n in (4,8,16):
        for _ in range(45):
            U=rng.randrange(1,100)
            x=[rng.randrange(-200,50) for i in range(n)]
            w,e2=elementary(x,2)[1:]
            tot=U*w-e2
            local=[]
            for j in range(n):
                a,b=elementary(x[:j]+x[j+1:],2)[1:]
                local.append(U*a-b)
                # Eliminate the full second moment and compare each omitted direction.
                s=sum(x);m=F(n-2,2)
                poly=x[j]**2+(m*U-s)*x[j]+F(U*s,2)
                assert poly==comb(n,2)*tot-comb(n-1,2)*local[-1]
                checks+=1
            assert sum(local)==n*tot
    return checks


def escape():
    rows=[]
    for U in (10,50,500,1000):
        # This list satisfies the two leading size constraints from c_3
        # and c_2^2, including the full set of omitted eigenvalue tests.
        L=U**4;k=q=1
        r=U+k-q;R=r-k
        x=[-L]+[F(U,2)]*15
        w,v,z=elementary(x,3)[1:]
        c2,c3,c4=15,35,70
        square=(c2+5*k*R)**2-2*(c2+5*k*R)*q*w+q*q*v
        d3=c3+c2*R+q*((U-5*k)*w-v)
        d4=c4+c3*R-q*((U**2-5*k*U+c2)*w+(-2*U+5*k)*v+z)
        norm=d4/(q*U**2*abs(w))
        assert v==U*w-F(U**2,4)
        assert z==F(3,4)*w*U**2-F(U**3,4)
        if U>=50:
            assert d3>0 and square>(r+4*k)*d3 and d4<0
            assert abs(norm+F(1,4))<F(5,U)
        rows.append(dict(U=U,scale=L,second=str(v/(U*w)),third=str(z/(U*U*w)),
                         fourth_normalized=str(norm),fourth_negative=d4<0))
    # Scalar directional test permits a list with zero averaged error and
    # nonzero directional errors.
    a=[-7]+[F(1,4)]*15
    b,c=elementary(a,2)[1:]
    scale=b/c
    a=[scale*x for x in a]
    b,c=elementary(a,2)[1:]
    assert b==c
    assert len({tuple(elementary(a[:i]+a[i+1:],2)) for i in range(16)})>1
    assert any(t[1]!=t[2] for t in (elementary(a[:i]+a[i+1:],2) for i in range(16)))
    return rows


def exact_line():
    # A solution with negative sum would have negative and positive roots;
    # even replacing the positive root by 1/2 cannot make the sum large enough.
    neg=[]
    for j in range(1,17):
        assert F(15-j,2)<=7
        neg.append([j,str(F(15-j,2))])
    # At zero and identity the projected class vanishes; elsewhere among
    # binary projectors its value is strictly positive.
    for j in range(17):
        m,e2=elementary([1]*j+[0]*(16-j),2)[1:]
        assert m-e2==F(j*(16-j),16*15)
    return neg


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    data=dict(characters=characters(),directional=directional(),escape=escape(),multiplicities=exact_line())
    f=ROOT/'receipts/151_escape.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('151 passed',data['characters'],data['directional'],data['escape'][-1])
