#!/usr/bin/env python3
"""A smoothing and a persistent torsion line, and the two-part degree obstruction."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
# Monomials in x,y,z. z is the arc parameter.
x=(1,0,0);y=(0,1,0);z=(0,0,1)
def mon(t):return {t:1}
def add(*a):
    r={}
    for p in a:
        for k,v in p.items():r[k]=r.get(k,0)+v
    return {k:v for k,v in r.items() if v}
def mul(a,b):
    r={}
    for t,u in a.items():
        for s,v in b.items():
            k=tuple(i+j for i,j in zip(t,s))
            r[k]=r.get(k,0)+u*v
    return {k:v for k,v in r.items() if v}
def neg(p):return {k:-v for k,v in p.items()}
def central(p):return {k:v for k,v in p.items() if not k[2]}
def dim(n):return max(0,n+1)
def models():
    X,Y,Z=map(mon,(x,y,z))
    a=mul(X,X);b=add(mul(X,Y),Z)
    # The ideal (a,b) contains z^2, and maps to x(x,y) at z=0.
    assert add(mul(b,add(Z,neg(mul(X,Y)))),mul(a,mul(Y,Y)))==mul(Z,Z)
    assert central(b)==mul(X,Y)
    assert mul(Z,neg(mul(Y,Y)))!=mul(Z,Z)
    # A=(x,y,z), with two of three relations included in the middle module.
    u=(Y,neg(X),{});v=(Z,{},neg(X));w=({},Z,neg(Y))
    dot=lambda r:add(*(mul(p,q) for p,q in zip(r,(X,Y,Z))))
    for r in (u,v,w):assert not dot(r)
    for j in range(3):
        assert mul(X,w[j])==add(mul(Y,v[j]),neg(mul(Z,u[j])))
    assert tuple(map(central,w))==({},{},neg(Y))
    assert tuple(map(central,v))==({},{},neg(X))
    # Hilbert functions over k[x,y] with generators assigned their actual degrees.
    # Smoothing: two generators degree 2, one relation degree 4 on the center.
    # Persistent case: three generators degree 1, two relations degree 2.
    cnt=0
    for d in range(24):
        image=dim(d-1) if d>=2 else 0
        assert 2*dim(d-2)-dim(d-4)==image+int(d>=3)
        ideal=dim(d) if d>=1 else 0
        line=int(d>=1)
        assert 3*dim(d-1)-2*dim(d-2)==ideal+line
        assert line-int(d>=2)==int(d==1)
        if d>=3:assert 3*dim(d-1)-dim(d-2)>ideal+line
        cnt+=1
    return dict(degrees=cnt,vertical_length=1,arc_nilpotence=2)

def normal():
    # A general section of a two-plane with smaller evaluation on a singular stratum.
    data=[[2,2],[1,1],[0,1]]
    assert max(d-r for d,r in data)==0
    assert max(d-r for d,r in data+[[1,0]])==1
    tests=0
    for t in range(4,11):
        # The elliptic pencil trick needs positive degrees after each subtraction.
        assert t-3>0 and t-2>0 and 3-t<0
        for m in range(1,13):
            deg=3+t-m*t
            if m==1:assert deg>0
            else:assert deg<0 and 16-m>0
            tests+=1
    return dict(strata=data,koszul=tests,failed_at_three=(3-3==0))

def gaps():
    cnt=one=two=sign=0;lo=None
    for t,q,r,s,h in product((4,6,13,51),range(1,6),range(7),range(7),range(5)):
        if not r+s:continue
        e=12*t+1;k=F(12*t,e);eps=F(3,e)
        g1=F(r,5);g2=F(s,5)
        if not s and h:continue
        # h measures the nonnegative slack in c2(N(3 Theta)).
        aw=g2/q;av=(F(h,10)-eps*g2)/q
        lower=q*(av+g2)
        assert (q+eps)*(q*av+eps*g2)>=0
        assert lower>=(q-eps)*g2
        w=-aw-g1/q
        v=av+2*aw*g1/q+(g1/q)**2
        assert -q*w==g1+g2
        required=q*(v-q*w)
        assert required==lower+q*g1+(2*g1*g2+g1*g1)/q
        upper=k*g1-lower
        delta=required-upper
        assert delta>0
        assert delta>=(q-k)*g1+2*(q-eps)*g2
        # A wrong sign for the contribution of the part in the divisor
        # allows spurious solutions with empty first part.
        if required<=k*g1+lower:sign+=1
        one+=int(not r);two+=int(not s)
        lo=delta if lo is None else min(lo,delta)
        cnt+=1
    assert sign==one and two>0
    return dict(tests=cnt,all_inside=one,all_moving=two,wrong_sign_hits=sign,min_gap=str(lo))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(modules=models(),normal=normal(),gaps=gaps())
    f=ROOT/'receipts/164_inside.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('164 passed',out)
