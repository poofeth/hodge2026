#!/usr/bin/env python3
"""Signed ranks, one-sided slope tails and the degree-four bound."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def lap(d):
    return {j:d.get(j-1,0)-2*d.get(j,0)+d.get(j+1,0)+5*int(j==0)
            for j in range(min(d)-1,max(d)+2)}


def moments(m,k):
    return sum(v*j**k for j,v in m.items())


def tail(m,t):
    # Call or put. Both give the same values on the centered excess.
    a=sum(v*max(j-t,0) for j,v in m.items())-5*max(-t,0)
    b=sum(v*max(t-j,0) for j,v in m.items())-5*max(t,0)
    assert a==b
    return a


def bound(t,y):
    assert y>0
    return t+y/4 if t>=0 else (-t+y)/4


def outward(d,full):
    for j,v in sorted(d.items()):
        if v<=0 or (full and j in [-1,0]):continue
        u=d.get(j+(1 if j>=0 else -1),0)
        if (v+u>0 if full else v+u>=0):
            return j
    raise AssertionError(d)


def check(d,full):
    assert any(d.values()) and sum(d.values())==0
    m=lap(d)
    assert [moments(m,i) for i in range(3)]==[5,0,0]
    assert moments(m,3)==6*moments(d,1)
    assert moments(m,4)==12*moments(d,2)
    assert all(tail(m,t)==d.get(t,0) for t in range(min(m),max(m)+1))
    j=outward(d,full)
    t=j+(F(1,2) if j>=0 else -F(1,2))
    q=tail(m,t)
    if full:
        assert moments(m,3)==moments(m,4)==0
        assert q>=F(1,2) and j not in [0,-1] and bound(t,q)>=F(3,4)
    else:
        assert q>=0
        # If the midpoint is zero test the positive side limit.
        assert q>0 or d[j]>0
        assert bound(t,q if q else F(1,10**6))>=F(3,8)
    return m


def enumerate_rows():
    n=r=0
    for b in product(range(-2,3),repeat=5):
        a=b+(-sum(b),)
        if not any(a) or abs(a[-1])>3:continue
        d=dict(zip(range(-3,3),a))
        check(d,False)
        n+=1
    for a in product(range(-2,3),repeat=4):
        if not any(a):continue
        d={j:0 for j in range(-3,4)}
        for i,v in zip(range(-3,1),a):
            for k,c in enumerate([1,-3,3,-1]):
                d[i+k]+=v*c
        check(d,True)
        r+=1
    return dict(second_only=n,through_fourth=r)


def sharp():
    d={-2:1,-1:-3,0:3,1:-1}
    m=check(d,True)
    assert m=={-3:1,-2:-5,-1:10,0:-5,1:5,2:-1}
    V={F(3,4):4,F(-3):1}
    # All break points prove the two polygon inequalities everywhere.
    x=sorted(set(m)|set(V)|{0})
    for t in x:assert tail(m,t)<=tail(V,t)
    assert tail(m,0)==tail(V,0)==3
    bad={F(749,1000):4,F(-2996,1000):1}
    assert tail(bad,0)<tail(m,0)
    assert bound(F(-5,2),tail(m,F(-5,2)))==F(3,4)
    # There is no sharpness inference for actual monads from the polygon alone.
    return dict(indices=list(m),signed_ranks=list(m.values()),tails=list(d.values()),
                comparisons=len(x),lower='3/4',smaller_rejected=True)


def offsets():
    d={-2:1,-1:-3,0:3,1:-1}
    m=lap(d)
    # Replace each copy by rank two with symmetric internal slope offsets.
    data={}
    for k,v in m.items():
        for sign in (-1,1):
            data[F(k)+sign*F(49,100)]=v
    assert sum(data.values())==10
    def call(t):
        return sum(v*max(j-t,0) for j,v in data.items())-10*max(-t,0)
    tests=0
    for j in range(-4,4):
        t=j+F(1,2)
        assert call(t)==2*tail(m,t)
        tests+=1
    # A block straddling its midpoint can spoil the exact value.
    t=F(3,2)
    data[F(249,100)]+=1;data[F(151,100)]+=1
    data[F(251,100)]=-1;data[F(149,100)]-=1
    assert call(t)!=2*tail(m,t) and sum(data.values())==10
    return dict(inside_tests=tests,straddling_detected=True)


def monad_fault():
    # A direct linear example of beta(alpha) with both maps of full rank.
    A=[[1,0],[0,1],[0,0],[0,0],[0,0]]
    B=[[0,0,1,0,0],[0,0,0,1,0]]
    def comp():
        return [[sum(x*y for x,y in zip(v,w)) for w in zip(*A)] for v in B]
    assert comp()==[[0,0],[0,0]]
    B[0][1]=1
    assert comp()==[[0,1],[0,0]]
    # A pair of maximal rank with nonzero product cannot define rank-one cohomology.
    return True


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(rows=enumerate_rows(),sharp=sharp(),offsets=offsets(),product_error=monad_fault())
    p=HERE/'receipts/124_tails.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('124 passed',out)
