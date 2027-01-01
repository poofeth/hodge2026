#!/usr/bin/env python3
"""Arithmetic of the Hilbert function argument for a slice of the degeneracy scheme."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def first_diff(h):return [h[0]]+[b-a for a,b in zip(h,h[1:])]


def rise(c,i):
    result=0
    for j in range(i,0,-1):
        if not c:break
        m=j
        while comb(m+1,j)<=c:m+=1
        c-=comb(m,j)
        result+=comb(m+1,j+1)
    assert not c
    return result


def gen():
    # All binary monomial staircases of width at most six and height at most seven.
    def descend(prefix=(),bound=7):
        if prefix:yield prefix
        if len(prefix)<6:
            for j in range(1,bound+1):yield from descend(prefix+(j,),j)
    return descend()


def counts(shape):
    a=[0]*(len(shape)+shape[0]-1)
    for i,m in enumerate(shape):
        for j in range(m):a[i+j]+=1
    while not a[-1]:a.pop()
    return a


def numerical(a,D):
    n=sum(a)
    T=len(a)-1
    m=next(j for j,z in enumerate(a+[0]) if j and z<=j)
    assert m*(m+1)<=2*n
    assert all(a[i+1]<=a[i] for i in range(m,T))
    assert all(a[i+1]<=rise(a[i],i) for i in range(1,T))
    if D<=T:
        assert m<=D and all(a[i+1]<a[i] for i in range(D,T))
        assert T<=D+a[D]-1<=D+n//(D-m+1)-1
    wt=sum(i*z for i,z in enumerate(a))
    h=0
    for i in range(T+1):
        h+=a[i]
    assert h==n and wt==sum(n-sum(a[:j+1]) for j in range(T+1))
    for j in range(m,T+1):
        before=sum(a[:j])
        assert 2*wt<=2*(j-1)*before+(j+T)*(n-before)
        assert before*(T-j+2)<=n*(j+T)-2*wt
    return m,T,wt


def small():
    num=tests=0
    for q in gen():
        a=counts(q)
        # A monomial ideal is generated in the degrees of its outside corners.
        D=max([len(q),q[0]]+[i+x for i,x in enumerate(q) if i and x<q[i-1]])
        m,T,wt=numerical(a,D)
        num+=1
        tests+=max(0,T-m+1)
        assert wt==sum(sum(i+j for j in range(v)) for i,v in enumerate(q))
    for i in range(1,33):
        assert all(rise(j,i)==j for j in range(i+1))
        assert rise(i+1,i)==i+2
    return dict(staircases=num,prefix_bounds=tests,constant_ranges=32)


def rectangles():
    out=[]
    for r,d in product((1,2,5,9),(33,121,511)):
        a=counts((d,)*r)
        m,T,wt=numerical(a,d)
        n=d*r
        assert wt*2==n*(d+r-2)
        g=wt-n+1
        assert 2*g==(r+d-4)*r*d+2
        j0=2*r+3
        linear=sum(a[:j0+1])
        assert linear==(j0+1)*r-r*(r-1)//2
        # A larger curve requires a strictly larger degree-j0 Hilbert function.
        assert linear<(j0+1)*(r+1)-(r+1)*r//2
        out.append(dict(degree=r,d=d,m=m,last=T,n=n,genus=g,first_moment=wt))
    return out


def faults():
    # A length n row held above degree D without a generating-degree test.
    D=20
    bad=[1]*(2*D)
    assert all(bad[i+1]<=rise(bad[i],i) for i in range(1,len(bad)-1))
    try:numerical(bad,D)
    except AssertionError:pass
    else:raise AssertionError('persistence missing')
    # A square has the same length as a row but a much smaller first moment.
    c=25;d=c*c
    square=counts((c,)*c);row=counts((d,))
    _,_,w0=numerical(square,d);_,_,w1=numerical(row,d)
    assert sum(square)==sum(row)==d
    assert 2*w0<d*(d-3)<=2*w1
    # An artificial increase loses the prefix inequality.
    def prefix(a,j):
        n=sum(a);wt=sum(i*z for i,z in enumerate(a));T=len(a)-1
        return n*(j+T)-2*wt-sum(a[:j])*(T-j+2)
    assert prefix([1]*10,1)==0 and prefix([1]*9+[3],1)<0
    return dict(stalled_plateau=True,square_vs_row=[w0,w1],increased_tail=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertion tests')
    data=dict(small=small(),complete_intersections=rectangles(),faults=faults())
    f=ROOT/'receipts/144_growth.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('144 passed',data['small'],data['faults'])
