#!/usr/bin/env python3
"""Fixed divisors forced by an ordered presentation of the rank-four class."""
import json
from pathlib import Path
from itertools import product
from collections import defaultdict

ROOT=Path(__file__).resolve().parent


def interleaved(s):
    p=s+4;q=2*s+3
    a=2*(p+31+s)+1
    # Derive the signed lists from each of the 4-fold finite differences.
    rows=[(0,-s)]
    rows.extend((-i,s*(-1)**(i.bit_count()+1)) for i in range(1,32))
    rows.append((0,5))
    for j in range(1,q+1):
        base=a*(15*q+j)
        for i in range(16):
            k=-base*i
            sign=(-1)**i.bit_count()
            if j<=p:rows.extend([(k+j,sign),(k,-sign)])
            else:rows.extend([(k,sign),(k-31-j+p,-sign)])
    z=defaultdict(int)
    for i,m in rows:z[i]+=m
    u=-min(z)+1
    z[-u]-=1
    return {i:m for i,m in z.items() if m},u


def verify(z,u):
    assert sum(z.values())==4
    assert all(sum(m*i**j for i,m in z.items())==-(-u)**j for j in range(1,5))
    p,m2,m3=[sum(m*i**j for i,m in z.items() if i>0) for j in range(1,4)]
    assert p>0 and m2>0 and m3>0
    # Positive side. The injection must be triangular at the generic point.
    n=0
    for i in sorted((j for j in z if j>0),reverse=True):
        n+=z[i]
        assert n>=0
    # Negative side, in increasing distance from zero.
    r=n+z.get(0,0)-4
    a=0;D=0;prev=0;gap=None;sum2=sum3=sum4=0
    for x in sorted(-j for j in z if j<0):
        assert r>=0
        if r==0 and gap is None:gap=prev
        if gap is None:a+=r*(x-prev)
        else:D+=r*(x-prev)
        sum2+=r*(x*x-prev*prev)
        sum3+=r*(x**3-prev**3)
        sum4+=r*(x**4-prev**4)
        prev=x
        r+=z[-x]
    assert r==0 and gap is not None
    assert sum2==u*u+m2 and sum3==u**3-m3
    assert sum4==u**4+sum(m*i**4 for i,m in z.items() if i>0)
    assert a+D+p==u
    assert sum(m for j,m in z.items() if j<-gap)==0
    assert D==sum(j*m for j,m in z.items() if j<-gap)
    assert gap<=a and D>3*p
    # Evaluate the quadratic at its minimum analytically, without rounding.
    jac=4*D*(u**3-a**3-m3)-3*(u*u-a*a+m2)**2
    weak=(u-a)**3-4*p*(u*u+u*a+a*a)
    assert 0<=jac<weak*(u-a)
    assert weak>0
    return dict(u=u,p=p,core=a,first_gap=gap,fixed_divisor=D,minimum_numerator=jac)


def packets(p,steps,offset):
    # Step function on x, with +1 on [0,u) and a disjoint signed 4th difference.
    u=sum(steps)+offset
    z=defaultdict(int,{0:5,-u:-1})
    for i in range(16):
        l=-p+sum(steps[j] for j in range(4) if i>>j&1)
        sign=(-1)**i.bit_count()
        z[-l]+=sign
        z[-l-p]-=sign
    return {i:m for i,m in z.items() if m},u


def cases():
    total=nonzero=0
    for p,j,k,l,m,q in product(range(1,6),range(4),range(3),range(3),range(3),range(2)):
        steps=[]
        for gap in (j,k,l,m):steps.append(sum(steps)+p+gap)
        info=verify(*packets(p,steps,q))
        assert info['p']==p and info['first_gap']==j and info['core']==j
        total+=1
        nonzero+=int(info['core']>0)
    return dict(tests=total,interior=nonzero)


def faults():
    # The continuous weak inequality allows D=3p at a=0. Any positive
    # width or positive higher moment excludes that endpoint.
    for p in range(1,18):
        u=4*p;a=0;D=3*p
        assert (u-a)**3==4*p*(u*u+u*a+a*a)
        assert 4*D*(u**3-a**3-p**3)<3*(u*u-a*a+p*p)**2
    # The moment identities alone admit negative intermediate ranks.
    z,u=packets(3,[3,3,3,3],1)
    assert all(sum(m*i**j for i,m in z.items())==-(-u)**j for j in range(1,5))
    try:verify(z,u)
    except AssertionError:pass
    else:raise AssertionError('negative rank undetected')
    # Changing the last entry does not change the generic matching rank.
    z,u=interleaved(3);z[-u-1]=z.pop(-u)
    try:verify(z,u)
    except AssertionError:pass
    else:raise AssertionError('moved entry undetected')
    return dict(endpoint=17,overlap=True,moved_entry=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    rows=[]
    for s in (1,3,5,17,48):
        z,u=interleaved(s)
        a=verify(z,u)
        assert a['p']==(s+4)*(s+5)//2 and a['fixed_divisor']==u-a['p']
        r=sum(m for m in z.values() if m>0)
        assert r==16*s+15*(2*s+3)+s+4
        rows.append(dict(s=s,target=r,**a))
    data=dict(interleaved=rows,packets=cases(),faults=faults())
    f=ROOT/'receipts/147_divisor_gap.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(data,indent=2)+'\n')
    print('147 passed',data['packets'],rows[3])
