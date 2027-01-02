#!/usr/bin/env python3
"""Explicit orders for the period-independent surface construction."""
from itertools import product
from math import isqrt
from pathlib import Path
import json

def sample(d,e,v,t,C,n):
    p=d-2; k=12*t if d==4 else 0
    q=d+7
    R=k//e+p*n*v+3
    u=q*R**2+C
    w=isqrt(u-1)+1
    assert (w-1)**2<u<=w*w
    K=k+p*n*v*e
    assert K+(2-R)*e<0 and (2*R-2)*e-K>0
    assert 2*w*e>K
    assert (w*w-q*R**2-C)>=0
    assert (w-1)**2-q*R**2-C<0
    # Using one less for R loses strict negativity.
    assert K+(3-R)*e>=0
    assert q-1<d+7
    return dict(d=d,theta_power=e,v=v,t=t,normal=n,initial_cost=C,
                R=R,w=w,unused=w*w-u,first=K+(2-R)*e,second=(2*R-2)*e-K)
def cases():
    cnt=0
    for d,e,v,t,C,n in product([4,16],[3,4,5,7],[1,7],[6,8],[0,123456],[2,10,30,100]):
        sample(d,e,v,t,C,n)
        cnt+=1
    return dict(tests=cnt,examples=[sample(d,3,2,6,0,8)for d in (4,16)])
def powers():
    for p in (2,14):
        for n in range(2,101):
            ex=[n-1]*p
            assert sum(ex)==p*(n-1)
            assert max(ex)<n
            # At the next total degree at least one exponent is n.
            assert (sum(ex)+1+p-1)//p==n
    return 2*99
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cost=cases(),cofinal=powers())
    f=Path(__file__).resolve().parent/'receipts/214_rectangular.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('214 passed',out)
