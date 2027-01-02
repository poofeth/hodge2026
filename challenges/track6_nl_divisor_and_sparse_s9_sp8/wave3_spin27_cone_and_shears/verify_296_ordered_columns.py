#!/usr/bin/env python3
"""Ordered split blocks with arbitrarily separated twists."""
from fractions import Fraction as Q
from itertools import product
from math import ceil,comb,floor,isqrt
from pathlib import Path
from random import Random
import json


def C(x):
    return Q(max(x+1,0)*max(x+2,0),2)


def widths():
    rng=Random(296)
    n=signed=heur=0
    for s,r,p,D in product([1,2,7,24],[2,3,5,17],[2,14],[0,1,17,10**25]):
        c=6
        v=[rng.randrange(-20,21)for _ in range(s*r-1)]
        v+= [-sum(v)]
        v[0]+=10**75
        v[1]-=10**75
        a=sorted([x-c for x in v],reverse=True)
        b=[Q(sum(a[j:j+s]),s)for j in range(0,len(a),s)]
        assert sum(b)==-r*c
        w=c+1+isqrt(16*(20*r)**p*D//s)
        if (w-c-1)**2*s<16*(20*r)**p*D:w+=1
        t=[w-floor(x)for x in b]
        m=sum(t)
        assert r*(w+c)<=m<r*(w+c+1)<=2*r*w
        N=3*m+4
        assert N<=10*r*w
        small=comb(w//2+p,p)
        big=comb(N+p-1,p)
        assert big<=(20*r)**p*small
        assert (Q(s*w*w,8)-D)*small>D*big
        for i,y in enumerate(b):
            k=t[i]-w//2
            block=sum(C(x+k)for x in a[s*i:s*(i+1)])
            assert block>=s*C(y+k)>=Q(s*w*w,8)
            if i:
                heuristic=sum(C(x+k) for x in a)-i*s*C(a[0]+k)
                heur+=heuristic<Q(s*w*w,8)
        signed+=sum(map(abs,t))>m
        n+=1
    assert n==signed and heur
    return dict(cases=n,unsigned=signed,coarse_bound_fails=heur)


def greedy():
    # Homogeneous degrees vary by row. Select outside the pivot span at each step.
    rng=Random(1456)
    trials=lost=0
    for r in [2,3,5,17]:
        for _ in range(100):
            pivots=set();degrees=[]
            choices=[]
            for i in range(1,r+1):
                row=rng.sample(range(r),i)
                new=next(j for j in row if j not in pivots)
                choices.append(row[0])
                degrees.append(rng.randrange(6))
                pivots.add(new)
            assert len(pivots)==r and sum(degrees)<=5*r<3*(10*r)+4
            lost+=len(set(choices))<r
            trials+=1
    assert lost
    return dict(trials=trials,arbitrary_first_fails=lost)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(widths=widths(),greedy=greedy())
    path=Path(__file__).resolve().parent/'receipts/296_ordered_columns.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('296 passed',out)
