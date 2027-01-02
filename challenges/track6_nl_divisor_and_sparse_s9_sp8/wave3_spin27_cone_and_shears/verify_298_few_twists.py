#!/usr/bin/env python3
"""Grouping by large slope gaps. Check shifts and the two exact-sequence losses."""
from itertools import product
from fractions import Fraction as Q
from pathlib import Path
from math import floor
import json


def groups():
    total=merged=0
    for u in [1,7,10**17]:
        for seq in product([0,1,2*u+2,2*u+3,10**30],repeat=4):
            x=[Q(3,7)];a=[0]
            for gap in seq:
                if gap>2*u+2:a.append(len(x))
                x.append(x[-1]-gap)
            a.append(5)
            c=Q(7,2)
            for i,j in zip(a,a[1:]):
                t=floor(c-x[i]-u)-1
                assert all(y-c+u+t<=-1 for y in x[i:])
                assert all(y-c-u+t>=-2 for y in x[:i])
                assert all(y-c-u+t>=-2-4*(2*u+2)-2*u for y in x[i:j])
                total+=1
            merged+=max(x)-min(x)>4*(2*u+2)
    assert merged
    return dict(groups=total,one_group_fails=merged)


def index():
    cases=wrong=0
    for d,k,v,roots in product([2,4,16],[0,15,99],[2,8],[(1,3),(0,0),(13,10**60),(-7,-130,10)]):
        c=Q(k+d+1,2)
        degrees=[a-c+u for a in roots for u in [-1,1]*(v//2)]
        lhs=sum(a*a/2 for a in degrees)
        center=Q(v,2)*sum(x*x for x in roots)
        assert lhs==center-v*c*sum(roots)+v*len(roots)*(1+c*c)/2
        wrong+=lhs!=center+v*len(roots)*(1+c*c)/2
        cases+=1
    assert wrong
    return dict(cases=cases,dropped_linear=wrong)


def exact():
    bad=checks=0
    for first,part,k,l in product(range(0,8),repeat=4):
        if k>first or l>part:continue
        # k is killed by H^0 of a lower group, l maps to H^2 above it.
        total=first-k
        if first<part-l:continue
        if k==l==0:
            assert total>=part
            checks+=1
        else:bad+=total<part
    assert bad
    return dict(positive=checks,uncut=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(groups=groups(),index=index(),exact=exact())
    path=Path(__file__).resolve().parent/'receipts/298_few_twists.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('298 passed',out)
