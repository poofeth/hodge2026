#!/usr/bin/env python3
"""Integral rank-two compression, with signed binomial coefficients."""
from math import factorial, prod
from itertools import product
from pathlib import Path
import json

def choose(x,k):
    return prod(x-i for i in range(k))//factorial(k)
def coeff(pol,n):
    return [sum(c*choose(x,k) for c,x in pol) for k in range(n+1)]
def check(d):
    base={4:[1,1,1,2],16:[1]*15+[4]}[d]
    w0={4:4,16:14}[d]
    faults=[]
    for a in [1,2,7,123,1001]:
        u=[a*j for j in base];w=a*w0;l=sum(u)
        assert 2*w*w==l*l+sum(i*i for i in u)
        def P(w):
            return [(d+1,-l-w),(1,w)]+[(-1,-i-l-w) for i in u]
        p=coeff(P(w),3)
        assert p[:3]==[2,0,0] and p[3]!=0
        q=coeff(P(w+1),2)
        assert q[0:2]==p[0:2] and q[2]==2*w+1
        faults.append([a,q[2],p[3]])
        for k in range(11):
            assert coeff([(d,-k),(1,d*k)],1)==[d+1,0]
    coranks=[(d+1-(d-i))*i for i in (1,2)]
    assert coranks==[2,6] and d+2-d==2
    m=sum(base)
    assert 2*w0>m+max(base)
    return dict(d=d,inputs=base,total=m,w=w0,codim=coranks,
                surplus=2*w0-m-max(base),faults=faults)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cuts=[check(d) for d in (4,16)])
    f=Path(__file__).resolve().parent/'receipts/206_rank_two_tube.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('206 passed',out)
