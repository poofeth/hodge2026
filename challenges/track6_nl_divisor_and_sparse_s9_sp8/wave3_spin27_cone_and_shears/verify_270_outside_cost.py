#!/usr/bin/env python3
"""Two fourth losses, tested by exact cubic quadrature and integer tails."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from pathlib import Path
import json


def quadrature(a,b,f):
    return F(b-a,6)*(f(a)+4*f(F(a+b,2))+f(b))


def check():
    nchecks=last=0
    for M,p,e in product([F(i,8) for i in range(33)],range(1,32),[F(1,16),1]):
        n=int(4*M)+1
        if p<=n:continue
        for s in (0,4*M):
            f=lambda t:12*t*t-2*s*s
            a=e*quadrature(n,p-1,f)
            b=e*quadrature(p-1,p,lambda t:(p-t)*f(t))
            J=e*(p**4-(p-1)**4-4*n**3-s*s*(2*p-1-2*n))
            assert J==a+b and b>0 and J>0
            nchecks+=1
            last+=J!=a
    assert last==nchecks
    return dict(tests=nchecks,last_interval_faults=last)


def tails():
    checks=ties=excluded=0
    for y in combinations_with_replacement(range(-1,6),5):
        for k in range(1,max(y)):
            best=sum(max(0,x-k) for x in y)
            for r in range(6):
                # Any candidate projection to C has this degree upper bound.
                z=y[5-r:]
                val=sum(x-k for x in z)
                assert val<=best
                if val==best:
                    assert all(x<=k for x in y[:5-r]) and all(x>=k for x in z)
                    assert max(y) in z
                    excluded+=1;ties+=k in y
                else:assert val<=best-1
                checks+=1
    assert ties and checks>excluded
    return dict(tests=checks,forced_high=excluded,ties=ties)


def dense():
    samples=[]
    H=lambda v,t:sum(max(0,x-t)for x in v)
    for p in (3,7,23,57):
        # A ray of integer slopes with one unit sent from p to zero.
        y=list(range(1,p+1))
        v=[0]*5
        b=y[:-1]+[p-1,1,0,0,0,0]
        diff=sum(x**4 for x in y)-sum(x**4 for x in b)
        J=p**4-(p-1)**4-4
        assert diff==J+3>0
        for k in range(1,p):
            assert H(y,k)-H(b,k)==1
            assert H(y,k)-H(v+y,k)==0 # split planted control
        assert H(y,p)-H(b,p)==0
        samples.append([p,diff,J,p-1])
    return samples


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cost=check(),threshold=tails(),dense=dense())
    target=Path(__file__).resolve().parent/'receipts/270_outside_cost.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('270 passed',out)
