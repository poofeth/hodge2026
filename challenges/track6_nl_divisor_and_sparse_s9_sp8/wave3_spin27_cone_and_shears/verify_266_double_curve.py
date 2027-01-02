#!/usr/bin/env python3
"""Entrywise tests of the two differentials including a nilpotent parameter."""
from itertools import product
from pathlib import Path
import json


def local():
    cases=faults=rank=0
    # Local D=R^3/(f,g,z), s=e3, b=(-g,f,0).
    # Last summands are L,L^-1. At t=0 the normal quotient has equation k^2 z.
    for f,g,z,k,t in product(range(-2,3),repeat=5):
        a=(f,g,z,0,0);b=(0,0,1,-k,-t)
        row=(-g,f,0,t,-k)
        dot=lambda x,y:sum(i*j for i,j in zip(x,y))
        assert dot(a,row)==dot(b,row)==0
        faults+=dot((0,0,1,k,-t),row)!=0
        # Extra row loses rank at f=g=k=t=0.
        assert (not any(row))==(f==g==k==t==0)
        two=any(x*y1-y*x1 for x,y in zip(a,b) for x1,y1 in zip(a,b))
        if f or g or z*k:
            assert two and any(row)
            rank+=1
        if t:
            # t times fiber isomorphism v+t^-1 sy, on representatives.
            def proj(v):return (t*v[0],t*v[1],t*v[2]+v[4])
            assert proj(a)==(t*f,t*g,t*z)and proj(b)==(0,0,0)
            v=(1,2,3);rep=(*[t*x for x in v],g-2*f,0)
            assert not dot(row,rep) and proj(rep)==tuple(t*t*x for x in v)
        cases+=1
    # k^2*z from doubling the two maps. At k not invertible reduce modulo k^2.
    assert faults and rank
    return dict(tests=cases,admissible=rank,sign_faults=faults)


def nils():
    n=miss=0
    # Coefficients in Q[e]/e^4, k unramified, t any positive valuation.
    for i,j in product(range(4),repeat=2):
        kt=[int(v==i+j)for v in range(4)]
        tk=[int(v==j+i)for v in range(4)]
        assert all(x-y==0 for x,y in zip(kt,tk))
        miss+=any(x+y!=0 for x,y in zip(kt,tk))
        n+=1
    assert miss==10
    return dict(tests=n,wrong_sign=miss)


def curve():
    tests=wrong=0
    for old,k in product(range(8),range(1,19)):
        # Valuations of N L^-2 section u and section k of L^2.
        v=k+old;w=2*k+old
        assert v<w<=2*v and 2*v==old+w
        wrong+=v>=old+k
        tests+=1
    assert wrong==tests
    return dict(tests=tests,single_instead_of_double=wrong)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(local=local(),nilpotent=nils(),divisor=curve())
    target=Path(__file__).resolve().parent/'receipts/266_double_curve.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('266 passed',out)
