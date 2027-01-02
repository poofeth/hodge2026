#!/usr/bin/env python3
"""Polar elementary modifications on the rank-two surface test."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def polar():
    n=bad=eq=0
    for e,i,j in product((1,3,5,7),range(1,55),range(-7,22)):
        p=F(i,e); b=F(j,e)
        ch=-F(1,2)*(b*b-(b-p)**2)
        delta=ch-p*p/2+2*p*p/8
        assert delta==p*(p/4-b)
        assert (delta==0)==(i==4*j)
        if i!=4*j:
            assert abs(delta)>=p/(4*e)
        else:eq+=1
        bad+=int(ch!=delta)
        n+=1
    assert n==bad
    return dict(tests=n,equalities=eq,missing_twist_faults=bad)

def cases(d):
    u=[1,1,1,2] if d==4 else [1]*15+[4]
    l=sum(u); w={4:4,16:14}[d]; m=max(u)
    assert 4*w*w-(l+m)**2==(l-m)**2+2*(sum(x*x for x in u)-m*m)>0
    vals=[]
    for a,b in product((1,3,5),range(1,102)):
        if b>=w*a:
            assert max(x*a+l*a+w*a-3*b for x in u)<0
            assert l*a+w*a-3*b<=(l-2*w)*a
            v=b
        else:
            assert b-w*a<0
            v=w*a+2*b
        assert v>=w*a
        vals.append(v)
    assert 2*(w+l)>4*w
    assert min(vals)==w
    return dict(d=d,minimum=min(vals),threshold=2*(w+l),polar=4*w,
                sufficient_twist=2*w-l,tests=len(vals))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(polar=polar(),cases=[cases(d) for d in (4,16)])
    f=Path(__file__).resolve().parent/'receipts/207_tube_divisor.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('207 passed',out)
