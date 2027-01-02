#!/usr/bin/env python3
"""Two high slopes, the index difference and the double flag summation."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
import json


def cubic():
    tests=bad=0
    for a,c,k in product(range(1,5),range(1,7),[0,2,36]):
        def loss(t):
            f=lambda x:x**4-2*k*x**3
            return f(t)+f(-t)-f(t-a)-f(-t+c)
        d3=loss(3)-3*loss(2)+3*loss(1)-loss(0)
        assert d3==24*(a+c)
        bad+=d3!=24*a
        tests+=1
    assert tests==bad
    return dict(tests=tests,lost_bottom=bad)


def lists():
    tests=omitted=0
    for u in range(6,42):
        p=u*u
        x=(p,u,u,u,u,-4*u,-p)
        for a,c in product(range(1,5),repeat=2):
            y=sorted([p-a,u+a,u,u,u,-4*u-c,-p+c],reverse=True)
            dot=sum(v*(w-v) for w,v in zip(x,y))
            sq=sum(w*w-v*v for w,v in zip(x,y))
            assert 2*dot+sum((w-v)**2 for w,v in zip(x,y))==sq
            assert dot>=a*(y[0]-y[1])+c*(y[-2]-y[-1])
            if y[0]==p-a and y[-1]==-p+c:
                assert sq==2*(a*(p-u-a)+c*(p-4*u-c))
                omitted+=sq!=2*a*(p-u-a)
            tests+=1
    assert omitted
    return dict(tests=tests,top_only=omitted)


def bound():
    shift=0
    for T in range(1,350):
        assert sum(T+j for j in range(1,T+1))==(3*T*T+T)//2
        shift+=sum(T+j for j in range(T))!=(3*T*T+T)//2
    assert shift==349
    rows=[]
    for e,t in [(1,1),(3,3),(4,6)]:
        s=e**4*t**12*factorial(16)
        L=2+Q(10**6*(5*s+1)**4,e)
        assert Q(300*(5*s+1)**4*3125,e**2)<L/e
        for eps in [Q(1),Q(1,16)]:
            delta=Q(2,9)*eps/L**2
            assert Q(3,2)*L*L*delta==eps/3
            assert (2*eps+delta)/10==eps*(Q(1,5)+Q(1,45)/L**2)>eps/5
            rows.append([e,t,str(eps),str(delta)])
    return dict(bad_shift=shift,positive_defect=rows)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cubic=cubic(),lists=lists(),bound=bound())
    p=Path(__file__).resolve().parent/'receipts/294_strict_five.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('294 passed',out['cubic'],out['lists'])
