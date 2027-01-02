#!/usr/bin/env python3
"""Plane index gap, tensor slopes and growth exponents in both dimensions."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json


def gap():
    tests=wrong=0
    for d,s,r,t in product([4,16],[2,12],[2,5,17],[1,13,10**44]):
        k=3;c=(k+d+1)//2
        base=[(r-1)*t]+[-t]*(r-1)
        a=[x-c+(-1)**i for x in base for i in range(s)]
        sq=sum(z*z for z in base)
        ch=Q(sq,2)-Q(7,11)
        assert sum(a)==-s*r*c
        assert Q(sum(x*x for x in a),2)-s*ch==Q(s*r*(c*c+1),2)+Q(7*s,11)
        # Plane Hilbert polynomial at twist zero.
        poly=lambda b:sum(Q((x+1)*(x+2),2)for x in b)
        b=a[:]
        i=b.index(max(b));j=b.index(min(b))
        b[i]-=1;b[j]+=1
        assert poly(b)<poly(a) and sum(b)==sum(a)
        wrong+=poly(b)-poly(a)==1-(max(a)-min(a))
        tests+=1
    assert wrong==tests
    return dict(tests=tests,reversed_refinement=wrong)


def tensor():
    tests=omit=0
    for r,t,m,u in product(range(1,13),[0,17,10**13],[-14,0,1,98],[0,1,31]):
        x=[t*(2*i-r+1)+m for i in range(r)]
        y=[a-b for a in x for b in x]
        sq=lambda a:Q(sum(j*j for j in a),2)
        d=Q(3,7)+u
        ch=sq(x)-d
        c12=sum(x)**2-u
        e=2*r*ch-c12
        assert sq(y)-e==2*r*d-u<=2*r*d
        omit+=sq(y)-2*r*ch!=2*r*d-u
        tests+=1
    assert omit
    return dict(tests=tests,missed_square=omit)


def rate():
    tests=bad=0
    for d,m in product([4,16],[1,4,7,101,10**8]):
        D=m*m
        assert (1+D)**(d//2)<= (1+m)**d<=2**(d//2)*(1+D)**(d//2)
        threshold=(1+D)**(d//2)
        bad+=threshold>(1+D)**(d//2-1)
        tests+=1
    assert bad==tests
    return dict(tests=tests,lower_power=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(gap=gap(),tensor=tensor(),rate=rate())
    path=Path(__file__).resolve().parent/'receipts/297_defect_return.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('297 passed',out)
