#!/usr/bin/env python3
"""Flag sums and both orders of the projective splitting error."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path
import json


def binpos(n,r):
    return comb(n,r) if n>=r else 0


def flag():
    n=fault=0
    for a,j in product(range(2,5),range(-50,51)):
        assert sum(binpos(a-1+i,a-1) for i in range(0,j+1))==binpos(j+a,a)
        assert sum(binpos(-1-i,a-1) for i in range(j+1,1))==binpos(-1-j,a)
        fault+=sum(binpos(-1-i,a-1) for i in range(j,1))!=binpos(-1-j,a)
        n+=1
    assert fault
    return dict(cases=n,shifted_top=fault)


def polynomial():
    n=fault=0
    for e,k,v in product([1,3,7],[0,12,36],[2,100]):
        c=(5+Q(k,e))/2
        s=e**4*v
        errors=[]
        for x in [-10**9,-135,0,76,10**8]:
            a=Q(x,e)-c
            # Centered pair of deviations, with all other u zero.
            sq=s*a*a+2
            td=Q(v*e**2*(3*k*k+k),24)
            ch=Q(e**2*v,2)*(x*x-k*x)+td-Q(5,2)*s*a-Q(35,12)*s
            errors.append(sq/2-ch)
            t=lambda y:(y+1)*(y+2)*(y+3)*(y+4)
            split=t(a-1)+t(a+1)+(s-2)*t(a)
            rem=split-v*(x**4-2*k*x**3)
            # Mean-free perturbations leave a polynomial of degree at most two.
            def err(y):
                z=Q(y,e)-c
                return t(z-1)+t(z+1)+(s-2)*t(z)-v*(y**4-2*k*y**3)
            assert rem==err(0)+x*(err(1)-err(-1))/2+x*x*((err(1)+err(-1))/2-err(0))
            n+=1
            fault+=(10-4*c!=0 and k!=0)
        assert len(set(errors))==1
        assert 10-4*c==-Q(2*k,e)
    assert fault
    return dict(cases=n,missed_canonical=fault)


def gaps():
    bad=n=0
    for q in range(2,7):
        for gaps in product(range(5),repeat=q-1):
            a=[0]
            for g in gaps:a.append(a[-1]-g)
            i=next((j+1 for j,g in enumerate(gaps) if g>1),q)
            m=Q(sum(a[:i]),i)
            assert a[0]<=m+q-1
            bad+=a[0]>Q(sum(a),q)+q-1
            n+=1
    assert bad
    return dict(cases=n,ignoring_gap=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(flag=flag(),polynomial=polynomial(),gaps=gaps())
    p=Path(__file__).resolve().parent/'receipts/293_plane_defect.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('293 passed',out)
