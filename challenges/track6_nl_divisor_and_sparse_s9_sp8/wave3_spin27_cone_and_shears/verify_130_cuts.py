#!/usr/bin/env python3
"""Arbitrary ranks at a separated cut and nearby flat polar levels."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,accumulate,product
from pathlib import Path
from math import floor
import json

HERE=Path(__file__).resolve().parent


def sq(a):return sum(x*x for x in a)


def ordered_cut():
    cases=inside=atvertex=sharp=0
    examples={}
    for r,s in ((1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3)):
        # Slopes are doubled. Integer degrees at strict breaks.
        group={}
        for x in combinations_with_replacement(range(-4,7),r+s):
            w=x[::-1]
            ps=tuple(accumulate(w))
            if any(a>b and ps[i]%2 for i,(a,b) in enumerate(zip(w,w[1:]))):continue
            if ps[-1]%2:continue
            group.setdefault(sum(w),[]).append((w,ps,sq(w)))
        for v in combinations_with_replacement(range(-2,4),r+s):
            v=tuple(2*x for x in v[::-1])
            g=v[r-1]-v[r]
            if g<4:continue
            p=tuple(accumulate(v))
            stronger=list(v);stronger[r-1]-=2;stronger[r]+=2
            assert stronger==sorted(stronger,reverse=True)
            loss=sq(v)-sq(stronger)
            assert loss==4*(g-2)
            for w,t,q in group[sum(v)]:
                if any(a<b for a,b in zip(p,t)):continue
                d=p[r-1]-t[r-1]
                if not d:
                    assert w[r-1]>w[r]
                    continue
                if w[r-1]==w[r]:
                    assert 2*d>=g
                    inside+=1
                    examples.setdefault('inside',[v,w])
                else:
                    assert d%2==0
                    atvertex+=1
                    examples.setdefault('break',[v,w])
                assert d>=2 and sq(v)-q>=loss
                if sq(v)-q==loss:
                    assert list(w)==stronger
                    sharp+=1
                cases+=1
    assert inside and atvertex and sharp and cases==inside+atvertex
    # A nonintegral degree at a strict break would invalidate the proof.
    v=(6,4,0,-2);w=(6,3,1,-2)
    assert w[1]>w[2] and (sum(w[:2])%2)
    assert sq(v)-sq(w)<4*(v[1]-v[2]-2)
    return dict(lists=cases,inside=inside,at_break=atvertex,sharp=sharp,
                examples=examples,rejected_nonintegral_break=list(w))


def polar():
    count=0
    def bound(s,d,e):
        u=F(1,16*e)
        return s+max(2*u,u+d/u)
    for e,k in product((1,3,5,12),range(-99,99)):
        assert bound(k,0,e)<k+1
        count+=1
    m=F(1,2);b=1;e=3
    v=bound(4*m,10*m**2+F(8*b,5*e**2),e)
    assert floor(v)+1==131
    low=[(0,F(5)),(2,F(3,2)),(F(5,3),0)]
    n=floor(max([v]+[bound(s,d,e) for s,d in low]))+1
    assert n==241 and n>v and n-1<=bound(*low[0],e)
    # If one ignores the defect, the nonsplit Euler quotient would be
    # incorrectly forced to split. Its slope floor is at least one.
    euler=F(25,8)-F(5,2)
    assert bound(0,0,3)<1 and bound(0,euler,3)>F(5,4)
    return dict(flat_neighbors=count,rank_five=floor(v)+1,after_low=n,
                Euler_lower_defect=str(euler),slope_only_fault=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(cuts=ordered_cut(),polar=polar())
    p=HERE/'receipts/130_cuts.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('130 passed',out)
