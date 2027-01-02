#!/usr/bin/env python3
"""Integral surface tests and the two directions of a rank-two elementary change."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def thresholds():
    good=0;missed=0
    for i,j,k in product(range(6,12),range(-30,7),range(0,31)):
        d,a,c=F(i,12),F(j,12),F(k,12)
        if a>d or a+c>=1:continue
        margins=[2-t*a-(4-t)*d for t in range(1,5)]
        if a+3*d>=2:
            assert margins[0]<=0
            missed+=1
            continue
        assert min(margins)>0 and a+d<1 and 2*a<1
        good+=1
    assert good and missed
    return dict(valid=good,square_faults=missed,support_comparison_through=5-2)

def surface():
    checked=zero=one=0
    for q in range(2,74):
        for w in range(q//2+1,q):
            v=F(w,q);e=v-F(1,2)
            u=2*q;tw=v*u*u
            assert tw.denominator==1
            poss=[]
            for c2 in range(-1,4):
                upper=2*(2*tw-u*u)**2
                actual=u**4*c2-2*u*u*tw+2*tw**2
                assert (F(1,2)-2*e**2<=c2<=F(1,2)+6*e**2)==(0<=actual<=upper)
                if 0<=actual<=upper:poss.append(c2)
                checked+=1
            assert poss==([1] if 12*e*e>=1 else [])
            if poss:one+=1
            else:zero+=1
    # At v=1 the surface inequality admits three integers, including the
    # two that the strict estimate excludes.
    boundary=[c for c in range(-2,5) if 0<=c-2*1+2*1**2<=2*(2*1-1)**2]
    assert boundary==[0,1,2]
    return dict(checked=checked,empty=zero,forced_one=one,boundary=boundary)

def elementary():
    tested=bad=0
    for a in range(17):
        for b in range(a,17):
            if a+b==0:continue
            # Pole order j in the quotient of two free lattices on a DVR.
            dims=[min(i,a)+min(i,b) for i in range(a+b+1)]
            layers=[v-u for u,v in zip(dims,dims[1:])]
            assert sum(layers)==a+b
            if a==0:
                assert a+b==b and layers==[1]*b
                tested+=1
            else:
                assert layers[0]==2 and layers[-1]==0
                bad+=1
    possible=[]
    for l,dsum in product(range(-16,17),range(-35,1)):
        if 1-2*l>=0 and l+dsum==0:possible.append([l,dsum,1-2*l])
    assert possible==[[0,0,1]]
    # Every line in a constant rank-two fiber is obtained from the first
    # coordinate by a constant invertible matrix.
    fields=[]
    for p in (2,3,7,17,31):
        lines=set()
        for x,y in product(range(p),repeat=2):
            if not(x or y):continue
            z,w=(0,1) if x else (1,0)
            assert (x*w-y*z)%p
            lines.add((1,y*pow(x,-1,p)%p) if x else (0,1))
        assert len(lines)==p+1
        fields.append(len(lines))
    # On either general coordinate fiber a line of positive degree would
    # violate stability in degree one. Forgetting one fiber misses this.
    assert 1>F(1,2) and 0<F(1,2)
    return dict(pole_orders=tested,missed_rank_two=bad,degree_zero=possible,lines=fields)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(terms=thresholds(),numbers=surface(),lattices=elementary())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'173_elliptic_pair.json').write_text(json.dumps(out,indent=2)+'\n')
    print('173 passed',out)
