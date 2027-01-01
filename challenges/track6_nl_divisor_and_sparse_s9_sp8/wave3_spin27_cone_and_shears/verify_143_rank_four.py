#!/usr/bin/env python3
"""The large destabilizing line, the rank-three quotient, and cancellation of its exponent."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import factorial
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def mul(a,b):return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(5)]
def add(a,b,c=1):return [x+c*y for x,y in zip(a,b)]
def line(z):return [F(z**j,factorial(j)) for j in range(5)]


def characters():
    tests=0
    for e,b,k,u in product((1,3,7),(0,1,11),range(1,5),(67,243,1508)):
        # Characters evaluated against the polarization in the selected units.
        # Multiplication below uses only exponentials and addition.
        v=[F(5),0,-F(8*b,5*e*e),0,0]
        ft=mul(add(v,line(-u),-1),line(k))
        dual=[(-1)**j*z for j,z in enumerate(ft)]
        d=add([8,0,0,0,0],dual,-1)
        assert d[0:2]==[4,u+4*k]
        req=F(2*d[2],d[1])
        assert req==u-6*k+F(20*k*k+F(16*b,5*e*e),u+4*k)
        assert 2*req>d[1] and req>u-6*k
        q=add(d,line(u-k),-1)
        assert q[0:2]==[3,5*k]
        w=add([8,0,0,0,0],q,-1)
        assert w==mul(v,line(-k))
        assert add(dual,line(u-k))==w
        for delta in (-1,1):
            wrong=add(dual,line(u-k+delta))
            assert wrong[2]-w[2]==F(2*(u-k)*delta+delta**2,2)
            assert wrong[2]!=w[2]
        tests+=1
    return tests


def hns():
    accepted=bad=0
    for k,u in [(1,17),(1,21),(2,35),(2,40)]:
        r=u+4*k
        for a,b,c in combinations_with_replacement(range(r//2+1),3):
            d=r-a-b-c
            if d<c:continue
            v=[a,b,c,d]
            need=(u-k)**2-5*k*k
            if sum(i*i for i in v)>=need:
                assert d>u-6*k and 2*d>r and sum(v[:3])<10*k
                accepted+=1
            else:bad+=1
    # Dropping generation permits large negative slope and no unique high line.
    u=36;k=1
    x=[-u,0,u+2*k,u+2*k]
    assert sum(x)==u+4*k and sum(i*i for i in x)>(u-k)**2-5*k*k
    assert x[-1]==x[-2] and min(x)<0
    return dict(accepted=accepted,rejected=bad,negative_slope_fault=x)


def rank_model():
    # Pointwise at a point where the line in the rank-four bundle vanishes.
    # The inverse image in the free rank eight still gives a free rank five
    # sheaf, but its inclusion into the free bundle is not a subbundle.
    r=8-4+1
    q=4-1
    assert r==5 and q==3 and r+q==8
    data=[]
    for zero in (False,True):
        image_rank=4+int(not zero)
        assert (r-image_rank)==int(zero)
        assert (8-image_rank)==q+int(zero)
        data.append([image_rank,8-image_rank])
    return dict(Evaluation_columns=8,bundle_rank=r,quotient_rank=q,fiber_ranks=data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(characters=characters(),slopes=hns(),ranks=rank_model())
    path=HERE/'receipts/143_rank_four.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('143 passed',out)
