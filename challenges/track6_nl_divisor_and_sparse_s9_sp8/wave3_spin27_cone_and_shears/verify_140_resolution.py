#!/usr/bin/env python3
"""Exceptional curves in the normal and conormal arguments."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def mm(a,x):return [sum(i*j for i,j in zip(r,x,strict=True)) for r in a]
def dot(a,b):return sum(i*j for i,j in zip(a,b,strict=True))


def exceptional():
    # A_r negative definite chains: v_i are coefficients on the exceptional locus,
    # z_i the intersections of the strict zero divisor with its components.
    admissible=negative=missed=0
    for r in range(1,5):
        mat=[[1 if abs(i-j)==1 else -2 if i==j else 0 for j in range(r)] for i in range(r)]
        for v in product(range(-2,3),repeat=r):
            minus=[-min(0,x) for x in v]
            if any(minus):assert dot(minus,mm(mat,minus))<0
            m=mm(mat,v)
            for z in product(range(2),repeat=r):
                values=[a+b for a,b in zip(m,z)]
                if max(values)<=0:
                    assert min(v)>=0
                    admissible+=1
                elif min(v)<0:
                    assert dot(values,minus)>0
                    negative+=1
                    if min(values)>=0:missed+=1
    assert missed
    return dict(antinef=admissible,negative_parts_rejected=negative,wrong_sign_missed=missed)


def surfaces():
    # Blow-up models at distinct points. M=M'+F with M' nef, F effective
    # exceptional, M nonnegative on exceptional curves.
    seen=wrong=0
    for b,c,d in product(range(6),repeat=3):
        h=b+c+d
        for i,j,k in product(range(b+2),range(c+2),range(d+2)):
            old=(b,c,d);extra=(i,j,k)
            new=[x-y for x,y in zip(old,extra)]
            v=h*h-dot(new,new)
            w=h*h-dot(old,old)
            assert v==w+dot(old,extra)+dot(new,extra)
            if min(new)>=0:
                assert v>=w>=0
                seen+=1
            elif v<0:wrong+=1
    assert seen and wrong
    return dict(line_quotients=seen,negative_with_missing_nefness=wrong)


def big():
    # In (3 zeta + t H)^3 written as (3 A + (t-3a)H)^3, the term
    # with A.H^2 alone supplies a positive lower bound.
    out=[]
    for t in range(5,12):
        a=F(t,t-1)
        lower=9*(t-3*a)**2
        assert lower>0 and 3*a<t
        out.append(str(lower))
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(exceptional=exceptional(),surface=surfaces(),big=big())
    p=HERE/'receipts/140_resolution.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('140 passed',out)
