#!/usr/bin/env python3
"""Chern classes of the two-row rank-two presentation."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from math import isqrt
from pathlib import Path
import json


def multiply(a,b):
    return [sum(a[j]*b[i-j]for j in range(i+1))for i in range(4)]


def chern():
    n=mist=0
    for a,e,b in product((1,2,7,32,61),range(1,10),(1,17,259)):
        z=-9*a
        g=Q(8*b,5*e*e)
        # Chern polynomial pushed against the appropriate powers of H.
        c=[1,5*z,10*z*z+g,10*z**3+3*z*g]
        for h in [10*a]*3+[11*a]:
            c=multiply(c,[h**j for j in range(4)])
        assert c[1]==-4*a and c[2]==16*a*a+g
        d=multiply(c,[1,4*a,0,0])
        assert d[:3]==[1,0,g]
        assert d[3]==250*a**3+18*a*g
        char=[5*z**j+(4*a)**j-3*(-10*a)**j-(-11*a)**j for j in range(4)]
        assert char==[2,0,0,750*a**3]
        assert Q(char[3],3)-2*z*g==d[3]
        mist+=Q(char[3],3)+2*z*g!=d[3]
        n+=1
    assert mist==n
    return dict(tests=n,wrong_mixed_sign=mist,rank_strata=[
        [(u-r)*(4-r)for r in (3,2)] for u in (5,6)])


def minimum():
    found=[];bad=0
    for v in combinations_with_replacement(range(1,10),4):
        t=sum(v)
        q=(t*t+sum(x*x for x in v))//2;p=isqrt(q)
        u=p+t
        data=[-u-d for d in v]
        assert p-5*u==sum(data)
        assert (5*u*u+p*p==sum(x*x for x in data))==(p*p==q)
        if p*p==q:
            found.append((u,p,list(v)))
            bad+=5*u*u+p*p!=sum(x*x for x in data[:-1])+(data[-1]+1)**2
    assert min(found)==(9,4,[1,1,1,2])
    assert len(found)==bad and all(u>=18 for u,p,v in sorted(found)[1:])
    return dict(first=sorted(found)[:3],solutions=bad,changed_gap=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(chern=chern(),minimum=minimum())
    assert out['chern']['rank_strata']==[[2,6],[3,8]]
    target=Path(__file__).resolve().parent/'receipts/260_open_two.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('260 passed',out)
