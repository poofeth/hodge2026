#!/usr/bin/env python3
"""Surface cohomology cost and square root alternative."""
from fractions import Fraction as F
from math import ceil, isqrt, comb
from itertools import product
from pathlib import Path
import json

def upper(z):
    k=isqrt(int(z))
    return k+int(k*k<z)
def bound(d,r,h,kappa,delta,M):
    z=r**3*M*M+4*abs(delta);w=upper(z)
    assert w*w>=z and (w==0 or (w-1)**2<z)
    q=w+ceil(kappa)+3
    U=r*(2*q+1)*(h*q+1)
    B=ceil(2*U+h*abs(delta)+r*h*kappa*kappa/8)
    J=q+B+1;C=B*(B+2*q)
    assert C==(2*q+1)*B+B*(B-1)
    assert upper(C)<=B+q
    n=4*r*(3*(q+B)+1)+2*d-3
    assert n>=4*r*(J+2*upper(C))+2*d-3
    assert q>w+kappa+1 and J-2>w+kappa
    return [w,q,U,B,J,C,n]
def examples():
    samples=[]
    for d,r,h,kappa,delta in ((4,2,3,F(5,2),F(8,5)),(4,5,9,F(14,5),F(23,19)),(16,17,15,F(14),F(-33,5))):
        out=[bound(d,r,h,kappa,delta,F(m,2)) for m in (0,2,4,200,2000,20000)]
        assert all(s[-1]<t[-1] for s,t in zip(out,out[1:]))
        assert 95*out[-2][-1]<out[-1][-1]<100*out[-2][-1]
        samples.append(dict(dim=d,rank=r,one=out[1],large_n=out[-1][-1]))
    return samples
def identities():
    cnt=bad=0
    for r,h,w,k in product((2,5,17),range(1,9),range(9),range(1,18)):
        q=w+k+3
        assert sum(r*(h*(q+j)+1)for j in range(-q,q+1))==r*(2*q+1)*(h*q+1)
        a=F(k,2)
        assert a*(a-k)==F(-k*k,4)
        assert F(-k*k,4)<F(-k*k,4)+F(1,100)
        cnt+=1
    for B in range(1,51):
        assert B*(B-1)==2*sum(range(B))
        bad+=int(B>1 and B*(B-2)<2*sum(range(B)))
    # Losing a power of M in the ultimate threshold fails at a large scale.
    x=bound(4,5,3,F(3),F(1),F(1000))
    y=bound(4,5,3,F(3),F(1),F(10000))
    assert y[-1]>90*x[-1]>10*x[-1]
    return dict(formulas=cnt,undersized_tail=bad,quadratic=[x[-1],y[-1]])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(costs=examples(),sums=identities())
    f=Path(__file__).resolve().parent/'receipts/241_slope_cost.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('241 passed',out)
