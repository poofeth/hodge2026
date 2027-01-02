#!/usr/bin/env python3
"""Sharpness computations with explicit local determinant columns."""
from pathlib import Path
from itertools import product
import json


def numeric():
    n=fault=0
    cases=[]
    for a in range(1,22):
        A=4*a
        # e absorbed in a. A is the old positive slope.
        for r in range(2*A+3,10*A+30,2):
            p,rem=divmod(r*r-A*A+1,2)
            q=p-1
            assert rem==0 and q>r and p>r+7*a
            T=[-r-6*a]*3+[-r-7*a]
            E=[-r-5*a]*5+[r]
            assert sum(E)==sum(T)
            assert sum(x*x for x in E)-sum(x*x for x in T)==2*(r*r-A*A)
            assert q*q+r*r-A*A==p*p
            M=r+q-p
            assert M==r-1>A
            assert M*M-A*A==2*(p-M-1)
            assert p-q==1 and p+q==2*p-1
            n+=1
            fault+=(q+1)**2+r*r-A*A!=p*p
        r=2*A*A+1;p=(r*r-A*A+1)//2
        if a in [1,4,12,21]:cases.append([A,r,p,(r-1)**2,2*p])
    assert fault==n
    return dict(tests=n,wrong_exponent=fault,limits=cases)


def local():
    n=good=bad=sign=0
    for a,b,c,x,y,z,w,s in product(range(-1,2),repeat=8):
        # Old column t, lift v, and row given by t cross v.
        t=(a,b,c,0,0);v=(x,y,z,w,s)
        row=(b*z-c*y,c*x-a*z,a*y-b*x,s,-w)
        assert sum(i*j for i,j in zip(row,t))==sum(i*j for i,j in zip(row,v))==0
        sing=not any(t)
        ind=any(i*l-j*k for i,j in zip(t,v) for k,l in zip(t,v))
        if not sing:
            assert bool(ind)==any(row)
            good+=ind
        else:bad+=any(row)
        sign+=sum(i*j for i,j in zip(row[:-1]+(w,),v))!=0
        n+=1
    assert bad and sign and good
    return dict(tests=n,monad=good,old_column_fault=bad,sign_fault=sign)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(numeric=numeric(),local=local())
    target=Path(__file__).resolve().parent/'receipts/268_sharp_opposite.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('268 passed',out)
