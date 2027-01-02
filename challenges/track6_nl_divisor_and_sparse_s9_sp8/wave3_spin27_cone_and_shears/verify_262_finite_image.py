#!/usr/bin/env python3
"""Finite image windows including repeated jumps and the threefold dual formula."""
from itertools import product
from pathlib import Path
from math import comb
from collections import Counter
import json


def kernels(h,orders):
    # A free column and scalar x^a blocks. Track bases in each image.
    jumps=sorted(set(a for a in orders if a<h))
    starts=[0]+jumps
    widths=[a-b for a,b in zip(jumps+[h],starts)]
    size=max(widths)
    p=starts[widths.index(size)]
    assert size*(len(orders)+1)>=h and p+size<=h
    def basis(j,shift):
        return {(b,i)for b,a in enumerate([2*h]+list(orders))
                for i in range(j) if i+a>=j+shift}
    for j in range(1,size+1):
        B=basis(j,p)
        assert len(B)==j*len(basis(1,p))
        assert {(b,i)for b,i in B if i<j-1}==basis(j-1,p)
        assert {(b,i)for b,i in B if i>=1}=={(b,i+1)for b,i in basis(j-1,p)}
    return size,(len(basis(h,0))!=h*len(basis(1,0)))


def interval():
    count=loss=sharp=later=0
    for h in range(1,12):
        for seq in product(range(2),repeat=h-1):
            a=[j for j,v in enumerate(seq,1)if v]
            size,bad=kernels(h,a)
            sharp+=size*(len(a)+1)==h
            loss+=bad
            later+=bool(a) and size>a[0]
            count+=1
    assert later and sharp and loss
    for h in (12,25,81,127):
        assert kernels(h,[1,1,3,3,4,h-1,h+1])[0]>=h//8
    return dict(tests=count,sharp=sharp,flat_faults=loss,later_better=later)


def dual():
    n=bad=0
    # O^3 <- O(-a)^3 and a residual rank-two triple on P^3.
    # F=coker O(-3a)-> O(-a)^3. The defect length is (2a)^3.
    def chi(t):
        return (t+1)*(t+2)*(t+3)//6
    for a,j in product(range(1,16),range(-8,9)):
        # Use F(j) and Fdual(-j) to test the odd cancellation with c1 != 0.
        A=3*chi(j-a)-chi(j-3*a)
        B=3*chi(-j-a)-chi(-j-3*a)
        c2char=-3*a*a+j*j
        L=(2*a)**3
        assert L==A+B-4-4*c2char
        bad+=L!=4+4*c2char-A-B
        n+=1
    assert bad==n
    return dict(tests=n,sign_faults=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(interval=interval(),dual=dual())
    target=Path(__file__).resolve().parent/'receipts/262_finite_image.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('262 passed',out)
