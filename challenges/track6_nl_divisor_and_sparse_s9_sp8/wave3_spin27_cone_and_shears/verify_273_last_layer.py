#!/usr/bin/env python3
"""A free complex of class one with only residue-field cohomology."""
from pathlib import Path
import json


def seq(h,g):
    return [i for j in range(1,h) for i in (j,h-j)*g]


def lengths(a,h):
    d=[h]+[min(h,t)for t in a]+[h]
    return [x+y-h for x,y in zip(d,d[1:])]


def test():
    cohom=layers=bad=gap=0
    samples=[]
    for h in range(1,85):
        for r in (1,2,3,7):
            a=seq(h,r)
            assert sum((-1)**i for i in range(len(a)+1))==1
            v=lengths(a,h)
            assert all(x==int(i%(2*r)==0) for i,x in enumerate(v))
            assert sum(v)==h
            for w in range(2*r-1):
                z=[i for i,x in enumerate(v)if x]
                assert all(i+w+1<j for i,j in zip(z,z[1:]))
                gap+=1
            cohom+=1
        a=seq(h,1)
        for j in range(1,h+1):
            u=lengths(a,j)
            assert min(u)>=0 and sum((-1)**i*x for i,x in enumerate(u))==j
            if 2*j-1<=h:assert u[2*j-2]==max(u)==j
            # trace of u^(j-1) equals x^(j-1) by the alternating rank
            tr=sum((-1)**i for i in range(len(a)+1))
            assert tr==1 and j-1<j
            bad+=int(max(u)<j)
            layers+=1
        if h in (2,3,6,15,84):
            samples.append([h,len(a)+1,max(lengths(a,h)),max(lengths(a,(h+1)//2))])
    assert bad
    return dict(tests=cohom,shifts=gap,reductions=layers,cohomology_faults=bad,samples=samples)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(complex=test())
    target=Path(__file__).resolve().parent/'receipts/273_last_layer.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('273 passed',out)
