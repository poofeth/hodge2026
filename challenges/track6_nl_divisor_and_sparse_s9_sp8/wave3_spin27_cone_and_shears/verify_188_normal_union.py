#!/usr/bin/env python3
"""The branch, jet and finite center maps on actual coefficient spaces."""
from itertools import product
from math import comb
from random import Random
from pathlib import Path
import json

def image(m,h,L):
    # One monomial. A separate point-jet coefficient exists if total<L.
    # It agrees with all surviving branch coordinates inside the jet.
    branches=[i for i in range(7) if m[i]<h]
    if sum(m)<L:
        return [[-1]+branches]
    return [[i] for i in branches]

def transition(row,m,h,L):
    return sorted(i for i in row if (i==-1 and sum(m)<L) or (i>=0 and m[i]<h))

def test():
    rng=Random(188)
    tests=solo=liftable=wrong=0
    for h,L in product((1,2,3,5,7,14,19),(1,6,7,12,14,44,73)):
        top=max(h,L)+1
        for _ in range(65):
            m=[rng.randrange(2*top) if _%3 else rng.randrange(4) for i in range(7)]
            dst=image(m,h,L)
            if dst==[[-1]]:solo+=1
            rows=[transition(row,m,h,L) for row in image(m,top,top)]
            for row in rows:
                assert set(row)=={j for c in dst if set(row)&set(c) for j in c}
            if len(dst)>sum(bool(r) for r in rows):wrong+=1
            else:liftable+=1
            tests+=1
    assert wrong and solo
    return dict(samples=tests,point_only=solo,surjectivity_faults=wrong,onto=liftable)

def square():
    tests=removed=0
    # Branch coordinates of degree below h^2 at level h^2
    # always come from the common part.
    for h in [1,2,3,7,14,21,44]:
        m=[0]*7
        for a,b in product((0,h-1,h,h*h-1,h*h),(0,1,h+2,h*h)):
            m[0],m[1]=a,b
            for row in image(m,h*h,h*h):
                direct=transition(row,m,h,h)
                via_jet=([-1]+[j for j in range(7) if m[j]<h]) if -1 in row else []
                via_jet=transition(via_jet,m,h,h)
                if sum(m)>=h*h:direct=[]
                assert direct==via_jet
                removed+=int(bool(direct) and sum(m)>=h)
                tests+=1
    assert removed
    return dict(tests=tests,too_short_jet=removed)

def generic():
    tests=0
    for h in (1,2,6,7,14,101):
        for i in range(7):
            for j in range(7):
                if i==j:continue
                m=[0]*7
                m[i]=h-1;m[j]=100*h
                assert [i] in image(m,h,h)
                if h>1:assert [i] not in image(m,1,h)
                m[i]+=1
                assert [i] not in image(m,h,h)
                tests+=1
    counts=[[h,comb(h+6,7),h] for h in [1,7,14,40]]
    assert counts[2][1]==77520
    return dict(tests=tests,point_and_normal=counts)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(projections=test(),square=square(),generic=generic())
    f=Path(__file__).resolve().parent/'receipts/188_normal_union.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('188 passed',out)
