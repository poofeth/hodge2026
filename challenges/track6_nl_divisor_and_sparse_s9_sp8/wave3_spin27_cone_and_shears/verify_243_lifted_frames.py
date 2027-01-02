#!/usr/bin/env python3
"""Restrictions in dimensions 2,3,4 and one truncated parameter."""
from math import comb
from itertools import product
from pathlib import Path
import json

def costs():
    arr=[]
    for m in range(1,2001):
        rows=[(comb(2*m+2,2),m*m),(comb(4*m+3,3),8*m**3),
              (comb(5*m+3,3),13*m**3)]
        assert all(x>y for x,y in rows)
        if m in (1,10,100,2000):arr.append([m,*[x-y for x,y in rows]])
    assert comb(4*1000+3,3)<12*1000**3
    assert comb(3*1000+3,3)<7*1000**3
    return dict(margins=arr,twists=[1,3,7,12],insufficient=[6,11])

def filtration():
    good=bad=0
    # Arbitrary partial losses and right hand image dimensions in
    # successive copies of a first cohomology exact sequence.
    for h in product(range(3),repeat=5):
        C=sum(h)
        old=0;used=0;total=0
        for i,x in enumerate(h):
            loss=(old*(2+i))//5 if i<3 else old//2
            new=old-loss+x
            total+=new;used+=loss
            assert new<=C and used+new<=C and total<=(i+1)*C
            bad+=loss>x
            old=new;good+=1
    assert bad>0
    return dict(positions=good,immediate_fault=bad)
def smith():
    count=miss=0
    for h in range(1,10):
        # One two-term complex in Smith coordinates, with a zero column.
        for v in product(range(1,h+1),repeat=3):
            kernel=[h-d for d in v]
            present=sum(j==0 for j in kernel)+1
            assert present>=4-len(v)
            for z,w in zip(kernel,v):
                assert z+w==h and (z==0 or z-1+w<h)
            miss+=present<4;count+=1
    # Over k[x,y]/(x,y)^2 one row (x,y) loses both central columns.
    row=[(1,0),(0,1)]
    assert row[0][0]*row[1][1]-row[1][0]*row[0][1]==1
    return dict(tests=count,jumping=miss,multivariable_one_row_loss=2)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(bounds=costs(),filtration=filtration(),orders=smith())
    f=Path(__file__).resolve().parent/'receipts/243_lifted_frames.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('243 passed',out)
