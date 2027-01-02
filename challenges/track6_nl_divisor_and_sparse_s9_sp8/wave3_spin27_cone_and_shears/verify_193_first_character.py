#!/usr/bin/env python3
"""Corrected first character in the Fourier test."""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json
def word(w):
    for j in range(16):
        i=j;sign=1
        for k,a in enumerate(w[::-1]):
            b=(j>>k)&1
            if a in 'XJ':i^=1<<k
            if a=='Z' and b or a=='J' and not b:sign=-sign
        yield i,sign
def compose(a,b):return tuple((a[i][0],q*a[i][1]) for i,q in b)
def expectation():
    cnt=0;skew=0;tests=0
    for w in product('IXJZ',repeat=4):
        if w.count('J')%2!=1:continue
        A=tuple(word(w))
        assert all(A[j]==(i,-c) for i,(j,c) in enumerate(A))
        vec={(i,j):s for j,(i,s) in enumerate(A) if i<j}
        assert len(vec)==8
        for a,b in product(range(16),repeat=2):
            # diagonal of the exterior Lie action of e_ab on that vector
            r=0
            for (i,j),s in vec.items():
                if i==b:r+=s*(vec.get((a,j),0)-vec.get((j,a),0))
                if j==b:r+=s*(vec.get((i,a),0)-vec.get((a,i),0))
            assert r==int(a==b)
            tests+=1
        skew+=1
    assert skew==comb(16,2)
    return dict(skew_words=skew,tests=tests)
def wall():
    options=[]
    for c in range(17):
        for j in (15,16,17):
            if -1<=c-j<=1:
                options.append([c,j,c-j,16-c])
    assert [15,15,0,1] in options and [15,16,-1,1] in options
    assert all(0<=i<=2 for c,j,k,i in options)
    assert [x for x in options if x[-1]==2]==[[14,15,-1,2]]
    return dict(codimension_degree_dual_original=options,curve_example=[15,15,0,1])
def signed():
    faulty=opposite=0
    for b,r,j,d in product(range(1,6),range(-3,7),range(-6,7),range(-6,7)):
        new=j*j*r+2*j*d
        if j*j*r<8*b<=new:faulty+=1
        if new<8*b<=j*j*r:opposite+=1
        # 2nd moment of a twist through two intermediate polar offsets
        for k in range(-3,4):
            assert new==(j-k)**2*r+2*(j-k)*(d+k*r)+k*k*r+2*k*d
    assert faulty and opposite and faulty!=opposite
    return dict(dropped_degree_false_no=faulty,dropped_degree_false_yes=opposite)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(expectation=expectation(),wall=wall(),signed=signed())
    f=Path(__file__).resolve().parent/'receipts/193_first_character.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('193 passed',out)
