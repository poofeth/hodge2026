#!/usr/bin/env python3
"""Determinant sections, leading normal terms, and the rank-five slope polygon."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from pathlib import Path
import json

def bounds():
    A=[]
    for r in range(2,6):
        y=[]
        for j in range(1,r):
            s,t=F(1,j),F(1,r-j)
            H=[s]*j+[-t]*(r-j)
            assert sum(H)==0 and sum(H[:j])==1
            assert max(H)==s and -min(H)==t
            y.append([j,str(s),str(t),str(max(s,t)),str(s*t)])
        assert min(F(z[1])for z in y)==F(1,r-1)
        assert min(F(z[3])for z in y)==F(1,r//2)
        assert min(F(z[4])for z in y)==F(1,r*r//4)
        A.append(y)
    assert A[-1][2]==[3,'1/3','1/2','1/2','1/6']
    assert F(1,5)<F(1,4)
    return A
def leading():
    # A decomposable polynomial bivector with no nonzero constant restriction.
    # Its first nonzero normal coefficient recovers a decomposable value.
    def wedge(a,b):
        return [a[i]*b[j]-a[j]*b[i]for i,j in combinations(range(5),2)]
    def pf(u):
        m=dict(zip(combinations(range(5),2),u))
        return [m[i,j]*m[k,l]-m[i,k]*m[j,l]+m[i,l]*m[j,k]
                for i,j,k,l in combinations(range(5),4)]
    def evalw(x,y):
        return wedge([x,0,y,0,x*x],[0,y,0,x,x*y])
    def lead(x,y):
        return wedge([x,0,y,0,0],[0,y,0,x,0])
    assert not any(evalw(0,0))
    n=0
    for x,y in product(range(-4,5),repeat=2):
        L=lead(x,y)
        assert not any(pf(L))
        assert [a+b for a,b in zip(evalw(x,y),evalw(-x,-y))]==[2*t for t in L]
        n+=int(any(L))
    assert n==80
    mixed=[a-b-c for a,b,c in zip(lead(1,1),lead(1,0),lead(0,1))]
    assert any(pf(mixed))  # Taking just a mixed coefficient can fail.
    return dict(values=n,order=2,planted_mixed=pf(mixed),
                monomials_normal_quadric=comb(12+2-1,2))
def linecase():
    examples=[]
    for r in range(2,6):
        best=0
        for p in product(range(-3*(r-1),4),repeat=r-1):
            a=(*p,-sum(p));m=max(a)
            if not 0<m<=3:continue
            v=F(sum(t*t for t in a),m*m)
            assert v<=r*(r-1)
            best=max(best,v)
        assert best==r*(r-1)
        examples.append(int(best))
    return examples
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(bounds=bounds(),normal=leading(),line_case=linecase())
    f=Path(__file__).resolve().parent/'receipts/231_determinants.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('231 passed',out)
