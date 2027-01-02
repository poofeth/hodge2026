#!/usr/bin/env python3
"""Central points, the deleted cell, and the two margins for line persistence."""
from math import isqrt
from itertools import product
from pathlib import Path
import json

def ceilroot(a):
    assert a>=0
    return isqrt(a)+(isqrt(a)**2!=a)
def grids():
    ans=[]
    for q,r,s in ((11,3,4),(23,5,5)):
        assert r*s>q
        # 2 sqrt(q)-(r+s-1) is positive. Lower bound by 3/5 or 1/2.
        n=6 if q==11 else 5
        assert (10*(r+s-1)+n)**2<400*q
        assert 2*q<(r+s)**2 and (r+s)**2>4*q
        checks=0;missed=0;worst=None
        for C in (0,1,17,100,1911,10000):
            for R in range(1,4001):
                w=ceilroot(q*R**2+C); E=w*w-q*R**2-C; j=ceilroot(E)
                assert 0<=E<2*w and j*j>=E
                # f plays the part of a fixed separating degree.
                for f in (0,7,30):
                    inequalities=(2*w-(r+s-1)*R-j-f,2*w-r*R-2*j-f)
                    if min(inequalities)<=0:
                        missed+=1
                        continue
                    loss=(r+s)*R-2*w+j+f
                    assert loss<R and 2*w-f-r*R>=2*j+1
                    checks+=1
                    if R==4000:worst=inequalities
                if R>=max(400,ceilroot(C),10*f):
                    # sqrt(2w)+1 <= sqrt(12R)+1 < R/4
                    assert w<=6*R and 4*j<R
                    assert min(inequalities)>0
        assert missed and checks and min(worst)>0
        ans.append(dict(q=q,shape=[r,s],lower_tenths=n,checks=checks,small_cases=missed,big_slack=list(worst)))
    return ans

def rank(A,p=101):
    # Sparse elimination at integer evaluation nodes.
    pivots={}
    for row in A:
        x={i:a%p for i,a in enumerate(row)if a%p}
        while x:
            i=min(x);a=x[i]
            if i not in pivots:
                pivots[i]={j:b*pow(a,-1,p)%p for j,b in x.items()}
                break
            for j,b in pivots[i].items():
                v=(x.get(j,0)-a*b)%p
                if v:x[j]=v
                elif j in x:del x[j]
    return len(pivots)
def interpolation():
    # Projective plane model. At degree K+(r+s)R-l compare
    # the whole rectangular grid with the grid minus one R by R cell.
    data=[]
    for r,s in ((3,4),(5,5)):
        for R in (1,2,3):
            points=list(product(range(1,r*R+1),range(1,s*R+1)))
            for loss in (R-1,R):
                a=(r+s)*R-loss-3
                mons=[(i,j)for i in range(a+1)for j in range(a-i+1)]
                ev=lambda u,v: [pow(u,i,101)*pow(v,j,101)%101 for i,j in mons]
                A=[ev(*x)for x in points]
                B=[w for w,(u,v)in zip(A,points)if u>R or v>R]
                defects=[len(z)-rank(z)for z in (A,B)]
                assert defects==[(loss+1)*(loss+2)//2,0 if loss<R else 2]
                data.append([r,s,R,loss,*defects])
    return data
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(sizes=grids(),codimensions=interpolation())
    f=Path(__file__).resolve().parent/'receipts/235_grid_sections.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('235 passed',out)
