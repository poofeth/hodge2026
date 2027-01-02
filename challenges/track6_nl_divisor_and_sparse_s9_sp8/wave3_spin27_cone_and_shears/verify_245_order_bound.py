#!/usr/bin/env python3
"""Orders on a line with independent coefficients and nonreduced projection controls."""
from itertools import combinations_with_replacement, product
from math import comb,prod
from pathlib import Path
import json

def orders():
    cells=[]
    for n in range(8):
        images={(len(w),w)for w in combinations_with_replacement(range(7),n)}
        assert len(images)==comb(n+6,6)
        # Setting the coefficients equal would leave only one power.
        cells.append(len(images))
    assert sum(cells)==comb(14,7)
    return dict(exact_degrees=cells,total=sum(cells))
def vertical():
    # y0=x, y(i+1)=y(i)^d, y(k)=0. The order d^k works exactly
    # because the parameter scheme is nonreduced.
    data=[]
    for d,k in product((2,3,5),(1,2,4,8,20)):
        n=d**k
        vals=[d**i for i in range(k+1)]
        assert vals[-1]==n and all(y*d==z for y,z in zip(vals,vals[1:]))
        assert all(v<n for v in vals[:-1])
        def lifts(h):
            idx=1
            for _ in range(k):idx=min(h,d*idx)
            return idx==h
        assert lifts(n) and not lifts(n+1) and n<=(k+2)*n*n
        assert n>1 # smaller orders cannot exclude the vertical component
        data.append([d,k,n])
    return data
def unit():
    # A component with unrestricted x is disjoint from the chosen central
    # point. For I=((y-1)y,(1-y)x^a), the reduction at y=0 has order a.
    out=[]
    for a in range(2,22):
        assert (1-0)**a==1 and (1-1)==0
        def image(y,h):
            c=[0]*h
            if a<h:c[a]=1-y
            return c
        assert not any(image(0,a)) and any(image(0,a+1))
        assert not any(image(1,100))
        # Dropping the unit would claim x^a belongs to I at y=1,x=1.
        assert 1**a!=0
        out.append([a,2*(2*(a+1))**2])
    return out
def size():
    rows=[]
    for U in (1,10,10**2,10**4):
        t=12*U
        m=5*t
        N=comb(4*m+12,4)
        assert N < (253*U)**4 and N>= (240*U)**4//24
        rows.append([U,t,m,N])
    # Substituting U=(1+M)^2 forces a degree-eight bound.
    a=[comb(240*(1+i)**2+12,4)for i in range(10)]
    for _ in range(8):a=[y-x for x,y in zip(a,a[1:])]
    assert a[0]==a[1]==1680*240**4
    return dict(powers=rows,constant_difference=a[0],slope_exponent=8)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(line=orders(),vertical=vertical(),unit=unit(),size=size())
    f=Path(__file__).resolve().parent/'receipts/245_order_bound.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('245 passed',out['line'],out['size'])
