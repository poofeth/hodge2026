#!/usr/bin/env python3
"""Moment ranks and determinants for signed finite configurations."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import json

def rank(m):
    a=[list(map(F,r)) for r in m]
    i=0
    for j in range(len(a[0])):
        p=next((p for p in range(i,len(a)) if a[p][j]),None)
        if p is None:continue
        a[i],a[p]=a[p],a[i]
        q=a[i][j]
        a[i]=[x/q for x in a[i]]
        for p in range(i+1,len(a)):
            if a[p][j]:
                a[p]=[x-a[p][j]*y for x,y in zip(a[p],a[i])]
        i+=1
    return i

def exp_mom(s,n):
    r=[F(1)]
    for k in range(1,n+1):
        r.append(-sum(r[k-j]*s(j) for j in range(1,k+1))/k)
    return r

def hankel(s,d,n=5):
    r=exp_mom(s,d+2*n)
    return rank([[r[d+1+i+j] for j in range(n)] for i in range(n)])

def signed():
    rows=[]
    for t in [0,1,2,5]:
        a=[(1,3,1),(1+t,3,-1),(2,-1,3),(-1,2,-2)]
        d=sum(abs(c) for x,y,c in a)
        def s(i,j):return sum(c*x**i*y**j for x,y,c in a)
        v=[(i,j) for i in range(4) for j in range(4-i)]
        q=rank([[s(i+k,j+l) for k,l in v] for i,j in v])
        assert q==(2 if t==0 else 4)
        orders=[]
        for u,w in product(range(1,4),repeat=2):
            f=lambda k:sum(c*(x*x*u+y*w+2)**k for x,y,c in a)
            h=hankel(f,d)
            assert h<=3
            orders.append(h)
        rows.append(dict(t=t,rank=q,max_tail=max(orders),length=d))
    assert rows[0]['rank']<rows[1]['rank']
    return rows

def faults():
    # A derivative at 1 and half the weight at 1 both have finite
    # linear moment rank yet infinite determinant-tail rank.
    dets=[]
    for s,q in [(lambda k:F(k),2),(lambda k:F(1,2),1)]:
        assert rank([[s(i+j) for i in range(7)] for j in range(7)])==q
        h=hankel(s,4)
        assert h==5
        dets.append(h)
    # s((a*x+b*y)^n) equals the sum of the nth powers of the
    # two eigenvalues of [[0,a],[b,0]], for every a,b. This
    # prescription does not give a finite set of points on the plane.
    def s(i,j):return F(2,comb(2*i,i)) if i==j else F(0)
    for a,b in product(range(1,5),repeat=2):
        def lin(k):return sum(comb(k,j)*a**j*b**(k-j)*s(j,k-j) for j in range(k+1))
        assert exp_mom(lin,12)==[1,0,-a*b]+[0]*10
    r=rank([[s(i,j) for j in range(20)] for i in range(20)])
    h=hankel(lambda k:s(k,k),6,7)
    assert r==20 and h==7
    return dict(tail_faults=dets,linear_false_positive_rank=r,quadratic_tail=h)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(signed=signed(),faults=faults())
    f=Path(__file__).resolve().parent/'receipts/202_signed_surface.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('202 passed',out)
