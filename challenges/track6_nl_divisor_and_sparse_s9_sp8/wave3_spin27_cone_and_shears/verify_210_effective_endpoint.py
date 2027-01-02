#!/usr/bin/env python3
"""Exact decomposable projectors and the conormal condition at m^2=4a."""
from itertools import combinations,product
from fractions import Fraction as F
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for t in s:
        b={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[x*y for x in r for y in q] for r in a for q in b]
    return a
def mm(a,b):
    return [[sum(u*v for u,v in zip(r,c)) for c in zip(*b)] for r in a]
def mt(a):
    return [list(r)for r in zip(*a)]
def mv(m,x):
    return [sum(i*j for i,j in zip(r,x))for r in m]
def dot(r,s):return sum(x*y for x,y in zip(r,s))
def e(i,j=99):return [int(i==k)+1j*int(j==k) for k in range(8)]
def merge(x,y):return [u for z in zip(x,y) for u in z]
def norm(x):return int(x.real)**2+int(x.imag)**2
G=[word(s) for s in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
def check():
    for i,j in product(range(7),repeat=2):
        m=mm(mt(G[i]),G[j])
        assert all(m[k][l]+m[l][k]==2*int(i==j and k==l) for k,l in product(range(8),repeat=2))
    x=e(0);y=e(1)
    # Necessarily u=c*x and v=d*y. The mixed coefficient forces c=d.
    k=[dot(x,mv(g,y)) for g in G]
    assert sum(norm(v) for v in k)==1
    assert dot(x,x)!=0 and dot(y,y)!=0
    return dict(clifford_entries=7**2*64,mixed=next(i for i,v in enumerate(k)if v))

def projections():
    o=e(99);a=e(0);x=e(0,4);y=e(1,5)
    pairs=[(merge(a,o),merge(o,a)),(merge(x,y),merge([-i.conjugate()for i in y],[i.conjugate() for i in x])),
           (merge(x,o),merge([i.conjugate()for i in y],o))]
    weights=[[0]*4 for _ in pairs]
    sizes=[]
    for j in range(4):
        n=0
        for gs in combinations(G,j):
            sp=word('III')
            for g in gs:sp=mm(g,sp)
            for w in ('I' if j in (0,3) else 'XJZ'):
                col=mm(word(w),word('J'))
                h=[[sp[i//2][k//2]*col[i%2][k%2] for k in range(16)] for i in range(16)]
                assert all(h[i][k]==-h[k][i] for i,k in product(range(16),repeat=2))
                for l,(a,b) in enumerate(pairs):
                    weights[l][j]+=norm(dot(a,mv(h,b)))
                n+=1
        sizes.append(n)
    assert sizes==[1,21,63,35]
    for w,(a,b) in zip(weights,pairs):
        assert sum(w)==8*sum(norm(a[i]*b[j]-a[j]*b[i])for i,j in combinations(range(16),2))
    rows=[[F(v,sum(w)) for v in w]for w in weights]
    assert [[8*v for v in row]for row in rows]==[[1,0,0,7],[1,0,6,1],[0,0,8,0]]
    goal=[(8+v)*s for v,s in zip([48,-8,8,0],sizes)]
    out=[sum(r[j]*n for r,n in zip(rows,[2,1,6]))/9 for j in range(4)]
    assert out==[F(v,sum(goal))for v in goal]
    assert F(2,9)*rows[0][3]!=out[-1]
    assert (2*3-8)<0 and sum(goal)==1344
    return dict(weights=weights,goal=goal,normalized=list(map(str,out)),threshold=4)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(projections=projections(),test=check())
    f=Path(__file__).resolve().parent/'receipts/210_effective_endpoint.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('210 passed',out)
