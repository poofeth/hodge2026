#!/usr/bin/env python3
"""Rank-two obstruction using three translation pairs on an avoiding plane."""
from itertools import combinations,product
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for q in s:
        b={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],
           'Z':[[1,0],[0,-1]],'J':[[0,1],[-1,0]]}[q]
        a=[[x*y for x in r for y in t] for r in a for t in b]
    return a

def mul(a,b):
    return [[sum(x*y for x,y in zip(u,v)) for v in zip(*b)] for u in a]
G=[word(t) for t in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
def clifford():
    d=[word('III')]
    for m in G[:6]:d=d+[mul(m,x) for x in d]
    assert len(d)==64
    for i,x in enumerate(d):
        for j,y in enumerate(d):
            assert sum(a*b for r,s in zip(x,y) for a,b in zip(r,s))==8*int(i==j)
    return len(d)

P=[0,1,8,9]
C=list(combinations(P,2))
eps=word('IIIJ')
G16=[word(t+'I') for t in ('III','JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]

def exterior(g,i,j,k,l):
    return g[i][k]*g[j][l]-g[i][l]*g[j][k]
def T(i,j,k,l,t=0):
    return (2*sum(exterior(g,i,j,k,l) for g in G16)
            +4*eps[i][j]*eps[k][l]-t*exterior(G16[-1],i,j,k,l))

def plane():
    mat=[[T(i,j,k,l) for k,l in C] for i,j in C]
    assert mat==[[6,0,0,0,0,6],[0,4,0,0,0,0],[0,0,2,2,0,0],
                 [0,0,2,2,0,0],[0,0,0,0,4,0],[6,0,0,0,0,6]]
    # Independent rows with disjoint supports.
    assert len({tuple(r)for r in mat})==4
    assert all(comb(i,2)!=4 for i in range(5))
    return mat
def test(omit,t):
    u=[(i,i+8,1 if i==1 else -1) for i in [1,3,5,7] if i not in omit]
    I=sorted({a^m for i,j,c in u for a in [i,j] for m in [0,1]})
    if omit==[5]:assert not any(G16[-1][i][j] for i in I for j in P)
    Y={(i,j):[(-1)**(k+l)*T(i,j,k^1,l^1,t) for k,l in C] for i,j in product(I,repeat=2)}
    def v(i,j,k,l):return sum(x*y*s for x,y,s in zip(Y[i,j],Y[k,l][::-1],(1,-1,1,1,-1,1)))
    R=W=0
    for i,j,c in u:
        for k,l,d in u:
            k^=1;l^=1
            R+=c*d*v(i,j,k,l)
            W+=c*d*(v(i,j,k,l)-v(i,k,j,l)+v(i,l,j,k))
    return [R,W,str(R-F(W,3))]
def tests():
    a=test([5],0); b=test([7],0)
    assert a==b==[-144,-384,'-16']
    assert test([5],1)==test([5],113)==a
    f=test([5,7],0)
    assert F(f[-1])>0
    wrong=test([7],8)
    assert wrong!=a
    return dict(corrected=a,restricted=b,omitted_two=f,wrong_omission=wrong)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(basis=clifford(),plane=plane(),pairings=tests())
    f=Path(__file__).resolve().parent/'receipts/208_low_rank_hulls.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('208 passed',out)
