#!/usr/bin/env python3
"""Local rank threshold. Verify the Clifford span, B3 list and quadric Chern tests."""
from itertools import combinations, product
from math import prod, comb
from fractions import Fraction as F
from pathlib import Path
import json

# Use signed words for all products. On the marked spatial 8-space the
# g_i and their commutators give the full Lie algebra of rotations.
words=['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']
def axis(s):
    return tuple((i^sum(1<<j for j,c in enumerate(s[::-1])if c in 'XJ'),
                 (-1)**sum((i>>j if c=='Z' else 1+(i>>j))&1
                            for j,c in enumerate(s[::-1])if c in 'JZ'))for i in range(8))
def mm(x,y):
    return tuple((x[i][0],s*x[i][1])for i,s in y)
def neg(x):
    return tuple((i,-s)for i,s in x)
def dot(x,y):
    return sum(a*b for (i,a),(j,b)in zip(x,y)if i==j)
def clifford():
    g=[axis(s)for s in words]
    one=axis('III')
    assert all(mm(x,x)==neg(one)for x in g)
    assert all(mm(x,y)==neg(mm(y,x))for x,y in combinations(g,2))
    def span(k):
        L=g[:k]+[mm(a,b)for a,b in combinations(g[:k],2)]
        assert all(mm(a,a)==neg(one)for a in L)
        assert all(dot(a,b)==0 for a,b in combinations(L,2))
        return len(L)
    H=[one]
    for x in g[:6]:H+=[mm(x,u)for u in H]
    assert len(H)==64 and all(dot(a,b)==0 for a,b in combinations(H,2))
    assert span(7)==28==comb(8,2)and span(6)==21
    return dict(generators=len(g),skew=span(7),associative=len(H),lost_metric=span(6))

def b3(a,b,c):
    # Twice the coordinates of rho+lambda for highest weight
    # a*e1+b*(e1+e2)+c*(e1+e2+e3)/2.
    u=(5,3,1);v=(5+2*a+2*b+c,3+2*b+c,1+c)
    q=prod(F(x,y)for x,y in zip(v,u))*prod(F(v[i]**2-v[j]**2,u[i]**2-u[j]**2)
                                           for i,j in combinations(range(3),2))
    assert q.denominator==1
    return int(q)
def reps():
    small=[]
    for x in product(range(14),repeat=3):
        d=b3(*x)
        assert d>=max(x)+1
        if d<14:small.append([list(x),d])
    assert small==[[[0,0,0],1],[[0,0,1],8],[[1,0,0],7]]
    assert b3(0,1,0)==21 and b3(2,0,0)==27 and b3(0,0,2)==35
    assert all(b3(*v)>=14 for v in [(13,0,0),(0,13,0),(0,0,13)])
    # Restriction to rotations of the fixed six-dimensional complement.
    signs=list(product((-1,1),repeat=3))
    data=[]
    for parity in (1,-1):
        W=[x for x in signs if prod(x)==parity]
        assert len(W)==4 and all(sum(w[j]for w in W)==0 for j in range(3))
        C=[[sum(F(w[i]*w[j],4)for w in W)for j in range(3)]for i in range(3)]
        assert C==[[int(i==j)for j in range(3)]for i in range(3)]
        data.append([list(w)for w in W])
    return dict(dynkin=small,half_spin_doubled=data,
                first_excluded=[b3(0,1,0),b3(2,0,0),b3(0,0,2)])
def chern():
    # ch_2 of a homogeneous block on the 6-quadric times the color line.
    # Input degree on Q, degree of the multiplicity line on P^1.
    def ch(n,q,d,t):
        return (n*d,t,n*d*d/2+q,d*t) # (c1_x,c1_y,ch2_xx,ch2_xy)
    def add(*L):return tuple(map(sum,zip(*L)))
    # The spin weights along the first oriented plane are half-integral.
    for k in range(-32,33):
        d=F(2*k+1,2)
        assert ch(4,F(-1,2),d,0)[2]>=0
    assert ch(4,F(-1,2),F(0),0)[2]<0  # planted failure to descend by (-1,-1)
    # In the vector case, 2*ch2_xx = -2+6d^2+sum(t_i^2).
    # Negative forces d=0 and at most one t_i=+1 or -1.
    cases=[]
    for rank in range(7,14):
        good=[]
        for d in (-1,0,1):
            for t in (-1,0,1):
                c=add(ch(6,-1,F(d),7),ch(1,0,F(t),-7))
                if c[0]or c[2]>=0:continue
                assert d==t==0 and c[3]==0 and c[3]!=2*c[2]
                good.append([int(c[2]),int(c[3])])
        assert good==[[-1,0]]
        cases.append([rank,*good[0]])
    # At 14 there are two copies of the spatial vector under the
    # group fixing one real spatial direction. A restriction of the
    # symplectic quotient has two 6s and two lines of opposite twists.
    # Its Chern signature does come from -H^2.
    terminal=add(ch(6,-1,F(0),0),ch(6,-1,F(0),0),
                 ch(1,0,F(1),-1),ch(1,0,F(-1),1))
    assert terminal==(0,0,-1,-2)
    # A single line twist with both degrees positive fails the mixed test.
    wrong=add(ch(6,-1,F(0),0),ch(6,-1,F(0),0),
              ch(1,0,F(1),1),ch(1,0,F(-1),-1))
    assert wrong[2]==-1 and wrong[3]!=-2
    return dict(vector_candidates=cases,first_possible=14,
                rank14=list(map(int,terminal)),planted_sign=list(map(int,wrong)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(clifford=clifford(),representations=reps(),chern=chern())
    f=Path(__file__).resolve().parent/'receipts/226_cone.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('226 passed',out['clifford'],out['chern'])
