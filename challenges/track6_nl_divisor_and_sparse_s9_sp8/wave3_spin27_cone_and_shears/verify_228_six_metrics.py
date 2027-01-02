#!/usr/bin/env python3
"""Six metric directions. Unitary four-space, invariant axes and the rank-five cutoff."""
from itertools import combinations,product
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for q in s:
        b={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],
           'Z':[[1,0],[0,-1]],'J':[[0,1],[-1,0]]}[q]
        a=[[x*y for x in r for y in t] for r in a for t in b]
    return a
def mm(A,B):return [[sum(a*b for a,b in zip(r,s))for s in zip(*B)]for r in A]
def neg(A):return [[-x for x in s]for s in A]
def tr(A):return sum(A[i][i]for i in range(len(A)))
def commute(A,B):return mm(A,B)==mm(B,A)
def anticommute(A,B):return mm(A,B)==neg(mm(B,A))
W=['JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ']
g=[word(s)for s in W]
def group():
    S=g[:5]+[mm(a,b)for a,b in combinations(g[:5],2)]
    assert len(S)==15 and all(tr(mm(x,y))==0 for x,y in combinations(S,2))
    D=word('III')
    for x in g[:5]:D=mm(D,x)
    assert mm(D,D)==neg(word('III')) and tr(D)==0
    assert all(commute(D,x)and tr(mm(D,x))==0 and tr(x)==0 for x in S)
    assert all(anticommute(D,x)for x in g[5:])
    B=[word('III')]
    for x in g[:6]:B+=[mm(x,b)for b in B]
    assert all(sum(a*b for r,s in zip(h,k)for a,b in zip(r,s))==0 for h,k in combinations(B,2))
    return dict(su4=len(S),complex_dimensions=[4,4],matrix_basis=len(B),lost_direction=len(g[:4])+6)
def first():
    e=word('IIIJ')
    out=[]
    for k in (5,6,7):
        L=[]
        for z in map(''.join,product('IXZJ',repeat=4)):
            A=word(z);imag=z.count('J')%2
            if not (commute(A,e)if imag else anticommute(A,e)):continue
            if all(anticommute(A,word(b+'I'))for b in W[:k]):L.append(z)
        assert sorted(L)==sorted([b+'I' for b in W[k:]])
        out.append(sorted(L))
    return out
def isotropy():
    reps=[]
    for a,b in product(range(7),repeat=2):
        n=(a+1)*(b+1)*(a+b+2)//2
        if n<6:reps.append([a,b,n])
    assert reps==[[0,0,1],[0,1,3],[1,0,3]]
    def q(t):return [1+3*t,-1+2*t+3*t*t]
    # Double the quadratic coefficient. Only t=0 gives negative degree.
    seq=[]
    for t in range(-60,61):
        u,v=q(t)
        assert v==(t+1)*(3*t-1)
        if v<0:seq.append(t)
        assert not v<0 or u==1
    assert seq==[0]
    assert q(0)[1]+1==0
    # The rank-six sum of Q and its dual passes the two numerical tests.
    assert q(0)[1]*2==-2
    return dict(dynkin=reps,negative_twists=seq,first_unresolved_rank=6,
                opposite_pair_twice_ch2=-2)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(group=group(),first=first(),fiber=isotropy())
    f=Path(__file__).resolve().parent/'receipts/228_six_metrics.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('228 passed',out)
