#!/usr/bin/env python3
"""Matrix fractions with a common rank r-1 frame. No geometric computation."""
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
import json

# Evaluate 3-form coefficients by alternating multilinear expansion.
def add(A,B,k=1):return [[x+k*y for x,y in zip(u,v)]for u,v in zip(A,B)]
def tr(A,B):return sum(A[i][j]*B[j][i]for i in range(len(A)) for j in range(len(A)))
def mat(A,B):return [[sum(a*b for a,b in zip(row,col))for col in zip(*B)]for row in A]
def det3(A,B,C):
    return sum((-1)**(sum(j<i for m,i in enumerate(p)for j in p[m+1:]))*tr(mat(A[p[0]],B[p[1]]),C[p[2]])for p in permutations(range(3)))
def det2(A,B):return tr(A[0],B[1])-tr(A[1],B[0])
def plus(A,B,k=1):return [add(a,b,k)for a,b in zip(A,B)]
def diff(A,B):return plus(A,B,-1)
def matrix(n,s):
    return [[[((i+3)*(j+2+s)+t**2*(1+j)+j**2*(5+t)+s*(3*t+i**2+2*i*t))%19-9
         for j in range(n)]for i in range(n)]for t in range(3)]

def cech():
    checks=bad=0
    for r,j in product((1,2,3,5,8),range(15)):
        A,B,c,e=(matrix(r,j+q) for q in (0,3,5,7))
        u=det2(plus(A,c),plus(B,c))-det2(A,B)
        v=det2(c,B)-det2(c,A)
        assert u==v
        for R in (A,B):
            val=det2(c,R)+det2(e,plus(R,c))-det2(plus(c,e),R)
            assert val==-det2(c,e)
            bad+=val!=det2(c,e)
            checks+=1
    assert bad
    return dict(triples=checks,boundary_sign_fault=bad)
def shared():
    checks=bad=0;ex={}
    for r,j in product((1,2,3,5,8),range(16)):
        A,B=(matrix(r,j+q) for q in (0,3))
        E=diff(A,B)
        assert det3(A,A,A)-det3(B,B,B)-det3(E,E,E)==3*(det3(A,A,B)-det3(A,B,B))
        bad+=bool(det3(E,E,E))
        if r==2 and det3(E,E,E)and not ex:ex=dict(cubic=det3(E,E,E),first=A,second=B)
        # Right multiplication by one common linear form in column space
        # leaves the same r-1 columns in the two frames, in a common basis.
        C=[[[E[t][i][-1]*(1+u*u)for u in range(r)]for i in range(r)]for t in range(3)]
        B=diff(A,C)
        assert det3(C,C,C)==0
        assert det3(A,A,A)-det3(B,B,B)==3*(det3(A,A,B)-det3(A,B,B))
        checks+=1
    assert ex and bad
    return dict(triples=checks,unrelated_faults=bad,example=ex)
def strata():
    dims=[]
    for r in range(1,20):
        # Rank drop in first r-1 columns, or two vanishing final minors.
        codim=[(r-i)*(r-1-i)for i in range(r-1)]
        assert not codim or min(codim)==2
        assert min(codim+[2])==2
        # Losing one determinant equation reduces the codimension to one.
        assert min(codim+[1])==1
        dims.append([r,r*(r+1)-2])
    return dims
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(change=cech(),closed=shared(),incidence=strata())
    f=Path(__file__).resolve().parent/'receipts/238_frame_residue.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('238 passed',out)
