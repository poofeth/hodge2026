#!/usr/bin/env python3
"""Integral four-torus restriction of Z and the fourth-character test."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
import json

pairs=list(combinations(range(4),2))
def word(s):
    a=[[1]]
    for t in s:
        b={'I':[(1,0),(0,1)],'X':[(0,1),(1,0)],'J':[(0,1),(-1,0)],'Z':[(1,0),(0,-1)]}[t]
        a=[[x*y for x in r for y in q] for r in a for q in b]
    return a

def scale(a,q):return [[q*x for x in r]for r in a]
def add(a,b):return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def mm(a,b):return [[sum(x*y for x,y in zip(r,s)) for s in zip(*b)] for r in a]
def ct(a):return [[x.conjugate() for x in s] for s in zip(*a)]
def det(a):
    return sum((-1)**sum(i>j for i,j in combinations(p,2))*prod(a[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(a))))
def second(a):
    return [[a[i][k]*a[j][l]-a[i][l]*a[j][k] for k,l in pairs] for i,j in pairs]
def trace(a):return sum(x[i] for i,x in enumerate(a))
def integers(a):
    b=[[int(x.real) for x in r] for r in a]
    assert a==b
    return b

f=[1,0,0,0,0,1]
G=[[x*y-int(i==j) for j,y in enumerate(f)] for i,x in enumerate(f)]
def form(a):
    return sum(x*y*a[i][j] for i,x in enumerate(f) for j,y in enumerate(f))

def test_lines():
    # Gaussian integers. Every operation on these small components is exact.
    e=word('IJ')
    A=[scale(word(x+y),1j if y=='J' else 1)for x,y in product('IXZ','XJZ')]
    A.append(scale(word('JI'),1j))
    assert len(A)==10
    basis=A+[add(a,b)for a,b in combinations(A,2)]
    negative=0
    for a in basis:
        assert a==ct(a)
        assert mm(a,e)==scale(mm(e,[list(row) for row in zip(*a)]),-1)
        T=scale(second(a),-1)
        assert trace(T)==form(T)==trace(mm(a,a))/2
        assert T==ct(T)
        # Single line: t^* G t = c G, including the exact sign on primitives.
        assert mm(mm(T,G),T)==scale(G,det(a))
        assert det(a).real>=0 and det(a).imag==0
        if det(a):negative+=int(mm(mm(T,G),T)!=scale(G,-det(a)))
    singular=scale(second(add(A[0],A[6])),-1)
    assert trace(singular).real>0 and all(singular[i][j]==0 for i,j in product(range(6),repeat=2) if i or j)
    assert mm(G,G)==[[int(i==j)for i in range(6)]for j in range(6)]
    assert trace(G)==-4 and form(G)==2
    # A negative time orientation alone would invalidate the spectral conclusion.
    assert mm(mm(scale(singular,-1),G),scale(singular,-1))==scale(G,0)
    assert trace(scale(singular,-1)).real<0 and negative
    return dict(basis=len(A),quadratic_checks=len(basis),sign_faults=negative,
                signature=[1,5],rank_one=integers(singular)[0][0])

def wedge(a,b):
    t=defaultdict(int)
    for i,x in a.items():
        for j,y in b.items():
            s=i+j
            if len(set(s))==len(s):
                t[tuple(sorted(s))]+=(-1)**sum(u>v for u,v in combinations(s,2))*x*y
    return {i:x for i,x in t.items() if x}

def combine(rows):
    t=defaultdict(int)
    for k,v in rows:
        for j,c in v.items():t[j]+=k*c
    return {j:c for j,c in t.items() if c}

def star(a):
    return [(-1)**(i+1)*a[i^1].conjugate() for i in range(len(a))]

def compress(corrupt=False):
    # Pull back every p and q before expanding the exterior formula.
    # The four columns have length two. Divide the quartic by 16.
    x=[int(i==0)+1j*int(i==2)+int(i==5)+1j*int(i==7) for i in range(16)]
    y=[int(i==8)+1j*int(i==10)+int(i==13)+1j*int(i==15) for i in range(16)]
    if corrupt:y[15]*=-1
    U=[list(row) for row in zip(x,star(x),y,star(y))]
    assert mm(ct(U),U)==scale(word('II'),4)
    p=[{(j,):v for j,v in enumerate(r) if v} for r in U]
    q=[{(j+4,):(-1)**i*v.conjugate() for j,v in enumerate(U[i^1]) if v} for i in range(16)]
    def pair(p):
        return combine((1,wedge(p[i],p[i+1])) for i in range(0,16,2))
    E=pair(p);F0=pair(q)
    L=combine(((-1)**i,wedge(p[i],q[i^1]))for i in range(16))
    terms=[(-4,wedge(E,F0)),(1,wedge(L,L))]
    for w in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ'):
        g=word(w+'I')
        Np=[combine((r[i],q[j])for j,r in enumerate(g) if r[i])for i in range(16)]
        D=combine((1,wedge(v,z)) for i in range(0,16,2)
                  for v,z in [(p[i],Np[i+1]),(Np[i],p[i+1])])
        terms.append((1,wedge(D,D)))
    Z=combine(terms)
    T=integers([[-Z.get(a+(i+4,j+4),0) for i,j in pairs]for a in pairs])
    assert all(v%16==0 for row in T for v in row)
    T=[[v//16 for v in row] for row in T]
    return T

def witness():
    T=compress()
    assert T==ct(T) and trace(T)==form(T)==36
    eigen=[[1,0,0,0,0,1],[1,0,0,0,0,-1],[0,1,0,0,0,0],
           [0,0,0,0,1,0],[0,0,1,1,0,0],[0,0,1,-1,0,0]]
    vals=[18,6,6,6,6,-6]
    assert det(eigen)!=0
    assert mm(eigen,T)==[list(map(lambda u:u*z,v))for v,z in zip(eigen,vals)]
    assert form(T)==36 and T!=compress(True)
    A=mm(mm(T,G),T)
    assert add(A,scale(G,-36))==[[144*x*y for x in f] for y in f]
    v=[eigen[-1]]
    assert mm(mm(v,add(A,scale(G,-35))),ct(v))==[[-2]]
    return dict(matrix=T,spectrum=vals,plane_minimum=36)

def average():
    # Average over the unit sphere of imaginary quaternionic structures.
    top=F(comb(18,5),18)
    assert top==comb(8,2)+F(8*comb(7,2)*4,3)+F(comb(8,4)*16,5)==476
    dims=[comb(16,j)*comb(16,8-j) for j in range(9)]
    assert sum(dims)==comb(32,8)
    N=dims[4]-dims[3]
    assert N==866320 and top*36/N==F(9,455)
    assert top*36/dims[4]!=F(9,455)
    # The real rotation reducing four-occupied lines has coefficients
    # (3/5)^4,(4/5)^4 and six mixed pairs each weighted (3/5)^2(4/5)^2.
    assert 1-F(3,5)**4-F(4,5)**4==2*F(12,25)**2>0
    return dict(angular_degree=int(top),singlets=N,universal_bound=str(top*36/N))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertion checks')
    out=dict(lines=test_lines(),witness=witness(),average=average())
    root=Path(__file__).resolve().parent/'receipts'
    root.mkdir(exist_ok=True)
    (root/'168_plane_energy.json').write_text(json.dumps(out,indent=2)+'\n')
    print('168 passed',out['witness']['spectrum'],out['average'])
