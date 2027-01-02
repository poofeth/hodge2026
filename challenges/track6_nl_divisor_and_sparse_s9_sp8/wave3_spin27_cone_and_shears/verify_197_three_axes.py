#!/usr/bin/env python3
"""Mixed-index orientation differences, exact interpolation and moment gaps."""
from fractions import Fraction as F
from itertools import combinations,product
from math import comb,gcd,prod
from functools import reduce
from pathlib import Path
import json

def z(i,j):
    if i//2==j//2:return -6
    if i%2==j%2:return -4
    return -2
def parts(S):
    return [sum(z(i,j) for i,j in combinations(range(16),2)
                if (i in S)+(j in S)==k) for k in (2,1,0)]
def partitions():
    I=[0,1,2];J=[0,2,5]
    c,d=parts(I),parts(J)
    diff=[s-t for s,t in zip(c,d)]
    assert diff==[-4,8,-4]
    for k in (1,2):
        # k=1 cannot see orientation. k=2 can, but loses the
        # separation between two overlapping degree intervals.
        vals={tuple(parts(t)) for t in combinations(range(16),k)}
        assert (len(vals)==1)==(k==1)
    assert set([-1,0,1])&set([1,2,3])=={1}
    assert set([-1,0,1]).isdisjoint([2,3,4])
    cnt=bad=0
    for v,x,y in product(range(-7,8),range(-7,8),range(8,12)):
        t=v-x;s=v+y
        actual=sum(e*t**(i+1)*s**(13-i) for i,e in enumerate(diff))
        assert actual==diff[0]*(x+y)**2*t*s**11
        bad+=int(actual!=diff[0]*t*s**13)
        cnt+=1
    return dict(I=c,J=d,delta=diff,tests=cnt,single_term_faults=bad)

def poly_mul(p,q):
    a=[0]*(len(p)+len(q)-1)
    for j,x in enumerate(p):
        for k,y in enumerate(q):a[j+k]+=x*y
    return a
def bases(T):
    out=[]
    for t in T:
        p=reduce(poly_mul,([-x,1] for x in T if t!=x),[1])
        b=prod(t-x for x in T if t!=x)
        out.append([F(y,b) for y in p])
    return out

def slopes():
    Y=list(range(6,18));A=bases(Y)
    cnt=0;near=0
    for n in [7,41,10**5,10**30+73]:
        # Closely spaced levels with integrally admissible primitives.
        w=[(F(-2),13),(F(2,n),n**12),(F(3,n),-2*n**12),(F(4),-5)]
        for v,v1 in zip(w,w[1:]):
            x=(v[0]*2+v1[0])/3
            dx=(v1[0]-v[0])/10**3
            high=[(l,b) for l,b in w if l>x]
            def evaluate(t):
                return [sum(b*(l-t)*(l+y)**11 for l,b in high) for y in Y]
            def restore(vals):
                return [sum(vals[j]*A[j][11-k] for j in range(12))/comb(11,k)
                        for k in range(12)]
            L=restore(evaluate(x));R=restore(evaluate(x+dx))
            M=[sum(b*l**k for l,b in high) for k in range(13)]
            assert all(L[k]==M[k+1]-x*M[k] for k in range(12))
            assert all((L[k]-R[k])/dx==M[k] for k in range(12))
            if dx<F(1,10**12):near+=1
            cnt+=12
    assert near
    # Eleven probes cannot detect a nonzero degree-eleven polynomial.
    missing=reduce(poly_mul,([-y,1] for y in Y[:-1]),[1])
    vals=[sum(c*y**j for j,c in enumerate(missing)) for y in Y]
    assert not any(vals[:-1]) and vals[-1]
    return dict(slopes=cnt,tiny_gaps=near,eleven_probe_fault=vals[-1])

def lattice():
    gaps=[]
    for k in range(2,15):
        vals={sum(z(i,j) for i,j in combinations(t,2)) for t in combinations(range(16),k)}
        l=reduce(gcd,(v-min(vals) for v in vals))
        assert l>0
        gaps.append(l)
    assert gaps[0]==gaps[-1]==2
    for p,q in product(range(1,9),range(2,23)):
        if gcd(p,q)==1:assert (F(q**12)*F(p,q)**12).denominator==1
    return dict(steps=gaps,last_power=len(gaps)-1)

def limits():
    # Telescoping across a closed component with signed, arbitrarily large weights.
    # The two sides must have the same limiting affine values.
    M=[F(5)*F(1,3)**k for k in range(13)]
    for k in range(12):assert M[k+1]==F(1,3)*M[k]
    M[7]+=F(1,2)
    assert sum(M[k+1]!=F(1,3)*M[k] for k in range(12))==2
    return dict(terms=len(M),planted_errors=2)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(partitions=partitions(),slopes=slopes(),lattice=lattice(),limits=limits())
    f=Path(__file__).resolve().parent/'receipts/197_three_axes.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('197 passed',out)
