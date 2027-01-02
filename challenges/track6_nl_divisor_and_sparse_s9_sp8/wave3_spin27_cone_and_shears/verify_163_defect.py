#!/usr/bin/env python3
"""Polar line quotient, reduced surface defect, and extremal projector tests."""
from fractions import Fraction as F
from math import comb,factorial
from itertools import product
from random import Random
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent

def add(*x):return [sum(t) for t in zip(*x)]
def mul(x,y):return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(5)]
def sc(a,x):return [a*b for b in x]
def sub(x,y):return add(x,sc(-1,y))
def ex(a):return [F(a**i,factorial(i)) for i in range(5)]
one=ex(0)
def cut(a):return sub(one,ex(-a))
def chern(x):
    c=[1]
    for i in range(1,5):
        c.append(sum((-1)**(k-1)*factorial(k)*x[k]*c[i-k] for k in range(1,i+1))/i)
    return c

def chern_tests():
    cnt=faults=0
    for a,b,q,w in product(range(1,5),range(1,4),range(1,6),range(-4,5)):
        S=mul(cut(a),cut(b))
        sigma=mul(sub(ex(q),one),cut(w))
        delta=add(S,sigma)
        assert delta[2]==a*b+q*w
        assert 2*delta[3]==-a*b*(a+b)+q*w*(q-w)
        C=sc(8,one)
        C=sub(C,sc(5,ex(-1)))
        values=[]
        for R in (5,12,23,100):
            U=R+q
            D=add(C,ex(U),ex(R-w),sc(-1,ex(U-w)))
            I=mul(ex(R),sub(one,S))
            Q=sub(D,I)
            assert Q==add(C,mul(ex(R),delta))
            assert Q[3]-C[3]==delta[3]+R*delta[2]
            assert Q[4]-C[4]==delta[4]+R*delta[3]+R*R*delta[2]/2
            A=chern(I);B=chern(Q)
            assert A[2]==a*b and A[3]==a*b*(a+b-R)
            assert mul(A,B)==chern(D)
            M=add(mul(ex(-q),sub(one,S)),mul(cut(q),ex(-w)))
            assert M==sub(one,mul(ex(-q),delta))
            faults+=int(M!=add(one,mul(ex(-q),delta)))
            values.append((R,A[4]))
            cnt+=1
        # c4 of the ideal is quadratic in the growing exponent.
        assert sum(y/prod(x-u for u,v in values if u!=x) for x,y in values)==0
    assert faults>=cnt*9//10
    return dict(samples=cnt,wrong_sign=faults)

def prod(x):
    y=1
    for z in x:y*=z
    return y

def surface_union():
    # T=(g,a*b), S=(g,a), moving component =(g,b);
    # the intersection curve (g,a,b) has degree g*a*b.
    tests=bad=0
    for g,a,b in product(range(1,6),repeat=3):
        S=mul(cut(g),cut(a))
        R=mul(cut(g),cut(b))
        T=mul(cut(g),cut(a+b))
        C=mul(S,cut(b))
        assert add(S,R)==add(T,C)
        assert C[3]==g*a*b
        for m in (g+b,g+b+1,g+a+b):
            U=[(-1)**j*z for j,z in enumerate(T)]
            U=mul(U,ex(-m))
            B=-m*T[2]-2*T[3]
            assert U[3]-T[3]==B
            # The moving quotient is generically generated when m<=g+a+b.
            assert U[3]-R[3]+S[3]+m*S[2]==g*b*(g+a+b-m)
            assert B+m*S[2]+2*S[3]==g*b*(g+a+b-m)+g*a*b
            bad+=int(B-m*S[2]+2*S[3]<0)
            tests+=1
    assert bad>0
    return dict(samples=tests,wrong_sign=bad)

def local():
    # R^5/(x,y,0,0,0) -> (x,y) + R^3. At each positive
    # homogeneous degree test relations by incidence on monomials.
    n=0
    for d in range(100):
        # y*u-x*v, u,v homogeneous of degree d
        # Exponent i of x indexes a basis in each homogeneous part.
        source=[(slot,i) for slot in range(2) for i in range(d+1)]
        M={p:(i+slot,(-1)**slot) for p in source for slot,i in [p]}
        image={m for m,v in M.values()}
        assert len(image)==d+2 and len(source)-len(image)==d
        def apply(rel):
            coeff={}
            for p,v in rel.items():
                j,w=M[p]
                coeff[j]=coeff.get(j,0)+w*v
            return {j:z for j,z in coeff.items() if z}
        ker=[{(0,i+1):1,(1,i):1} for i in range(d)]
        assert all(not apply(rel) for rel in ker)
        assert len({max(row) for row in ker})==d
        if d:
            ker[0][(1,0)]=-1
            assert apply(ker[0])=={1:2}
        n+=1
    # Replacing y by y^2 changes the length of the double dual defect.
    lengths=[sum(i<a and j<b for i,j in product(range(6),repeat=2))
             for a,b in ((1,1),(1,2),(2,3))]
    assert lengths==[1,2,6]
    return dict(degrees=n,lengths=lengths,wrong_relations=n-1)

def directions():
    rng=Random(163);cnt=bad=0
    samples=[[F(1,2)]*2+[F(0)]*14,[F(1,16)]*16,[F(1)]+[F(0)]*15]
    for _ in range(300):
        p=[F(0)]*16
        pairs=rng.randrange(1,15)
        for j in range(pairs):
            for k in rng.sample(range(16),2):p[k]+=F(1,2*pairs)
        samples.append(p)
    low=0
    for p in samples:
        w=-F(rng.randrange(1,1000),16)
        x=[w*(16-240*i) for i in p]
        assert sum(x)==16*w
        for i in range(16):
            assert F(sum(x)-x[i],240)==p[i]*w
        v=sum(x[i]*x[j] for i in range(16) for j in range(i))/comb(16,2)
        assert v==w*w*(16-240*sum(i*i for i in p))
        if max(p)<=F(1,2):
            assert v>=-104*w*w
            low=min(low,v/(w*w));cnt+=1
        else:
            assert v<-104*w*w
            bad+=1
    assert low==-104 and bad==1
    return dict(samples=cnt,minimum=int(low),dropped_cap_faults=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(chern=chern_tests(),surfaces=surface_union(),local=local(),directions=directions())
    f=ROOT/'receipts/163_defect.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('163 passed',out)
