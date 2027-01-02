#!/usr/bin/env python3
"""Finite identities for logarithms, divisor spans and relative K1."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, lcm
from pathlib import Path
import json

def log_test():
    C=[0]+[F(1,factorial(i)) for i in range(1,5)]
    def mul(x,y):
        return [sum(x[i]*y[k-i] for i in range(k+1)) for k in range(5)]
    p=[1,0,0,0,0];psum=[[0]*5 for j in range(5)]
    for j in range(1,5):
        p=mul(p,C)
        psum[j]=[F((-1)**(j+1),j)*x for x in p]
    assert [sum(a) for a in zip(*psum)]==[0,1,0,0,0]
    def pair(x,y,drop=False):
        return sum(psum[i][x]*psum[j][y] for i in range(1,4) for j in range(1,5-i)
                   if (i,j)!=(2,2) or not drop)
    for x in range(5):
        for y in range(5-x):assert pair(x,y)==int((x,y)==(1,1))
    assert pair(2,2,True)==-F(1,4)
    den=lcm(*(i*j for i in range(1,4) for j in range(1,5-i)))
    assert den==12
    return dict(denominator=den,omitted_mixed=str(pair(2,2,True)))

def spans():
    # Diagonal entries and real and imaginary off-diagonal parameters.
    n=16
    dim=n+2*n*(n-1)//2
    H=[2]+[1]*(n-1)+[0]*(dim-n)
    tests=0
    for a in (5,100,300):
        h=[a*z for z in H]
        for i in range(dim):
            x=[z+int(i==j) for j,z in enumerate(h)]
            assert [k for k,(r,s) in enumerate(zip(x,h)) if r-s]==[i]
            assert min(x[:n])>sum(map(abs,x[n:]))
            tests+=1
    assert dim==256
    return dict(dimension=dim,tests=tests)

def eliminate():
    # Z/p^e and reduction mod p. Every pivot is a unit.
    def det(a,m):
        return sum((-1)**sum(i>j for k,i in enumerate(s) for j in s[k+1:])
                   *a[0][s[0]]*a[1][s[1]]*a[2][s[2]] for s in permutations(range(3)))%m
    cnt=bad=pairs=0
    for p,e in [(2,4),(3,3),(7,2)]:
        m=p**e
        for i in range(1,m,p):
            u=pow(i,-1,m)
            def mul(a,b):
                return [[sum(r*s for r,s in zip(row,col))%m for col in zip(*b)] for row in a]
            w=mul(mul([[1,i],[0,1]],[[1,0],[-u,1]]),[[1,i],[0,1]])
            assert mul(w,[[0,-1],[1,0]])==[[i,0],[0,u]]
            pairs+=1
        for x in product(range(2),repeat=9):
            a=[[int(i==j)+p*x[3*i+j] for j in range(3)] for i in range(3)]
            d=det(a,m)
            assert d%p==1
            for j in range(3):
                assert a[j][j]%p==1
                for i in range(3):
                    if i==j:continue
                    q=-a[i][j]*pow(a[j][j],-1,m)%m
                    assert q%p==0
                    a[i]=[(r+q*s)%m for r,s in zip(a[i],a[j])]
            assert d==a[0][0]*a[1][1]*a[2][2]%m
            bad+=int(d!=a[0][0]*a[1][1]%m)
            cnt+=1
    assert cnt==1536 and bad>0
    return dict(tests=cnt,pairs=pairs,missing_unit=bad)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(log=log_test(),span=spans(),elimination=eliminate())
    f=Path(__file__).resolve().parent/'receipts/200_fixed_support.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('200 passed',out)
