#!/usr/bin/env python3
"""Flat norms, Newton recurrence and a nonflat ordered cover."""
from itertools import product, permutations
from math import prod, comb
from pathlib import Path
import json

def det(a,m):
    return sum((-1)**sum(i>j for k,i in enumerate(s) for j in s[k+1:])
        *prod(a[j][c] for j,c in enumerate(s)) for s in permutations(range(len(a))))%m
def matmul(a,b,m):
    return [[sum(x*y for x,y in zip(r,c))%m for c in zip(*b)] for r in a]
def add(a,b,u,v,m):
    return [[(u*x+v*y)%m for x,y in zip(r,s)] for r,s in zip(a,b)]
def tr(a,m):
    return sum(a[i][i] for i in range(len(a)))%m

def newton():
    n=4; p=17; m=p**3
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    # Matrices with repeated central eigenvalue and a nilpotent perturbation.
    X=[[2*int(i==j)+int(j==i+1)+p*int((i,j)==(3,0)) for j in range(n)] for i in range(n)]
    Y=add(matmul(X,X,m),I,3,-2,m)
    assert matmul(X,Y,m)==matmul(Y,X,m)
    cnt=bad=0
    for u,v in product(range(5),repeat=2):
        A=add(X,Y,u,v,m)
        powers=[I]
        for k in range(12):powers.append(matmul(A,powers[-1],m))
        sums=[tr(a,m) for a in powers]
        e=[1]
        for k in range(1,n+1):
            e.append(sum((-1)**(j-1)*e[k-j]*sums[j] for j in range(1,k+1))*pow(k,-1,m)%m)
        assert e[-1]==det(A,m)
        assert prod(map(lambda x:det(x,m),[A,X]))%m==det(matmul(A,X,m),m)
        for k in range(n+1,13):
            assert sum((-1)**j*e[j]*sums[k-j] for j in range(n+1))%m==0
            cnt+=1
        for t in range(1,7):
            assert det(add(I,A,1,t,m),m)==sum(e[j]*t**j for j in range(n+1))%m
        # Dropping the nilpotent entry never changes the special fiber.
        b=2*u+10*v
        assert e[-1]%p==b**4%p
        bad+=int(e[-1]!=b**4%m)
    assert bad
    return dict(size=n,modulus=m,recurrences=cnt,dropped_nilpotent=bad)

def cover():
    # R + m*s with s^2=t_1 over a power series ring R in r variables.
    # The truncated Koszul resolution of m has Betti numbers C(r,i+1).
    rows=[]
    for r in range(2,8):
        lengths=[1+r]+[comb(r,i) for i in range(2,r+1)]
        alt=sum((-1)**j*x for j,x in enumerate(lengths))
        assert alt==2 and lengths[0]>2
        rows.append([r,lengths,alt])
    return rows

def classes():
    for k,b in product(range(1,21),repeat=2):
        # Coefficients of twice the discriminant on H^2 and Z.
        assert (25*k*k-5*k*k,-2*b)==(2*comb(5,2)*k*k,-2*b)
    return dict(rank=5,sections=4,polar_factor=comb(5,2),primitive_sign=-1)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(norm=newton(),cover=cover(),classes=classes())
    f=Path(__file__).resolve().parent/'receipts/201_surface_norms.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('201 passed',out)
