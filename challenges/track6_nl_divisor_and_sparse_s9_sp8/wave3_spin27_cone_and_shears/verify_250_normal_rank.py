#!/usr/bin/env python3
"""Cost of recovering one determinant by leading normal terms."""
from itertools import product, combinations
from math import comb, isqrt
from pathlib import Path
import json


def ceil_sqrt(x):
    return isqrt(x)+(isqrt(x)**2<x)


def verify_cost(p,r,H,M,kap,delta):
    q=ceil_sqrt(r**3*M*M+4*abs(delta))+kap+3
    k0=8*r*(q+2)
    B=2*r*(2*q+1)*(H*q+1)+H*abs(delta)+(r*H*kap**2+7)//8
    for k in (k0,k0+1,2*k0,k0*k0):
        assert 2*(r*k*(k-kap)-2*abs(delta)-(r-1)*(k+q+2)**2)>=k*k
        assert 2*(k*k-3*r*(q+2)*k-r*(q+2)**2)>=k*k
    n=1+max(12*r+16,8*r*k0,ceil_sqrt(((16*r)**2*(8*r)**p*B+H-1)//H))
    t=(n-4)//(3*r)
    assert 4*r*t>=n>=3*r*t+4 and 2*k0<=t
    a=comb(t//2+p,p);b=comb(n+p-1,p)
    assert a*(2*n)**p>=b*t**p
    assert H*t*t*a>16*B*b
    assert r*(t//2)<n
    # Using only a twist of order q with no rank or normal dimension cost can fail.
    u=q
    assert H*u*u*comb(u//2+p,p)<16*B*comb(3*r*u+3+p,p)
    return [p,r,M,q,B,n,t]


def costs():
    tests=0;data=[]
    for args in product((1,2,5,14),(1,2,3,5,17),(1,17,10000),(0,1,11,1000),(1,29),(-3,0,5)):
        row=verify_cost(*args)
        if args[0]==2 and args[1]==5 and args[2]==17 and args[4:]==(1,5):data.append(row)
        tests+=1
    return dict(tests=tests,examples=data)


def layers():
    tests=bad=0
    # Each step has initial h^1=a, new layer h^1=b, connecting rank c,
    # and possible map from old h^1 to layer h^2 of rank e.
    for a,b in product(range(13),repeat=2):
        for c,e in product(range(b+1),range(a+1)):
            left=a+b-c-e
            for lifted_loss in range(left+1):
                assert c+lifted_loss<=a+b
                bad+=c+lifted_loss>b
                tests+=1
    assert bad
    return dict(tests=tests,omitted_old_faults=bad)


def powers(p,j):
    if p==1:
        yield (j,)
    else:
        for i in range(j+1):
            for x in powers(p-1,j-i):yield (i,)+x


def directions():
    tests=bad=0;last=[]
    for p,j in [(2,7),(3,4),(4,3),(14,2)]:
        # Falling factorial basis on the affine chart, homogenized to degree j.
        ex=sorted([x[:-1] for x in powers(p,j)],key=lambda y:(sum(y),y))
        n=len(ex)
        assert n==comb(j+p-1,p-1)
        mat=[]
        for x in ex:
            row=[]
            for y in ex:
                z=1
                for u,v in zip(x,y):z*=comb(u,v)
                row.append(z)
            mat.append(row)
        assert all(mat[i][i]==1 and not any(mat[i][i+1:])for i in range(n))
        assert len(set(map(tuple,mat)))==n
        mat[-1]=mat[0]
        assert len(set(map(tuple,mat)))<n
        bad+=1;tests+=n*n;last.append(n)
    return dict(sizes=last,entries=tests,repeated_faults=bad)


def determinant():
    tests=[]
    for r,j in product((2,5,17),(1,3,50)):
        # P=x^j I_r on k[x,...]/(x,...)^n, zero at every reduced point.
        n=6*r*j+4
        t=(n-4)//(3*r)
        assert j<=t//2 and 0<r*j<n and 3*r*t<n-3
        assert r*((n+r-1)//r)>=n
        tests.append([r,j,r*j,n])
    return tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(costs=costs(),layers=layers(),directions=directions(),determinant=determinant())
    path=Path(__file__).resolve().parent/'receipts/250_normal_rank.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('250 passed',out)
