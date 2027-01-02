#!/usr/bin/env python3
"""Rank-four chains, deformed triangular products and sign corrections by levels."""
from itertools import product
from collections import Counter
from math import comb
from random import Random
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent

def rank(M,p):
    a=[row[:] for row in M];k=0
    for j in range(len(a[0])):
        i=next((i for i in range(k,len(a)) if a[i][j]%p),None)
        if i is None:continue
        a[k],a[i]=a[i],a[k]
        z=pow(a[k][j],-1,p);a[k]=[z*x%p for x in a[k]]
        for i in range(k+1,len(a)):
            z=a[i][j]
            a[i]=[(x-z*y)%p for x,y in zip(a[i],a[k])]
        k+=1
    return k

def local():
    p=3;counts=Counter()
    # A chain can be formed by adding one column and a new row at each step.
    # At a zero of the last section the new column must survive in the rank-four quotient.
    for m in range(1,4):
        for ds in product(range(2),repeat=m):
            n=5+m
            M=[[int(i==j) for j in range(m)] for i in range(n)]
            for j in range(1,m):M[4+j][j]=ds[j-1]
            assert rank(M,p)==m and not any(M[-1])
            for rest in product(range(p),repeat=4):
                c=[0]*n
                c[m:m+4]=rest
                c[-1]=ds[-1]
                A=[row+[x] for row,x in zip(M,c)]
                ok=rank(A,p)==m+1
                assert ok==(bool(ds[-1]) or any(rest))
                counts['survived' if ok else 'dependent']+=1
                if ok:
                    # The previous cokernel maps with fiber rank 3 or 4.
                    more=[row+[int(i==j) for j in range(n-1)] for i,row in enumerate(A)]
                    image=rank(more,p)-rank(A,p)
                    assert image==3+ds[-1]
                    counts['on' if not ds[-1] else 'off']+=1
    assert counts['dependent']==7
    return dict(counts)

def class_signs():
    rng=Random(5);profiles=0;faults=0
    for n in range(20):
        for _ in range(8):
            r=[rng.randint(5,1000)]
            for i in range(n):r.append(r[-1]+rng.randint(1,10**6))
            # formal independent central flat variables in the normalised levels
            a=[(rng.randrange(-8,9),rng.randrange(-8,9)) for _ in range(n+1)]
            signed=[(r[i],a[i][0],-1) for i in range(n+1)]+[(r[i],a[i][1],1) for i in range(n)]
            target=[(r[-1],0,1)]+signed
            def coord(m,seq):
                return sum(v*comb(j,m) for j,f,v in seq)
            assert all(coord(k,target)==0 for k in range(5))
            assert all(coord(k,target[:-1]) for k in range(5))
            faults+=5
            # Retaining the flat powers matters in general for the correction.
            profiles+=int(sum(k*v for j,k,v in target)!=0)
    assert profiles>120
    return dict(chains=160,flat_linear_nonzero=profiles,omission_faults=faults)

def cone():
    # Direct sums of objects in amplitude -l..0. Check which degree of ordinary
    # Ext an obstruction, a choice and a difference of maps could use.
    cases=[]
    for l in range(5):
        possible={i:max(i+a-b for a,b in product(range(-l,1),repeat=2)) for i in (-1,0,1,2)}
        # Lifting the high part only uses Ext^1 towards the lower part.
        assert (possible[1]<4)==(l<=2)
        cases.append([l,*possible.values()])
    return cases

def moment_test():
    # Ranks need not cancel individually if their polar class does.
    s=[(-1)**i*comb(5,i) for i in range(6)]
    for base,step in product([1,15,10**5],[1,8,100]):
        r=[base+i*step for i in range(6)]
        assert all(not sum(c*comb(j,d) for c,j in zip(s,r)) for d in range(5))
        assert sum(c*comb(j,5) for c,j in zip(s,r))==-step**5
    return s

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(local=local(),deformations=cone(),characters=class_signs(),ranks=moment_test())
    f=ROOT/'receipts/157_multiple.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('157 passed',out)
