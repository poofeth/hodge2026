#!/usr/bin/env python3
"""Integral finite differences for multiplication pushes and the cohomology margins."""
from fractions import Fraction as F
from math import comb,lcm,isqrt
from pathlib import Path
from itertools import product
import json

def interpolate(d):
    weights=[(-1)**(j+1)*comb(d,j) for j in range(1,d+1)]
    sizes=[1,2,5,79,113,2**32,10**20+3,10**45+5]
    moments=ring=torsion=fault=0
    for N in sizes:
        ns=[1+j*N for j in range(1,d+1)]
        for k in range(d+1):
            # Coefficient of (L-1)^k for the Laurent ring at L=1
            vals=[comb(n,k) for n in ns]
            r=sum(a*x for a,x in zip(weights,vals))
            p=sum(a*n**k for a,n in zip(weights,ns))
            if k<d:
                assert r==comb(1,k)
                assert p==1
                ring+=1
                if k%2==0:moments+=1
                for q in (2,5,7,2**16,3**20,31*37):
                    assert sum(a*(x%q) for a,x in zip(weights,vals))%q==comb(1,k)%q
                    torsion+=1
                mutated=r-weights[-1]*vals[-1]
                if mutated!=comb(1,k):fault+=1
            else:
                assert r==(-1)**(d+1)*N**d!=0
                assert p!=1
        # The rank term of the virtual class is zero, rank of each actual
        # push is 17*n^32 even though the coefficient of ch2 uses n^28.
        total=17*sum(abs(a)*n**32 for a,n in zip(weights,ns))
        assert total>0 and 5+total-total==5
        assert sum(a*n**28 for a,n in zip(weights,ns))==1
    assert fault>0 and sum(weights)==1
    return dict(steps=sizes,largest_coefficient=max(map(abs,weights)),pushes=d,
                line_coefficients=ring,even_moments=moments,torsion=torsion,deleted_last=fault)

def ranges():
    tests=0;records=[]
    for c in (1,16,200,3**20,10**16+7):
        N=isqrt(2*c)+1
        assert 2*c<N*N and 2*c>=(N-1)**2
        ns=[N,N+1,N+5,3*N+7];L=lcm(*ns)
        exps=[c*(L//n)**2 for n in ns]
        assert all(F(e,L**2)==F(c,n**2) for n,e in zip(ns,exps))
        for a,b,t,l in product(exps,exps,(1,3,5),range(1,13)):
            assert a+b-l*t*L**2<0
            for m,n in ((1,0),(1,-6),(2,0),(3,1)):
                assert min(a+b-(m+n)*L**2,a+b-(m-n)*L**2)<0
            tests+=1
        records.append(dict(c=c,n=N,bound=str(F(c,N*N))))
    assert 2*2==2**2 and not 2+2-2**2<0
    assert min(8-i for i in range(3))==6
    assert min(16-l-i for l in range(1,13) for i in range(3))==2
    # Dropping one negative factor in the tensor test is invalid.
    assert F(3,5)<1 and 2*F(3,5)-1>0
    return dict(records=records,cover_tests=tests,half_min=6,restriction_min=2)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(interpolation=interpolate(33),vanishing=ranges())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'171_small_push.json').write_text(json.dumps(out,indent=2)+'\n')
    print('171 passed',out['interpolation'])
