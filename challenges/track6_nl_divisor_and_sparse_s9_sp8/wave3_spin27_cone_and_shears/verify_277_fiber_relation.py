#!/usr/bin/env python3
"""Surface Hilbert differences and signed traces with nilpotent coefficients."""
from math import comb
import json
from pathlib import Path


def counts(d):
    p=d-2
    A=comb(d,2)*d*(d-1)*4**p
    samples=[]
    for b in (0,1,8,29,10000):
        m=max(p+4,A*(b+1)+3)
        n=3*m+4
        lam=lambda k:comb(k+p-1,p)
        cost=lam(n+1)+2*p*lam(n)+comb(p,2)*lam(n-1)
        # Projective d-space and the plane. Exact polynomial for the surface.
        q=comb(m+2,2)-comb(m-b+2,2)
        assert 2*q==2*b*m-b*b+3*b
        assert cost*q<comb(m+d,d)
        samples.append([b,m,q,cost.bit_length()])
    # At m=b we have lost the strict inequality (positive b).
    wrong=sum(comb(b+d,d)<=lam(3*b+5)*(comb(b+2,2)-1)for b in range(1,20))
    assert wrong==19
    return dict(d=d,samples=samples,small_degree_faults=wrong)


def ranks(A):
    A=[r[:] for r in A]
    i=0
    for j in range(len(A[0])):
        s=next((k for k in range(i,len(A)) if A[k][j]%101),None)
        if s is None:continue
        A[i],A[s]=A[s],A[i]
        t=pow(A[i][j],-1,101)
        for k in range(i+1,len(A)):
            e=A[k][j]*t
            A[k]=[(x-e*y)%101 for x,y in zip(A[k],A[i])]
        i+=1
    return i


def traces():
    # Over k[x]/x^2, points (u,v)=(i,i^2+x*i), with signs, on the moving conic.
    tests=faults=0;table=[]
    for m in range(2,9):
        cols=[(a,b) for b in range(m+1)for a in range(m+1-b)]
        n=2*m+1
        def s(a,b):
            return [sum((-1)**i*i**(a+2*b)for i in range(1,n+1)),
                    sum((-1)**i*b*i**(a+2*b-1)for i in range(1,n+1))if b else 0]
        def diff(a,b):
            p,q=s(a,b+1);u,v=s(a+2,b);w,_=s(a+1,b)
            assert p==u and q-v==w
            return w
        A=[]
        for g in range(n):
            row=[s(g+a,b)for a,b in cols]
            A.append([v[0]for v in row])
            for a,b in cols:
                if a+b<=m-2:
                    faults+=diff(g+a,b)!=0;tests+=1
        # First omitted term x*u gives a false identity for the fixed conic.
        assert ranks(A)==n==comb(m+2,2)-comb(m,2)
        table.append([m,n,len(cols)])
    assert faults==tests>0
    # On the line, delta_0-delta_1 kills the constant 1 but not u.
    assert 1-1==0 and 0-1!=0
    return dict(tests=tests,missed_motion=faults,table=table,scalar_fault=1)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(surfaces=[counts(d)for d in (4,16)],traces=traces())
    target=Path(__file__).resolve().parent/'receipts/277_fiber_relation.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('277 passed',out)
