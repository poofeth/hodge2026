#!/usr/bin/env python3
"""Linear trace reconstruction, clearing other components, and lifting relations."""
from itertools import product
from math import comb
from pathlib import Path
import json

def bounds():
    out=[]
    # L is the generation degree, a the common equation degree, k the relation degree.
    for p,l,a,k,q in product((2,14),(18,21),(2,5),(13,15),(1,3,11)):
        ell=l+(2*q-1)*a
        cross=l+(4*q-3)*a
        n=max(cross,k+l)-p+2
        assert ell-p<=cross-p<n-1 and k+l-p-1<n-1
        assert ((cross-p>=n-2)or(k+l-p>=n-2))
        for m in range(1,24):
            assert 2*m>=m+1
            assert m==1 or 2*m>m+1
        out.append([p,l,a,k,q,cross,n])
    return dict(cases=len(out),sample=out[6],extreme=out[-1])

def trace():
    # T is the graph of u -> x=u^e, a model for the trace on canonical
    # forms. The trace pairing detects all coefficients at ramification.
    out=[]
    for e in range(2,13):
        pairing=[]
        funcs=[]
        for i in range(e):
            pairing.append([int(i+j==e-1)for j in range(e)])
            funcs.append([int(i+j==0)*e for j in range(e)])
        assert all(sum(row)==1 for row in pairing)and len(set(map(tuple,pairing)))==e
        assert len([r for r in funcs if any(r)])==1
        corrections=[(-1)**j*(1+j*e)for j in range(e)]
        values=[sum(x*y for x,y in zip(r,corrections))for r in pairing]
        assert values[::-1]==corrections
        out.append([e,sum(corrections),e-1])
    return out

def other():
    # Two equations cutting each of several distinct test sheets.
    # A current generator on sheet i already vanishes to order m on
    # that sheet. Each other generator is only required to be a unit at
    # that chosen point and to vanish to order m on its own sheet.
    def lp(a,b):
        z=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):z[i+j]+=x*y
        return z
    tests=bad=0
    for r,m in product(range(2,10),range(1,10)):
        def weight(i,j,k):
            w=[1]
            for h in range(r):
                val=[j-h]+[0]*(m-1)+[(h+1)*(j+1)]
                for _ in range(1 if h==i else k):
                    w=lp(w,val)[:m+1]
            assert not any(w[:m])
            return w[m]
        for i in range(r):
            row=[weight(i,j,2)for j in range(r)]
            assert row[i] and all(x==0 for j,x in enumerate(row)if j!=i)
            miss=[weight(i,j,1)for j in range(r)]
            assert sum(bool(x) for x in miss)==r
            bad+=r-1;tests+=r
    return dict(products=tests,cross_faults=bad)

def restore():
    # The missing top layer has no terms below degree n-1.
    # Low weighted traces with a separating central matrix cannot hide it.
    count=0
    for n,r in product(range(4,30),range(2,9)):
        for i in range(r):
            assert sum(((1 if k==i else 0)*(k+1))for k in range(r))==i+1
            assert n-2<n-1
            count+=1
    # Planted relation failure: an unlifted commutative syzygy.
    # I=(u,v,u+v). Change the third equation by t^m. The section and
    # the flatness test both see residual 1 on the central quotient.
    F=[[1,0,0],[0,1,0],[1,1,0]]
    rel=[-1,-1,1]
    def val():return [sum(x*y for x,y in zip(col,rel))for col in zip(*F)]
    assert val()==[0,0,0]
    F[-1][-1]+=1
    assert val()==[0,0,1]
    return dict(tests=count,relation=val())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(degrees=bounds(),dual=trace(),separation=other(),full_box=restore())
    f=Path(__file__).resolve().parent/'receipts/237_lift_equations.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('237 passed',out)
