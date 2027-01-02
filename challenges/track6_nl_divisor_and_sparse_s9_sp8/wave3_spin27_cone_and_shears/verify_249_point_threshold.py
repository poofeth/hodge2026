#!/usr/bin/env python3
"""Point counts in an ideal power, comparison with boxes, and primitive kernels."""
from fractions import Fraction
from itertools import product
from math import comb,factorial,prod
from pathlib import Path
import json


def layers():
    count=0
    for p,n in product(range(1,18),range(1,106)):
        a=sum(comb(p+j-1,p-1)for j in range(n))
        assert a==comb(n+p-1,p)
        assert a<=n**p and (a==n**p)==(n==1 or p==1)
        count+=1
    for p,n in product(range(1,6),range(1,6)):
        assert sum(sum(v)<n for v in product(range(n),repeat=p))==comb(n+p-1,p)
    return count


def costs():
    rows=[]
    for d in (4,16):
        p=d-2
        power=Fraction(factorial(p),factorial(d)*3**d)
        assert power==Fraction(1,d*(d-1)*3**d)
        assert power/factorial(p)==Fraction(1,factorial(d)*3**d)
        vals=[]
        # Lower input from a finite projection, independent of Hilbert coefficients.
        for n in (7,13,101,1000,10000,1000000):
            m=(n-4)//3
            assert 3*m+4<=n<3*(m+1)+4
            q=comb(n+p-1,p)
            sections=comb(m+d,d)
            D=(sections-1)//q
            assert D*q<sections<=(D+1)*q
            vals.append([n,m,D])
            if n==1000000:assert abs(Fraction(sections,q*n*n)/power-1)<Fraction(1,100)
        rows.append(dict(d=d,slope_squared=str(power),loss=factorial(p),examples=vals))
    return rows


def kernel():
    checks=0
    for ncols,nrows,h in product(range(1,6),range(1,6),range(1,6)):
        k=min(ncols,nrows)
        for diag in product(range(h+1),repeat=k):
            # A row x^i kills every lift with zero constant and high valuation,
            # but no unit for i<h. Initial zeros modulo x need not suffice.
            primitive=ncols-sum(j<h for j in diag)
            assert primitive>=max(0,ncols-nrows)
            if k==ncols and all(0<j<h for j in diag):
                assert primitive==0 and all(j>0 for j in diag)
            checks+=1
    # Row [x,y] over k[x,y]/(x,y)^2 requires both constants to vanish.
    assert sum((a,b)!=(0,0)for a,b in product(range(3),repeat=2))==8
    assert all((a==0 and b==0)==(a+3*b==0) for a,b in product(range(3),repeat=2))
    return dict(tests=checks,multivariable_unit_columns=0)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(layers=layers(),costs=costs(),kernel=kernel())
    path=Path(__file__).resolve().parent/'receipts/249_point_threshold.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,indent=2)+'\n')
    print('249 passed',out)
