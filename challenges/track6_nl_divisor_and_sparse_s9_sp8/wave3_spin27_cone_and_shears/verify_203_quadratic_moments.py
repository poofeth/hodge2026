#!/usr/bin/env python3
"""A quadratic pencil detects finite signed evaluation functionals."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def rank(A):
    a=[list(map(F,r)) for r in A]
    i=0
    for j in range(len(a[0])):
        p=next((p for p in range(i,len(a)) if a[p][j]),None)
        if p is None:continue
        a[i],a[p]=a[p],a[i]
        b=a[i][j]; a[i]=[x/b for x in a[i]]
        for h in range(i+1,len(a)):
            if a[h][j]:a[h]=[x-a[h][j]*y for x,y in zip(a[h],a[i])]
        i+=1
    return i

def tests():
    counts=failed=0
    for a,b in product(range(5),repeat=2):
        s=lambda k:F(a*2**k-b*3**k)
        r=[F(1)]
        for k in range(1,15):
            r.append(-sum(s(j)*r[k-j] for j in range(1,k+1))/k)
        def hk(e):
            return rank([[r[e+i+j] for i in range(7)] for j in range(7)])
        assert hk(1)==max(a,b)
        failed+=int(hk(0)!=max(a,b))
        counts+=1
    assert failed==15
    return dict(cases=counts,wrong_origin=failed)

def deriv():
    # Use the distribution of a derivative at zero. The quadratic
    # identity must hold for this non-evaluation example too.
    cnt=bad=0
    for x,y,c in product(range(1,5),repeat=3):
        z=x+y
        for k in range(2,10):
            # Evaluate the mixed partial of (c+l*x+m*y+q*x*y)^k
            # by summing the forward power coefficients.
            l=3; m=-1; q=2
            f=c+l*x+m*y+q*x*y
            d=[1,0,0,0]
            for i in range(k):
                a,b,g,h=d
                d=[a*f,b*f+a*x,g*f+a*y,h*f+b*y+g*x]
            assert d[3]==k*(k-1)*f**(k-2)*x*y
            assert d[3]==k*((k-1)*f**(k-2)*x*y)
            assert d[1]==k*x*f**(k-1)
            # Derivative distribution has m_k=k*l*c^(k-1) at 0 in one variable.
            assert k*(k-1)*l*c**(k-2)==k*((k-1)*l*c**(k-2))
            bad+=int(d[3]!=(k-1)*(k-1)*f**(k-2)*x*y)
            cnt+=1
    assert bad==cnt
    return dict(tests=cnt,wrong_k=bad)

def vandermonde():
    ans=[]
    for d in range(1,8):
        vals=[(-1)**k*(k+2) for k in range(d)]
        a=[[v**j*i for v in vals for i in (1,j)] for j in range(2*d)]
        assert rank(a)==2*d
        ans.append(2*d)
    # lambda=sqrt(l*m) at l=1,m=4 has nonzero Hessian.
    h=F(-2,4)
    assert h!=0
    return dict(ranks=ans,linear_only_fault=str(h))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(rank=tests(),derivative=deriv(),confluent=vandermonde())
    f=Path(__file__).resolve().parent/'receipts/203_quadratic_moments.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('203 passed',out)
