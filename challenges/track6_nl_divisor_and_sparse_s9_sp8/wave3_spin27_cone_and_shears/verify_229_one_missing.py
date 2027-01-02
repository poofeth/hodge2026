#!/usr/bin/env python3
"""A linear combination of quadratic minors with one variance removed exactly."""
from itertools import combinations,product
from fractions import Fraction as F
from pathlib import Path
import json

def word(s):
    a=[[1]]
    for q in s:
        b={'I':[[1,0],[0,1]],'X':[[0,1],[1,0]],
           'Z':[[1,0],[0,-1]],'J':[[0,1],[-1,0]]}[q]
        a=[[x*y for x in r for y in t] for r in a for t in b]
    return a
def dot(A,B):return sum(a*b for r,s in zip(A,B)for a,b in zip(r,s))
W=[''.join(z)for z in product('IXZJ',repeat=3)if z.count('J')%2==0]
A=['III','XII','ZII','JJI','JXJ','JZJ']
I=range(8)
P=list(combinations(I,2))
def minor(X):
    return [[X[i][k]*X[j][l]-X[i][l]*X[j][k]for k,l in P]for i,j in P]
def coeffs(t):
    D={k:word(k)for k in W}
    M={k:minor(D[k])for k in A}
    q=[[F(-7,288)*(sum(M[k][i][j] for k in A[1:])-M[A[0]][i][j])
        +F(M[t][i][j],24)for j in range(28)]for i in range(28)]
    def f(X):return dot(q,minor(X))
    diag={k:f(X)for k,X in D.items()}
    assert diag[A[0]]==1 and not diag[t] and all(diag[k]==-1 for k in A[1:]if k!=t)
    rest=[diag[k]for k in W if k not in A]
    assert rest.count(F(1,6))==12 and rest.count(F(-1,6))==18
    # Full polarization on 36 variables.
    for k,l in combinations(W,2):
        R=[[a+b for a,b in zip(r,s)]for r,s in zip(D[k],D[l])]
        assert f(R)==diag[k]+diag[l]
    # The same coefficients with one scaled row missing fail.
    planted=[r.copy()for r in q]
    planted[0]=[0]*28
    assert any(dot(planted,minor(D[k]))!=diag[k]for k in W)
    return diag

def gram(t):
    d=coeffs(t)
    c=[]
    for b in [-1000,-3,0,12,100]:
        z={k:1+2*(k in A)+b*(k==t) for k in W}
        mean=sum(z[k]*d[k]for k in W)
        m2=mean**2+2*sum((z[k]*d[k])**2 for k in W)
        assert mean==-10 and m2==F(575,3)
        c.append(str(m2))
    assert mean**2/m2==F(12,23)>F(1,2)
    det=[r*m2/6-mean**2 for r in (2,3,4)]
    assert det[0]<det[1]==F(-25,6)<0<det[2]
    return dict(missing=t,mean=int(mean),second=c[0],limit=str(mean**2/m2),
                determinants=list(map(str,det)),tested_shifts=len(c))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(axes=[gram(t)for t in A[1:]],variables=len(W),polarizations=len(W)*(len(W)+1)//2)
    f=Path(__file__).resolve().parent/'receipts/229_one_missing.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('229 passed',out['axes'][0])
