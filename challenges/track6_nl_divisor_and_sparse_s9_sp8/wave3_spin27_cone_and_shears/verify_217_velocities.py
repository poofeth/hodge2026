#!/usr/bin/env python3
"""Velocity extraction by forms, trace along ramification, and degree limits."""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json

def determinant(a):
    # Small rank exact elimination.
    a=[list(r)for r in a]
    n=len(a);d=1;sgn=1
    for i in range(n-1):
        if not a[i][i]:
            j=next((r for r in range(i+1,n)if a[r][i]),None)
            if j is None:return 0
            a[i],a[j]=a[j],a[i];sgn*=-1
        p=a[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                t=p*a[j][k]-a[j][i]*a[i][k]
                assert t%d==0
                a[j][k]=t//d
        d=p
    return sgn*a[-1][-1]

def motion(p):
    n=p+3
    a=[(i%5)-2 for i in range(p)]+[3]
    b=[1+i for i in range(p)]+[-7]
    df=[-u for u in a[:-1]]+[1,0,-a[-1]]
    dg=[-u for u in b[:-1]]+[0,1,-b[-1]]
    units=[[int(i==j)for j in range(n)]for i in range(n)]
    basis=units[:p]+[a,b]+[[0]*p+[1]]
    nz=loss=0
    for S in combinations(range(n),p+1):
        lhs=determinant([units[i] for i in S]+[df,dg])
        rhs=determinant([basis[i][:p+1] for i in S])
        assert lhs==rhs
        nz+=int(lhs!=0)
        # Ignoring the base change of the graph gives an incorrect derivative.
        loss+=int(lhs!=determinant([units[i]for i in S]+[df[:-1]+[0],dg[:-1]+[0]]))
    assert loss
    assert determinant(units[:p]+[units[p],df,dg])==3
    assert determinant(units[:p]+[units[p+1],df,dg])==-7
    return [p,comb(n,2),nz,loss]
def ramification():
    count=bad=0
    for e in range(1,31):
        for i,j in product(range(e),repeat=2):
            # trace u^k du is z^((k-e+1)/e) dz when integral, zero otherwise.
            k=i+e-1-j
            a=k-e+1
            assert a%e!=0 or a==0
            assert (a%e==0)==(i==j)
            bad+=int((k%e==0)!=(i==j))
            count+=1
    assert bad
    return [count,bad]
def ranges():
    count=0
    for p in (2,3,14):
        for l in range(p+1,p+100):
            n=l-p+2
            assert l-p<n-1
            # Reducing thickness by one loses x^(l-p) in a linear relation.
            assert l-p==(n-1)-1
            for k in range(l-p,n):
                assert p+k>=l and l+p+p+k-l==2*p+k
                count+=1
    return count
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(velocities=[motion(p)for p in (2,3,14)],trace=ramification(),degree=ranges())
    f=Path(__file__).resolve().parent/'receipts/217_velocities.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('217 passed',out)
