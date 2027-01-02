#!/usr/bin/env python3
"""Alternating square of a three-term complex and eigenvalue margins."""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from pathlib import Path
import json

def test_square(a,c,fault=False):
    # Split monad over a field with a cohomology space of dimension five.
    e=a+5+c
    deg=[-1]*a+[0]*e+[1]*c
    idx=list(range(len(deg)))
    diff={i:a+i for i in range(a)}
    diff.update({a+e-c+i:a+e+i for i in range(c)})
    if fault:diff[0]=a+e-c
    basis=[(i,j) for i,j in combinations_with_replacement(idx,2) if i!=j or deg[i]%2]
    def add(s,i,j,w):
        if i==j and deg[i]==0:return
        if i>j:
            i,j=j,i
            w*=1 if deg[i]*deg[j]%2 else -1
        s[i,j]=s.get((i,j),0)+w
    def deriv(v):
        s={}
        for (i,j),w in v.items():
            if i in diff:add(s,diff[i],j,w)
            if j in diff:add(s,i,diff[j],w*(-1 if deg[i]%2 else 1))
        return {p:v for p,v in s.items() if v}
    sq=sum(bool(deriv(deriv({p:1}))) for p in basis)
    if fault:
        assert sq>0
        return sq
    assert sq==0
    counts=[sum(deg[i]+deg[j]==u for i,j in basis)for u in range(-2,3)]
    assert counts==[a*(a+1)//2,a*e,e*(e-1)//2+a*c,e*c,c*(c+1)//2]
    # Signed rank binom(5,2)
    assert sum(n*(-1)**i for i,n in enumerate(counts))==10
    ac=[(i,j) for i,j in basis if deg[i]==-1 and deg[j]==1]
    images=[deriv({p:1}) for p in ac]
    assert all(len(v)==1 and abs(next(iter(v.values())))==1 for v in images)
    assert len({next(iter(v)) for v in images})==a*c
    return dict(ranks=[a,e,c],dimensions=counts,injective=a*c,
                broken_product_detected=test_square(a,c,True))

def bounds():
    tests=0;weak=0;miss=0;data=[]
    for s,t in product(range(0,37),range(1,9)):
        d=F(s,12)
        for k in (1,2):
            pairs=0
            for m,n in product(range(1,8),range(-7,8)):
                hi=m+abs(n);lo=m-abs(n)
                if hi>k*d:continue
                pairs+=1
                assert lo>=2-k*d
                if d<1:assert [k,m,n]==[2,1,0]
                if 4*d-2<t:
                    assert k*d-t-lo<0
                    assert 16-11-k>=3
                    tests+=1
                if 4*d-2==t and k*d-t-lo==0:weak+=1
                if hi<=k*d and lo<0:miss+=1
            assert pairs==int(k*d)**2
            if t==3 and s in (5,6,11,12,18,24):data.append([str(d),k,pairs])
    assert tests and weak and miss
    mins=[]
    for k in (1,2):
        ranks=[(1,1)] if k==1 else [(2,1),(4,2)]
        mins.append(min(F(mult,r if not dual else 5-r)for r,mult in ranks for dual in (False,True)))
    assert mins==[F(1,4),F(1,3)]
    return dict(strict_cases=tests,invalid_equality=weak,negative_other_half=miss,examples=data,
                slope_bounds=list(map(str,mins)))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    result=dict(complexes=[test_square(a,c)for a,c in ((1,1),(3,5),(5,3),(13,12))],bounds=bounds())
    folder=Path(__file__).resolve().parent/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'172_end_terms.json').write_text(json.dumps(result,indent=2)+'\n')
    print('172 passed',result['bounds'])
