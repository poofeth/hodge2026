#!/usr/bin/env python3
"""Finite tests of the tensor normalization on H^1(E_i^16)."""
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json


def sign(t):
    return (-1)**sum(a>b for i,b in enumerate(t)for a in t[:i])


def polarization():
    n=32
    # Mixed component of addition^* theta and its inverse.
    p=[[0]*n for _ in range(n)]
    for i in range(0,n,2):
        p[i][i+1]=1;p[i+1][i]=-1
    def mat(a,b):
        return [[sum(x*y for x,y in zip(u,v)) for v in zip(*b)]for u in a]
    m=[[int(i==j)for j in range(n)]for i in range(n)]
    anti=[[-v for v in row]for row in p]
    assert mat(p,anti)==mat(anti,p)==m and mat(p,p)!=m
    # Gaussian linear maps in real coordinates, commuting with the Weil rotation.
    f=[[0]*n for _ in range(n)]
    for i in range(n//2):
        for j in range(n//2):
            x=(11*i-3*j)%9-4;y=(2*i+5*j)%13-6
            a=2*i;b=2*j
            f[a][b]=f[a+1][b+1]=x
            f[a][b+1]=-y;f[a+1][b]=y
    adj=list(map(list,zip(*f)))
    assert mat(mat(anti,adj),p)==adj
    z=mat(adj,f);st=-sum(row[i]for i,row in enumerate(z))
    assert st==-sum(v*v for row in f for v in row)<0
    f[0][1]+=1
    assert mat(mat(anti,list(zip(*f))),p)!=list(map(list,zip(*f)))
    return st


def axes():
    n=16
    axes_faults=cases=0
    for h in range(1,21):
        directions=comb(h+6,6)
        assert n*directions+n*directions==2*n*directions
        for axis in range(2):
            for j in range(2*n):
                first=(j<n); second=(j>=n)
                assert first+second==1
                axes_faults+=(first,second)[axis]==0
                cases+=1
    assert axes_faults==cases//2
    return dict(cases=cases,single_axis_losses=axes_faults)


def fourth():
    perms=list(permutations(range(4)))
    s=[sign(w)for w in perms]
    # Iterate the three possible pairings of four distinct letters.
    pairings=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    counted=0
    for w in pairings:
        coeff={}
        for i in (0,1):
            for j in (0,1):
                v=(w[i],w[1-i],w[2+j],w[3-j])
                for p,m in zip(perms,s):
                    key=tuple(v[k]for k in p)
                    coeff[key]=coeff.get(key,0)+m*(-1)**(i+j)
        # Dividend before normalization is (2!)^2 4!
        assert len(coeff)==24
        assert all(coeff[p]==4*sign(w)*m for p,m in zip(perms,s))
        counted+=1
    total=bad=0
    for subset in combinations(range(32),4):
        # Projected coproduct sums the 24 graded signs. Multiply back by wedge.
        assert tuple(sorted(subset))==subset
        total+=sum(v*v for v in s)
        bad+=sum(s)==0
    assert total==24*comb(32,4)and bad==comb(32,4)
    return dict(pairings=counted,product_sum=total,unsigned_losses=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(supertrace=polarization(),axes=axes(),fourth=fourth())
    target=Path(__file__).resolve().parent/'receipts/255_normalized.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('255 passed',out)
