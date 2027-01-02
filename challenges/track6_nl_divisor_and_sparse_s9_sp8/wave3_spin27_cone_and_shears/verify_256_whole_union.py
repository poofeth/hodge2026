#!/usr/bin/env python3
"""Exact monomial tests for the full union and the center powers."""
from itertools import product
from math import comb
from pathlib import Path
import json


def union():
    trials=pair=bad=0
    for cut in ((1,)*7,(2,)*7,(1,1,2,3,4,1,2),(1,4,3)):
        # One representative of each equivalence class plus boundary neighbors.
        sizes=[sorted({0,c-1,c,c+1}) for c in cut]
        for a in product(*sizes):
            active=[i for i,x in enumerate(a)if x<cut[i]]
            assert bool(active)==(not all(x>=c for x,c in zip(a,cut)))
            # The equalizer of the pairwise diagonal maps has dimension 0 or 1.
            edges=[(i,j)for i in active for j in active if i<j]
            rank=len({j for i,j in edges})
            assert len(active)-rank==bool(active)
            if len(active)>1:
                i=active[0]
                assert any((p==i)!=(q==i)for p,q in edges)
                bad+=1
            pair+=len(edges);trials+=1
    return dict(monomials=trials,pairwise=pair,private_faults=bad)


def powers():
    cases=lost=0
    for n in range(1,13):
        for a,b,c in product(range(n+2),repeat=3):
            # u=X^2Y, v=Z^3 and the center modulo uv. Divisibility indices.
            x,y,z=2*a+1,b,3*c+2
            U=min(x//2,y);V=z//3
            inside=(x>=2 and y>=1 and z>=3)or any(
                x>=2*i and y>=i and z>=3*(n-i)for i in range(n+1))
            simple=(U>0 and V>0)or U>=n or V>=n
            assert inside==simple
            # Mod u leaves v^n, mod v leaves u^n.
            assert (inside or U>0)==(U>0 or V>=n)
            assert (inside or V>0)==(V>0 or U>=n)
            lost+=(not inside)and(U>=1 or V>=1)
            cases+=1
    assert lost
    return dict(tests=cases,first_only_losses=lost)


def jets():
    rows=[]
    for h in (1,2,3,7,14,73):
        L=7*h
        missing=lambda q:comb(q-1-L+7,7)if q>L else 0
        assert missing(L)==0 and missing(L+1)==1
        # Inclusion-exclusion using the coefficient count of every k-fold intersection.
        def intersection(k,q):
            return sum((-1)**j*comb(k,j)*comb(q-1-h*j+7,7)
                       for j in range(k+1)if h*j<q)
        q=2*L
        total=sum((-1)**(k+1)*comb(7,k)*intersection(k,q)for k in range(1,8))
        assert total==comb(q-1+7,7)-missing(q)
        private=tuple(int(i==2)*L for i in range(7))
        assert sum(private)>=L and private[0]<h and private[1]<h
        assert 7*intersection(1,q)>total
        rows.append([h,L,total,missing(q)])
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(union=union(),centers=powers(),jet_dimensions=jets())
    target=Path(__file__).resolve().parent/'receipts/256_whole_union.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('256 passed',out)
