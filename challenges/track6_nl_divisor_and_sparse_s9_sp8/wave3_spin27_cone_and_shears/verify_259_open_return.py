#!/usr/bin/env python3
"""Stabilized images in finite truncations with arbitrary delayed obstructions."""
from pathlib import Path
from math import comb
from itertools import product
import json


def complex_test(orders):
    # Differential with a zero column and blocks x I - J_a, J_a a Jordan block.
    # Each block has one chain of truncated solutions, parameter its leading row.
    nmax=max(orders)
    def solutions(n):
        result=[]
        for j in range(n):result.append((0,j))
        for a in orders:
            # labelled by different block sizes
            for j in range(n):
                # recurrence v[i+1]=x v[i] and x v[a-1]=0
                terms=[j+i if j+i<n else None for i in range(a)]
                if terms[-1] is None or terms[-1]+1==n:
                    result.append((a,j))
        return set(result)
    def image(n,p):
        return {(a,j)for a,j in solutions(n+p)if j<n}
    tests=faults=0
    for n in range(1,14):
        lost=solutions(n)-image(n,1)
        assert {a for a,_ in lost}=={a for a in orders if a<=n}
        assert len(lost)==len(set(a for a,j in lost))
        for p in range(1,nmax+3):
            st=image(n,nmax)
            assert image(n,p)=={(a,j)for a,j in solutions(n)if not a or j+a>=n+p}
            if p>=nmax:assert image(n,p)==st
            else:faults+=image(n,p)!=st
            # Exact kernel x^n B_p on stabilized images, including free ranks.
            ker={(a,j)for a,j in image(n+p,nmax)if j>=n}
            assert ker=={(a,j+n)for a,j in image(p,nmax)}
            assert len(st)==n
            tests+=1
    assert faults and image(1,nmax-1)!=image(1,nmax)
    assert len(solutions(nmax+1))!=(nmax+1)*len(solutions(1))
    return dict(orders=orders,stabilization=nmax,tests=tests,premature=faults)


def depth():
    # Cech complexes for fixed Laurent monomials along coordinate linear loci:
    # summands indexed by the nonempty sets of inverted coordinates.
    bad=tests=0
    for c in range(2,7):
        for mask in range(1<<c):
            k=mask.bit_count()
            cells=[sum(i.bit_count()==j and i&mask==mask for i in range(1,1<<c))
                   for j in range(1,c+1)]
            assert cells==[comb(c-k,j-k)if j>=k else 0 for j in range(1,c+1)]
            e=sum((-1)**i*n for i,n in enumerate(cells))
            assert e==(1 if k==0 else (-1)**(c-1)if k==c else 0)
            if k==c:
                assert cells[:-1]==[0]*(c-1)
                if c==2:bad+=cells[1]
                else:assert cells[1]==0
            tests+=1
    assert bad
    return dict(monomials=tests,codim_two_extra_H1=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(depth=depth(),image_tests=[complex_test(list(a))for a in ((1,2,4),(3,8),(1,17,23))])
    target=Path(__file__).resolve().parent/'receipts/259_open_return.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(out,indent=2)+'\n')
    print('259 passed',out)
