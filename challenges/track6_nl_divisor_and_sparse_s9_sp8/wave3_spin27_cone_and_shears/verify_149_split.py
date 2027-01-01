#!/usr/bin/env python3
"""The independent quadratic obstruction blocks at the split rank-one sheaf."""
from itertools import combinations,product
from math import comb
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def wedge(a,b):
    if set(a)&set(b):return (),0
    return tuple(sorted(a+b)),(-1)**sum(i>j for i in a for j in b)


def primary(n):
    one=list(combinations(range(n),1))
    two=list(combinations(range(n),2))
    rows={};hits=0
    for a,b in product(one,two):
        j,z=wedge(a,b)
        if z:
            assert wedge(b,a)==(j,z)
            rows.setdefault(j,[]).append((a,b,z))
            hits+=1
    assert len(rows)==comb(n,3) and all(len(r)==3 for r in rows.values())
    assert all(sorted(z for a,b,z in r)==[-1,1,1] for r in rows.values())
    fixed=len({wedge((0,),a)[0] for a in two if wedge((0,),a)[1]})
    assert fixed==comb(n-1,2)
    blocks=[('LT',j) for j in rows]+[('TL',a) for a in one]+[('LL',a) for a in two]
    assert len(blocks)==len(set(blocks))==n+comb(n,2)+comb(n,3)
    # t^(2) and the surface-variable products would be spurious equations.
    assert ('TT',()) not in blocks
    return dict(h1=n,h2=len(two),h3=len(rows),wedge_entries=hits,
                rank_at_nonzero_difference=fixed,remaining_h2=len(two)-fixed,
                mixed_relations=n+len(two),independent=len(blocks))


def monomials(n,order):
    # Use z=(d,v), ignoring the additional relation d wedge v.
    # A scalar t meets every z_i in a zero product.
    nums=[]
    for h in range(1,order+1):
        count=sum(comb(n+j-1,j)+(j>0) for j in range(h))
        assert count==comb(n+h-1,n)+h-1
        if n<6:
            found=[a for a in product(range(h),repeat=n+1)
                   if sum(a)<h and (a[0]==0 or not any(a[1:]))]
            assert len(found)==count
        nums.append(count)
    return nums


def example():
    # The ring k[a,b]/(a^3,b^3,ab) has nonzero elements in each of the two ideals.
    # Pass through the nonreduced common locus as well.
    basis=[(0,0),(1,0),(2,0),(0,1),(0,2)]
    def mul(a,b):return (a[0]+b[0],a[1]+b[1])
    t,d=(1,0),(0,1)
    assert mul(t,d) not in basis and mul(t,t) in basis and mul(d,d) in basis
    assert wedge((0,),(0,1))[1]==0
    assert wedge((2,),(0,1))[1] and mul(d,d) in basis
    # First-order data with product in the last hidden coefficient.
    bad=[]
    for j in range(2,22):
        a=j//2;b=j-a
        assert max(a,b)<j and a+b==j
        # Mod x^j the product is zero. It is nonzero mod x^(j+1).
        bad.append([a,b,j])
    return dict(two_axes=len(basis),hidden_products=bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    out=dict(obstructions=primary(16),smaller=[primary(i) for i in range(3,9)],
             toy=monomials(4,6),crossing=monomials(136,6),faults=example())
    assert out['obstructions']['independent']==696
    f=ROOT/'receipts/149_split.json'
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(out,indent=2)+'\n')
    print('149 passed',out['obstructions'])
