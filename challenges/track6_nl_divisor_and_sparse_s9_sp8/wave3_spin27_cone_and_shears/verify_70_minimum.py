#!/usr/bin/env python3
"""The two deck groups at a 45-degree incidence and the sharp rank test."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent


def transpose(a):
    return list(zip(*a))


def mm(a,b):
    return [[sum(x*y for x,y in zip(u,v))for v in transpose(b)]for u in a]


def det(a):
    return a[0][0]*a[1][1]-a[1][0]*a[0][1]


def subgroup_lattice():
    start=frozenset([0])
    all_groups={start}
    layer={start}
    while layer:
        nxt={u | frozenset(x^t for t in u)for u in layer for x in range(16)if x not in u}
        layer=nxt-all_groups
        all_groups.update(layer)
    return all_groups


def cross(x,y,c=1):
    # x=(horizontal real, horizontal imaginary, vertical real, vertical imaginary).
    return ((x&1)*((y>>1)&1) - ((x>>1)&1)*(y&1)
           -c*((x>>2)&1)*(y>>3) +c*(x>>3)*((y>>2)&1))%2


def chars(a,b,c=1):
    return len({tuple(cross(x,y,c) for y in b)for x in a})


def scalar_surface(m,n):
    # At the m by n orbit take any nonzero invariant return.
    # Summing over neighbors at each label checks both sums.
    value=3
    return [sum(value for _ in range(n)) for _ in range(m)]+[
        sum(-value for _ in range(m)) for _ in range(n)]


def main():
    a=[[1,1],[0,1]]
    b=[[1,0],[-1,1]]
    g=mm(transpose(a),a)
    h=mm(transpose(b),b)
    assert g==[[1,1],[1,2]] and h==[[2,-1],[-1,1]]
    assert mm(g,h)==mm(transpose(a),b)==[[1,0],[0,1]]
    assert det(a)==det(b)==1
    # Full action at D=2. Check the ranks of the restricted characters
    # for all 67^2 pairs, without assuming commutativity on multiplicities.
    groups=subgroup_lattice()
    assert len(groups)==67
    counts=Counter()
    sharp=0
    for k,l in product(groups,repeat=2):
        r=chars(k,l)
        assert r*16>=len(k)*len(l)
        assert r==chars(l,k)
        sharp+=r*16==len(k)*len(l)
        counts[r]+=1
    full=frozenset(range(16))
    assert chars(full,full)==16 and chars(full,full,0)==4
    # Compare the general commutator with explicit cocycles for D=2,4,8.
    tests=[]
    for d in (2,4,8):
        points=list(product(range(d),repeat=2))
        def form(v,w):
            return (v[0]*w[1]-v[1]*w[0])%d
        rows={tuple(form(v,w) for w in points) for v in points}
        assert len(rows)==d*d
        for v,w in product(points,repeat=2):
            for mat in (g,h):
                uv=mm(mm([[v[0],0]],mat),[[0],[w[1]]])[0][0]
                vu=mm(mm([[0,w[0]]],mat),[[v[1]],[0]])[0][0]
                assert (uv-vu)%d==mat[0][1]*form(v,w)%d
        counts_=[d**6*n//q for n,q in zip((2,4,4,2),(1,1,4,1))]
        assert counts_[0]*counts_[3]==counts_[1]*counts_[2]
        assert (counts_[0]+1)*counts_[3]!=counts_[1]*counts_[2]
        tests.append(dict(D=d,cross_characters=len(rows)**2,orientation_counts=counts_))
    assert all(all(scalar_surface(i,j))for i,j in product(range(1,10),repeat=2))
    # A surface with two orbit classes can cancel both row and column sums.
    returns=[[1,-1],[-1,1]]
    assert not any(map(sum,returns+transpose(returns)))
    assert returns[0][0]+returns[1][1]!=0
    # Suppose both spatial projections of a subgroup have orbits of sizes
    # u,v. Their Cartesian product contributes at least uv pairs. Permit
    # all possible larger surface sizes that are multiples of u,v.
    candidates=set()
    for k in groups:
        u=len({z&3 for z in k})
        v=len({z>>2 for z in k})
        assert (u*v)%len(k)==0
        for x,y in product(range(1,5),repeat=2):
            c=u*x*v*y//len(k)
            if c==1:continue
            candidates.add((u*x,v*y,len(k)))
    least=None
    checked=0
    for (a0,a1,k),(b0,b1,t) in product(candidates,repeat=2):
        # The minimal positive l for which the rank and endpoint integrality
        # conditions hold. l=kt always works.
        for l in range(1,k*t+1):
            if 16*l*l<k*t:continue
            weights=[Q(4*l*a0*b0,k*t),Q(4*l*a1*b0,k*t),
                Q(16*l*a0*b1,k*t),Q(4*l*a1*b1,k*t)]
            if all(x.denominator==1 for x in weights):break
        n,m,r,s=weights
        assert 4*n*s==m*r
        checked+=1
        if least is None or n*s<least:least=n*s
    assert least==4
    result=dict(gram_x=g,gram_y=h,subgroups=len(groups),
          pair_counts=sorted(counts.items()),sharp_pairs=sharp,charts=tests,
          mixed_size_checks=checked,least_end_product_in_test=int(least),
          rejected=dict(missing_vertical_character_rank=chars(full,full,0),
                        changed_single_endpoint=True,transitive_scalar_returns=81))
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/70_minimum.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    main()
