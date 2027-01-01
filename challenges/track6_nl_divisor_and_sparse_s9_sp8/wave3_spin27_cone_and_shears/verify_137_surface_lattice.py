#!/usr/bin/env python3
"""Integral lattice of the two horizontal four-forms and the surface lower bound."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def matrix(w):
    a=[[1]]
    letters={'I':((1,0),(0,1)),'X':((0,1),(1,0)),'Z':((1,0),(0,-1)),'J':((0,1),(-1,0))}
    for c in w:a=[[x*y for x in row for y in s] for row in a for s in letters[c]]
    return a


def both(a,sign):
    return {(i+t,j+t):a[i][j]*(sign if t else 1) for i,j in combinations(range(16),2)
            for t in (0,16) if a[i][j]}


def square(v):
    r=defaultdict(int)
    for x,q in v.items():
        for y,w in v.items():
            if set(x)&set(y):continue
            r[tuple(sorted(x+y))]+=q*w*(-1)**sum(i>j for i in x for j in y)
    return {k:v for k,v in r.items() if v}


def dot(a,b):return sum(v*b.get(k,0) for k,v in a.items())


def lattice():
    J=matrix('IIIJ')
    H={(i,i+16):1 for i in range(16)}
    A=both(J,-1)
    B={(i,16+j):J[i][j] for i,j in product(range(16),repeat=2) if J[i][j]}
    G=[both(matrix(w+'I'),1) for w in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    h=square(H)
    z=defaultdict(int)
    for f,a in [(H,-1),(A,-1),(B,-1)]+[(g,1) for g in G]:
        for k,v in square(f).items():z[k]+=a*v
    z={k:v for k,v in z.items() if v}
    assert (dot(h,h),dot(h,z),dot(z,z))==(480,-768,7680)
    rows=Counter((h.get(k,0),z.get(k,0)) for k in h.keys()|z.keys())
    assert all(not a%2 and not b%2 for a,b in rows)
    d=gcd(*(a*b1-a1*b for (a,b),(a1,b1) in combinations(rows,2)))
    assert d==4 and (0,2) in rows and (-2,2) in rows
    # Half of either four-form is integral, an extra factor 1/2 fails.
    for r,s in product(range(4),repeat=2):
        ok=all((r*a+s*b)%4==0 for a,b in rows)
        assert ok==(not r%2 and not s%2)
    return dict(gram=[dot(h,h),dot(h,z),dot(z,z)],minor_gcd=d,
                denominator=2,coefficient_pairs=[[a,b,n] for (a,b),n in sorted(rows.items())])


def lower():
    # If r/d <= 5/13 then d <= 5/13 and |mu| <= (5/13)/(2 sqrt(48/325)) < 1.
    norm=F(48,325);goal=F(5,13)
    assert goal**2<4*norm and goal<F(1,2)
    possible=[]
    for j in range(-1,2):
        m=F(j,2)
        interval=(F(8,5)*m,F(8,5)*m+goal)
        assert min(interval)>-2 and max(interval)<2
        for i in range(-4,5):
            a=F(i,2);d=a-F(8,5)*m
            if not 0<d<=goal:continue
            q=(a*a-F(16,5)*a*m+F(176,65)*m*m)/d
            assert q==d+norm*m*m/d and q>=goal
            possible.append(dict(polar=str(a),Z=str(m),degree=str(d),ratio=str(q)))
    assert [r['Z'] for r in possible if r['ratio']==str(goal)]==['1/2']
    # Without integrality t=6 would have no contradiction.
    q=F(1,4)
    assert q<goal and q<F(603,1600)
    assert F(1,5)<goal  # ignoring the primitive norm fails at the minimizer
    return dict(primitive_norm=str(norm),minimum=str(goal),small_candidates=possible)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    out=dict(lattice=lattice(),lower=lower())
    p=HERE/'receipts/137_surface_lattice.json'
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out,indent=2)+'\n')
    print('137 passed',out)
