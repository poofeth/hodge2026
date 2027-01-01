#!/usr/bin/env python3
"""Rational interpolation and positive support for all nine Pluecker moments."""
from fractions import Fraction as Q
from itertools import combinations, product, combinations_with_replacement
from math import comb, prod, factorial
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
r8=range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
# Selected rows of the integer table of 12 T from 24, indexed from zero.
INPUT={
     0: [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
     1: [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12],
     2: [12, 0, 0, 0, 0, 12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12],
     3: [12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 12, 0, 0, 0, 0, 12],
     4: [6, 6, 6, 6, 6, 6, -6, -6, 6, -6, 6, -6, 6, -6, -6, 6],
    35: [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0],
    36: [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, 0, 12, 0, 0, 12, 0],
    37: [-12, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12],
    38: [-12, 0, 0, 0, 0, 0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0],
    39: [-12, 0, 0, 0, 0, 0, 0, 12, 0, 0, -12, 0, 0, 12, 0, 0],
    41: [0, -12, 0, 0, -12, 0, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
    42: [0, 0, -12, 0, 0, -12, 0, 0, -12, 0, 0, 0, 0, 0, 0, -12],
    43: [0, 0, 0, -12, 0, -12, 0, 0, 0, 0, -12, 0, -12, 0, 0, 0],
    44: [0, 0, 0, 12, 0, -12, 0, 0, 0, 0, -12, 0, 12, 0, 0, 0],
    47: [-12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12, 0, 0, 0, 0, -12],
}
AFFINE=[(0, 47), (1, 41), (1, 42), (1, 43), (1, 44), (2, 37), (2, 38), (2, 39), (2, 41), (3, 35), (3, 36), (3, 37), (3, 42), (4, 35), (4, 37), (4, 39), (4, 42)]
NORMAL={-1:((0,35),[1,0,-1,0,0,1,0,-1]),1:((1,47),[0,-1,0,0,0,0,1,0])}
P=C[3]


def inv(A):
    a=[x+y for x,y in zip(A,I)]
    for i in r8:
        j=next((k for k in range(i,8) if a[k][i]),None)
        if j is None:
            return
        a[j],a[i]=a[i],a[j]
        a[i]=[Q(x,a[i][i]) for x in a[i]]
        for k in r8:
            if k!=i:
                a[k]=[x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return [v[8:] for v in a]


def pencil(pair):
    a=[[0 if (k^j)&1 else INPUT[pair[k%2]][4*(k//2)+j//2] for j in r8] for k in r8]
    assert mm(a,a)==times(144,I) and tr(a)==a
    return add(a,P,12)


def affine():
    even=range(0,8,2)
    basis=[[add(I,P,t)[k] for k in even] for t in [1,-1]]
    assert mm(basis[0]+basis[1],tr(basis[0]+basis[1]))==times(2,I)
    rows=[]
    for i,j in AFFINE:
        a=pencil((i,j))
        r=add(P,inv(a),-24)
        assert mm(r,a)==add(mm(P,a),I,-24)
        assert tr(r)==r and mm(r,P)==times(-1,mm(P,r))
        b=mm(mm(basis[1],r),tr(basis[0]))
        rows.append([1]+[Q(x,2) for u in b for x in u])
    den=prod(set(x.denominator for u in rows for x in u))
    def volume(m):
        return Q(det([[int(x*den) for x in u] for u in m]),den**len(m))
    z=volume(rows)
    assert z and len(rows)==17
    assert volume(rows[:-1]+[rows[0]])==0
    return dict(corners=AFFINE,rank_affine_coordinates=len(rows)-1,determinant=str(z))


def singular():
    qs=[word(q) for q in ['III','IIJ','IJX','IJZ']]
    ans=[]
    for t,(pair,v) in NORMAL.items():
        a=pencil(pair)
        assert det(a)==0 and not any(dot(r,v) for r in a)
        assert [dot(r,v) for r in P]==[t*x for x in v]
        assert [dot(r,v) for r in P]!=[-t*x for x in v]
        i=next(i for i in r8 if v[i])
        minor=det([[x for j,x in enumerate(a[k]) if j!=i] for k in r8 if k!=i])
        assert minor
        orb=[[dot(r,v) for r in q] for q in qs]
        assert mm(orb,P)==times(t,orb) and mm(orb,tr(orb))==times(dot(v,v),eye(4))
        ans.append(dict(corner=pair,normal=v,P_eigenvalue=t,deleted=i,
                        nonsingular_minor=minor,quaternion_columns=len(orb)))
    return ans


def check_graph():
    # (R-P)(T+P)=-2 I. The intersection is the direct sum
    # of subspaces of P^+ and P^-, not necessarily of equal dimension.
    checks=[]
    for p,m in product(range(5),repeat=2):
        n=p+m
        if not n:
            continue
        h=[[int(i==j)*(1 if i<p else -1) for j in range(n)] for i in range(n)]
        r=[[((i+1)*(j+1)+int(i-j in (-1,1))) if (i<p)!=(j<p) else 0
             for j in range(n)] for i in range(n)]
        a=add(r,h,-1)
        assert det(a)!=0
        # Explicit columns (x,-B x) and (B^t y,y).
        g=[[int(i==j)+r[i][j]*(1 if j>=p else -1) for j in range(n)] for i in range(n)]
        assert det(g)!=0
        assert mm(a,add(mm(g,h),mm(h,g)))==times(-2,g)
        if p*m:
            assert mm(a,add(mm(tr(g),h),mm(h,tr(g))))!=times(-2,tr(g))
        checks.append((p,m))
    return checks


def finite_counts():
    # Binomial polynomials binom(t,alpha) on the integer simplex
    # |t|<=D give a unit lower triangular interpolation matrix.
    d=16
    pieces=16
    nodes=sum(comb(15+i,15) for i in range(d+1))
    assert nodes==comb(pieces+d,d)
    for i,j in product(range(d+1),repeat=2):
        assert (comb(i,j)==0)==(j>i)
        if i==j:
            assert comb(i,j)==1
    assert all(comb(i,d)==0 for i in range(d))
    assert comb(d,d)==1
    assert sum(comb(4,k) for k in range(5))==16
    # Entries of an unnormalized Pluecker coordinate on the smaller
    # eigenspace have degree at most the number of graph columns.
    degrees=[4*min(k,8-k) for k in range(9)]
    assert max(degrees)==d
    return dict(directions=pieces,degree=d,quartic_degrees=degrees,
                simplex_nodes=nodes,extra_triples_for_normals=4,
                cubature_degree_needed_per_normal=8)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a=affine()
    s=singular()
    x=dict(affine=a,normals=s,compression_dims=check_graph(),grid=finite_counts(),
           controls=['duplicate a selected invertible corner',
                     'reverse the kernel eigenspace sign','reverse the graph slopes',
                     'drop the last interpolation level'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/32_interior.json').write_text(json.dumps(x,indent=2)+'\n')
    print('32 positive interior passed',a['rank_affine_coordinates'],a['determinant'],
          [y['P_eigenvalue'] for y in s])


if __name__=='__main__':
    main()
