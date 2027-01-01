#!/usr/bin/env python3
"""Check the sign conventions for the graded test and the wall commutant.

The width tests use a real Clifford pencil with invertible entries on all
coordinate subspaces. All arithmetic is integral or rational.
"""
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from collections import Counter
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def word(w):
    z = [[1]]
    for s in w:
        a = dict(I=[[1, 0], [0, 1]], X=[[0, 1], [1, 0]],
                 J=[[0, 1], [-1, 0]], Z=[[1, 0], [0, -1]])[s]
        z = [[x*y for x in u for y in v] for u in z for v in a]
    return z


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def ip(A, B):
    return sum(dot(x, y) for x, y in zip(A, B))


def mm(a, b):
    return [[dot(x, y) for y in zip(*b)] for x in a]


def add(a, b, t=1):
    return [[x+t*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(t, a):
    return [[t*x for x in r] for r in a]


def trans(a):
    return list(map(list, zip(*a)))


def wall():
    G = [word(s) for s in ('JII','XJI','XXJ','XZJ','ZIJ','ZJX','ZJZ')]
    I = word('III')
    assert all(trans(a) == scale(-1, a) and mm(a, a) == scale(-1, I) for a in G)
    assert all(mm(a, b) == scale(-1, mm(b, a)) for a, b in combinations(G, 2))
    # Every omitted normal is tested.
    for j in range(7):
        p = [I]
        for a in G[:j]+G[j+1:]:
            p += [mm(b,a) for b in p]
        assert len(p) == 64
        assert all(ip(u,v) == 8*(k == l)
                   for k,u in enumerate(p) for l,v in enumerate(p))
        assert all(mm(G[j],a) == scale(-1,mm(a,G[j])) for a in G if a != G[j])
        bad = add(G[j],G[(j+1)%7])
        u = G[(j+1)%7]
        assert mm(bad,u) != scale(-1,mm(u,bad))
    # The five active directions in the real symmetric chart.
    C = [word(s) for s in ('XII','ZII','JJI','JXJ','JZJ')]
    W = [word(s) for s in product('IXJZ',repeat=3) if s.count('J')%2 == 0]
    assert len(W) == 36
    for j in range(5):
        null = [b for b in W if all(mm(b,a) == scale(-1,mm(a,b))
                                    for a in C if a != C[j])]
        assert null == [C[j]]
    return C, dict(omitted_normals=7, orthogonal_spatial_products=64,
                   active_chart_normals=5, symmetric_axes=36)


def signature(a):
    # Each pivot removes one direction by congruence. These examples have
    # nonsingular restrictions to every coordinate subset.
    a = [list(map(Q, r)) for r in a]
    s = 0
    while a:
        p = a[0][0]
        assert p
        s += 1 if p>0 else -1
        a = [[r[j]-r[0]*a[0][j]/p for j in range(1,len(a))] for r in a[1:]]
    return s


def width(C):
    I = word('III')
    r = range(8)
    coeff = [3,17,2,1,5]
    a = reduce(add,[scale(u,v) for u,v in zip(coeff,C)])
    assert mm(a,a) == scale(dot(coeff,coeff),I)
    by = {}
    hist = Counter()
    for u in range(256):
        p = [int((u>>i)&1) for i in r]
        U = [j for j in r if p[j]]
        d = signature([[a[i][j] for j in U] for i in U])
        L = [[(p[i]+p[j]-1)*a[i][j] for j in r] for i in r]
        assert signature(L) == 2*d
        by[u] = d
        hist[d] += 1
    assert hist[4] == hist[-4] == 1
    steps = [(u,u^(1<<j)) for u in range(256) for j in r if not u>>j&1]
    assert all(abs(by[u]-by[v]) == 1 for u,v in steps)
    def allowed(d,w):
        return [j for j in range(w+1) if j >= 4+d and w-j >= 4-d]
    assert all(allowed(d,8) == [4+d] and not allowed(d,7) for d in range(-4,5))
    assert all(allowed(d,9) == [4+d,5+d] for d in range(-4,5))
    assert all(allowed(d,8) != [4+d+1] for d in range(-4,5))
    assert any(abs(by[u]-by[v])==2 for u in by for v in by if (u^v).bit_count()==2)
    return dict(pencil=coeff, coordinate_subspaces=len(by), signature_histogram=hist,
                steps=len(steps), shortest_width=8, primitive_minimal_width=9,
                primitive_occupied_grades_minimum=10)


def toy():
    # On a single quaternionic surface use scalar letters x,y with
    # x^natural=y, y^natural=-x. Each one-form corresponds to a pair.
    pair = lambda a,b: (a,b)
    def natural(t):
        return (scale(-1,trans(t[1])), trans(t[0]))
    def mul(t,u):
        return add(mm(t[0],u[1]),mm(t[1],u[0]),-1)
    def plus(t,u,c=1):
        return add(t[0],u[0],c),add(t[1],u[1],c)
    def ad(K,f):
        return tuple(add(mm(K,x),mm(x,K),-1) for x in f)
    z = [[0,0],[0,0]]
    f = pair([[0,0],[3,0]],z)
    b = plus(f,natural(f),-1)
    bp = natural(b)
    K = [[0,0],[0,1]]
    theta = [[-9,0],[0,9]]
    assert mul(f,f) == z and mul(natural(f),natural(f)) == z
    assert add(mul(f,natural(f)),mul(natural(f),f)) == theta
    assert mul(b,b) == scale(-1,theta)
    assert add(mul(b,bp),mul(bp,b)) == z
    assert ad(K,b) == bp and ad(K,bp) == b and ad(K,f) == f
    assert ad(scale(2,K),b) != bp
    # A loop can retain the zero square while changing the moment.
    alt = plus(f,pair([[1,0],[0,0]],z))
    assert mul(alt,alt) == z
    assert add(mul(alt,natural(alt)),mul(natural(alt),alt)) != theta
    return dict(two_vertex_weights=[-9,9],levels=[0,1],norm_squared=18)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    C,e = wall()
    out = dict(commutant=e, widths=width(C), signs=toy(),
               controls=['tangential contamination on each facet',
                         'double step allowed as one','one grade removed or displaced',
                         'doubled grading operator','extra loop breaking the moment equation'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/19_grading.json').write_text(json.dumps(out,indent=2)+'\n')
    print('19 grading tests passed',out['widths'])


if __name__ == '__main__':
    main()
