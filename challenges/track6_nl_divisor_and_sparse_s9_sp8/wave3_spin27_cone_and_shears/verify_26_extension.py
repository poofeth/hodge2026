#!/usr/bin/env python3
"""Test the extension of the two E8 shells to three-spaces.
Use integer row reduction, saturated or unsaturated pairs, no group
averaging of weights, no assumptions about the nonzero arrow labels.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product, combinations
from math import gcd, isqrt
from pathlib import Path
import json

R = range(8)
I = tuple(tuple(int(i == j) for i in R) for j in R)
ROOT = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(a, b):
    return tuple(tuple(dot(x, y) for y in zip(*b)) for x in a)


def transpose(a):
    return tuple(zip(*a))


def plus(*m):
    return tuple(tuple(sum(c) for c in zip(*rows)) for rows in zip(*m))


def word(t):
    a = [[1]]
    for c in t:
        b = dict(I=((1, 0), (0, 1)), X=((0, 1), (1, 0)),
                 Z=((1, 0), (0, -1)), J=((0, 1), (-1, 0)))[c]
        a = tuple(tuple(u*v for u in x for v in y) for x in a for y in b)
    return a


C = tuple(map(word, ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')))
H = tuple(map(word, ('IIJ', 'IJX', 'IJZ')))


def primitive(v):
    g = gcd(*v)
    if not g:
        return None
    if next(t for t in v if t) < 0:
        g = -g
    return tuple(q//g for q in v)


def rank(rows):
    piv = {}
    for a in rows:
        v = primitive(a)
        while v is not None:
            k = next(i for i, z in enumerate(v) if z)
            if k not in piv:
                piv[k] = v
                break
            b = piv[k]
            if b == v:
                break
            v = primitive([b[k]*x-v[k]*y for x, y in zip(v, b)])
    return len(piv)


def points():
    out = []

    def extend(u, p, rem):
        if len(u) == 8:
            if sum(u) % 4 == 0 and any(u):
                out.append(tuple(u))
            return
        t = isqrt(rem)
        for a in range(-t if any(u) else 0, t+1):
            if a % 2 == p:
                extend(u+[a], p, rem-a*a)
    for p in (0, 1):
        extend([], p, 16)
    return sorted(out, key=lambda u: (dot(u, u), u))


A = points()
N = [dot(u, u) for u in A]


def act(M, v):
    return tuple(dot(row, v) for row in M)


CV = [[act(m, v) for m in C] for v in A]
X = [tuple(dot(u, v) for u in y) for v, y in zip(A, CV)]


def symmetries():
    s = [plus(I, mul(C[i], C[j])) for i, j in combinations(range(5), 2)]
    L = list(H)+list(C)+[plus(I, *H)]+[mul(s[0], r) for r in s[1:]]
    tab = {primitive(v):i for i, v in enumerate(A)}
    assert len(tab) == 1200
    perms = []
    for g in L:
        h = dot(g[0], g[0])
        assert isqrt(h)**2 == h
        assert mul(g, transpose(g)) == tuple(tuple(h*x for x in r) for r in I)
        for m in C:
            u = mul(mul(g, m), transpose(g))
            assert any(u == tuple(tuple(t*x for x in row) for row in y)
                       for y in C for t in (-h, h))
        p = [tab[primitive(act(g, v))] for v in A]
        assert sorted(p) == list(range(1200))
        assert all(N[i] == N[j] for i, j in enumerate(p))
        perms.append(p)
    return perms


def orbit(U, perms):
    items = [U]
    found = {U}
    for q in items:
        for p in perms:
            v = tuple(sorted(p[j] for j in q))
            if v not in found:
                found.add(v)
                items.append(v)
    return found


def planes():
    perms = symmetries()
    labels = {}
    for i in range(1200):
        if i in labels:
            continue
        k = len(set(labels.values()))
        for j, in orbit((i,), perms):
            labels[j] = k
    assert Counter(labels.values()) == {0:120, 1:120, 2:960}
    assert all(k == (0 if N[i] == 8 else 1 if 16 in map(abs, X[i]) else 2)
               for i, k in labels.items())

    def signature(q):
        i, j = q[:2]
        d = N[i]*N[j]-dot(A[i], A[j])**2
        md = min(N[u]*N[v]-dot(A[u], A[v])**2 for u, v in combinations(q, 2))
        assert md % 16 == 0
        count = Counter(labels[u] for u in q)
        return (*[count[u] for u in range(3)], md//16,
                Fraction(N[i]*N[j]-dot(X[i], X[j]), 2*d))

    seen, reps, types, sizes = {}, [], [], []
    for i in (0, 120, min(j for j in labels if labels[j] == 2)):
        a = A[i]
        by_dir = defaultdict(list)
        for j, b in enumerate(A):
            if i != j:
                t = dot(a, b)
                by_dir[primitive([N[i]*x-t*y for x, y in zip(b, a)])].append(j)
        for L in sorted(by_dir.values()):
            q = tuple(sorted(L+[i]))
            if q in seen:
                continue
            if len(q) == 2 and any(dot(A[L[0]], c) for c in CV[i]):
                continue
            u = orbit(q, perms)
            k = len(reps)
            for y in u:
                assert y not in seen
                seen[y] = k
            reps.append(q)
            types.append(signature(q))
            sizes.append(len(u))
    index = sorted(set(t for t in types if sum(t[:3]) >= 3))
    index.extend(sorted(set(t for t in types if sum(t[:3]) == 2)))
    tab = {}
    for q, k in seen.items():
        for p in combinations(q, 2):
            assert p not in tab
            tab[p] = (q, k)
    assert len(index) == 22 and len(reps) == 28 and len(seen) == 92020
    assert sum(s for q, s in zip(reps, sizes) if len(q) >= 3) == 89860
    return reps, tab, [index.index(t) for t in types], sizes


def sym(v):
    return tuple(x*y for j, y in enumerate(v) for x in v[:j+1])


def compressed(U):
    return [tuple(dot(act(c, y), x) for j, y in enumerate(U) for x in U[:j+1]) for c in C]


def cross(x, y):
    return tuple(x[j]*y[k]-x[k]*y[j] for j,k in ((1, 2), (2, 0), (0, 1)))


def perpendicular(a, b):
    s, t, u = dot(a,a), dot(a,b), dot(b,b)
    d = s*u-t*t
    return [tuple(d*I[i][j] - u*a[i]*a[j] - s*b[i]*b[j]
                  + t*(a[i]*b[j]+a[j]*b[i]) for j in R) for i in R]


def catalogue(P, tab):
    # All three-spaces through P and a further ray. Group by the
    # direction after projection off P and retain the complete ray set.
    a, b = (A[i] for i in P[:2])
    V = perpendicular(a, b)
    by_dir = defaultdict(list)
    for j, v in enumerate(A):
        z = primitive(act(V, v))
        if z:
            by_dir[z].append(j)
        else:
            assert j in P
    Y = compressed(V)
    assert rank(V) == 6
    out = []
    for z, L in by_dir.items():
        corners = set(tab[p] for p in combinations(sorted(L+list(P)), 2) if p in tab)
        if len(corners) < 3:
            continue
        B = (a, b, z)
        # Coordinates by dotting with a basis. This is a common
        # invertible map, so take cross products in these coordinates.
        cols = []
        for q, k in corners:
            v, w = (act(B, A[j]) for j in q[:2])
            cov = act(transpose(mul(B, transpose(B))), cross(v, w))
            assert any(cov)
            cols.append((k, primitive(sym(cov))))
        rhs = compressed(B)
        if rank([r for k, r in cols]+rhs) == rank([r for k, r in cols]):
            out.append((z, cols, rhs))
    return Y, out, len(by_dir)


def test(data, selected):
    def valid(cols, rhs):
        v = [r for k, r in cols if k in selected]
        return len(v) >= 3 and rank(v) == rank(v+rhs)
    log = {}
    for j in sorted(selected):
        y, candidates, _ = data[j]
        normals = [z for z, cols, rhs in candidates if valid(cols, rhs)]
        m = [sym(z) for z in normals]
        r = rank(m)
        log[j] = (len(m), r, rank(m+y)-r, normals)
    return log


def solve():
    assert len(A) == 1200 and Counter(N) == {8:120, 16:1080}
    assert all(dot(x, x) == n*n for x, n in zip(X, N))
    reps, tab, cls, sizes = planes()
    data = [catalogue(P, tab) for P in reps]
    six = {0, 5, 8, 11, 13, 16}
    selected = {i for i, k in enumerate(cls) if k in six}
    log = test(data, selected)
    j = reps.index((120, 133, 134))
    assert cls[j] == 5 and sizes[j] == 5760
    _, _, gap, z = log[j]
    assert len(z) == 2 and gap > 0
    assert sorted(z) == [(0,0,0,1,-1,2,0,0), (0,0,0,1,2,-1,0,0)]
    assert all(v[0] == 0 for v in z)
    assert all(A[i][0] == 0 for i in reps[j]) and C[1][0][0] == 1
    example = dict(rays=[A[i] for i in reps[j]], candidates=data[j][2],
                   admissible_normals=sorted(z), deficiency=gap,
                   initial_six={str(k):v[:3] for k,v in log.items()})
    trajectory = []
    selected = set(range(len(reps)))
    while selected:
        h = test(data, selected)
        keep = {i for i,v in h.items() if v[2] == 0}
        assert len(keep) < len(selected)
        trajectory.append(dict(before=len(selected), after=len(keep),
                               surviving_planes=sum(sizes[k] for k in keep),
                               details={str(k):v[:3] for k,v in h.items()}))
        selected = keep
    assert [t['after'] for t in trajectory] == [14, 6, 2, 0]

    # Positive controls. The full incoming restriction fits when all
    # rank-one directions on a three-space are supplied. Losing one
    # required direction makes this specific restriction fail.
    U = (I[0], I[1], I[4])
    B = [(1,0,0), (0,1,0), (0,0,1)]
    v = [sym(p) for p in B]+[sym(add(x,y)) for x,y in combinations(B,2)]
    assert rank(v) == rank(v+compressed(U)) == 6
    assert rank(v[:4]+v[5:]) < rank(v[:4]+v[5:]+compressed(U))
    # False positive if the removed class is counted as still available.
    assert test(data, set(range(len(reps))))[0][2] == 0
    assert trajectory[2]['details']['0'][2] == 4
    # Seed test on the given six nonzero masses.
    masses = {0:Fraction(1,20),5:Fraction(1,40),8:Fraction(1,5),
              11:Fraction(49,2880),13:Fraction(49,2880),16:Fraction(2,15)}
    assert sum(masses.get(k,0)*s for k,s in zip(cls,sizes)) == 460
    assert sum(masses.get(k,0)*(s+int(k==5)) for k,s in zip(cls,sizes)) != 460
    return dict(rays=len(A),plane_orbits=len(reps), total_planes=sum(sizes),
                orbit_table=[dict(rep=q,plane_class=k,count=s,extensions=len(v[1]))
                             for q,k,s,v in zip(reps,cls,sizes,data)],
                six_class_example=example, stages=trajectory,
                controls=['dropped a required incoming normal',
                          'retained a deleted neighbor','altered a class size'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    out = solve()
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/26_extension.json').write_text(json.dumps(out, indent=2)+'\n')
    print('26 E8 extension passed', out['total_planes'], [x['after'] for x in out['stages']])
