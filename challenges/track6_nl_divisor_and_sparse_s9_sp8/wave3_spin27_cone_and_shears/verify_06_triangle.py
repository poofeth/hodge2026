#!/usr/bin/env python3
"""Three separating planes and a full coefficient identity for the target.
Python integers only. X and Y below are arbitrary real 8 by 8 matrices.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = 64
U = range(N)
DIMS = (3, 7, 21, 105)
ROWS = ((1, -7, -21, 35), (1, -15, 27, -5), (1, 9, 3, -5), (1, 1, 3, 3))
CORNERS = ((2, -7, 21, 0), (8, 35, 21, 0), (1, 0, 0, 7))
FACETS = ((0, 0, 0, 1), (7, 2, 0, -1), (35, -8, 0, -5))
FACTORS = (Q(2, 35), Q(4, 63), Q(8, 63))


def word(s):
    """Signed row encoding, one-based column numbers."""
    m = [1]
    for l in s:
        b = {'I': [1, 2], 'X': [2, 1], 'J': [2, -1], 'Z': [1, -2]}[l]
        m = [(1 if x*y > 0 else -1)*(2*(abs(x)-1)+abs(y)) for x in m for y in b]
    return tuple(m)


def mm(a, b):
    return tuple(b[abs(x)-1] * (1 if x > 0 else -1) for x in a)


def minus(a):
    return tuple(-x for x in a)


def tr(a):
    v = [0]*len(a)
    for i, j in enumerate(a, 1):
        v[abs(j)-1] = i if j > 0 else -i
    return tuple(v)


def act(a, b):
    """Matrix of X -> a X b on rows of the vectorized matrix."""
    return tuple((1 if i*j > 0 else -1)*(8*(abs(i)-1)+abs(j)) for i in a for j in tr(b))


def apply(a, x):
    return tuple(x[abs(k)-1]*(1 if k > 0 else -1) for k in a)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


I = word('III')
G = [word(k) for k in ('JII', 'XJI', 'XXJ', 'XZJ', 'ZIJ', 'ZJX', 'ZJZ')]
C = [word(k) for k in ('IXJ', 'IJI', 'IZJ')]
H = [word(k) for k in ('XII', 'JIJ', 'JJX', 'JJZ', 'ZII')]


def groups():
    assert all(mm(a, b) == minus(mm(b, a)) for a, b in combinations(G, 2))
    assert all(mm(a, a) == minus(I) for a in G+C)
    assert all(tr(h) == h and mm(h, h) == I for h in H)
    assert all(mm(h, c) == mm(c, h) for h in H for c in C)
    assert all(mm(h, k) == minus(mm(k, h)) for h, k in combinations(H, 2))
    return [[(reduce(mm, t, I), c)
             for t in combinations(G, k) for c in (C if k in (0, 3) else [I])]
            for k in range(4)]


def vec(k):
    # Complex 16 by 2 representatives encoded as real octonionic row coordinates
    # (real 0, imag 0, real 1, imag 1) in each quaternionic column.
    x = [0]*64
    if k == 0:
        x[0] = x[8*4+4] = 1
    if k == 1:
        x[0] = x[8*4+1] = x[8*1+4] = x[8*5+5] = 1
    if k == 2:
        for j, (a, s) in enumerate([(0, 1), (1, 1), (3, 1), (2, 1),
                                     (4, 1), (5, 1), (7, -1), (6, -1)]):
            x[8*j+a] = s
    assert dot(x, x) == 2*(1 << k)
    assert all(dot(x, apply(act(I, h), x)) == 0 for h in H)
    return x


def planes():
    out = []
    for j in range(3):
        x = vec(j)
        y = apply(act(G[0], I) if j < 2 else act(I, C[2]), x)
        def evaluate(v):
            result = []
            for group in groups():
                total = 0
                for a, c in group:
                    b = [dot(v, apply(act(a, mm(c, u)), x)) for u in [I]+H]
                    total += sum(q*q for q in b[1:])-b[0]**2
                result.append(Q(total, 2*len(group)))
            return result
        q = evaluate(y)
        assert q == [FACTORS[j]*dot(row, FACETS[j]) for row in ROWS]
        v = list(y)
        v[0] += 1
        assert evaluate(v) != q
        out.append(dict(x_nonzero=[[i, t] for i, t in enumerate(x) if t],
                        y_nonzero=[[i, t] for i, t in enumerate(y) if t],
                        values=list(map(str, q)), positive_factor=str(FACTORS[j])))
    assert [len(g) for g in groups()] == list(DIMS)
    return out


def key(x, y, z, w):
    return (((min(x, y)*64+max(x, y))*64+min(z, w))*64+max(z, w))


def square(d, a, scale):
    """Add scale*(Y^t a X)^2 to the full biquadratic coefficient table."""
    parts = [(abs(x)-1, i, 1 if x > 0 else -1) for i, x in enumerate(a)]
    for j, (x, y, s) in enumerate(parts):
        d[key(x, x, y, y)] += scale
        for z, w, t in parts[:j]:
            d[key(x, z, y, w)] += 2*scale*s*t


def product(d, a, scale):
    """Add scale*(X^t a X)*(Y^t a Y)."""
    for x, i in enumerate(a):
        for y, j in enumerate(a):
            d[key(x, abs(i)-1, y, abs(j)-1)] += scale*(1 if i*j > 0 else -1)


def target():
    # Normalized target has grade powers (0,5,1,10)/16.
    # Compare 14*48 times the q-average on all 2080^2 coefficients.
    left, right = defaultdict(int), defaultdict(int)
    for g, weight in zip(groups(), [0, 15, 1, 2]):
        if not weight:
            continue
        for a, c in g:
            for h in [I]+H:
                square(left, act(a, mm(c, h)), -weight if h == I else weight)
    for h in [I]+H:
        product(right, act(I, h), 14 if h == I else -14)
        for a in [I]+G:
            square(right, act(a, h), -14 if h == I else 14)
    def nz(x):
        return {k: v for k, v in x.items() if v}
    p, q = nz(left), nz(right)
    assert p and p == q
    # Plant one wrong sign in the five-dimensional Clifford sum.
    square(right, act(G[1], H[0]), -28)
    assert nz(right) != p
    return dict(checkable_biquadratic_coefficients=(64*65//2)**2,
                nonzero_coefficients=len(p), largest_abs_coefficient=max(map(abs, p.values())),
                multiplier=672, terms_before_collecting=133*6, changed_sign_detected=True)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    test = planes()
    p = target()
    cols = [[dot(r, f) for f in FACETS] for r in CORNERS]
    assert cols == [[0, 0, 126], [0, 126, 0], [7, 0, 0]]
    def bary(t):
        y, a, b = [dot(t, f) for f in FACETS]
        return [Q(b, 63*t[0]), Q(4*a, 63*t[0]), Q(y, 7*t[0])]
    examples = dict(target=CORNERS[0], old_cycle=(1, -1, 7, 1), cube=(41, -75, 333, 29),
                    real_surface=CORNERS[2], other_corner=CORNERS[1])
    for t in examples.values():
        w = bary(t)
        assert sum(w) == 1 and min(w) >= 0
        assert all(sum(w[i]*Q(CORNERS[i][k], CORNERS[i][0]) for i in range(3)) ==
                   Q(t[k], t[0]) for k in range(4))
    for j, t in enumerate([(1, 0, 8, -1), (1, -4, 10, 1), (1, 5, 2, 0)]):
        assert sum(t[1:]) == 7*t[0]
        assert [i for i, r in enumerate(FACETS) if dot(r, t) < 0] == [j]
    data = dict(trace_forms=FACETS, normalized_extreme_rays=CORNERS, facet_on_rays=cols,
                rational_plane_evaluations=test, target_positivity=p,
                barycentric={k:list(map(str, bary(t))) for k,t in examples.items()},
                controls=['perturb each contraction', 'reverse one Clifford term',
                          'three traces each violating just one inequality'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/06_triangle.json').write_text(json.dumps(data, indent=2)+'\n')
    print('06 metric triangle passed', cols, p, data['barycentric']['cube'])


if __name__ == '__main__':
    main()
