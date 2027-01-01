#!/usr/bin/env python3
"""Trace recurrences, plane angle moments, root pairs and the extreme test."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
WORDS = ['XII', 'ZII', 'JJI', 'JXJ', 'JZJ']


def act(name, v):
    r = list(v)
    for j, c in enumerate(reversed(name)):
        r = [r[i ^ ((1 << j) if c in 'JX' else 0)]*(-1 if c in 'JZ' and (i >> j) & 1 else 1)
             for i in range(8)]
    return tuple(r)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def t(v, w):
    return [dot(v, act(c, w)) for c in WORDS]


def clifford():
    # Check the polarized Hopf formula for the quaternionic projector.
    r = range(8)
    cols = [tuple(int(i == j) for j in r) for i in r]
    for v in cols+[tuple(a+b for a, b in zip(x, y)) for x, y in combinations(cols, 2)]:
        q = [act(s, v) for s in ('III', 'IIJ', 'IJX', 'IJZ')]
        assert all(dot(x, y) == 0 for x, y in combinations(q, 2))
        z = t(v, v)
        assert sum(a*a for a in z) == dot(v, v)**2
        assert all(dot(z, t(cols[i], cols[j])) == 2*sum(x[i]*x[j] for x in q)-dot(v, v)*(i == j)
                   for i, j in product(r, repeat=2))


def table():
    a, b, p = 0, 0, Q(1)
    rows = [[0, 1, 0, 0]]
    for j in range(1, 9):
        b += 5*(10-2*j)*p
        a = b-a
        p = (a+2*b)/(j*(j+2))
        assert all(x.denominator == 1 for x in (p, a, b))
        rows.append([j, int(p), int(a), int(b)])
    assert [z[1] for z in rows] == [1, 40, 460, 2008, 3430, 2008, 460, 40, 1]
    assert sum(z[1] for z in rows) == 8448
    def test(records):
        return all(a+2*b == j*(j+2)*p and
                   (not j or (b == a+records[j-1][2] and
                              b == records[j-1][3]+5*(10-2*j)*records[j-1][1]))
                   for j, p, a, b in records)
    assert test(rows)
    for j in range(1, 9):
        v = [x[:] for x in rows]
        v[j][1] += 1
        assert not test(v)
    s1 = Q(4*rows[2][1]-rows[2][2], 4)
    s2 = (2*s1+4*rows[1][1])/6
    assert (s1, s2, s2/s1) == (160, 80, Q(1, 2))
    # Moment matrix with a^2 replaced by the upper bound sa.
    m = [[40, 20, 5], [20, 12, 3], [5, 3, 3]]
    u = [Q(-1, 10), Q(1, 6), Q(1, 3)]
    squared = dot(u, [dot(r, u) for r in m])
    assert squared == Q(2, 5) and squared/sum(u)**2 == Q(5, 2)
    assert 3*sum(u)**2 > squared
    return dict(columns=['dimension', 'mass', 'A', 'B'], rows=rows, total=8448,
                first_angle_moment=int(s1), second_angle_moment=int(s2), ratio=str(s2/s1),
                line_mass_limit='5/2', E8_primitive_h_m0_lower_bound=str(16*Q(2, 5)))


def roots():
    # Doubled coordinates. For the integer part take the leading nonzero sign positive.
    v = [tuple(2*(int(k == i)+s*int(k == j)) for k in range(8))
         for i, j in combinations(range(8), 2) for s in [-1, 1]]
    v += [(1,)+x for x in product([-1, 1], repeat=7) if (1+sum(x)) % 4 == 0]
    assert len(set(v)) == 120 and all(dot(x, x) == 8 for x in v)
    z = [t(x, x) for x in v]
    # These roots actually give the bottom identity at equal masses.
    e = [tuple(int(i == j) for j in range(8)) for i in range(8)]
    def powers(vs, ts):
        return [[sum(x[i]*x[j]*y[k] for x, y in zip(vs, ts)) for k in range(5)]
                for i, j in product(range(8), repeat=2)]
    target = [[192*u for u in t(e[i], e[j])] for i, j in product(range(8), repeat=2)]
    assert powers(v, z) == target and powers(v[1:], z[1:]) != target
    counts = Counter()
    for i, j in combinations(range(120), 2):
        a, b = Q(abs(dot(v[i], v[j])), 8), Q(dot(z[i], z[j]), 64)
        angle = (1-b)/(2*(1-a*a))
        if a:
            assert a == Q(1, 2) and angle in [0, Q(2, 3)]
        else:
            if not any(t(v[i], v[j])):
                assert angle == 0
        counts[str(a), str(b), str(angle)] += 1
    assert sum(counts.values()) == 7140 and counts['1/2', '0', '2/3'] == 2880
    assert 160*Q(2, 3) != 80
    return dict(rays=120, bottom_mass_each='1/3', bottom_entries=320,
                pair_columns=['absolute_real_product', 'hopf_product', 'plane_parameter', 'count'],
                pair_types=[[*k, v] for k, v in sorted(counts.items())], total_pairs=sum(counts.values()),
                only_possible_positive_angle='2/3', required_ratio='1/2')


def extreme():
    # Plane coordinates v=(1,0), w=(0,1), u=(-1,1).
    # Determine the products t_vw from the two evaluations at each corner.
    pts = [(1, 0), (0, 1), (-1, 1)]
    def det(x, y):
        return x[0]*y[1]-x[1]*y[0]
    def evaluate(h, x, y):
        return sum(w*det(p, x)*det(p, y) for p, w in zip(pts, h))
    for h in product(range(-2, 3), repeat=3):
        for i, x in enumerate(pts):
            other = [j for j in range(3) if j != i]
            m = [[det(pts[j], x)*det(pts[j], y) for j in other] for y in pts[:2]]
            assert abs(det(m[0], m[1])) == 1
            assert all(dot(row, [h[i]*h[j] for j in other]) == h[i]*evaluate(h, x, y)
                       for row, y in zip(m, pts[:2]))
        c = evaluate(h, pts[0], pts[1])
        assert h == (evaluate(h, pts[1], pts[1])-c, evaluate(h, pts[0], pts[0])-c, c)
    # From 4(p-a)^2=2pa with p>0, use a/p as variable.
    assert [4, -10, 4] == [2*2, 2*(-4)+(-1)*2, (-1)*(-4)]
    u = Q(1, 2)
    hopf = u-1
    angle = (1-hopf)/(2*(1-u*u))
    assert angle == 1 and 160*angle != 80
    # A rank-two bottom need not satisfy the scalar trace factorization.
    p, q = [[1, 0], [0, 0]], [[0, 0], [0, 1]]
    def tr(a):
        return a[0][0]+a[1][1]
    def mm(a, b):
        return [[dot(x, y) for y in zip(*b)] for x in a]
    assert tr(mm(p, q)) == 0 and tr(p)*tr(q) == 1
    return dict(triangle_tests=125, admissible_normed_dot='1/2',
                forced_positive_angle=1, necessary_bottom_multiplicity=2,
                necessary_top_multiplicity=2)


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    clifford()
    out = dict(layers=table(), roots=roots(), extreme=extreme(),
               controls=['alter each positive-level mass', 'oversize line', 'missing root',
                         'root-only second moment', 'unit-angle second moment',
                         'scalar factorization applied to two copies'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/12_layers.json').write_text(json.dumps(out, indent=2)+'\n')
    print('12 layer masses and root angles passed', out['layers']['total'], out['roots']['total_pairs'])


if __name__ == '__main__':
    main()
