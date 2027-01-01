#!/usr/bin/env python3
"""An explicit Gaussian chart isogeny, exact finite averaging, and all derivatives.
Matrix arithmetic here uses small Gaussian integers (exactly representable).
Quartic operations and the final Gram calculations use Python integers.
"""
from collections import Counter, defaultdict
from functools import reduce
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
D = range(16)
PAIR = list(combinations(D, 2))
SIZES = [1, 21, 63, 35]


def word(w):
    t = {'I': [[1, 0], [0, 1]], 'X': [[0, 1], [1, 0]],
         'Z': [[1, 0], [0, -1]], 'J': [[0, 1], [-1, 0]]}
    a = [[1]]
    for x in w:
        a = [[r*s for r in u for s in v] for u in a for v in t[x]]
    return a


def times(k, u):
    return [[k*x for x in r] for r in u]


def conj(u):
    return [[x.conjugate() for x in r] for r in u]


def transpose(u):
    return list(map(list, zip(*u)))


def adj(u):
    return transpose(conj(u))


def plus(*mats):
    return [[sum(r) for r in zip(*rows)] for rows in zip(*mats)]


def mm(a, b):
    # Intermediate integer components never exceed 65536.
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(i, j)) for j in cols] for i in a]


I = word('IIII')
E = word('IIIJ')
Ep = word('JIII')
G = [word(k+'I') for k in ('JII', 'XJI', 'XXJ', 'XZJ', 'ZIJ', 'ZJX', 'ZJZ')]
Gp = [times(-1j, word('XIII')), Ep] + [times(-1j, word('Z'+k))
                                      for k in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
colors = [times(1j, word('IIIX')), E, times(1j, word('IIIZ'))]


def check_transport(t):
    return (mm(t, adj(t)) == times(8, I) and mm(t, Ep) == mm(E, conj(t))
            and all(mm(g, t) == mm(t, h) for g, h in zip(G, Gp)))


def chart():
    t = times(0, I)
    t[0][0] = t[1][8] = 1
    for g, h in zip(G[:6], Gp[:6]):
        t = plus(t, mm(mm(g, t), adj(h)))
    d = gcd(*(int(z) for r in t for x in r for z in [x.real, x.imag]))
    assert d
    t = [[complex(int(x.real)//d, int(x.imag)//d) for x in r] for r in t]
    assert check_transport(t)
    bad = [r[:] for r in t]
    bad[0][0] += 1
    assert not check_transport(bad)
    # The imaginary coefficient of one Clifford letter is essential.
    assert mm(G[0], t) != mm(t, word('XIII'))
    return [[[int(x.real), int(x.imag)] for x in r] for r in t]


def axes():
    out = []
    gens = G[:6]+colors[:2]
    for n in range(4):
        for s in combinations(range(7), n):
            for c in ([I] if n in (0, 3) else colors):
                u = reduce(mm, [G[i] for i in s], c)
                a = mm(u, E)
                assert transpose(a) == times(-1, a)
                sig = []
                for y in gens:
                    # Conjugation sends these axes to themselves up to a real sign.
                    v = mm(mm(y, a), transpose(y))
                    assert v == a or v == times(-1, a)
                    sig.append(1 if v == a else -1)
                r = next(a[i][j] for i, j in PAIR if a[i][j])
                v = {(i, j): int((r.conjugate()*a[i][j]).real)
                     for i, j in PAIR if a[i][j]}
                assert len(v) == 8 and set(v.values()) <= {-1, 1}
                out.append((n, tuple(sig), v))
    assert len(out) == len({s for _, s, _ in out}) == 120
    assert len({s[:-1] for _, s, _ in out}) < 120
    return out


def averaging():
    for x in G+colors:
        assert mm(mm(x, E), transpose(x)) == E
    for i, j in combinations(range(7), 2):
        u = plus(I, mm(G[i], G[j]))
        assert mm(mm(u, E), transpose(u)) == times(2, E)
        for k in range(7):
            want = G[j] if i == k else times(-1, G[i]) if j == k else G[k]
            assert mm(mm(u, G[k]), adj(u)) == times(2, want)
    u = plus(I, *colors)
    assert mm(mm(u, E), transpose(u)) == times(4, E)
    perm = []
    for x in colors:
        v = mm(mm(u, x), adj(u))
        z = [j for j, c in enumerate(colors) if v in (times(4, c), times(-4, c))]
        assert len(z) == 1
        perm.append(z[0])
    assert perm in ([1, 2, 0], [2, 0, 1])
    perms = [p for p in permutations(range(7))
             if sum(i > j for i, j in combinations(p, 2)) % 2 == 0]
    assert len(perms) == 2520
    counts = []
    for k in range(4):
        for s in combinations(range(7), k):
            c = Counter(tuple(sorted(p[i] for i in s)) for p in perms)
            assert len(set(c.values())) == 1 and len(c)*next(iter(c.values())) == 2520
        counts.append([len(c), next(iter(c.values()))])
    assert [x[0] for x in counts] == [1, 7, 21, 35]
    # Deleting a permutation destroys uniformity.
    assert len(set(Counter(p[0] for p in perms[:-1]).values())) != 1
    return counts, perm


def signed_map(a):
    b = []
    for r in transpose(a):
        i = next(i for i, v in enumerate(r) if v)
        assert r[i] in (-1, 1) and sum(abs(x) for x in r) == 1
        b.append((i, int(r[i])))
    return b


def character(ray, basis):
    # 2520 times the averaged p,p,q,q class.  T = -(class) (wedge^2 E).
    y = defaultdict(int)
    e = signed_map(E)
    for k, s, v in basis:
        f, rem = divmod(315*ray[k], SIZES[k])
        assert rem == 0
        for a, x in v.items():
            for (i, j), z in v.items():
                (u, c), (w, d) = e[i], e[j]
                y[a+(16+min(u, w), 16+max(u, w))] -= f*x*z*c*d*(1 if u < w else -1)
    return {k: z for k, z in y.items() if z}


def lower(x, g):
    y = defaultdict(int)
    a = signed_map(g)
    for (p, r, s, t), value in x.items():
        for h, i, j in [(-1, r, p), (1, p, r)]:
            u, c = a[j]
            u += 16
            if u not in (s, t):
                y[(i,)+tuple(sorted((u, s, t)))] += h*c*value*(-1 if s < u < t else 1)
    return {k: z for k, z in y.items() if z}


def dot(a, b):
    return sum(q*b.get(k, 0) for k, q in a.items())


def derivatives(basis):
    # Every point on the hyperplane = tau_0 Z/2 + a U + b V.
    rays = [[2, -7, 21, 0], [0, 1, -1, 0], [0, 0, -1, 1],
            [41, -75, 333, 29], [1, -1, 7, 1]]
    vectors = []
    for t in rays:
        x = character(t, basis)
        assert not lower(x, I)
        assert dot(x, x) == sum(Fraction(2520**2*a*a, n) for a, n in zip(t, SIZES))
        vectors.append([lower(x, g) for g in G])
    gram = []
    for f in vectors:
        row = []
        for h in vectors:
            mat = [[dot(u, v) for v in h] for u in f]
            a = mat[0][0]
            assert all(mat[i][j] == (a if i == j else 0)
                       for i in range(7) for j in range(7))
            row.append(a)
        gram.append(row)
    assert gram[0] == [0]*len(rays)
    v, w = gram[1:3]
    assert v[1] > 0 and v[1]*w[2] > v[2]*w[1]
    assert gram[3][3] > 0 and gram[4][4] > 0
    bad = character([2, -7, 20, 0], basis)
    assert lower(bad, I)
    return dict(rays=rays, denominators_multiplier=2520,
                lowering_gram_scalars=gram, cube_average_rank=7,
                horizontal_average_rank=0, determinant_on_trace_deviations=v[1]*w[2]-v[2]*w[1])


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    t = chart()
    counts, perm = averaging()
    basis = axes()
    d = derivatives(basis)
    data = dict(intertwiner_real_imaginary=t, squared_similitude=8, ch2_scale=64,
                null_cross_terms=120*119//2, distinct_sign_patterns=120,
                even_subset_orbits_and_hits=counts, color_permutation=perm,
                averaging_factors=256*2520*3, integral_lift=16,
                derivative_tests=d, controls=['changed chart entry', 'lost phase',
                    'one omitted sign', 'one omitted permutation', 'off-hyperplane perturbation'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/03_orbit.json').write_text(json.dumps(data, indent=2)+'\n')
    print('03 orbit passed', data['averaging_factors'], d['lowering_gram_scalars'])


if __name__ == '__main__':
    main()
