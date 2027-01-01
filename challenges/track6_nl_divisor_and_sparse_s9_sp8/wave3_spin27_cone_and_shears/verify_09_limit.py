#!/usr/bin/env python3
"""An independent exact calculation of the finite-graph limit field.

This uses rational polynomial and signed-word arithmetic. It also checks
the second marking, the full target covariance and the two-bit seed.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
I = (0, 0)


def w(s):
    # Row i, column i xor b has sign (-1)^(i.a).
    return (int(''.join(str(int(c in 'JZ')) for c in s), 2),
            int(''.join(str(int(c in 'JX')) for c in s), 2))


def sign(r, s):
    return (-1)**((r[1] & s[0]).bit_count())


def mul(r, s):
    return r[0] ^ s[0], r[1] ^ s[1]


def entry(r, i, j):
    return (-1)**((i & r[0]).bit_count()) if i ^ j == r[1] else 0


names = {w(''.join(s)): ''.join(s) for s in product('IXJZ', repeat=3) if s.count('J') % 2 == 0}
words = list(names)
A = list(map(w, ('III', 'XII', 'ZII')))
B = list(map(w, ('JJI', 'JXJ', 'JZJ')))
D = list(map(w, ('JIJ', 'JJX', 'JJZ')))
T = [r for r in words if r not in A+B+D]
parts = [A, B, D, T]


def seed():
    # K = [[1,2],[2,1]].  Include the empty corner. Normalize by sum d^2.
    # The transformed projectors are d S = padded adjugates.
    base = [(1, (0, 0, 0)), (1, (1, 0, 0)), (1, (0, 0, 1)), (-3, (1, -2, 1))]
    def get(table):
        R = sum(d*d for d, _ in table)
        def coeffs(a, b, c):
            return a+c, 2*b, a-c  # twice coefficients in I, X, Z
        m = [sum(d*coeffs(*s)[i] for d, s in table) for i in range(3)]
        return [[Q(R*sum(coeffs(*s)[i]*coeffs(*s)[j] for d, s in table)-m[i]*m[j],
                   4*R*R) for j in range(3)] for i in range(3)]
    # K=(-4 I + 5 X)/3, V=2 I-X. Clear det and d S by 3.
    # On the full set, 3 V adj(K) V^t = -9 X.
    exact = [(3, (0, 0, 0)), (-4, (12, -6, 3)), (-4, (3, -6, 12)), (-3, (0, -9, 0))]
    cov = get(exact)
    assert all(cov[i][j] == (i == j)*cov[0][0] for i, j in product(range(3), repeat=2))
    assert cov[0][0] > 0 and get(base) != cov
    # Twelve real root lines.  No normalization by sqrt(2) is needed.
    rays = [tuple(int(i == a)+s*int(i == b) for i in range(4))
            for a, b in combinations(range(4), 2) for s in (-1, 1)]
    # Embed each of the three symmetric two by two axes tensor uu^t.
    # Work in coordinates multiplied by 8 for the spatial words.
    def count(rs):
        cols = []
        for x in ['I', 'X', 'Z']:
            for u in rs:
                cols.append({r:sum(entry(r, i, j)*u[i & 3]*u[j & 3]*
                                   entry(w(x), i >> 2, j >> 2) for i, j in product(range(8), repeat=2))
                             for r in words})
        return {(r, s): sum(c[r]*c[s] for c in cols) for r, s in product(words, repeat=2)}
    table = count(rays)
    assert all(table[r, s] == (r == s)*(192 if r in A else 64 if r in T else 0)
               for r, s in table)
    assert count(rays[:-1]) != table
    return dict(K_times_three=[[-4, 5], [5, -4]], V=[[2, -1], [-1, 2]], independent_bit_covariance=str(cov[0][0]),
                directions=rays, unscaled_collected_variances=[192, 0, 0, 64])


def mulp(a, b):
    out = Counter()
    for r, x in a.items():
        for s, y in b.items():
            if x*y:
                out[mul(r, s)] += x*y*sign(r, s)
    return {k:v for k, v in out.items() if v}


def addp(*t):
    out = Counter()
    for k, a in t:
        for r, x in a.items():
            out[r] += k*x
    return {k:v for k, v in out.items() if v}


def outer(cov, x, y, k):
    for i, u in x.items():
        for j, v in y.items():
            cov[i, j] += k*u*v


def coeff(H, S, det_power=2):
    # S -> S - t F + t^2 G, weighted by 1 + t l + t^2 q.
    h = {H:1}
    sh = mulp(S, h)
    f = mulp(sh, S)
    g = mulp(sh, f)
    l = det_power*8*sh.get(I, 0)
    q = (l*l - det_power*8*mulp(sh, sh).get(I, 0))//2
    m = addp((l, S), (-1, f))
    p = addp((1, g), (-l, f))
    a = Counter()
    outer(a, p, S, 1)
    outer(a, S, p, 1)
    outer(a, f, f, 1)
    outer(a, S, S, q)
    return q, m, a


def table(H, det_power=2):
    unit = {r: coeff(H, {r:1}, det_power) for r in words}
    pairs = {}
    for r, s in combinations(words, 2):
        # Wick evaluation of a quartic with variance a, b.  The coefficient
        # of ab is its (2,2) coefficient. Store twice that integer.
        u = Counter()
        for v in [-1, 1]:
            u.update(coeff(H, {r:1, s:v}, det_power)[2])
        u.subtract(unit[r][2])
        u.subtract(unit[r][2])
        u.subtract(unit[s][2])
        u.subtract(unit[s][2])
        assert all(v % 2 == 0 for v in u.values())
        pairs[r, s] = {k:v//2 for k, v in u.items() if v}
    return unit, pairs


def var(y, z):
    return {r:a for group, a in zip(parts, (3, y, z, 1)) for r in group}


def wick(tables, y, z, normalize=True):
    weights = var(y, z)
    result = Counter()
    for unit, pairs in tables:
        tr = sum(weights[r]*q for r, (q, _, _) in unit.items())
        mu = addp(*[(weights[r], m) for r, (_, m, _) in unit.items()])
        c = Counter()
        for r, a in weights.items():
            for k, v in unit[r][2].items():
                c[k] += 3*a*a*v
            if normalize:
                c[r, r] -= a*tr
        for (r, s), q in pairs.items():
            for k, v in q.items():
                c[k] += weights[r]*weights[s]*v
        outer(c, mu, mu, -1)
        result.update(c)
    assert not any(v for (r, s), v in result.items() if r != s)
    return [Q(result[r, r], 8*len(tables)) for group in parts for r in group]


def formula(y, z):
    f = 4 + Q(11, 4)*z - Q(29, 4)*y
    return (3*f, Q(15, 2)+Q(1, 4)*z*z+Q(5, 4)*y*z-Q(43, 6)*y*y,
            Q(15, 2)-Q(3, 4)*z*z-Q(29, 4)*y*z, f)


def field():
    ts = [table(H) for H in B]
    points = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0), (2, 2), (3, 1)]
    rows = []
    for y, z in points:
        df = formula(y, z)
        actual = wick(ts, y, z)
        expected = [q for q, group in zip(df, parts) for r in group]
        assert actual == expected, (y, z, actual, expected)
        a, b, d, f = df
        dy, dz = b-y*f, d-z*f
        assert dy == Q(15, 2)+Q(z*z, 4)-(4+Q(3, 2)*z)*y+Q(y*y, 12)
        assert dz == (1-z)*Q(15+7*z, 2)
        rows.append([y, z, *map(str, df), str(dy), str(dz)])
    assert wick(ts, 1, 0, False) != wick(ts, 1, 0)
    assert wick(ts, 1, 1) != wick([table(H, 1) for H in B], 1, 1)
    assert wick(ts, 2, 0) != wick(ts[:2], 2, 0)
    return rows


def ray(y, z):
    return (12+y+z, z-12-15*y, 84+27*y+3*z, 12-5*y+3*z)


def exterior():
    # Build every entry of the negative second minor in the second chart.
    eps = w('JIII')
    gg = list(map(w, ['XIII', 'JIII', 'ZXII', 'ZZII', 'ZJJI', 'ZJXJ', 'ZJZJ']))
    colors = list(map(w, ['IIIJ', 'IIJX', 'IIJZ']))
    axes = []
    pairs = list(combinations(range(16), 2))
    for n in range(4):
        for s in combinations(gg, n):
            for c in ([I] if n in (0, 3) else colors):
                h = mul(c, eps)
                for r in s:
                    h = mul(h, r)
                assert sign(h, h) == -1
                axes.append((n, h))
    assert len(set(h for n, h in axes)) == 120
    def calculate(y, z):
        op = Counter()
        for r, a in var(y, z).items():
            h = w('Z'+names[r])
            for i, j in pairs:
                k, l = i ^ h[1], j ^ h[1]
                op[(i, j), (min(k, l), max(k, l))] -= a*entry(h, i, k)*entry(h, j, l)*(1 if k < l else -1)
        t = [0]*4
        target = Counter()
        for n, h in axes:
            v = {(i, j):entry(h, i, j) for i, j in pairs if entry(h, i, j)}
            t[n] += sum(a*b*op[i, j] for i, a in v.items() for j, b in v.items())
            outer(target, v, v, (6, -1, 1, 0)[n])
        assert tuple(t) == tuple(24*x for x in ray(y, z))
        return all(op[i, j] == target[i, j] for i, j in product(pairs, repeat=2))
    assert calculate(3, 1)
    assert not calculate(3, 0) and not calculate(2, 1) and not calculate(0, 0)
    # Mixed minor with opposite first bits recovers every covariance entry.
    # The 36 signed words are an orthogonal basis of symmetric matrices.
    assert len(words) == 36 and [len(x) for x in parts] == [3, 3, 3, 27]
    assert all(sum(entry(r, i, j)*entry(s, i, j) for i, j in product(range(8), repeat=2)) == 8*(r == s)
               for r, s in product(words, repeat=2))
    return dict(axes=len(axes), operator_entries=120**2, covariance_dimension=36,
                full_target_weights=[3, 3, 1, 1], target_trace=[3*u for u in ray(3, 1)])


def limit():
    # Pairs denote x + y sqrt(249). Use exact multiplication and finite bounds.
    def mulq(a, b):
        return (a[0]*b[0]+249*a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    def lin(a, b, c):
        return (a*b[0]+c, a*b[1])
    def plus(a, b):
        return (a[0]+b[0], a[1]+b[1])
    y = (33, -2)
    y2 = mulq(y, y)
    assert plus(y2, lin(-66, y, 93)) == (0, 0)
    num = lin(4, mulq(lin(3, y, 11), lin(3, y, 11)), 0)
    den = lin(5, plus(lin(9, y2, 113), lin(42, y, 0)), 0)
    assert lin(75700, num, 0) == mulq((68437, 351), den)
    a, b = Q(15779733838, 10**9), Q(15779733839, 10**9)
    assert a*a < 249 < b*b
    low, high = [(68437+351*t)/75700 for t in [a, b]]
    assert Q(83167, 87104) < Q(9772217513, 10**10) < low < high < Q(9772217514, 10**10) < 1
    assert 1 < 33-2*b < 33-2*a < 2
    assert plus(y2, lin(-66, y, 94)) != (0, 0)
    return dict(y='33 - 2 sqrt(249)', z=1,
                score='(68437 + 351 sqrt(249))/75700',
                rational_bracket=list(map(str, [low, high])),
                strict_finite_existence_threshold='9772217513/10000000000')


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    out = dict(parts=[[names[r] for r in group] for group in parts],
               exterior=exterior(), seed=seed(), field_columns='y z A B D T dy dz',
               field_values=field(), limit=limit(),
               controls=['unequal seed covariance', 'missing root line', 'missing rank normalization',
                         'unsquared determinant', 'missing third shear', 'wrong target variances',
                         'shifted stationary polynomial'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/09_limit.json').write_text(json.dumps(out, indent=2)+'\n')
    print('09 two-bit seed, Wick field and algebraic limit passed', out['limit'])


if __name__ == '__main__':
    main()
