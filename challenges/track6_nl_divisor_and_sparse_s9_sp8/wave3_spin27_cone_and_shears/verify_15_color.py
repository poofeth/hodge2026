#!/usr/bin/env python3
"""Color decomposition and an exact 3,521 distinct-slope bound.

The Wick recursion here uses disjoint blocks of a single determinant,
independent of the row-by-row two-determinant procedure in verifier 14.
"""
from pathlib import Path
import json

from functools import cache
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product, permutations
from math import prod, comb, gcd
from fractions import Fraction as Q
from operator import xor
from functools import reduce

ROOT = Path(__file__).resolve().parent


def sgn(x):
    return (-1) ** sum(i > j for i, j in combinations(x, 2))


def sig(i, j):
    return (-1) ** ((i & j).bit_count())


N = range(8)
hw = ("III", "XII", "ZII", "JJI", "JXJ", "JZJ")
high = {
    tuple(sum((k in m) << i for i, k in enumerate(reversed(w))) for m in ("JZ", "JX")) for w in hw
}
weights = {(a, b): 3 if (a, b) in high else 1 for a in N for b in N if sig(a, b) == 1}
# C[i][j][b] = covariance of S[i,i xor b] with S[j,j xor b].
C = [
    [[sum(w * sig(a, i ^ j) for (a, k), w in weights.items() if k == b) for b in N] for j in N]
    for i in N
]
# Both determinants sit on a block diagonal 16-space. Pair two rows.
# For rows in one block both column orders contribute, with opposite signs.
cand = {}
for i, j in combinations(range(16), 2):
    row = []
    for b in N:
        u, v = i ^ b, j ^ b
        if u >= v:
            continue
        w = C[i % 8][j % 8][b]
        if i // 8 == j // 8:
            w -= C[i % 8][j % 8][u ^ j]
        if w:
            row.append(((1 << u) + (1 << v), ((1 << v) - (2 << u)), w))
    cand[1 << i, 1 << j] = row


@cache
def moment(m, n):
    """Expected determinant on row and column masks m,n."""
    if not m:
        return 1
    i = m & -m
    rem = m ^ i
    z = rem
    t = 0
    while z:
        j = z & -z
        z -= j
        r = rem ^ j
        s = sig(rem, j - 1)
        for v, a, c in cand[i, j]:
            if n & v == v:
                t += s * sig(n, a) * c * moment(r, n ^ v)
    return t


def minor(i, j, k, l):
    return moment(i + (k << 8), j + (l << 8))


def shift(t, i):
    u = [j ^ t for j in N if i >> j & 1]
    return sum(1 << x for x in u), sgn(u)


shifts = [[shift(t, i) for i in range(256)] for t in N]


def move(t, i, j):
    a, x = shifts[t][i]
    b, y = shifts[t][j]
    return (min(a, b), max(a, b)), x * y


def orbit(i, j):
    return tuple(move(t, i, j) for t in N)


def ch(i):
    return reduce(xor, (v for v in N if i >> v & 1), 0)


def groups():
    g = defaultdict(list)
    for k in [2, 3, 4, 5]:
        for i, j in combinations_with_replacement([r for r in range(256) if r.bit_count() == k], 2):
            u = orbit(i, j)
            if min(z for z, w in u) == (i, j):
                g[k, ch(i) ^ ch(j)].append((i, j, u))
    return g


def compressed(g, k, l, b):
    return [
        [[w * minor(i, j, x, y) for (x, y), w in e] for _, _, e in g[l, b]] for i, j, u in g[k, b]
    ]


def sector(H, a):
    coef = [sig(t, a) for t in N]
    return [[sum(x * y for x, y in zip(coef, q)) for q in row] for row in H]


def rank(A):
    """Congruence elimination with exact gcd scaling. Verify PSD at every pivot."""
    assert A == list(map(list, zip(*A)))
    p = 0
    while A:
        m = A[0][0]
        if m == 0:
            assert not any(A[0])
            A = [x[1:] for x in A[1:]]
            continue
        assert m > 0
        x = A[0][1:]
        A = [[m * u - r[0] * v for u, v in zip(r[1:], x)] for r in A[1:]]
        d = gcd(*(gcd(*r) for r in A))
        if d > 1:
            A = [[x // d for x in r] for r in A]
        p += 1
    return p


def assemble(P, Q0, U, top):
    m, n = top.numerator, top.denominator
    return [[x * n for x in r + t] for r, t in zip(P, U)] + [
        [x * n for x in t] + [m * v for v in r] for r, t in zip(Q0, zip(*U))
    ]


def check(g, i, j, top):
    rejected = False
    acc = Counter()
    rows = []
    for b in N:
        mats = [compressed(g, k, l, b) for k, l in [(i, i), (j, j), (i, j)]]
        for a in N:
            P, Q0, U = [sector(h, a) for h in mats]
            rp, rq = rank(P), rank(Q0)
            h = assemble(P, Q0, U, top)
            r = rank(h)
            rows.append((a, b, rp, rq, rp + rq - r))
            acc.update({i: rp, j: rq, "drop": rp + rq - r})
            if a == b == 0:
                try:
                    rank(assemble(P, Q0, U, top - Q(1, 1000000)))
                except AssertionError:
                    rejected = True
                else:
                    raise AssertionError("Reduced Schur bound did not fail")
    assert (acc[i], acc[j], acc["drop"]) == ({2: (336, 1764, 1), 3: (1176, 1176, 6)}[i])
    assert rejected
    return rows


def d5():
    # Twice the half-spin weights. The two colors have torus weights +/-1.
    def enc(s):
        return sum(z * 59**i for i, z in enumerate(s))

    signs = [s for s in product((-1, 1), repeat=5) if prod(s) == 1]
    rho = (8, 6, 4, 2, 0)
    W = [
        (enc(rho) - enc([x * y for x, y in zip(s, p)]), sgn(p))
        for p in permutations(rho)
        for s in signs
    ]
    pts = [Counter() for _ in range(17)]
    pts[0][0] = 1
    for v in map(enc, signs):
        for k in reversed(range(16)):
            for w, n in pts[k].items():
                pts[k + 1][w + v] += n
    # The contribution to weight 16-2e is the alternating D5 sum.
    u = []
    for e in range(9):
        a, b = pts[e], pts[16 - e]
        u.append(sum(n * s * b.get(z - w, 0) for z, s in W for w, n in a.items()))
    assert u == [1, 1, 1, 1, 2, 2, 2, 2, 3]
    copies = {
        8 - j: n - (u[j - 1] if j else 0) for j, n in enumerate(u) if n != (u[j - 1] if j else 0)
    }
    assert copies == {8: 1, 4: 1, 0: 1}
    assert sum(m * (2 * l + 1) for l, m in copies.items()) == 27
    assert u[-1] != copies[0]  # zero weight is not the invariant dimension
    return u, copies


def color_sizes():
    # Character of Lambda^k spatial coordinates, with 4 copies of (+1,-1).
    def counts(k):
        return {2 * p - k: comb(4, p) * comb(4, k - p) for p in range(max(0, k - 4), min(4, k) + 1)}

    sizes = {}
    for k in range(2, 6):
        s = Counter()
        for i, j, r in [(k, k, 1), (k + 1, k - 1, -1)]:
            for x, h in counts(i).items():
                for y, f in counts(j).items():
                    s[x + y] += r * h * f
        dim = [(2 * l + 1) * (s[2 * l] - s[2 * l + 2]) for l in range(5)]
        assert all(z >= 0 for z in dim)
        distinct = sum(
            all(x <= y for x, y in zip(I, J)) for I, J in product(combinations(N, k), repeat=2)
        )
        assert sum(dim) == distinct == comb(8, k) ** 2 - comb(8, k + 1) * comb(8, k - 1)
        sizes[k] = dim
    assert sizes == {
        2: [56, 180, 100, 0, 0],
        3: [126, 630, 350, 70, 0],
        4: [210, 840, 600, 105, 9],
        5: [126, 630, 350, 70, 0],
    }
    return sizes


def floor(sizes):
    # In spin 2 there are two mutually isotropic directions for the actual
    # harmonic quartic. Spin 3 has a >=4 dimensional kernel against spin 1.
    ev = sum(sizes[2]) + sum(sizes[4][:2]) + 2 * sizes[4][2] // 5 - 1
    od = sum(sizes[3][:3]) + 4 * sizes[3][3] // 7 + sum(sizes[5][:2]) - 6
    assert (ev, od, ev + od) == (1625, 1896, 3521)

    # Test the fourth contraction obstruction in the proof on rational data.
    def tr(a):
        return sum(a[i][i] for i in range(3))

    def mm(a, b):
        return [[sum(x * y for x, y in zip(p, q)) for q in zip(*b)] for p in a]

    def vec(a, b, c, d, e):
        return [[a, c, d], [c, b, e], [d, e, -a - b]]

    # A polynomial of degree at most four in each of five variables.
    count = 0
    for t in product(range(5), repeat=5):
        h = vec(*t)
        a = mm(h, h)
        assert 2 * tr(mm(a, a)) == tr(a) ** 2
        count += 1
    assert count == 3125
    wrong = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert 2 * tr(mm(wrong, wrong)) != tr(wrong) ** 2
    return dict(
        even_rank=ev, odd_rank=od, distinct_slopes_minimum=ev + od, spin2_trace_identity_grid=count
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    m, c = d5()
    sizes = color_sizes()
    g = groups()
    blocks = []
    for i, j, top in [(2, 4, Q(150, 217)), (3, 5, Q(49, 72))]:
        data = check(g, i, j, top)
        assert len(data) == 64
        blocks.append(
            dict(
                degrees=[i, j],
                squared_maximum=str(top),
                rank_loss=sum(r[-1] for r in data),
                sectors_a_b_two_ranks_loss=data,
            )
        )
    out = dict(
        d5_color_weight_counts=m,
        d5_color_spin_copies=c,
        minor_dimensions_by_spin=sizes,
        pairs=blocks,
        bound=floor(sizes),
        controls=[
            "zero weight used as invariant count",
            "Schur threshold reduced by 1/1000000 in each pair",
            "nontraceless three by three matrix",
        ],
    )
    (ROOT / "receipts").mkdir(exist_ok=True)
    (ROOT / "receipts/15_color.json").write_text(json.dumps(out, indent=2) + "\n")
    print("15 color ranks passed", out["bound"])


if __name__ == "__main__":
    main()
