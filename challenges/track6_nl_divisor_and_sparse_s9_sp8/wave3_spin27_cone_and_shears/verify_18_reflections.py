#!/usr/bin/env python3
"""Reflection layers from the full exterior moment problem.

Compute the scalar moments, layer dimensions, and design bounds without
input files. Use minor translations and transposes to save work.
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


def color_sizes():
    # Character of Lambda^k spatial coordinates, with 4 copies of (+1,-1).
    def counts(k):
        return {2 * p - k: comb(4, p) * comb(4, k - p) for p in range(max(0, k - 4), min(4, k) + 1)}

    sizes = {}
    for k in range(9):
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
        assert sum(dim) == distinct == comb(8, k) ** 2 - comb(8, k + 1) * (comb(8, k - 1) if k else 0)
        sizes[k] = dim
    assert {k:sizes[k] for k in range(2, 6)} == {
        2: [56, 180, 100, 0, 0],
        3: [126, 630, 350, 70, 0],
        4: [210, 840, 600, 105, 9],
        5: [126, 630, 350, 70, 0],
    }
    return sizes


def sums():
    vals, forced = [], []
    for k in range(9):
        u = 0
        total = 0
        ids = [i for i in range(256) if i.bit_count() == k]
        for i, j in combinations_with_replacement(ids, 2):
            labels = set(t for t, v in orbit(i, j))
            if (i, j) != min(labels):
                continue
            x = len(labels) * (1 if i == j else 2)
            u += x * minor(i, j, i, j)
            total += x
        assert total == comb(8, k)**2
        a = Q(48**k*comb(8, k), u)
        assert a == prod(Q(12, 12-j) for j in range(k))
        vals.append(u)
        forced.append(a)
    assert vals == [1,384,59136,4730880,212889600,5449973760,
                    76299632640,523197480960,1307993702400]
    assert forced[4] != forced[3] and forced[2] != 1
    assert any(u*prod(Q(12, 13-j) for j in range(k)) != 48**k*comb(8, k)
               for k, u in enumerate(vals))
    return vals, forced


def support():
    sizes = color_sizes()
    assert all(sizes[k] == sizes[8-k] for k in range(9))
    ranks = [sum(z[:2]) + 2*z[2]//5 for z in sizes.values()]
    assert ranks == [1,36,276,896,1290,896,276,36,1] and sum(ranks) == 3708
    assert sum(sum(z) for z in sizes.values()) == 4862
    # Losing one spin-2 direction changes the rank in each layer 2 through 6.
    assert sum(sum(z[:2]) + z[2]//5 for z in sizes.values()) < sum(ranks)
    return sizes, ranks


def word(w):
    ans = [[1]]
    for s in w:
        a = dict(I=[[1,0],[0,1]], X=[[0,1],[1,0]],
                 J=[[0,1],[-1,0]], Z=[[1,0],[0,-1]])[s]
        ans = [[x*y for x in p for y in q] for p in ans for q in a]
    return ans


def mm(a,b):
    return [[sum(x*y for x,y in zip(p,q)) for q in zip(*b)] for p in a]


def act4(M, f):
    # Differential action on one degree-four monomial.
    v = Counter()
    for h,i in enumerate(f):
        for j,t in enumerate(M[i]):
            if t:
                v[tuple(sorted(f[:h]+(j,)+f[h+1:]))] += t
    return v


def invariants(gs):
    # Exact sparse elimination modulo 1009 gives an upper bound.
    polys = list(combinations_with_replacement(N,4))
    ix = {f:i for i,f in enumerate(polys)}
    p = 1009
    rel = {}
    for f in polys:
        z = {}
        for k, g in enumerate(gs):
            for e, c in act4(g,f).items():
                if c:
                    z[k*len(polys)+ix[e]] = c % p
        while z:
            i = min(z)
            if i not in rel:
                r = pow(z[i],-1,p)
                rel[i] = {j:u*r%p for j,u in z.items()}
                break
            t = z[i]
            for j,u in rel[i].items():
                z[j] = (z.get(j,0)-t*u) % p
                if not z[j]:
                    del z[j]
    return len(polys) - len(rel)


def design():
    C = list(map(word,hw[1:]))
    gens = [mm(a,b) for a,b in combinations(C,2)]
    assert all(g[i][j]+g[j][i] == 0 for g in gens for i,j in product(N,repeat=2))
    assert invariants(gens) == 1
    assert invariants([mm(a,b) for a,b in combinations(C[:3],2)]) > 1
    # Matrix of moments on the 36 independent coordinate quadratics.
    pq = list(combinations_with_replacement(N,2))
    def e(i,j):
        return int(i == j)
    M = [[Q(e(i,j)*e(a,b)+e(i,a)*e(j,b)+e(i,b)*e(j,a),2)
          for i,j in pq] for a,b in pq]
    assert sum(M[pq.index((i,i))][pq.index((j,j))] for i,j in product(N,repeat=2)) == 40
    # Minimizer for the point bound at the unit vector e0.
    f = [Q(10*(i == 0)-1,9) if i == j else 0 for i,j in pq]
    Mf = [sum(x*y for x,y in zip(r,f)) for r in M]
    assert f[0] == 1 and Mf == [Q(10,9)]+[0]*35
    assert Mf[0] < Q(5,2) and 16/Mf[0] == Q(72,5)
    assert Q(16,14) > Mf[0] and Q(16,15) < Mf[0]
    return dict(generators=len(gens), quartic_monomials=330, invariant_dimension=1,
                fourth_moment='3/2', maximal_line_mass=str(Mf[0]),
                primitive_E8_h_times_bottom_multiplicity_at_least='72/5')


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    vals, forced = sums()
    sizes, ranks = support()
    data = dict(gaussian_squared_minor_sums=vals, forced_alpha=list(map(str,forced)),
                dimensions=sizes, ranks_by_layer=ranks, total_distinct_floor=sum(ranks),
                design=design(), controls=['Gamma shape shifted by one',
                'one isotropic direction omitted', 'only three active axes',
                'E8 product 14 with norm four line'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/18_reflections.json').write_text(json.dumps(data,indent=2)+'\n')
    print('18 reflection moments passed',sum(ranks),data['design'])


if __name__ == '__main__':
    main()
