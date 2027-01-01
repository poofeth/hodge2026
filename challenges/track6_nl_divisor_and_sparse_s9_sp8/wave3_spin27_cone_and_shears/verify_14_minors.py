#!/usr/bin/env python3
"""A lower bound on the number of distinct real symmetric slopes at equality.
Only standard-library integers and fractions are used. The odd moment
matrix is decomposed by the signs of the spatial Pauli words.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, reduce
from itertools import combinations, combinations_with_replacement
from operator import xor
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
N = range(8)


def sig(a, b):
    return (-1)**((a & b).bit_count())


# P(a,b) has entries P[i,i xor b]=sig(a,i).
axes = {(a, b): 1 for a in N for b in N if sig(a, b) == 1}
for word in ('III', 'XII', 'ZII', 'JJI', 'JXJ', 'JZJ'):
    ab = tuple(sum((k in mask) << j for j, k in enumerate(reversed(word)))
               for mask in ('JZ', 'JX'))
    assert axes[ab] == 1
    axes[ab] = 3


@cache
def cov(i, j, k, l):
    if i ^ j != k ^ l:
        return 0
    return sum(w*sig(a, i ^ k) for (a, b), w in axes.items() if b == i ^ j)


@cache
def ch(a):
    return reduce(xor, a, 0)


@cache
def remove(i, j):
    return i[:j]+i[j+1:]


@cache
def gram(a=(), b=(), c=(), d=()):
    """Gaussian expectation det S[a,b] det S[c,d] by Wick recursion."""
    if not a:
        return gram(c, d) if c else 1
    if ch(a) ^ ch(b) ^ ch(c) ^ ch(d) or (len(a)+len(c)) % 2:
        return 0
    total = 0
    i, r = a[0], a[1:]
    for t, j in enumerate(b):
        e = remove(b, t)
        # First entry paired within the first determinant or into the second.
        for u, k in enumerate(r):
            for v, l in enumerate(e):
                h = cov(i, j, k, l)
                if h:
                    total += (-1)**(t+u+v)*h*gram(remove(r, u), remove(e, v), c, d)
        for u, k in enumerate(c):
            for v, l in enumerate(d):
                h = cov(i, j, k, l)
                if h:
                    total += (-1)**(t+u+v)*h*gram(r, e, remove(c, u), remove(d, v))
    return total


@cache
def shift(t, i, j):
    w = 1
    ij = []
    for k in [i, j]:
        v = [h ^ t for h in k]
        w *= (-1)**sum(x > y for x, y in combinations(v, 2))
        ij.append(tuple(sorted(v)))
    return tuple(sorted(ij)), w


def candidates(k):
    return list(combinations_with_replacement(combinations(N, k), 2))


def lower_dimensions():
    dims = []
    for k in range(4):
        pairs = [(i, j) for i, j in candidates(k) if all(x <= y for x, y in zip(i, j))]
        diag = [tuple(sorted(zip(i, j))) for i, j in pairs]
        assert len(set(diag)) == len(pairs)
        dims.append(len(pairs))
    assert dims == [1, 36, 336, 1176]
    # The count of unordered pairs overstates the dimension for k=3.
    assert len(candidates(3)) == 1596 > dims[3]
    return dims


def cross(a, b, i, j):
    # Contract s_(a,b) with one entry, leaving a second minor.
    return axes[a, b]*sum((-1)**(u+v)*sig(a, k)*gram(remove(i, u), remove(j, v))
                          for u, k in enumerate(i) for v, l in enumerate(j) if k ^ l == b)


def divide(a, b):
    t, r = divmod(a, b)
    assert not r
    return t


def schur(h):
    """Exact symmetric elimination. The last row/column is the linear form."""
    pivots, m = 0, 1
    assert h == list(map(list, zip(*h)))
    while len(h) > 1:
        p = h[0][0]
        assert p >= 0
        if not p:
            assert not any(h[0])
            h = [r[1:] for r in h[1:]]
            continue
        h = [[divide(p*a-row[0]*b, m) for a, b in zip(row[1:], h[0][1:])]
             for row in h[1:]]
        m = p
        pivots += 1
    assert h[0][0] >= 0
    return Q(h[0][0], m), pivots


def odd():
    orbs = defaultdict(list)
    for i, j in candidates(3):
        if min(shift(t, i, j)[0] for t in N) == (i, j):
            orbs[ch(i) ^ ch(j)].append((i, j))
    result = []
    for (a, b), var in axes.items():
        base = orbs[b]
        # Eight times the Gram of the projected minors and the last axis.
        g = [[sum(sig(a, t)*w*gram(*u, *y)
                  for t in N for y, w in (shift(t, *v),)) for v in base] for u in base]
        x = [cross(a, b, *u) for u in base]
        h = [r+[8*c] for r, c in zip(g, x)]+[[8*c for c in x]+[8*var]]
        residual, rank = schur(h)
        ratio = 1-residual/(8*var)
        assert (len(base), rank) == (28, 21)
        assert ratio == (Q(3, 5) if var == 3 else Q(2, 5))
        if a == b == 0:
            # Doubling just the mixed term turns this into an indefinite matrix.
            bad = [r[:-1]+[2*r[-1]] for r in h[:-1]]+[[2*c for c in h[-1][:-1]]+[8*var]]
            try:
                schur(bad)
            except AssertionError:
                pass
            else:
                raise AssertionError('Indefinite planted matrix not detected')
        result.append([a, b, var, len(base), rank, str(ratio)])
    assert Counter(r[-1] for r in result) == {'3/5': 6, '2/5': 30}
    return result


def even():
    # D(S)=tr(J Lambda^2 S)/48. Fold transpose pairs together.
    mp = {}
    for a, b in candidates(2):
        h = 0
        for (l, m), v in axes.items():
            if v != 3:
                continue
            u = tuple(x ^ m for x in a)
            if tuple(sorted(u)) == b:
                h += (1 if l or m else -1)*(1 if u[0] < u[1] else -1)*sig(l, ch(a))
        if h:
            mp[a, b] = h*(1 if a == b else 2)
    assert len(mp) == 52

    def d(i, j):
        return Q(sum(gram(i, j, *k)*c for k, c in mp.items()), 48)

    means = []
    for k in (0, 2, 4):
        terms = 0
        for i, j in candidates(k):
            if ch(i) != ch(j):
                # Every term of D has the trivial diagonal character.
                assert all(ch(p) == ch(q) for p, q in mp)
                continue
            x = gram(i, j)
            y = d(i, j)
            assert y == (12+9*k//2)*x
            terms += int(x != 0)
        means.append([k, len(candidates(k)), terms, 12+9*k//2])
    assert [t[2] for t in means] == [1, 52, 251]
    assert d((), ()) == 12
    assert sum(d(*k)*c for k, c in mp.items())/48 == 252
    v = (0, 1, 4, 5)
    assert gram(v, v) and d(v, v) != 21*gram(v, v)
    return means


def bounds(dims):
    const, linear, quadratic, cubic = dims
    m = Q(4, 7)
    n = Q(12, 30)*m
    assert n == Q(8, 35) > Q(3, 5)*m*m
    # For alpha_2 above 4/7 the constant is independent.
    regular = const+linear+quadratic+cubic
    special_even = regular-1
    special_odd = regular-6
    assert min(regular, special_even, special_odd) == 1543
    assert Q(59, 100) < Q(3, 5)
    assert 3*(1-Q(3, 5)/Q(59, 100)) < 0
    assert 12*m != 30*Q(3, 5)*m*m
    return dict(alpha3_over_alpha2_squared_floor='3/5', alpha2_floor=str(m),
                alpha3_at_alpha2_floor=str(n), generic=regular,
                at_even_endpoint=special_even, at_odd_endpoint=special_odd,
                distinct_slopes_minimum=min(regular, special_even, special_odd))


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    dims = lower_dimensions()
    result = dict(independent_minor_counts=dims, even_degree_count_nonzero_D_factor=even(),
                  odd_a_b_variance_reps_rank_explained_fraction=odd(), bounds=bounds(dims),
                  controls=['counting all unordered minors', 'doubled mixed block',
                            'wrong degree-four D contraction', 'alpha3 ratio 59/100',
                            'simultaneous loss of seven dimensions'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/14_minors.json').write_text(json.dumps(result, indent=2)+'\n')
    print('14 minor moment ranks passed', result['bounds'])


if __name__ == '__main__':
    main()
