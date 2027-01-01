#!/usr/bin/env python3
"""Test the product of auxiliary curves and the mixed differences on actual lists."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
# Gaussian integers are exact in this check. Bound every dot product and
# permutation product by the sum of the absolute real and imaginary parts.
LIMIT = 2**50


def height(z):
    return abs(z.real)+abs(z.imag)


def safe_mul(a, b):
    assert height(a)*height(b) < LIMIT
    return a*b


def dot(a, b):
    assert sum(height(x)*height(y) for x, y in zip(a, b, strict=True)) < LIMIT
    return sum(x*y for x, y in zip(a, b))


def matrix(n, m, f):
    return [[f(i, j) for j in range(m)] for i in range(n)]


def eye(n, c=1):
    return matrix(n, n, lambda i, j: c*(i == j))


def mm(a, b):
    cols = list(zip(*b))
    return [[dot(r, c) for c in cols] for r in a]


def adj(a):
    return [[z.conjugate() for z in r] for r in zip(*a)]


def sub(a, I, J):
    return [[a[i][j] for j in J] for i in I]


def det(a):
    total = 0
    for p in permutations(range(len(a))):
        term = (-1)**sum(i > j for i, j in combinations(p, 2))
        for i, j in enumerate(p):
            term = safe_mul(term, a[i][j])
        assert height(total)+height(term) < LIMIT
        total += term
    return total


def real(z):
    assert z.imag == 0 and z.real == int(z.real)
    return int(z.real)


def adjugate(a):
    n = len(a)
    omit = [[j for j in range(n) if i != j] for i in range(n)]
    return matrix(n, n, lambda i, j: (-1)**(i+j)*det(sub(a, omit[j], omit[i])))


def frame(i):
    x = [0]*3
    y = [0]*3
    z = [0]*3
    x[i] = y[i] = 1
    x[(i+1)%3] = [1, 1j, 1][i]
    y[(i+1)%3] = -x[(i+1)%3]
    z[(i+2)%3] = 1+1j
    y, z = [[2*t for t in v] for v in (y, z)]
    a = [x, x, x, x, y, z]
    assert mm(adj(a), a) == eye(3, 8)
    return a


K = [[11, 1+1j, 2], [1-1j, 9, -1j], [2, 1j, 13]]
STEP = [2, 3, 5]
assert K == adj(K)
assert all(K[i][i]-sum(height(z) for j, z in enumerate(K[i]) if j != i) > 3 for i in range(3))


def increment(mask):
    return matrix(3, 3, lambda i, j: K[i][j]+(i == j)*STEP[i]*((mask >> i) & 1))


def twist(mask, fault=False):
    # B=I+R D R^* plus the three independent differences in the kernels.
    # D is 1 on the unequal subspace and 2K-3I on the equal subspace.
    D = matrix(6, 6, lambda i, j: K[i//2][j//2]-(i//2 == j//2)*(2-(i == j)))
    R = matrix(18, 6, lambda i, j: int(i == 6*(j//2)+j%2)-int(i == 6*(j//2)+j%2+2))
    B = mm(mm(R, D), adj(R))
    for i in range(18):
        B[i][i] += 1
    for s in range(3):
        if (mask >> s)&1:
            for i, j in product(range(2), repeat=2):
                B[6*s+i][6*s+j] += STEP[s]*(-1)**(i+j)
    if fault:
        B[0][6] += 1
        B[6][0] += 1
    return B


def term(K0, X):
    d = real(det(K0))
    assert d > 0
    A = adjugate(K0)
    assert mm(A, K0) == eye(3, d)
    C = mm(mm(X, A), adj(X))
    assert C == adj(C)
    # Store M=C/d as the reduced rational entries, including off-diagonals.
    atom = tuple(Q(int(x), d) for r in C for z in r for x in (z.real, z.imag))
    return atom, d, C


def accumulate(C, d, mine):
    for r in (1, 2, 3):
        idx = list(combinations(range(3), r))
        for I, J in product(idx, repeat=2):
            value = det(sub(C, I, J))
            den = d**(r-1)
            assert not (value.real % den or value.imag % den)
            mine[I, J] += value.real//den + 1j*(value.imag//den)


def scalar(mine):
    values = []
    for r in (1, 2, 3):
        idx = list(combinations(range(3), r))
        a = mine[idx[0], idx[0]]
        for I, J in product(idx, repeat=2):
            if mine[I, J] != a*(I == J):
                return None
        values.append(real(a))
    return values


def trial(mask, fault=False):
    B = twist(mask, fault)
    xr = sum((frame(i) for i in range(3)), [])
    X = [list(c) for c in zip(*xr)]
    assert B == adj(B)
    Xbig = matrix(9, 18, lambda i, j: (i//3 == j//6)*X[i%3][j])
    assert (mm(Xbig, B) == Xbig) != fault
    km = increment(mask)
    x = sub(X, range(3), [0, 6, 12])
    key, d, C = term(km, x)
    law, mine = Counter(), Counter()
    for sel in product(range(6), repeat=3):
        I = [6*i+s for i, s in enumerate(sel)]
        b = sub(B, I, I)
        a, mult, c = term(b, sub(X, range(3), I))
        if max(sel) < 2 and not fault:
            assert b == km and a == key and mult == d
        law[a] += mult
        accumulate(c, mult, mine)
    tensor = scalar(mine)
    return law, Counter({key: 8*d}), tensor, sum(law.values())


def clean(law):
    return {a: v for a, v in law.items() if v}


def main():
    data, combined, isolated = [], Counter(), Counter()
    pos, neg, pos8, neg8 = (Counter() for _ in range(4))
    for m in range(8):
        law, target, tensor, mass = trial(m)
        assert tensor and all(x > 0 for x in tensor)
        s = (-1)**(3-m.bit_count())
        (pos if s > 0 else neg).update(law)
        (pos8 if s > 0 else neg8).update(target)
        for z, t in ((combined, law), (isolated, target)):
            for k, v in t.items():
                z[k] += v*s
        data.append(dict(mask=m, mass=mass, scalar=tensor, distinct=len(law)))
    assert clean(combined) == clean(isolated) and len(clean(isolated)) == 8
    assert sum(combined.values()) == 8*2*3*5
    assert all(sum((-1)**(3-z['mask'].bit_count())*z['scalar'][j] for z in data) == 0
               for j in range(3))
    zero = tuple(Q(0) for _ in range(18))
    neg[zero] += 240
    neg8[zero] += 240
    # The raw isolated lists have the same nonscalar minors. After adding
    # whole positive lists on both sides, their atoms agree individually.
    merged = pos8+neg
    assert pos8 != neg8 and pos8.total() == neg8.total()
    assert merged == neg8+pos and min(merged.values()) > 0
    assert merged != neg8+pos+Counter({zero: 1})
    # Omitting the determinant factor or adding an off-diagonal between active blocks breaks the test.
    assert len(set(abs(x) for x in isolated.values())) > 1
    bad, _, tensor, _ = trial(7, True)
    assert tensor is None
    wrong = combined.copy()
    wrong.subtract(law)
    wrong.update(bad)
    assert clean(wrong) != clean(isolated)
    result = dict(ambient=3, factors=3, columns_per_factor=6, selections_per_mask=216,
                  grids=data, isolated_atoms=len(clean(combined)), signed_mass=sum(combined.values()),
                  before_mass=pos8.total(), common_mass=merged.total(), common_support=len(merged),
                  nonpolar_fault=True, wrong_mask_atoms=len(clean(wrong)))
    folder = ROOT/'receipts'
    folder.mkdir(exist_ok=True)
    (folder/'95_lists.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result)


if __name__ == '__main__':
    main()
