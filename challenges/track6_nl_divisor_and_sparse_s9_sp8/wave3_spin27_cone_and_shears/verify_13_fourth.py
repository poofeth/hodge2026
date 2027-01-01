#!/usr/bin/env python3
"""Fourth-character restrictions from a small plane and symmetric minors."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent


def word(s):
    z = [[1]]
    for x in s:
        h = {'I':[[1, 0], [0, 1]], 'X':[[0, 1], [1, 0]],
             'J':[[0, 1], [-1, 0]], 'Z':[[1, 0], [0, -1]]}[x]
        z = [[a*b for a in r for b in p] for r in z for p in h]
    return z


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(u, v)) for v in cols] for u in a]


def dot(x, y):
    return sum(a*b for r, s in zip(x, y) for a, b in zip(r, s))


def sign(t):
    if len(t) != len(set(t)):
        return 0
    return (-1)**sum(a > b for a, b in combinations(t, 2))


def compress():
    # First chart. The two-plane uses spatial units 0,4 and both colors.
    E = word('IIIJ')
    g = [word(s+'I') for s in ('JII', 'XJI', 'XXJ', 'XZJ', 'ZIJ', 'ZJX', 'ZJZ')]
    indices = list(combinations(range(16), 2))
    cols = list(combinations((0, 1, 8, 9), 2))
    entries = {(a, b):[0]*6 for a, b in product(range(16), repeat=2)}
    count = 0
    for d, wt in enumerate([6, -1, 1, 0]):
        for letters in combinations(g, d):
            for w in ('I' if d in (0, 3) else 'XJZ'):
                a = mm(word('III'+w), E)
                for p in letters:
                    a = mm(p, a)
                count += 1
                b = mm(mm(E, a), list(zip(*E)))
                for i, j in indices:
                    k = wt*a[i][j]
                    if k:
                        for l, (u, v) in enumerate(cols):
                            entries[i, j][l] += k*b[u][v]
                            entries[j, i][l] -= k*b[u][v]
    assert count == 120
    def form(i, j, k, l):
        # Complementary pairs in this order have relative signs +,-,+.
        x, y = entries[i, j], entries[k, l]
        return sum(x[t]*y[5-t]*v for t, v in enumerate((1, -1, 1, 1, -1, 1)))
    def evaluate(vec):
        r = h = nf = 0
        for (i, j), a in vec.items():
            for (k, l), b in vec.items():
                s = a*b*(-1)**(k+l)
                k, l = k ^ 1, l ^ 1
                v = form(i, j, k, l)
                x = form(i, k, j, l)
                y = form(i, l, j, k)
                r += s*v
                h += s*(v-x+y)
                nf += s*(v+x+y)
        return r, h, nf
    u = {(i, i+8):1 if i == 1 else -1 for i in range(1, 8, 2)}
    f = {(i, i+1):1 for i in range(0, 16, 2)}
    lo = evaluate(u)
    hi = evaluate(f)
    assert lo[:2] == (-256, -576) and hi[:2] == (4608, 4224)
    assert lo[1] != lo[2] or hi[1] != hi[2]
    assert Q(11*lo[0], 12*lo[1]) == Q(11, 27)
    assert Q(11*hi[0], 12*hi[1]) == 1
    assert lo[0]-Q(12, 11)*Q(2, 5)*lo[1] < 0
    assert hi[0]-Q(12, 11)*Q(12, 11)*hi[1] < 0
    assert lo[0]-lo[1] > 0 and hi[0]-hi[1] > 0
    return dict(plane=[0, 1, 8, 9], u=[[i, j, a] for (i, j), a in u.items()],
                lower_R_W=list(lo[:2]), upper_R_W=list(hi[:2]), lower='11/27', upper='1')


def symmetric():
    names = [''.join(t) for t in product('IXJZ', repeat=3) if t.count('J') % 2 == 0]
    m = {s:word(s) for s in names}
    c = ['XII', 'ZII', 'JJI', 'JXJ', 'JZJ']
    pairs = list(combinations(range(8), 2))
    # Build the sparse matrix J on Lambda^2 of spatial real coordinates.
    coeff = {}
    for i, j in pairs:
        for k, l in pairs:
            d = sum(m[s][i][k]*m[s][j][l]-m[s][i][l]*m[s][j][k] for s in c)-int((i,j)==(k,l))
            if d:
                coeff[i, j, k, l] = d
    def rhs(s):
        return sum(d*(s[i][k]*s[j][l]-s[i][l]*s[j][k]) for (i,j,k,l),d in coeff.items())
    def check(s):
        h = sum(dot(m[t], s)**2 for t in c)-dot(m['III'], s)**2
        assert 3*h == 4*rhs(s)
    for a in names:
        check(m[a])
    for a, b in combinations(names, 2):
        check([[x+y for x, y in zip(p, q)] for p, q in zip(m[a], m[b])])
    # Wick moments of the signed squared Gaussian coordinates.
    variances = [3]*6
    sig = [-1]+[1]*5
    mean = sum(s*u for s,u in zip(sig, variances))
    second = sum(sig[i]*sig[j]*a*b*(3 if i == j else 1)
                 for i, a in enumerate(variances) for j, b in enumerate(variances))
    assert (mean, second) == (12, 252)
    assert sum(variances)**2 != mean**2
    limit = Q(11*mean**2, 12*second)
    assert Q(11, 27) < limit == Q(11, 21)
    assert Q(12, 11)*second*Q(1, 2)-mean**2 < 0
    assert Q(12, 11)*second*limit == mean**2
    v = [[1]*8 for _ in range(8)]
    assert rhs(v) == 0 and sum(dot(m[t], v)**2 for t in c) > 0
    return dict(polarized_coefficients=36+36*35//2, exterior_nonzero_entries=len(coeff),
                wick_mean=mean, wick_second_moment=second, lower=str(limit),
                equality_condition='sum of five Clifford coefficient squares minus identity coefficient square equals 12 in normalized units')


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    z = dict(compression=compress(), symmetric=symmetric(),
             controls=['wrong alternating sign', 'rho below plane bound', 'rho above one',
                       'identity coefficient omitted', 'rho below symmetric bound'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/13_fourth.json').write_text(json.dumps(z, indent=2)+'\n')
    print('13 fourth-character tests passed', z['compression']['lower'], z['symmetric']['lower'])


if __name__ == '__main__':
    main()
