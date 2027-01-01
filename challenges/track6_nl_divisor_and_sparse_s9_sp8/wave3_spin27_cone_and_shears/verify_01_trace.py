#!/usr/bin/env python3
"""Exact 16-dimensional marking, all cross terms, and the real horizontal space.
No Wave 2 imports, numerical packages or data files are needed.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
dim = 16
pairs = list(combinations(range(dim), 2))
ident = tuple((i, 1) for i in range(dim))


def signed(word):
    """Image (row index, sign) of each column of a signed tensor product."""
    def entry(j):
        i, s = j, 1
        for k, letter in enumerate(reversed(word)):
            bit = (j >> k) & 1
            if letter in "XJ":
                i ^= 1 << k
            if (letter == "J" and bit == 0) or (letter == "Z" and bit):
                s = -s
        return i, s
    return tuple(map(entry, range(2 ** len(word))))


def compose(a, b):
    return tuple((a[i][0], s * a[i][1]) for i, s in b)


def negate(a):
    return tuple((i, -s) for i, s in a)


def transpose(a):
    out = [None] * len(a)
    for j, (i, s) in enumerate(a):
        out[i] = (j, s)
    return tuple(out)


def antisign(t):
    if len(set(t)) < len(t):
        return 0
    return (-1) ** sum(i > j for i, j in combinations(t, 2))


def accum(terms):
    v = defaultdict(int)
    for key, a in terms:
        v[key] += a
    return {k: z for k, z in v.items() if z}


def wedge(a, b):
    return accum((tuple(sorted(i + j)), x * y * antisign(i + j))
                 for i, x in a.items() for j, y in b.items())


def lower(v, a):
    def terms():
        for t, c in v.items():
            for k, j in enumerate(t):
                if j < dim:
                    i, s = a[j]
                    u = t[:k] + (i + dim,) + t[k+1:]
                    yield tuple(sorted(u)), s * c * antisign(u)
    return accum(terms())


def dot(a, b):
    return sum(x * b.get(k, 0) for k, x in a.items())


def biv(a):
    assert transpose(a) == negate(a)
    return {(i, j): s for j, (i, s) in enumerate(a) if i < j}


def mixed(a):
    return {(i, j + dim): s for j, (i, s) in enumerate(a)}


def action(a, ij):
    (i, s), (j, t) = [a[u] for u in ij]
    return (min(i, j), max(i, j)), s * t * (1 if i < j else -1)


def transport(a, v):
    return {key: x * s for ij, x in v.items() for key, s in [action(a, ij)]}


def character_matrix(v, eps):
    """Convert (p,p,q,q) coefficients to minus the (p,p,bar p,bar p) matrix."""
    return {(t[:2], u): -s * z for t, z in v.items()
            for u, s in [action(eps, (t[2]-dim, t[3]-dim))]}


def invariant_count(k, half_spin=False):
    # Doubled coordinates for B4 or D5. Include color multiplicity two.
    n = 5 if half_spin else 4
    signs = list(product((1, -1), repeat=n))
    if half_spin:
        signs = [s for s in signs if prod(s) == 1]
    rho = (8, 6, 4, 2, 0) if half_spin else (7, 5, 3, 1)
    counts = Counter(tuple(map(sum, zip(*sub))) for sub in combinations(2 * signs, k))
    return sum(antisign(p) * prod(s) * counts[tuple(rho[i]-s[i]*rho[p[i]] for i in range(n))]
               for p in permutations(range(n)) for s in signs)


def diag_signature(a, ops):
    m = []
    for b in ops:
        x, y = compose(a, b), compose(b, a)
        assert x in (y, negate(y))
        m.append(1 if x == y else -1)
    return tuple(m)


def make():
    G = [signed(w + 'I') for w in ('JII', 'XJI', 'XXJ', 'XZJ', 'ZIJ', 'ZJX', 'ZJZ')]
    eps = signed('IIIJ')
    assert all(compose(g, g) == negate(ident) and compose(g, eps) == compose(eps, g) for g in G)
    assert all(compose(a, b) == negate(compose(b, a)) for a, b in combinations(G, 2))
    E = biv(eps)
    F = {(i+dim, j+dim): c for (i, j), c in E.items()}
    L = mixed(eps)
    L2 = wedge(L, L)
    D = [lower(E, g) for g in G]
    Xi = accum((k, u * z) for u, a in [(-4, wedge(E, F))] + [(1, wedge(d, d)) for d in D]
               for k, z in a.items())
    Z = accum(list(Xi.items()) + list(L2.items()))
    assert dot(Z, Z) == 7680 and all(not lower(Z, g) for g in G + [ident])
    assert all(not lower(L2, g) for g in G) and lower(L2, ident)
    bad = dict(Z)
    bad[min(bad)] += 1
    assert any(lower(bad, g) for g in G)
    T = character_matrix(Z, eps)
    S = G[:6] + [signed('IIIX'), signed('IIIJ')]
    traces, slopes = [], []
    for d in range(4):
        for t in combinations(G, d):
            for col in 'IXJZ':
                a = reduce(compose, t, signed('III' + col))
                v = compose(a, eps)
                if transpose(v) == negate(v):
                    traces.append((d, a, biv(v)))
                else:
                    assert transpose(v) == v
                    phase2 = 1 if transpose(a) == a else -1
                    assert compose(a, eps) == (negate(compose(eps, a)) if phase2 == 1
                                                else compose(eps, a))
                    slopes.append((d, a, phase2))
    chars = [diag_signature(a, S) for d, a, _ in traces + slopes]
    assert len(chars) == len(set(chars)) == 256
    assert len(set(c[:-1] for c in chars)) == 128
    dims = Counter(d for d, _, _ in traces)
    assert list(dims.values()) == [1, 21, 63, 35]
    assert all(dot(u, v) == (8 if s == t else 0)
               for s, (_, _, u) in enumerate(traces) for t, (_, _, v) in enumerate(traces))
    eig = (48, -8, 8, 0)
    recon = accum(((x, y), eig[d] * r * s) for d, _, v in traces
                  for x, r in v.items() for y, s in v.items())
    assert recon == {k: 8*z for k, z in T.items()}
    assert sum((u * v)**2 for u, v in zip(eig, dims.values())) != dot(Z, Z)
    assert sum(u*u*v for u, v in zip(eig, dims.values())) == dot(Z, Z)
    ztr = [a*b for a, b in zip(eig, dims.values())]
    assert ztr == [48, -168, 504, 0]
    rows = {}
    all_obstructions = []
    for d, a, phase2 in slopes:
        # M = a or i*a, O_g = -i * phase * N_g(p^t a eps q).
        h = mixed(compose(a, eps))
        assert not lower(h, ident)
        o = [lower(h, g) for g in G]
        all_obstructions.append(o)
        norms = [dot(x, x) - dot(F, x)**2 for x in o]
        # The real coefficient convention, including the phase from -i.
        for x in o:
            y = {(i-dim, j-dim): c for (i, j), c in x.items()}
            assert transport(eps, y) == {k: -phase2*z for k, z in y.items()}
        tau8 = [0]*4
        for k, _, v in traces:
            tau8[k] -= phase2 * dot(v, transport(a, v))
        assert not any(y % 8 for y in tau8)
        tau = [y // 8 for y in tau8]
        assert 7*tau[0] == sum(tau[1:])
        assert sum(norms) == 8*(7*tau[0] + 2*tau[1] + tau[3])
        row = dict(tau=tau, mixed=sum(norms), uncorrected=sum(dot(x, x) for x in o))
        assert rows.setdefault(d, row) == row
    # Independent cross terms of the seven norm sum, without Pauli orthogonality.
    cross = 0
    for x, y in combinations(all_obstructions, 2):
        assert sum(dot(a, b)-dot(F, a)*dot(F, b) for a, b in zip(x, y)) == 0
        cross += 1
    assert cross == 9180
    assert [x['mixed'] for x in rows.values()] == [224, -224, 160, 96]
    assert rows[1]['uncorrected'] > 0 and rows[1]['mixed'] < 0
    assert 7*ztr[0]+2*ztr[1]+ztr[3] == 0 and 7*ztr[0]-2*ztr[1]+ztr[3] != 0
    # The full spin-invariant quartic dimension, independently of block averaging.
    ranks = {'B4': [invariant_count(k) for k in (2, 4)],
             'D5': [invariant_count(k, True) for k in (2, 4)]}
    assert ranks == {'B4': [1, 2], 'D5': [0, 1]}
    return dict(spin_invariant_dimensions_in_degrees_2_and_4=ranks,
                basis_signs=len(set(chars)), block_sizes=list(dims.values()),
                slope_dimensions=list(Counter(d for d, _, _ in slopes).values()),
                coefficient_table=rows, distinct_cross_pairs=cross, Z_eigen=eig, Z_trace=ztr,
                Z_norm_squared=dot(Z, Z), Z_terms=len(Z),
                mixed_norm_sum_equals_8_times=[7, 2, 0, 1],
                controls=['one missing sign', 'one modified Z coefficient', 'wrong trace sign',
                          'omitted symplectic contraction changes sign on i*g0'])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    r = make()
    (ROOT / 'receipts').mkdir(exist_ok=True)
    (ROOT / 'receipts/01_trace.json').write_text(json.dumps(r, indent=2) + '\n')
    print('01 trace passed', r['Z_trace'], r['distinct_cross_pairs'])
