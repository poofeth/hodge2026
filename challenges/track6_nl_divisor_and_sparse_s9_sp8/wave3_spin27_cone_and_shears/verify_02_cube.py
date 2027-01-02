#!/usr/bin/env python3
"""The full 256-vertex shear, exact ranks, all edges and exterior traces.
Pure standard library. No imports from earlier work or numeric solvers.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, lcm, prod
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
r8 = range(8)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def add(a, b, k=1):
    return [[x + k*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def times(c, a):
    return [[c*x for x in row] for row in a]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mm(a, b):
    col = list(zip(*b))
    return [[dot(u, v) for v in col] for u in a]


def tr(a):
    return [list(v) for v in zip(*a)]


def det(a):
    """Fraction-free elimination with row exchanges."""
    if not a:
        return 1
    m = [list(v) for v in a]
    n = len(a)
    s = d = 1
    for k in range(n-1):
        i = next((i for i in range(k, n) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[k], m[i] = m[i], m[k]
            s = -s
        h = m[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                q, rem = divmod(m[i][j]*h - m[i][k]*m[k][j], d)
                assert rem == 0
                m[i][j] = q
        d = h
    return s*m[-1][-1]


def word(s):
    m = [[1]]
    for z in s:
        t = {'I': eye(2), 'X': [[0, 1], [1, 0]], 'Z': [[1, 0], [0, -1]],
             'J': [[0, 1], [-1, 0]]}[z]
        m = [[u*v for u in a for v in b] for a in m for b in t]
    return m


I = eye(8)
C = [word(s) for s in ('XII', 'ZII', 'JJI', 'JXJ', 'JZJ')]
G = add(add(C[2], C[3]), C[4])
B = add(I, G)
K = add(I, B, 2)
P = times(3, B)
center = add(times(9, I), G, 6)
TRACE = (41, -75, 333, 29)
DIMS = (1, 21, 63, 35)


def seed():
    # Two independent intersection labels; Ext^2 across the two graphs is zero.
    loop = [1, 2, 3]
    fwd = [1]*3
    back = [1]*3
    def irreducible(eigs, row, col):
        # Vandermonde rows generate the dual, powers applied to the column span the space.
        return [det([[v[j]*eigs[j]**k for j in range(3)] for k in range(3)])
                for v in (row, col)]
    assert irreducible(loop, fwd, back) == [2, 2]
    assert irreducible(loop, fwd, [1, 1, 0]) == [2, 0]
    assert irreducible([1, 2, 2], fwd, back) == [0, 0]
    def returns(u, v):
        # Record both surface pairings in opposite trace orientations.
        t = int(u == v)
        return [[a*b*t for a in back for b in fwd], -t*dot(fwd, back)]
    assert returns((0, 0), (1, 0)) == [[0]*9, 0]
    assert returns((0, 0), (0, 0)) == [[1]*9, -3]
    # Every ordered pair of odd operators in different factors acquires opposite signs.
    def sign(i, j):
        return -1 if i > j else 1
    assert all(sign(i, j)+sign(j, i) == 0 for i, j in combinations(r8, 2))
    assert sign(0, 1) + sign(0, 1) != 0
    return dict(multiplicities=[3, 1], diagonal=loop, row=fwd, column=back,
                forward_E2=[0, 0], reverse_E2=[1, 0], tensor_pairs=28,
                rank_before_shear_on_objects=4**8, matrix_units_per_factor=16)


def corner(u):
    sel = [i for i in r8 if u >> i & 1]
    e = [[K[i][j] for j in sel] for i in sel]
    d = det(e)
    assert d != 0
    # J is the principal adjugate padded by zeros.
    J = times(0, I)
    for i, a in enumerate(sel):
        for j, b in enumerate(sel):
            J[a][b] = (-1)**(i+j)*det([[K[h][k] for k in sel if k != a]
                                       for h in sel if h != b])
    pi = [[I[i][j]+2*B[i][j]*int(j in sel) for j in r8] for i in r8]
    assert det(pi) == d
    assert mm(J, pi) == [[I[i][j]*d*int(i in sel) for j in r8] for i in r8]
    assert tr(J) == J
    # The spatial slope after the twist is N/d and the full slope is 2 Z_2 tensor N/d.
    N = add(times(2, mm(mm(P, J), P)), center, -d)
    return d, 3**(8-len(sel)), N


def rank_one(a):
    if tr(a) != a:
        return False
    k = next((i for i in r8 if a[i][i]), None)
    return k is not None and all(a[i][j]*a[k][k] == a[i][k]*a[k][j] for i in r8 for j in r8)


def rank(a):
    rows = {}
    for r in a:
        v = r[:]
        for i, w in rows.items():
            if v[i]:
                v = [w[i]*x-v[i]*y for x, y in zip(v, w)]
                h = gcd(*v)
                if h:
                    v = [x//h for x in v]
        if any(v):
            rows[next(k for k, x in enumerate(v) if x)] = v
    return len(rows)


def axes():
    # A common complex unit on a signed permutation drops out of its projector.
    J = word('JIII')
    gam = [word(s) for s in ('XIII', 'JIII', 'ZXII', 'ZZII', 'ZJJI', 'ZJXJ', 'ZJZJ')]
    colors = [word(s) for s in ('IIIJ', 'IIJX', 'IIJZ')]
    assert all(mm(g, h) == mm(h, g) for g in gam for h in colors)
    assert all(mm(a, b) == times(-1, mm(b, a)) for a, b in combinations(colors, 2))
    out = []
    for k in range(4):
        for t in combinations(gam, k):
            for h in ([eye(16)] if k in (0, 3) else colors):
                q = mm(h, J)
                for a in reversed(t):
                    q = mm(a, q)
                assert tr(q) == times(-1, q)
                v = {(i, j): q[i][j] for i, j in combinations(range(16), 2) if q[i][j]}
                assert len(v) == 8
                out.append((k, v))
    assert tuple(Counter(k for k, _ in out).values()) == DIMS
    assert all(sum(y.get(i, 0)*v for i, v in x.items()) == 0
               for (_, x), (_, y) in combinations(out, 2))
    return out


def traces(corners, total):
    # Accumulate the full 64 by 64 spatial covariance without rational division.
    # d^2 from rank cancels the two denominators of the second minor.
    cov = [[0]*64 for _ in range(64)]
    for d, m, n in corners:
        v = sum(n, [])
        for k, x in enumerate(v):
            if x:
                h = x*m
                cov[k] = [y+h*z for y, z in zip(cov[k], v)]
    def product_entry(i, j, a, b):
        if i//8 != j//8 or a//8 != b//8:
            return 0
        return (4 if a//8 == i//8 else -4) * cov[8*(i%8)+(j%8)][8*(a%8)+(b%8)]
    trace8 = [0]*4
    for k, vec in axes():
        trace8[k] += sum(x*y*(product_entry(i, b, j, a)-product_entry(i, a, j, b))
                         for (i, j), x in vec.items() for (a, b), y in vec.items())
    tau = tuple(Q(a, 8*total) for a in trace8)
    assert tau == tuple(Q(108, 7)*x for x in TRACE)
    # Independent Pauli coordinates and the Gram on the five active lowerings.
    s = sum(cov[j][j] for j in range(64))
    assert Q(s, total) == Q(8856, 7)
    power = [sum(m*inner(n, a)**2 for _, m, n in corners) for a in [I]+C]
    assert Q(power[0], 8*s) == Q(3, 41) and Q(sum(power[1:]), 8*s) == Q(35, 164)
    gram = [[0]*5 for _ in range(5)]
    for _, m, n in corners:
        v = [add(mm(a, n), mm(n, a)) for a in C]
        for i, j in product(range(5), repeat=2):
            gram[i][j] += 4*m*(inner(v[i], v[j])-inner(v[i], I)*inner(v[j], I))
    assert sum(gram[i][i] for i in range(5)) == 8*total*(7*tau[0]+2*tau[1]+tau[3])
    def psd(a):
        return all(det([[a[i][j] for j in subset] for i in subset]) >= 0
                   for k in range(1,6) for subset in combinations(range(5),k))
    assert gram == tr(gram) and psd(gram)
    bad=[row[:] for row in gram]
    bad[4][4]=-1
    assert not psd(bad)
    return tau, [[str(Q(z, total)) for z in row] for row in gram], rank(gram), rank(cov)


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    assert mm(G, G) == times(3, I) and tr(G) == G and det(P) == 104976
    base = seed()
    vs = [corner(u) for u in range(256)]
    total = sum(m*d*d for d, m, _ in vs)
    assert total == 10450944
    census = Counter((u.bit_count(), d) for u, (d, m, n) in enumerate(vs))
    types = set()
    ranks, edges = Counter(), 0
    for u, (d, m, n) in enumerate(vs):
        ranks[rank(n)] += 1
        types.add(tuple(Q(x, d) for x in sum(n, [])))
        for i in r8:
            if u >> i & 1:
                continue
            z, _, t = vs[u | (1 << i)]
            assert rank_one(add(times(z, n), t, -d))
            edges += 1
    assert edges == 1024 and len(types) == 256
    assert not rank_one(add(vs[0][2], vs[3][2], -vs[0][0]))  # not an edge
    assert rank(add(times(vs[3][0], vs[0][2]), vs[3][2], -1)) == 2
    def mean(weights):
        r = times(0, I)
        for w, (d, m, n) in zip(weights, vs):
            r = add(r, n, w*m*d)
        return r
    assert mean([1]*256) == times(0, I)
    assert mean([2]+[1]*255) != times(0, I)
    assert sum(m*abs(d) for d, m, _ in vs) != total
    tau, gram, rk, cvr = traces(vs, total)
    assert tau[1]+tau[2]+tau[3] == 7*tau[0]
    score = Q(dot(TRACE, (48, -8, 8, 0))**2, 7680) / sum(Q(x*x, n) for x, n in zip(TRACE, DIMS))
    assert Q(1029, 1168) < score == Q(83167, 87104) < 1
    assert 7*TRACE[0]+2*TRACE[1]+TRACE[3] == 166
    scale = lcm(*(abs(d) for d, m, n in vs))
    out = dict(seed=base, G=G, projection_P=P, twist_before_color_factor=center,
               determinant_census=[[k, d, t] for (k, d), t in sorted(census.items())],
               connected_vertices=len(types), undirected_edges=edges, complex_step_rank=2,
               quaternionic_ranks_of_centered_slopes=dict(sorted(ranks.items())), rank=total,
               sufficient_multiplication_for_identical_lines=scale**2,
               spatial_covariance_rank=cvr, trace_in_second_marking=list(map(str, tau)),
               mixed_gram_active=gram, mixed_gram_rank=rk, trace_ray=TRACE, trace_functional_on_ray=166,
               score=str(score), gap=str(1-score), improvement=str(score-Q(1029, 1168)),
               controls=['repeated loop eigenvalue', 'missing reverse component', 'coincident labels',
                         'even sign on crossed factors', 'two-bit difference', 'rank without square',
                         'extra origin multiplicity'])
    (ROOT/'receipts').mkdir(exist_ok=True)
    (ROOT/'receipts/02_cube.json').write_text(json.dumps(out, indent=2)+'\n')
    print('02 cube passed', total, ranks, tau, score, gram)


if __name__ == '__main__':
    main()
