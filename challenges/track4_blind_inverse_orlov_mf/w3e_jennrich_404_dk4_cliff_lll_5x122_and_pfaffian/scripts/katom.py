#!/usr/bin/env python3
"""katom.py: construction and blind recovery of k-atom Koszul configurations on a smooth sextic.

Construction. Plant k complete intersection surfaces Z_a = V(u^{(a)}) in P^5, each cut by a
regular sequence of the requested degrees. Every sextic in the common space

    C_6  =  intersection over a of (I^{(a)})_6

contains all k surfaces, so a random smooth member X = V(F) carries k Koszul atoms at once.
Smoothness of X forces the surfaces to be pairwise disjoint: if P lies on Z_a and Z_b then
writing F = sum_i u^{(a)}_i g_i with every g_i in I^{(b)} gives dF(P) = sum_i g_i(P) du^{(a)}_i = 0.

Blind recovery. The combined class P = sum_a c_a P(Z_a) has

    Ann(P)_d  contains  (I^{(1)} I^{(2)} ... I^{(k)})_d

and for pairwise disjoint complete intersections the left side is generically equal to the right
side plus the Jacobian ideal. The product ideal starts in the degree sum_a (min degree of I^{(a)}),
which is k for k atoms of type (1,2,2) and is dominated by one totally split form. That form is the
anchor the cascade starts from; see solve_katom_122 and solve_mixed below.
"""
from __future__ import annotations

import numpy as np

from hlib import (ideal_degree_part, intersect_rowspaces, monomials, padd, pclean, pdeg, pdiff,
                  peval, pmul, poly_of, pscale, rank_mod, row_space, vec_of)
from w3lib import complement, koszul_block, solve_multipliers, span_rows


# ---------------------------------------------------------------------------------------
# regular sequence test and planting
# ---------------------------------------------------------------------------------------
def koszul_hilbert(degs: list[int], d: int) -> int:
    """dim (S / (f_1, f_2, f_3))_d predicted by the Koszul complex, truncated at zero."""
    tot = len(monomials(d))
    for i in range(3):
        if d - degs[i] >= 0:
            tot -= len(monomials(d - degs[i]))
    for i in range(3):
        for j in range(i + 1, 3):
            if d - degs[i] - degs[j] >= 0:
                tot += len(monomials(d - degs[i] - degs[j]))
    if d - sum(degs) >= 0:
        tot -= len(monomials(d - sum(degs)))
    return max(tot, 0)


def is_regular_sequence(u: list[dict], p: int, dmax: int = 7) -> bool:
    """The three forms cut a codimension 3 complete intersection: the Hilbert function of the
    quotient agrees with the Koszul prediction in every degree up to dmax."""
    degs = [pdeg(f) for f in u]
    if any(d < 1 for d in degs):
        return False
    for d in range(dmax + 1):
        got = len(monomials(d)) - rank_mod(ideal_degree_part(u, d, p), p)
        if got != koszul_hilbert(degs, d):
            return False
    return True


def common_degree6(atoms: list[list[dict]], p: int) -> np.ndarray:
    """Row space of the intersection of the degree 6 parts of the k planted ideals."""
    out = None
    for u in atoms:
        R = row_space(ideal_degree_part(u, 6, p), p)
        out = R if out is None else intersect_rowspaces(out, R, p)
        if out.shape[0] == 0:
            break
    return out


# ---------------------------------------------------------------------------------------
# factoring a totally split form, and dividing a space by a known factor
# ---------------------------------------------------------------------------------------
def split_linear_factors(g: dict, p: int, rng, k: int, tries: int = 40):
    """Factor a degree k form that is a product of k linear forms over F_p.

    On a generic line x = a + t b the restriction is a degree k polynomial in t whose roots are
    the parameters where one factor vanishes. At such a point P the gradient of g is h(P) times
    the gradient of the vanishing factor, so the factor is read off from grad g(P) directly.
    Every candidate is accepted only after exact division is confirmed.
    """
    n = len(monomials(1))
    facs: list[dict] = []
    seen: set = set()
    for _ in range(tries):
        a = np.array([rng.randrange(p) for _ in range(n)], dtype=np.int64)
        b = np.array([rng.randrange(p) for _ in range(n)], dtype=np.int64)
        # restriction to the line, by evaluating at k + 1 parameters and interpolating
        ts = list(range(k + 1))
        vals = [peval(g, (a + t * b) % p, p) for t in ts]
        coef = _interp_univariate(ts, vals, p)
        for t0 in range(p):
            v = 0
            for c in reversed(coef):
                v = (v * t0 + c) % p
            if v:
                continue
            Pt = (a + t0 * b) % p
            grad = [peval(pdiff(g, i, p), Pt, p) for i in range(n)]
            if not any(grad):
                continue
            lf = {}
            for i, c in enumerate(grad):
                if c % p:
                    e = [0] * n
                    e[i] = 1
                    lf[tuple(e)] = c % p
            lf = _normalize(lf, p)
            key = tuple(sorted(lf.items()))
            if key in seen:
                continue
            q, ok = exact_divide(g, lf, p)
            if not ok:
                continue
            seen.add(key)
            facs.append(lf)
        if len(facs) >= k:
            break
    if len(facs) != k:
        return None
    prod = {(0,) * n: 1}
    for f in facs:
        prod = pmul(prod, f, p)
    if _normalize(prod, p) != _normalize(g, p):
        return None
    return facs


def _interp_univariate(ts, vals, p):
    """Lagrange interpolation, coefficients low to high."""
    n = len(ts)
    out = [0] * n
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if j == i:
                continue
            new = [0] * (len(num) + 1)
            for a, c in enumerate(num):
                new[a] = (new[a] - ts[j] * c) % p
                new[a + 1] = (new[a + 1] + c) % p
            num = new
            den = den * (ts[i] - ts[j]) % p
        f = vals[i] * pow(den % p, p - 2, p) % p
        for a, c in enumerate(num):
            out[a] = (out[a] + f * c) % p
    while out and out[-1] % p == 0:
        out.pop()
    return [c % p for c in out]


def _normalize(f: dict, p: int) -> dict:
    f = pclean(f, p)
    if not f:
        return {}
    lead = sorted(f)[0]
    inv = pow(int(f[lead]), p - 2, p)
    return {m: (c * inv) % p for m, c in f.items()}


def exact_divide(f: dict, g: dict, p: int):
    """Solve f = g h for h by graded linear algebra; returns (h, ok)."""
    df, dg = pdeg(f), pdeg(g)
    if df < dg or dg < 0:
        return None, False
    cols = [vec_of(pmul(g, {m: 1}, p), df, p) for m in monomials(df - dg)]
    A = np.array(cols, dtype=np.int64).T
    from w3lib import solve_affine
    sol, _ = solve_affine(A, vec_of(f, df, p), p)
    if sol is None:
        return None, False
    h = {}
    for val, m in zip(sol, monomials(df - dg)):
        if val % p:
            h[m] = int(val) % p
    return h, True


def divide_space(rows: np.ndarray, d: int, g: dict, p: int):
    """{h of degree d - deg g : g h in rowspace(rows)} as a row space, plus a flag saying whether
    the whole input space is divisible by g."""
    dg = pdeg(g)
    dq = d - dg
    if dq < 0:
        return None, False
    from hlib import nullspace_right, left_kernel
    R = row_space(rows, p)
    L = nullspace_right(R, p)                       # functionals vanishing on the space
    M = np.array([(L @ vec_of(pmul(g, {m: 1}, p), d, p)) % p for m in monomials(dq)],
                 dtype=np.int64)
    K = left_kernel(M, p)
    if K.shape[0] == 0:
        return np.zeros((0, len(monomials(dq))), dtype=np.int64), False
    img = row_space(np.array([vec_of(pmul(g, poly_of(r, dq, p), p), d, p) for r in K],
                             dtype=np.int64), p)
    return row_space(K, p), bool(img.shape[0] == R.shape[0])


def common_linear_factor(rows: np.ndarray, d: int, p: int, rng, tries: int = 12):
    """A linear form dividing every element of the given space of degree d forms."""
    R = row_space(rows, p)
    if R.shape[0] == 0:
        return None
    n = len(monomials(1))
    for _ in range(tries):
        c = np.array([rng.randrange(p) for _ in range(R.shape[0])], dtype=np.int64)
        g = poly_of((c @ R) % p, d, p)
        if not pclean(g, p):
            continue
        a = np.array([rng.randrange(p) for _ in range(n)], dtype=np.int64)
        b = np.array([rng.randrange(p) for _ in range(n)], dtype=np.int64)
        ts = list(range(d + 1))
        coef = _interp_univariate(ts, [peval(g, (a + t * b) % p, p) for t in ts], p)
        for t0 in range(p):
            v = 0
            for cc in reversed(coef):
                v = (v * t0 + cc) % p
            if v:
                continue
            Pt = (a + t0 * b) % p
            grad = [peval(pdiff(g, i, p), Pt, p) for i in range(n)]
            if not any(grad):
                continue
            lf = {}
            for i, cc in enumerate(grad):
                if cc % p:
                    e = [0] * n
                    e[i] = 1
                    lf[tuple(e)] = cc % p
            _, full = divide_space(R, d, lf, p)
            if full:
                return _normalize(lf, p)
    return None


def factor_rank2_quadric(q: dict, p: int):
    """Write a quadric of rank 2 as a product of two linear forms, when it splits over F_p."""
    n = len(monomials(1))
    S = np.zeros((n, n), dtype=np.int64)
    inv2 = pow(2, p - 2, p)
    for m, c in q.items():
        idx = [i for i in range(n) for _ in range(m[i])]
        if len(idx) != 2:
            continue
        i, j = idx
        if i == j:
            S[i, i] = c % p
        else:
            S[i, j] = (S[i, j] + c * inv2) % p
            S[j, i] = (S[j, i] + c * inv2) % p
    if rank_mod(S, p) != 2:
        return None
    # both factors vanish on the radical V(l_1) cap V(l_2), so they are pullbacks from the
    # two dimensional quotient: work with the covectors that annihilate the radical, never with
    # a complementary coordinate subspace, whose forms do not vanish on the radical
    from hlib import nullspace_right
    from w3lib import solve_affine
    rad = nullspace_right(S, p)
    Phi = nullspace_right(rad, p)
    if Phi.shape[0] != 2:
        return None
    phi = [poly_of(Phi[k], 1, p) for k in range(2)]
    cols = [pmul(phi[0], phi[0], p), pmul(phi[0], phi[1], p), pmul(phi[1], phi[1], p)]
    Mx = np.array([vec_of(f, 2, p) for f in cols], dtype=np.int64).T
    sol, _ = solve_affine(Mx, vec_of(q, 2, p), p)
    if sol is None:
        return None
    Aq, Bq, Cq = (int(x) % p for x in sol)
    disc = (Bq * Bq - 4 * Aq * Cq) % p
    r = _sqrt_mod(disc, p)
    if r is None:
        return None
    if Aq % p:
        inv = pow(2 * Aq % p, p - 2, p)
        m1 = (-Bq + r) * inv % p
        m2 = (-Bq - r) * inv % p
        f1 = [1, (-m1) % p]
        f2 = [Aq % p, (-Aq * m2) % p]
    elif Cq % p:
        inv = pow(2 * Cq % p, p - 2, p)
        m1 = (-Bq + r) * inv % p
        f1 = [0, 1]
        f2 = [Bq % p, Cq % p]
        del m1, inv
    else:
        f1 = [1, 0]
        f2 = [0, Bq % p]
    l1 = poly_of((np.array(f1, dtype=np.int64) @ Phi) % p, 1, p)
    l2 = poly_of((np.array(f2, dtype=np.int64) @ Phi) % p, 1, p)
    if _normalize(pmul(l1, l2, p), p) != _normalize(q, p):
        return None
    return [l1, l2]


def _sqrt_mod(a: int, p: int):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    for z in range(2, p):
        if pow(z, (p - 1) // 2, p) == p - 1:
            break
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    m, cc, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(cc, 1 << (m - i - 1), p)
        m, cc = i, b * b % p
        t = t * cc % p
        r = r * b % p
    return r


# ---------------------------------------------------------------------------------------
# quadratic syzygies of a clean Segre space: the coefficient span is the net space
# ---------------------------------------------------------------------------------------
def syzygy_coefficient_span(rows: np.ndarray, d: int, p: int):
    """Span of the coefficient entries over a basis of the quadratic syzygy module.

    For a space V = U_1 U_2 ... U_m of products of quadrics (with no Jacobian or other pollution)
    every quadratic syzygy has its coefficients inside U_1 + ... + U_m, because the only relations
    among the generators are the Koszul relations q (q' g) = q' (q g) inside one factor. So no rank
    condition is needed: the span over any basis of the syzygy module is the whole net space.
    """
    from blind2 import quadratic_syzygies, syzygy_matrix
    Syz, lab, n = quadratic_syzygies(rows, d, p)
    if Syz.shape[0] == 0:
        return np.zeros((0, len(monomials(2))), dtype=np.int64), {"syzygy_dim": 0}
    acc = []
    ranks = []
    for r in Syz:
        Mx = syzygy_matrix(r, lab, n, p)
        ranks.append(int(rank_mod(Mx, p)))
        acc.append(Mx)
    span = row_space(np.vstack(acc), p)
    prof: dict = {}
    for rk in ranks:
        prof[rk] = prof.get(rk, 0) + 1
    return span, {"syzygy_dim": int(Syz.shape[0]), "coefficient_span_dim": int(span.shape[0]),
                  "rank_profile": {str(k): int(v) for k, v in sorted(prof.items())}}


def cluster_spans(spans: list[np.ndarray], p: int, cap: int = 3):
    """Group subspaces by the relation dim(A + B) <= cap, returning the span of each component.

    Two coefficient spans that come from the same hidden net stay inside a single net of dimension
    cap, so their sum has dimension at most cap; spans from different nets sum to more. Transitive
    closure of that relation therefore reconstructs the nets with no search.
    """
    n = len(spans)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in range(n):
        for j in range(i + 1, n):
            if rank_mod(np.vstack([spans[i], spans[j]]), p) <= cap:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    groups: dict = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    out = []
    for _, idxs in sorted(groups.items()):
        S = row_space(np.vstack([spans[i] for i in idxs]), p)
        out.append(S)
    return out


# ---------------------------------------------------------------------------------------
# turning a recovered net into a verified Koszul block
# ---------------------------------------------------------------------------------------
def atom_from_generators(F: dict, gens: list[dict], p: int):
    """F = sum_i gens_i partner_i and the rank 4 Koszul factorization, or None."""
    if len(gens) != 3 or any(not pclean(f, p) for f in gens):
        return None
    if not is_regular_sequence(gens, p, dmax=6):
        return None
    g = solve_multipliers(gens, F, 6, p)
    if g is None or any(not pclean(f, p) for f in g):
        return None
    A, B = koszul_block(gens, g, p)
    degs = sorted({pdeg(f) for r in A + B for f in r if pclean(f, p)})
    if not set(degs) <= {1, 2, 3, 4, 5}:
        return None
    return {"gens": gens, "partner": g, "A": A, "B": B, "entry_degrees": degs}
