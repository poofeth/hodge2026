#!/usr/bin/env python3
"""gdrep.py: repeat-allowing type configurations (Wave 3g, Task 1a).

TYPES as in lib/gdtypes.py and lib/gdlevels.py: Gamma = Z^6 / L_0, an element is (b, rho) with b the degree and rho
the character normalised by rho_0 = 0.  A power cell of symbol u and degree d in [1, 5] between a row R and a column
K: R - K = d e_u.  The u-LINE of a type T is the coset T + Z e_u (the map m -> m e_u is injective into Gamma); the
degree b is a coordinate on every line.

AXIS CONDITION (N1).  Let (A, B) be a reduced graded G_D-equivariant factorisation of F_psi.  Setting x_l = 0 for
l != u gives a reduced graded factorisation of x_u^6 over k[x_u] whose entries join generators on the same u-line;
it is a direct sum of rank-one pieces (x^e, x^(6-e)), 1 <= e <= 5, and graded base changes preserve the multisets of
generator degrees.  Hence on every u-line the rows and the columns (with multiplicities) admit a perfect matching
with position differences in [1, 5].  For intervals of this shape a perfect matching exists iff the sorted one works:
with r_1 <= .. <= r_k and c_1 <= .. <= c_k the positions of the rows and columns of a line, the condition is
        same number of rows and columns,   1 <= r_i - c_i <= 5  for all i.
(Exchange argument: if r < r' are matched to c > c', then r - c' and r' - c lie strictly between r - c >= 1 and
r' - c' <= 5.)

An RA-CONFIGURATION (repeat-allowing configuration) is a pair of finite multisets (rows, columns) in Gamma that
satisfies (N1) on every line of every active symbol.  Every type configuration of a reduced G_D-equivariant
factorisation is an RA-configuration.  The "complete repeat-free" configurations of Waves 3b to 3f are exactly the
RA-configurations without repeated types in which every row has exactly one power column per symbol and dually.
A REPEAT is a row with two power columns of one symbol, or a column with two power rows of one symbol.

Everything here is exact integer combinatorics.
"""
from __future__ import annotations

import itertools
from collections import Counter, defaultdict

NV = 6


def canon(rho):
    r0 = rho[0]
    return tuple((x - r0) % 6 for x in rho)


ZERO = (0, (0,) * NV)


def add_e(T, u, d):
    r = list(T[1])
    r[u] += d
    return (T[0] + d, canon(r))


def sub_types(T, B):
    return (T[0] - B[0], canon([x - y for x, y in zip(T[1], B[1])]))


def add_types(T, B):
    return (T[0] + B[0], canon([x + y for x, y in zip(T[1], B[1])]))


def perm_type(T, perm):
    r = [0] * NV
    for u in range(NV):
        r[perm[u]] = T[1][u]
    return (T[0], canon(r))


def level(T, z, w):
    return (T[1][w] - T[1][z]) % 6


def line_key(T, u):
    """the u-line of T, as its element of degree 0"""
    return add_e(T, u, -T[0])


def lines(rows, cols, syms=range(NV)):
    """{(u, key): (sorted row positions, sorted column positions)} with multiplicities"""
    out = {}
    for u in syms:
        for R in rows:
            out.setdefault((u, line_key(R, u)), ([], []))[0].append(R[0])
        for K in cols:
            out.setdefault((u, line_key(K, u)), ([], []))[1].append(K[0])
    for v in out.values():
        v[0].sort()
        v[1].sort()
    return out


def line_ok(rp, cp):
    return len(rp) == len(cp) and all(1 <= r - c <= 5 for r, c in zip(rp, cp))


def is_ra_configuration(rows, cols, syms=range(NV)):
    """axis condition (N1) on every line of the symbols syms (rows, cols: lists, multiplicities allowed)"""
    if len(rows) != len(cols):
        return False
    return all(line_ok(rp, cp) for rp, cp in lines(rows, cols, syms).values())


def power_columns(R, cset, u):
    return [(d, add_e(R, u, -d)) for d in range(1, 6) if add_e(R, u, -d) in cset]


def power_rows(K, rset, u):
    return [(f, add_e(K, u, f)) for f in range(1, 6) if add_e(K, u, f) in rset]


def repeats(rows, cols, syms=range(NV)):
    """list of ('row' | 'col', type, symbol, degrees) for every repeat"""
    rset, cset = set(rows), set(cols)
    out = []
    for R in sorted(rset):
        for u in syms:
            pc = power_columns(R, cset, u)
            if len(pc) >= 2:
                out.append(("row", R, u, tuple(d for d, _ in pc)))
    for K in sorted(cset):
        for u in syms:
            pr = power_rows(K, rset, u)
            if len(pr) >= 2:
                out.append(("col", K, u, tuple(f for f, _ in pr)))
    return out


def is_repeat_free(rows, cols, syms=range(NV)):
    return not repeats(rows, cols, syms)


def dual(rows, cols):
    """the transposed factorisation: rows' = columns shifted by 6 in degree, columns' = rows (lib/gdtypes.dual_config)"""
    return [(K[0] + 6, K[1]) for K in cols], list(rows)


def negate(rows, cols):
    """the transposed factorisation (A^T, B^T): rows' = -columns, columns' = -rows.  A power cell R - K = d e_u
    becomes (-K) - (-R) = d e_u: same symbol, same degree, rows and columns exchanged.  (The map `dual` above is
    the shift (B, A), which sends d to 6 - d; the "duality" of lib/gdlevels.canonical_form is this negation.)"""
    neg = lambda T: (-T[0], canon([-x for x in T[1]]))  # noqa: E731
    return [neg(K) for K in cols], [neg(R) for R in rows]


def canonical_form_full(rows, cols):
    """minimum of canonical_form over the four images under the shift and the transposition: the class under
    S_6, translations, shift and transposition"""
    best = None
    for f in (lambda r, c: (r, c), dual, negate, lambda r, c: dual(*negate(r, c))):
        rr, cc = f(list(rows), list(cols))
        k = canonical_form(rr, cc, use_dual=False)
        if best is None or k < best:
            best = k
    return best


def is_connected(rows, cols, syms=range(NV)):
    """connected under power cells"""
    rset, cset = set(rows), set(cols)
    seen_r, seen_c, stack = {rows[0]}, set(), [("r", rows[0])]
    while stack:
        kind, X = stack.pop()
        for u in syms:
            for d in range(1, 6):
                Y = add_e(X, u, -d) if kind == "r" else add_e(X, u, d)
                if kind == "r" and Y in cset and Y not in seen_c:
                    seen_c.add(Y)
                    stack.append(("c", Y))
                if kind == "c" and Y in rset and Y not in seen_r:
                    seen_r.add(Y)
                    stack.append(("r", Y))
    return len(seen_r) == len(rset) and len(seen_c) == len(cset)


def translate(rows, cols, B):
    return [sub_types(T, B) for T in rows], [sub_types(T, B) for T in cols]


# ---------------------------------------------------------------------------------------------------------
# Theorem 28: the level decomposition for RA-configurations
# ---------------------------------------------------------------------------------------------------------
def level_decomposition(rows, cols, z, w):
    lv = defaultdict(lambda: ([], []))
    for R in rows:
        lv[level(R, z, w)][0].append(R)
    for K in cols:
        lv[level(K, z, w)][1].append(K)
    return {lam: (sorted(a), sorted(b)) for lam, (a, b) in lv.items()}


def check_level_theorem(rows, cols, syms=range(NV), zs=range(NV)):
    """Theorem 28 on an RA-configuration: for every pair z != w (w active) every level is an RA-configuration in the
    symbols other than z, w, and no level has more than half of the rank.  Returns dict(ok, profiles)."""
    syms = tuple(syms)
    r = len(rows)
    ok, why, prof = True, None, {}
    for w in syms:
        for z in zs:
            if z == w or (z in syms and z > w):
                continue
            V = tuple(v for v in syms if v not in (z, w))
            dec = level_decomposition(rows, cols, z, w)
            ranks = []
            for lam, (a, b) in dec.items():
                if len(a) != len(b) or (V and not is_ra_configuration(a, b, V)):
                    ok, why = False, ("level not an RA-configuration", z, w, lam)
                if 2 * len(a) > r:
                    ok, why = False, ("doubling bound", z, w, lam)
                ranks.append(len(a))
            prof[(z, w)] = tuple(sorted(ranks))
    return {"ok": ok, "why": why, "profiles": prof}


def rank_set_profiles(parts, r, max_levels=6):
    """all multisets of 2..max_levels parts from `parts` with sum r and every part <= r / 2"""
    parts = sorted(p for p in parts if 2 * p <= r)
    out = []

    def rec(start, chosen, total):
        if total == r and len(chosen) >= 2:
            out.append(tuple(chosen))
            return
        if len(chosen) == max_levels or total >= r:
            return
        for i in range(start, len(parts)):
            if total + parts[i] > r:
                break
            rec(i, chosen + [parts[i]], total + parts[i])

    rec(0, [], 0)
    return out


def S_sets(nmax, rmax):
    """a priori rank sets S_1..S_nmax up to rmax (valid for RA-configurations with multiplicities: the recursion of
    Theorem 18 uses only the doubling bound and S_1 = {1, 2, ..})"""
    S = {1: set(range(1, rmax + 1))}
    for n in range(2, nmax + 1):
        S[n] = {r for r in range(1, rmax + 1) if rank_set_profiles(S[n - 1], r)}
    return S


# ---------------------------------------------------------------------------------------------------------
# canonical form of a six-symbol RA-configuration: S_6, translations, optionally duality
# ---------------------------------------------------------------------------------------------------------
def _invariant(rows, cols):
    rset, cset = set(rows), set(cols)
    rs = Counter(tuple(tuple(sorted(d for d, _ in power_columns(R, cset, u))) for u in range(NV)) for R in rows)
    return rs


def row_signature(R, cset):
    return tuple(sorted(tuple(d for d, _ in power_columns(R, cset, u)) for u in range(NV)))


def canonical_form(rows, cols, use_dual=True):
    """minimum over symbol permutations, base rows of minimal signature, and (optionally) duality"""
    best = None
    variants = [(list(rows), list(cols))]
    if use_dual:
        variants.append(dual(rows, cols))
    for rws, cls in variants:
        cset = set(cls)
        sig = {R: row_signature(R, cset) for R in rws}
        smin = min(sig.values())
        bases = [R for R in rws if sig[R] == smin]
        cand = (smin, None)
        if best is not None and cand[0] > best[0]:
            continue
        for B in bases:
            tr = [sub_types(T, B) for T in rws]
            tc = [sub_types(T, B) for T in cls]
            tcs = set(tc)
            base_sig = [tuple(d for d, _ in power_columns(ZERO, tcs, u)) for u in range(NV)]
            for pm in itertools.permutations(range(NV)):
                ps = [None] * NV
                for u in range(NV):
                    ps[pm[u]] = base_sig[u]
                if ps != sorted(ps):
                    continue
                key = (smin, tuple(sorted(perm_type(T, pm) for T in tr)), tuple(sorted(perm_type(T, pm) for T in tc)))
                if best is None or key < best:
                    best = key
    return best


def cfg_line(rows, cols):
    f = lambda T: f"{T[0]} " + " ".join(str(x) for x in T[1])  # noqa: E731
    return f"CFG {len(rows)} " + " ".join("R " + f(T) for T in sorted(rows)) + " " + " ".join("C " + f(T) for T in sorted(cols))


def parse_cfg(line):
    tok = line.split()
    i = tok.index("CFG")
    rank = int(tok[i + 1])
    rows, cols = [], []
    k = i + 2
    while k < len(tok):
        T = (int(tok[k + 1]), canon([int(x) for x in tok[k + 2:k + 8]]))
        (rows if tok[k] == "R" else cols).append(T)
        k += 8
    assert len(rows) == rank and len(cols) == rank
    return rows, cols


# ---------------------------------------------------------------------------------------------------------
# known configurations
# ---------------------------------------------------------------------------------------------------------
def koszul_config(d, syms=range(NV)):
    """type sets of K(d) (rows: even subsets, columns: odd subsets), as in lib/gdlevels.koszul_config; for
    d = (x, 3, 3, 3, 3, 3), x != 3, it has repeats; for d = (3, .., 3) every type occurs twice"""
    rows, cols = [], []
    syms = tuple(syms)
    for k in range(len(syms) + 1):
        for S in itertools.combinations(range(len(syms)), k):
            T = ZERO
            for i in S:
                T = add_e(T, syms[i], -d[i])
            if k % 2 == 0:
                rows.append((T[0] + 6 * (k // 2), T[1]))
            else:
                cols.append((T[0] + 6 * ((k - 1) // 2), T[1]))
    return rows, cols


def describe(rows, cols):
    """cell statistics of a six-symbol RA-configuration"""
    rset, cset = set(rows), set(cols)
    rep = repeats(rows, cols)
    npow = sum(len(power_columns(R, cset, u)) for R in rset for u in range(NV))
    degs = Counter(d for R in rset for u in range(NV) for d, _ in power_columns(R, cset, u))
    return {"rank": len(rows), "row_types": len(rset), "col_types": len(cset), "power_cells": npow,
            "power_degrees": dict(sorted(degs.items())), "row_repeats": sum(1 for x in rep if x[0] == "row"),
            "col_repeats": sum(1 for x in rep if x[0] == "col"),
            "repeat_symbols": sorted({x[2] for x in rep}), "repeat_degree_sets": sorted({x[3] for x in rep}),
            "rows_equal_to_columns": len(rset & cset)}
