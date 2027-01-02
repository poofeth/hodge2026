#!/usr/bin/env python3
"""kummer32.py: the rank-32 (16 + 16) extensions of the Kummer (16, 6, 2) biplane.

Kummer configuration (Wave 3): rows R_i = (3, rho_i), columns K_j = (0, kappa_j), power cells of degree 3 on the
incidences of the biplane, symbol s(i, j).  In subset language rho_i = 3 e_S with |S| odd, kappa_j = 3 e_S' with
|S'| even (subsets of {0..5} modulo complement), incident iff S' = S + {v}; the incidence graph is the folded
6-cube.

Extension data: every Kummer row i receives exactly one new column K'_i = R_i - e_T(i) (a Jacobian cell for
|T| = 1, 5, a prodx cell for |T| = 2, 3, 4) and every Kummer column j exactly one new row R'_j = K_j + e_T'(j)
(REPORT_W3B, Theorem 4).  `admissible_assignments` enumerates all (T, T') for which every new row and column has a
power cell for each of the six symbols; the answer is the 62 CONSTANT assignments T(i) = U, T'(j) = complement(U).
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from gdtypes import NV, ZERO, cadd, csub, e_set, e_vec  # noqa: E402

FULL = frozenset(range(NV))
OPTS = [frozenset(T) for k in range(1, NV) for T in itertools.combinations(range(NV), k)]


def load_biplane():
    b = json.load(open(ROOT / "data" / "biplane16_search.json"))["biplanes"][0]
    return b["symbols"], b["alpha_exponents_mod_2^s"], b["minimal_2_power_for_coefficients"]


def kummer_types(sym=None):
    if sym is None:
        sym = load_biplane()[0]
    rho, kappa = {}, {0: ZERO}
    cells = {(i, j): e_vec(sym[i][j], 3) for i in range(16) for j in range(16) if sym[i][j] >= 0}
    changed = True
    while changed:
        changed = False
        for (i, j), c in cells.items():
            if j in kappa and i not in rho:
                rho[i] = cadd(kappa[j], c)
                changed = True
            elif i in rho and j not in kappa:
                kappa[j] = csub(rho[i], c)
                changed = True
    assert len(rho) == 16 and len(kappa) == 16
    return [(3, rho[i]) for i in range(16)], [(0, kappa[j]) for j in range(16)]


def new_col(R, T):
    T = tuple(sorted(T))
    return (R[0] - len(T), csub(R[1], e_set(T)))


def new_row(K, T):
    T = tuple(sorted(T))
    return (K[0] + len(T), cadd(K[1], e_set(T)))


def power_symbol(R, K):
    e = R[0] - K[0]
    if 1 <= e <= 5:
        chi = csub(R[1], K[1])
        for u in range(NV):
            if chi == e_vec(u, e):
                return (u, e)
    return None


def extension_config(Trow, Tcol, sym=None):
    """rows = 16 Kummer rows + 16 new rows (one per Kummer column), cols = 16 Kummer cols + 16 new cols"""
    rows, cols = kummer_types(sym)
    newcols = [new_col(rows[i], Trow[i]) for i in range(16)]
    newrows = [new_row(cols[j], Tcol[j]) for j in range(16)]
    return rows + newrows, cols + newcols


def constant_config(U, sym=None):
    U = frozenset(U)
    return extension_config([U] * 16, [FULL - U] * 16, sym)


def coverage_defects(rws, cls):
    """list of (kind, index, symbol) for generators lacking a power cell of that symbol"""
    out = []
    r = len(rws)
    rs = [set() for _ in range(r)]
    cs = [set() for _ in range(r)]
    for i, R in enumerate(rws):
        for j, K in enumerate(cls):
            ps = power_symbol(R, K)
            if ps:
                rs[i].add(ps[0])
                cs[j].add(ps[0])
    for i in range(r):
        for u in range(NV):
            if u not in rs[i]:
                out.append(("row", i, u))
            if u not in cs[i]:
                out.append(("col", i, u))
    return out


def power_tables(sym=None):
    """brute force tables used by the CSP:
       jac_row[i][T]  = symbol u if the Kummer row i has a power cell with its own new column R_i - e_T (|T| in {1,5});
       jac_col[j][T'] = same for the Kummer column j and its own new row;
       cross[(i, T, j, T')] = (symbol, degree) of the power cell between the new row of column j and the new column
       of row i (present only for incident (i, j)); and the statistics certifying that no other Kummer generator has
       a power cell with a new generator."""
    if sym is None:
        sym = load_biplane()[0]
    rows, cols = kummer_types(sym)
    stats = {"kummer_row_x_new_col_other_index": 0, "new_row_x_kummer_col_other_index": 0, "cross_non_incident": 0,
             "cross_symbol_mismatch": 0, "cross_total": 0}
    jac_row = [dict() for _ in range(16)]
    jac_col = [dict() for _ in range(16)]
    NC = {(i, T): new_col(rows[i], T) for i in range(16) for T in OPTS}
    NR = {(j, T): new_row(cols[j], T) for j in range(16) for T in OPTS}
    for (i, T), K in NC.items():
        for ip in range(16):
            ps = power_symbol(rows[ip], K)
            if ps:
                if ip == i:
                    jac_row[i][T] = ps[0]
                else:
                    stats["kummer_row_x_new_col_other_index"] += 1
    for (j, T), R in NR.items():
        for jp in range(16):
            ps = power_symbol(R, cols[jp])
            if ps:
                if jp == j:
                    jac_col[j][T] = ps[0]
                else:
                    stats["new_row_x_kummer_col_other_index"] += 1
    cross = {}
    for (j, Tp), R in NR.items():
        for (i, T), K in NC.items():
            ps = power_symbol(R, K)
            if ps:
                stats["cross_total"] += 1
                if sym[i][j] < 0:
                    stats["cross_non_incident"] += 1
                elif sym[i][j] != ps[0]:
                    stats["cross_symbol_mismatch"] += 1
                cross[(i, T, j, Tp)] = ps
    stats["distinct_new_col_types"] = len(set(NC.values()))
    stats["distinct_new_row_types"] = len(set(NR.values()))
    stats["new_types_equal_to_kummer_types"] = sum(1 for v in NC.values() if v in cols) + sum(1 for v in NR.values() if v in rows)
    return jac_row, jac_col, cross, stats


def admissible_assignments(sym=None, tables=None):
    """all (Trow, Tcol) such that every new column and every new row has a power cell for each symbol.
    For the incident pair (i, j) with symbol v the only possible suppliers are the cross cell and the own Jacobian
    cell, so the condition is an edge condition on the folded 6-cube (tables certify this exhaustively)."""
    if sym is None:
        sym = load_biplane()[0]
    jac_row, jac_col, cross, stats = tables or power_tables(sym)
    adj = {}
    for i in range(16):
        for j in range(16):
            v = sym[i][j]
            if v >= 0:
                adj.setdefault(("r", i), []).append((("c", j), v))
                adj.setdefault(("c", j), []).append((("r", i), v))

    def edge_ok(i, T, j, Tp, v):
        ps = cross.get((i, T, j, Tp))
        if ps is not None and ps[0] == v:
            return True
        return jac_row[i].get(T) == v and jac_col[j].get(Tp) == v

    order = [("r", 0)]
    seen = {("r", 0)}
    k = 0
    while k < len(order):
        x = order[k]
        k += 1
        for (y, v) in adj[x]:
            if y not in seen:
                seen.add(y)
                order.append(y)
    sols = []
    assign = {}
    nodes = [0]

    def rec(pos):
        nodes[0] += 1
        if pos == 32:
            sols.append(([assign[("r", i)] for i in range(16)], [assign[("c", j)] for j in range(16)]))
            return
        x = order[pos]
        for T in OPTS:
            good = True
            for (y, v) in adj[x]:
                if y in assign:
                    if x[0] == "r":
                        good = edge_ok(x[1], T, y[1], assign[y], v)
                    else:
                        good = edge_ok(y[1], assign[y], x[1], T, v)
                    if not good:
                        break
            if good:
                assign[x] = T
                rec(pos + 1)
                del assign[x]

    rec(0)
    return sols, nodes[0], stats


# ----------------------------------------------------------------------------------------------------------
# explicit factorisations over F_p
# ----------------------------------------------------------------------------------------------------------
def primitive_root(p):
    fac = {f for f in range(2, p) if (p - 1) % f == 0 and all(f % d for d in range(2, int(f ** 0.5) + 1))}
    return next(a for a in range(2, p) if all(pow(a, (p - 1) // q, p) != 1 for q in fac))


def kummer_alpha(p, sym=None, xs=None, s=None):
    """alpha_ij (fourth roots of unity in F_p, p = 1 mod 4) of the rank-16 Fermat factorisation of Wave 3"""
    if sym is None:
        sym, xs, s = load_biplane()
    assert (p - 1) % (1 << s) == 0
    g = primitive_root(p)
    step = (p - 1) >> s
    return {(i, j): pow(g, (xs[i][j] * step) % (p - 1), p) for i in range(16) for j in range(16) if sym[i][j] >= 0}


def mono(u, d):
    m = [0] * NV
    m[u] = d
    return tuple(m)


def xset(T):
    return tuple(1 if a in T else 0 for a in range(NV))


def tensor_solution(U, p, psi_num, sym=None, alpha=None):
    """Q_Kummer (x) (x_U, -6 psi x_{U^c}): A = [[A_0, x_U], [x_{U^c}, beta/(6 psi)]], B = [[B_0, -6 psi x_U],
    [-6 psi x_{U^c}, 6 psi alpha]] in the ordering rows = Kummer rows + new rows, cols = Kummer cols + new cols."""
    if sym is None:
        sym = load_biplane()[0]
    if alpha is None:
        alpha = kummer_alpha(p)
    U = frozenset(U)
    Uc = FULL - U
    s6 = (6 * psi_num) % p
    s6inv = pow(s6, p - 2, p)
    A = [[{} for _ in range(32)] for _ in range(32)]
    B = [[{} for _ in range(32)] for _ in range(32)]
    for (i, j), a in alpha.items():
        v = sym[i][j]
        ainv = pow(a, p - 2, p)
        A[i][j] = {mono(v, 3): a}
        B[j][i] = {mono(v, 3): ainv}
        # new row 16 + j, new column 16 + i
        A[16 + j][16 + i] = {mono(v, 3): (ainv * s6inv) % p}
        B[16 + i][16 + j] = {mono(v, 3): (s6 * a) % p}
    for i in range(16):
        A[i][16 + i] = {xset(U): 1}
        B[16 + i][i] = {xset(Uc): (-s6) % p}
    for j in range(16):
        A[16 + j][j] = {xset(Uc): 1}
        B[j][16 + j] = {xset(U): (-s6) % p}
    return A, B


def jacobian_koszul_solution(u, p, psi_num, sym=None, alpha=None):
    """second branch on the type configuration U = {u}: (rank-16 degree-3 factorisation of sum_{v != u} x_v^6 on the
    Kummer cells of symbols != u) tensor (x_u, x_u^5 - 6 psi P_u).  Same row and column types as constant_config({u})."""
    if sym is None:
        sym = load_biplane()[0]
    if alpha is None:
        alpha = kummer_alpha(p)
    s6 = (6 * psi_num) % p
    Pu = xset(FULL - {u})
    A = [[{} for _ in range(32)] for _ in range(32)]
    B = [[{} for _ in range(32)] for _ in range(32)]
    for (i, j), a in alpha.items():
        v = sym[i][j]
        if v == u:
            continue
        ainv = pow(a, p - 2, p)
        A[i][j] = {mono(v, 3): a}
        B[j][i] = {mono(v, 3): ainv}
        A[16 + j][16 + i] = {mono(v, 3): (-ainv) % p}
        B[16 + i][16 + j] = {mono(v, 3): (-a) % p}
    quint = {mono(u, 5): 1, Pu: (-s6) % p}
    for i in range(16):
        A[i][16 + i] = {mono(u, 1): 1}
        B[16 + i][i] = dict(quint)
    for j in range(16):
        A[16 + j][j] = dict(quint)
        B[j][16 + j] = {mono(u, 1): 1}
    return A, B


# ----------------------------------------------------------------------------------------------------------
# toric structure of the Kummer block: rectangles, gauge lattice, Smith invariants, the |U| = 2 family
# ----------------------------------------------------------------------------------------------------------
def kummer_cells(sym=None):
    if sym is None:
        sym = load_biplane()[0]
    cells = [(i, j) for i in range(16) for j in range(16) if sym[i][j] >= 0]
    return cells, {c: t for t, c in enumerate(cells)}


def rectangles(sym=None):
    """the 120 two-cycle rectangles: (exponent vector on the 96 cells, symbol pair, (i, k, j, j'))"""
    if sym is None:
        sym = load_biplane()[0]
    cells, idx = kummer_cells(sym)
    nbr = [[j for j in range(16) if sym[i][j] >= 0] for i in range(16)]
    out = []
    for i in range(16):
        for k in range(i + 1, 16):
            j, jp = sorted(set(nbr[i]) & set(nbr[k]))
            v = [0] * 96
            v[idx[(i, j)]] += 1
            v[idx[(k, jp)]] += 1
            v[idx[(i, jp)]] -= 1
            v[idx[(k, j)]] -= 1
            out.append((v, frozenset([sym[i][j], sym[i][jp]]), (i, k, j, jp)))
    return out


def gauge_lattice(sym=None):
    if sym is None:
        sym = load_biplane()[0]
    cells, idx = kummer_cells(sym)
    out = []
    for i in range(16):
        v = [0] * 96
        for j in range(16):
            if sym[i][j] >= 0:
                v[idx[(i, j)]] = 1
        out.append(v)
    for j in range(16):
        v = [0] * 96
        for i in range(16):
            if sym[i][j] >= 0:
                v[idx[(i, j)]] = -1
        out.append(v)
    return out


def snf_invariants(M):
    """nonzero Smith normal form invariants of an integer matrix (elementary row and column operations)"""
    A = [list(row) for row in M]
    if not A:
        return []
    m, n = len(A), len(A[0])
    inv = []
    top = 0
    for col in range(n):
        if top >= m:
            break
        while True:
            piv = None
            for i in range(top, m):
                for j in range(col, n):
                    if A[i][j] != 0 and (piv is None or abs(A[i][j]) < abs(A[piv[0]][piv[1]])):
                        piv = (i, j)
            if piv is None:
                return inv
            i, j = piv
            A[top], A[i] = A[i], A[top]
            for row in A:
                row[col], row[j] = row[j], row[col]
            pv = A[top][col]
            done = True
            for i in range(top + 1, m):
                if A[i][col] != 0:
                    q = A[i][col] // pv
                    A[i] = [a - q * b for a, b in zip(A[i], A[top])]
                    if A[i][col] != 0:
                        done = False
            for j in range(col + 1, n):
                if A[top][j] != 0:
                    q = A[top][j] // pv
                    for row in A:
                        row[j] -= q * row[col]
                    if A[top][j] != 0:
                        done = False
            if not done:
                continue
            bad = None
            for i in range(top + 1, m):
                for j in range(col + 1, n):
                    if A[i][j] % pv:
                        bad = i
                        break
                if bad is not None:
                    break
            if bad is None:
                inv.append(abs(pv))
                top += 1
                break
            A[top] = [a + b for a, b in zip(A[top], A[bad])]
    return inv


def int_nullspace(M):
    """primitive integer basis vectors of the rational kernel of an integer matrix (exact Fraction RREF)"""
    from fractions import Fraction
    from math import gcd
    A = [[Fraction(x) for x in row] for row in M]
    m, n = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        sel = next((i for i in range(r, m) if A[i][c] != 0), None)
        if sel is None:
            continue
        A[r], A[sel] = A[sel], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in set(piv)]
    out = []
    for fc in free:
        v = [Fraction(0)] * n
        v[fc] = Fraction(1)
        for i, c in enumerate(piv):
            v[c] = -A[i][fc]
        den = 1
        for x in v:
            den = den * x.denominator // gcd(den, x.denominator)
        w = [int(x * den) for x in v]
        g = 0
        for x in w:
            g = gcd(g, abs(x))
        out.append([x // g for x in w])
    return out


def n2_direction(U, sym=None):
    """integer exponent vector w on the 96 Kummer cells with <E, w> = 0 on the 112 rectangles of type != U and
    <E, w> = +-2 on the 8 rectangles of type U (the unique non-gauge direction, |U| = 2)"""
    U = frozenset(U)
    assert len(U) == 2
    rect = rectangles(sym)
    EU = [r[0] for r in rect if r[1] != U]
    Urect = [r for r in rect if r[1] == U]
    for v in int_nullspace(EU):
        pair = [sum(a * b for a, b in zip(r[0], v)) for r in Urect]
        if any(pair):
            return v, pair
    raise RuntimeError("no non-gauge direction found")


def n2_family_solution(U, tau, p, psi_num, sym=None, alphaK=None, w=None):
    """|U| = 2: alpha = alpha_Kummer * tau^w on the Kummer block, e and g cells x_a^2 x_b^2 switched on by (E2);
    tau = 1 is the tensor product.  Returns (A, B, n_e_nonzero, n_g_nonzero)."""
    if sym is None:
        sym = load_biplane()[0]
    if alphaK is None:
        alphaK = kummer_alpha(p)
    U = frozenset(U)
    a_, b_ = sorted(U)
    if w is None:
        w = n2_direction(U, sym)[0]
    cells, idx = kummer_cells(sym)
    s6 = (6 * psi_num) % p
    inv = lambda x: pow(x, p - 2, p)  # noqa: E731
    alpha = {c: alphaK[c] * pow(tau, w[idx[c]] % (p - 1), p) % p for c in cells}
    sig_r, sig_c = {}, {}
    for (_, kind, (i, k, j, jp)) in rectangles(sym):
        if kind == U:
            sig_r[i], sig_r[k], sig_c[j], sig_c[jp] = k, i, jp, j
    A = [[{} for _ in range(32)] for _ in range(32)]
    B = [[{} for _ in range(32)] for _ in range(32)]
    for (i, j) in cells:
        v = sym[i][j]
        al = alpha[(i, j)]
        A[i][j] = {mono(v, 3): al}
        B[j][i] = {mono(v, 3): inv(al)}
        A[16 + j][16 + i] = {mono(v, 3): inv(al) * inv(s6) % p}
        B[16 + i][16 + j] = {mono(v, 3): s6 * al % p}
    Uc = FULL - U
    m22 = [0] * NV
    m22[a_] = 2
    m22[b_] = 2
    m22 = tuple(m22)
    ne = ng = 0
    for i in range(16):
        k = sig_r[i]
        ja = next(j for j in range(16) if sym[i][j] == a_)
        jb = next(j for j in range(16) if sym[i][j] == b_)
        e = (-(alpha[(i, ja)] * inv(alpha[(k, ja)]) + alpha[(i, jb)] * inv(alpha[(k, jb)]))) % p
        A[i][16 + i] = {xset(U): 1}
        B[16 + i][i] = {xset(Uc): (-s6) % p}
        if e:
            B[16 + i][k] = {m22: e}
            ne += 1
    for j in range(16):
        jp = sig_c[j]
        ia = next(i for i in range(16) if sym[i][j] == a_)
        ib = next(i for i in range(16) if sym[i][j] == b_)
        g = ((alpha[(ia, jp)] * inv(alpha[(ia, j)]) + alpha[(ib, jp)] * inv(alpha[(ib, j)])) * inv(s6)) % p
        A[16 + j][j] = {xset(Uc): 1}
        B[j][16 + j] = {xset(U): (-s6) % p}
        if g:
            A[16 + j][jp] = {m22: g}
            ng += 1
    return A, B, ne, ng


def transpose_dual(A, B):
    """(A, B) -> (B^T, A^T): the transposed factorisation; it lives on gdtypes.dual_config(rows, cols)"""
    r = len(A)
    return [[B[j][i] for j in range(r)] for i in range(r)], [[A[j][i] for j in range(r)] for i in range(r)]


def automorphism_dimension(rows, cols):
    """dimension of the group of graded equivariant automorphisms of the two free modules modulo the common scalar:
    sum over ordered pairs of generators (X, Y) of one side of dim component(X - Y) (degree >= 0).  Returns
    (dimension, number of unipotent generators)."""
    from gdtypes import component
    tot, uni = 0, 0
    for L in (rows, cols):
        for i, X in enumerate(L):
            for k, Y in enumerate(L):
                d = X[0] - Y[0]
                if d < 0:
                    continue
                n = len(component(d, csub(X[1], Y[1])))
                tot += n
                if i != k:
                    uni += n
    return tot - 1, uni
