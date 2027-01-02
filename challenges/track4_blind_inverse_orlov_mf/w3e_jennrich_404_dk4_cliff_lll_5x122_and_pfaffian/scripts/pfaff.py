#!/usr/bin/env python3
"""pfaff.py: the 5 x 5 skew Pfaffian surface atom and its rank 6 matrix factorization.

Buchsbaum-Eisenbud.  For a 5 x 5 skew symmetric matrix M of linear forms the five signed 4 x 4
Pfaffians q_i = (-1)^i Pf(M with row and column i removed) are quadrics with M q = 0, and for
general M they generate the ideal of a smooth quintic del Pezzo surface Z in P^5 with resolution

        0 -> S(-5) -> S(-3)^5 --M--> S(-2)^5 --q--> S -> S / I_Z -> 0 .

A sextic F lies in I_Z exactly when F = sum_i c_i q_i with quartics c_i.  Bordering M by the column
v = c (up to the signs fixed below) gives the 6 x 6 skew matrix N = [[M, v], [-v^T, 0]] with
Pf(N) = F, and the Pfaffian adjugate N^# (entries +- Pf of the 4 x 4 principal minors) satisfies

        N N^#  =  N^# N  =  Pf(N) I_6  =  F I_6 .

Entry degrees: N has 1 on the M block and 4 on the border; N^# has 5 on the M block and 2 on the
border, so the factorization is reduced with a consistent Z grading and no entry of degree 0 or 6.

Blind recovery.  From the 5 dimensional space of quadrics Ann(P_Z)_2 a basis q' = P q is known but
not M.  The linear syzygies of q' form a 5 dimensional space of rows of M P^{-1}, and the unique (up
to scalar) combination C of those rows that is skew symmetric is C = P^{-T} M P^{-1}, by one linear
solve in 25 unknowns.  Its Pfaffians span the same space of quadrics, and F = sum c_i Pf_i(C) gives
the border.
"""
from __future__ import annotations

import itertools

import numpy as np

from hlib import (monomials, nullspace_right, padd, pclean, pdeg, pmul, poly_of, pscale,
                  rank_mod, row_space, vec_of)
from w3lib import solve_multipliers


def _pf4(M, a, b, c, d, p):
    """Pfaffian of the 4 x 4 principal submatrix on indices a < b < c < d."""
    t1 = pmul(M[a][b], M[c][d], p)
    t2 = pmul(M[a][c], M[b][d], p)
    t3 = pmul(M[a][d], M[b][c], p)
    return padd(padd(t1, t2, p, p - 1), t3, p)


def pf_vector5(M, p):
    """q_i = (-1)^i Pf(M minus row/col i), so that M q = 0 for skew M."""
    out = []
    for i in range(5):
        idx = [j for j in range(5) if j != i]
        f = _pf4(M, *idx, p)
        out.append(f if i % 2 == 0 else pscale(f, p - 1, p))
    return out


def pf6(N, p):
    """Pfaffian of a 6 x 6 skew matrix by expansion along the first row."""
    acc: dict = {}
    for j in range(1, 6):
        rest = [k for k in range(1, 6) if k != j]
        sub = _pf4(N, *rest, p)
        term = pmul(N[0][j], sub, p)
        acc = padd(acc, term, p, 1 if j % 2 == 1 else p - 1)
    return acc


def pf_adjugate6(N, p):
    """B with N B = Pf(N) I: B[i][j] = (-1)^(i+j) Pf(N minus {i, j}) for i < j, skew."""
    B = [[{} for _ in range(6)] for _ in range(6)]
    for i, j in itertools.combinations(range(6), 2):
        rest = [k for k in range(6) if k not in (i, j)]
        f = _pf4(N, *rest, p)
        s = 1 if (i + j) % 2 == 0 else p - 1
        B[i][j] = pscale(f, s, p)
        B[j][i] = pscale(f, (p - s) % p, p)
    return B


def random_skew_linear(rng, p, density: float = 1.0):
    M = [[{} for _ in range(5)] for _ in range(5)]
    for i, j in itertools.combinations(range(5), 2):
        f = {}
        for v in range(6):
            if rng.random() < density:
                c = rng.randrange(p)
                if c:
                    e = [0] * 6
                    e[v] = 1
                    f[tuple(e)] = c
        M[i][j] = f
        M[j][i] = pscale(f, p - 1, p)
    return M


def border(M, F, p):
    """N = [[M, v], [-v^T, 0]] with Pf(N) = F, or None when F is not in the Pfaffian ideal."""
    q = pf_vector5(M, p)
    c = solve_multipliers(q, F, 6, p)
    if c is None:
        return None
    for sgn in (1, p - 1):
        N = [[M[i][j] if i < 5 and j < 5 else {} for j in range(6)] for i in range(6)]
        for i in range(5):
            # the expansion of Pf(N) along the last row carries (-1)^i, matching the signs of q
            N[i][5] = pscale(c[i], sgn, p)
            N[5][i] = pscale(c[i], (p - sgn) % p, p)
        if pclean(pf6(N, p), p) == pclean(F, p):
            return N
    return None


def pfaffian_mf(N, p):
    return N, pf_adjugate6(N, p)


def mf_entry_degrees(A, B):
    degs = set()
    for M in (A, B):
        for row in M:
            for f in row:
                if f:
                    degs.add(pdeg(f))
    return sorted(degs)


# ---------------------------------------------------------------------------------------
# blind recovery of the skew matrix from the quadrics
# ---------------------------------------------------------------------------------------
def linear_syzygies(qs, p):
    """Basis of {(a_1..a_5) in S_1^5 : sum a_j q_j = 0}, each as a list of 5 linear forms."""
    cols, lab = [], []
    for j, q in enumerate(qs):
        for v in range(6):
            e = [0] * 6
            e[v] = 1
            cols.append(vec_of(pmul(q, {tuple(e): 1}, p), 3, p))
            lab.append((j, v))
    A = np.array(cols, dtype=np.int64).T % p             # 56 x 30
    K = nullspace_right(A, p)
    out = []
    for k in K:
        row = [dict() for _ in qs]
        for val, (j, v) in zip(k, lab):
            if int(val) % p:
                e = [0] * 6
                e[v] = 1
                row[j][tuple(e)] = int(val) % p
        out.append(row)
    return out


def skew_from_syzygies(syz, p):
    """The skew symmetric combination C = sum_r x_r syz_r (as a 5 x 5 matrix of linear forms)."""
    n = len(syz)
    # unknown coefficient matrix X (5 x n): row i of C = sum_r X[i, r] syz[r]
    eqs = []
    for i in range(5):
        for j in range(i, 5):
            for v in range(6):
                e = [0] * 6
                e[v] = 1
                mon = tuple(e)
                row = np.zeros(5 * n, dtype=np.int64)
                for r in range(n):
                    row[i * n + r] = (row[i * n + r] + syz[r][j].get(mon, 0)) % p
                    if i != j:
                        row[j * n + r] = (row[j * n + r] + syz[r][i].get(mon, 0)) % p
                eqs.append(row)
    K = nullspace_right(np.array(eqs, dtype=np.int64) % p, p)
    if K.shape[0] != 1:
        return None, int(K.shape[0])
    X = K[0].reshape(5, n)
    C = [[{} for _ in range(5)] for _ in range(5)]
    for i in range(5):
        for j in range(5):
            acc: dict = {}
            for r in range(n):
                c = int(X[i, r]) % p
                if c and syz[r][j]:
                    acc = padd(acc, pscale(syz[r][j], c, p), p)
            C[i][j] = acc
    return C, 1


def pfaffian_atom_from_quadrics(F, qs, p):
    """Blind: from a 5 dimensional space of quadrics to the rank 6 Pfaffian factorization of F."""
    if len(qs) != 5 or any(pdeg(q) != 2 for q in qs):
        return None, {"reject": "not five quadrics"}
    syz = linear_syzygies(qs, p)
    info = {"linear_syzygies": len(syz)}
    if len(syz) != 5:
        info["reject"] = "linear syzygy space is not 5 dimensional"
        return None, info
    C, nsol = skew_from_syzygies(syz, p)
    info["skew_solutions"] = nsol
    if C is None:
        info["reject"] = "no unique skew combination"
        return None, info
    q = pf_vector5(C, p)
    same = rank_mod(np.array([vec_of(f, 2, p) for f in list(q) + list(qs)], dtype=np.int64), p)
    info["pfaffians_span_rank"] = int(same)
    if same != 5:
        info["reject"] = "Pfaffians of the skew combination do not span the quadrics"
        return None, info
    N = border(C, F, p)
    if N is None:
        info["reject"] = "F is not in the Pfaffian ideal"
        return None, info
    A, B = pfaffian_mf(N, p)
    from hlib import check_mf
    if not check_mf(A, B, F, p):
        info["reject"] = "N N^# != F I_6"
        return None, info
    info["entry_degrees"] = mf_entry_degrees(A, B)
    return {"M": C, "N": N, "A": A, "B": B, "quadrics": q}, info


def random_skew_graded(e2, rng, p):
    """5 x 5 skew matrix with M_ij a random form of degree (e2_i + e2_j) / 2, e2 = twice the
    weights, so that the Pfaffian generators have degrees (sum(e2) - e2_i) / 2."""
    from hlib import rand_form
    M = [[{} for _ in range(5)] for _ in range(5)]
    for i, j in itertools.combinations(range(5), 2):
        d = (e2[i] + e2[j]) // 2
        f = rand_form(d, p, rng)
        M[i][j] = f
        M[j][i] = pscale(f, p - 1, p)
    return M


def pfaffian_hilbert(e2, d: int) -> int:
    """H_Z(d) from the self dual Buchsbaum-Eisenbud resolution with weights e2 / 2."""
    from math import comb

    def C(n):
        return comb(n + 5, 5) if n >= 0 else 0
    E2 = sum(e2)
    g = [(E2 - x) // 2 for x in e2]
    s = E2
    return C(d) - sum(C(d - x) for x in g) + sum(C(d - (s - x)) for x in g) - C(d - s)
