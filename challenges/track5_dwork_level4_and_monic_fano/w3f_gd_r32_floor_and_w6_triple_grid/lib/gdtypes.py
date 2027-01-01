#!/usr/bin/env python3
"""gdtypes.py: generator types, isotypic components and type configurations for graded G_D-equivariant matrix
factorisations of the Dwork sextic F_psi = x_0^6 + ... + x_5^6 - 6 psi x_0 ... x_5.

Conventions (identical to gd_equivariant_rank_floor.py of Wave 3):
  * G_D = {diag(zeta^a_i) : sum a_i = 0 mod 6} / scalars, characters = (Z/6)^6 / <(1,...,1)>, stored canonically
    as 6-tuples with first coordinate 0;
  * a generator TYPE is (degree, character).  A row type R = (b, rho) (generator of the even module) and a column
    type K = (a, kappa) (generator of the odd module) give the cell (R, K) whose A-entry lies in the isotypic
    component of rho - kappa in degree b - a, and whose B-entry lies in the component of kappa - rho in degree
    6 - (b - a).  Entries of degree <= 0 vanish (reduced: no units), entries of degree >= 6 on one side force the
    other side to vanish (one-sided cells);
  * a POWER cell of symbol u and degree d in [1,5]: rho - kappa = d e_u, A = x_u^d, B contains x_u^(6-d) (for d = 1
    or 5 the degree-5 side is the two-dimensional Jacobian component span(x_u^5, prod_{l != u} x_l));
  * a PRODX cell of type T (|T| = 2, 3, 4): rho - kappa = e_T in degree |T|, A = x_T, B = x_{T^c};
  * every other pair of nonzero components is ONE-SIDED (the product of the two components is never an invariant
    sextic, see T1 of the rank floor), and contributes only to off-diagonal cancellations.
"""
from __future__ import annotations

import itertools
from functools import lru_cache

NV = 6
MOD = 6


def canon(v):
    """canonical representative of a character vector modulo 6 and modulo (1,...,1)"""
    return tuple((x - v[0]) % MOD for x in v)


def cadd(c1, c2):
    return canon([x + y for x, y in zip(c1, c2)])


def csub(c1, c2):
    return canon([x - y for x, y in zip(c1, c2)])


def cneg(c):
    return canon([-x for x in c])


def e_vec(u, d=1):
    v = [0] * NV
    v[u] = d
    return canon(v)


def e_set(T):
    v = [0] * NV
    for t in T:
        v[t] = 1
    return canon(v)


ZERO = canon([0] * NV)


@lru_cache(maxsize=None)
def monomials(d):
    out = []
    for c in itertools.combinations_with_replacement(range(NV), d):
        e = [0] * NV
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out


@lru_cache(maxsize=None)
def components(d):
    """dict: character -> list of exponent tuples of degree d in that isotypic component"""
    comp = {}
    for m in monomials(d):
        comp.setdefault(canon(m), []).append(m)
    return comp


def component(d, chi):
    if d < 0:
        return []
    return components(d).get(chi, [])


# ----------------------------------------------------------------------------------------------------------
# cells
# ----------------------------------------------------------------------------------------------------------
def cell_kind(R, K):
    """Classify the cell (R, K).  Returns dict with keys: deg (A degree), chi, A (monomials), B (monomials),
    kind in {'power', 'prodx', 'onesidedA', 'onesidedB', 'empty'}, and for power cells 'symbol', and for prodx
    cells 'T'."""
    e = R[0] - K[0]
    chi = csub(R[1], K[1])
    A = component(e, chi) if e >= 1 else []
    B = component(6 - e, cneg(chi)) if 6 - e >= 1 else []
    out = {"deg": e, "chi": chi, "A": A, "B": B}
    if A and B:
        # both sides nonzero: by T1 the product is an invariant sextic: power (one sixth power) or prodx
        if 1 <= e <= 5:
            for u in range(NV):
                if chi == e_vec(u, e):
                    out["kind"] = "power"
                    out["symbol"] = u
                    return out
            for T in itertools.combinations(range(NV), e):
                if chi == e_set(T):
                    out["kind"] = "prodx"
                    out["T"] = T
                    return out
        raise RuntimeError(f"unexpected two-sided cell {R} {K}: {out}")
    if A:
        out["kind"] = "onesidedA"
    elif B:
        out["kind"] = "onesidedB"
    else:
        out["kind"] = "empty"
    return out


def col_type(R, u, d):
    """column type K with (R, K) a power cell of symbol u and degree d"""
    return (R[0] - d, csub(R[1], e_vec(u, d)))


def row_type(K, u, f):
    return (K[0] + f, cadd(K[1], e_vec(u, f)))


# ----------------------------------------------------------------------------------------------------------
# configurations: rows {type: multiplicity}, cols {type: multiplicity}
# ----------------------------------------------------------------------------------------------------------
def row_slack(rows, cols, R, u):
    """(sum of multiplicities of u-power columns of R) - n_R"""
    return sum(cols.get(col_type(R, u, d), 0) for d in range(1, 6)) - rows[R]


def col_slack(rows, cols, K, u):
    return sum(rows.get(row_type(K, u, f), 0) for f in range(1, 6)) - cols[K]


def deficits(rows, cols):
    out = []
    for R in rows:
        for u in range(NV):
            s = row_slack(rows, cols, R, u)
            if s < 0:
                out.append(("row", R, u, -s))
    for K in cols:
        for u in range(NV):
            s = col_slack(rows, cols, K, u)
            if s < 0:
                out.append(("col", K, u, -s))
    return out


def is_complete(rows, cols):
    return not deficits(rows, cols)


def total(d):
    return sum(d.values())


# ----------------------------------------------------------------------------------------------------------
# symmetry and canonical forms
# ----------------------------------------------------------------------------------------------------------
PERMS = list(itertools.permutations(range(NV)))


def perm_char(c, perm):
    v = [0] * NV
    for i in range(NV):
        v[perm[i]] = c[i]
    return canon(v)


def shift_type(T, base):
    """translate so that `base` becomes (0, 0)"""
    return (T[0] - base[0], csub(T[1], base[1]))


def dual_config(rows, cols):
    """the transposed factorisation (B^T, A^T).  The cell (R, K) with A-entry of degree e = b - a and character
    rho - kappa becomes the cell (K', R') with A'-entry B_KR of degree 6 - e and character kappa - rho.  With
    K' = (a + 6, kappa) and R' = (b, rho) one gets b' - a' = a + 6 - b and rho' - kappa' = kappa - rho as required."""
    nrows = {(K[0] + 6, K[1]): m for K, m in cols.items()}
    ncols = {(R[0], R[1]): n for R, n in rows.items()}
    return nrows, ncols


def config_key(rows, cols):
    return (tuple(sorted(rows.items())), tuple(sorted(cols.items())))


def canonical_form(rows, cols, use_dual=True):
    best = None
    variants = [(rows, cols)]
    if use_dual:
        variants.append(dual_config(rows, cols))
    for rws, cls in variants:
        for perm in PERMS:
            prows = {(T[0], perm_char(T[1], perm)): n for T, n in rws.items()}
            pcols = {(T[0], perm_char(T[1], perm)): m for T, m in cls.items()}
            for base in prows:
                srows = {shift_type(T, base): n for T, n in prows.items()}
                scols = {shift_type(T, base): m for T, m in pcols.items()}
                key = config_key(srows, scols)
                if best is None or key < best:
                    best = key
    return best


def config_from_key(key):
    rows = dict(key[0])
    cols = dict(key[1])
    return rows, cols


# ----------------------------------------------------------------------------------------------------------
# analysis helpers
# ----------------------------------------------------------------------------------------------------------
def power_cells(rows, cols):
    """list of (R, K, symbol, degree) over all potential power cells"""
    out = []
    for R in rows:
        for K in cols:
            e = R[0] - K[0]
            if 1 <= e <= 5:
                chi = csub(R[1], K[1])
                for u in range(NV):
                    if chi == e_vec(u, e):
                        out.append((R, K, u, e))
                        break
    return out


def prodx_cells(rows, cols):
    out = []
    for R in rows:
        for K in cols:
            e = R[0] - K[0]
            if 2 <= e <= 4:
                chi = csub(R[1], K[1])
                for T in itertools.combinations(range(NV), e):
                    if chi == e_set(T):
                        out.append((R, K, T))
                        break
    return out


def jacobian_cells(rows, cols):
    return [(R, K, u, e) for (R, K, u, e) in power_cells(rows, cols) if e in (1, 5)]


def has_prodx_everywhere(rows, cols):
    """necessary for psi != 0: every row type and every column type meets a Jacobian or prodx cell"""
    J = jacobian_cells(rows, cols)
    P = prodx_cells(rows, cols)
    rowsok = {R: False for R in rows}
    colsok = {K: False for K in cols}
    for (R, K, *_) in J + P:
        rowsok[R] = True
        colsok[K] = True
    return all(rowsok.values()) and all(colsok.values()), rowsok, colsok


def describe(rows, cols):
    pc = power_cells(rows, cols)
    degs = sorted({e for (_, _, _, e) in pc})
    return {"n_row_types": len(rows), "n_col_types": len(cols), "rank": total(rows), "rank_cols": total(cols),
            "row_mults": sorted(rows.values()), "col_mults": sorted(cols.values()),
            "n_power_cells": len(pc), "power_degrees": degs, "n_jacobian": len(jacobian_cells(rows, cols)),
            "n_prodx": len(prodx_cells(rows, cols)), "prodx_everywhere": has_prodx_everywhere(rows, cols)[0]}
