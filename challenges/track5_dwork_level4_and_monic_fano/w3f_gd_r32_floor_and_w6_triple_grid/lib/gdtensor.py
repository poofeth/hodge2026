#!/usr/bin/env python3
"""gdtensor.py: explicit graded G_D-equivariant matrix factorisations of the Dwork sextic on tensor-type
configurations (3-cycle in two variables) x (generalised Koszul in four variables), over F_p, and their
coefficient-level analysis (Wave 3e, Task 1).

Polynomials are dicts {exponent 6-tuple: coefficient mod p}; matrices are lists of lists of such dicts; A maps the
column generators to the row generators, B back, A B = B A = F I.

Constructions
  rank_one(p, v, d, c=0)       (x_v^d, x_v^(6-d)) with the Jacobian deformation c P_v on the degree-5 side
                               (c != 0 needs d in {1, 5}): a factorisation of x_v^6 + c x_0...x_5
  cycle3(p, dx, fy, alpha=0)   the cyclic 3 x 3 matrix with x_0^(dx_i) on the diagonal and x_1^(fy_i) on the
                               superdiagonal, B = adj(A): a factorisation of x_0^6 + x_1^6; with alpha != 0 and an
                               index i such that dx_i = 1 and fy_(i+1) = 1, the entry -alpha x_2 x_3 x_4 x_5 at the
                               position (i+2, i+1) gives x_0^6 + x_1^6 + alpha x_0...x_5 (a prodx cell of type
                               {2,3,4,5})
  tensor_mf(p, X, Y)           tensor product of factorisations of f and g: a factorisation of f + g of rank
                               2 rank(X) rank(Y), with generator types in the order of gdenum_ss_ref.tensor_config
  tensor_solution(p, dx, fy, kd, psi, split)
                               cycle3 x rank_one(2) x ... x rank_one(5) with the coefficient -6 psi of prod x split
                               between the admissible sources (`split`: dict source -> weight, sources 'cycle',
                               2, 3, 4, 5), together with its type configuration (rows, cols)
Analysis
  analyse(p, A, B, rows, cols, psi)   A B = B A = F_psi I, first-order deformation along psi (lib/gddeform.py),
                               tangent dimension of the solution variety at fixed psi, dimension of the gauge orbit
                               (all graded equivariant automorphisms, unipotent ones included), Kapustin-Li class
                               (C++ kernel via lib/hlib.py) and lam_psi (lib/dwork_kl.py)
"""
from __future__ import annotations

import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from dwork_kl import Fp, adj3, check_mf, dwork_F, lam_psi, pmul, padd, pscale  # noqa: E402
from gdtypes import NV, ZERO, cadd, cneg, component, csub  # noqa: E402
import gdenum_ref as G  # noqa: E402
import gdenum_ss_ref as SS  # noqa: E402

PROD = (1,) * NV


def mono(u, d):
    m = [0] * NV
    m[u] = d
    return tuple(m)


def pvar_pow(u, d, c=1, p=None):
    return {mono(u, d): c % p if p else c}


def P_without(u):
    return tuple(0 if a == u else 1 for a in range(NV))


# ----------------------------------------------------------------------------------------------------------
# factors: each returns (A, B, rows, cols)
# ----------------------------------------------------------------------------------------------------------
def rank_one(p, v, d, c=0):
    """row type (0, 0), column type -d e_v; A = x_v^d (+ c P_v if d = 5), B = x_v^(6-d) (+ c P_v if d = 1)"""
    assert 1 <= d <= 5 and (c % p == 0 or d in (1, 5))
    a = {mono(v, d): 1}
    b = {mono(v, 6 - d): 1}
    if c % p:
        if d == 1:
            b[P_without(v)] = c % p
        else:
            a[P_without(v)] = c % p
    rows = [(0, ZERO)]
    cols = [G.add_e((0, ZERO), v, -d)]
    return [[a]], [[b]], rows, cols


def cycle3(p, dx, fy, alpha=0):
    """3-cycle in (x_0, x_1); types as in gdenum_ss_ref.cycle_config(0, 1, dx, fy)"""
    R = Fp(p)
    assert len(dx) == 3 and len(fy) == 3 and sum(dx) == 6 and sum(fy) == 6
    A = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        A[i][i] = {mono(0, dx[i]): 1}
        A[i][(i + 1) % 3] = {mono(1, fy[i]): 1}
    if alpha % p:
        idx = [i for i in range(3) if dx[i] == 1 and fy[(i + 1) % 3] == 1]
        assert idx, "this cycle has no single-entry deformation (needs dx_i = 1 and fy_(i+1) = 1)"
        i = idx[0]
        A[(i + 2) % 3][(i + 1) % 3] = {(0, 0, 1, 1, 1, 1): (-alpha) % p}
    B = adj3(R, A)
    rows, cols = SS.cycle_config(0, 1, tuple(dx), tuple(fy))
    return A, B, rows, cols


def cycle3_deformable(dx, fy):
    return any(dx[i] == 1 and fy[(i + 1) % 3] == 1 for i in range(3))


def tensor_mf(p, X, Y):
    """X = (A1, B1, rows1, cols1), Y = (A2, B2, rows2, cols2).  Rows: (R, R') then (K, K') + 6; columns: (K, R') then
    (R, K').  A = [[A1 x 1, 1 x A2], [-1 x B2, B1 x 1]], B = [[B1 x 1, -1 x A2], [1 x B2, A1 x 1]]."""
    A1, B1, r1, k1 = X
    A2, B2, r2, k2 = Y
    n1, n2 = len(A1), len(A2)
    n = 2 * n1 * n2
    A = [[{} for _ in range(n)] for _ in range(n)]
    B = [[{} for _ in range(n)] for _ in range(n)]
    off = n1 * n2

    def idx(a, b):
        return a * n2 + b
    neg = lambda f: {m: (-c) % p for m, c in f.items()}  # noqa: E731
    for a in range(n1):
        for a2 in range(n1):
            for b in range(n2):
                if A1[a][a2]:
                    A[idx(a, b)][idx(a2, b)] = dict(A1[a][a2])                 # (K a2, R b) -> (R a, R b)
                    B[off + idx(a, b)][off + idx(a2, b)] = dict(A1[a][a2])     # B: row block 2 = (R, K') cols ... see below
                if B1[a][a2]:
                    A[off + idx(a, b)][off + idx(a2, b)] = dict(B1[a][a2])     # (R a2, K b) -> (K a, K b)
                    B[idx(a, b)][idx(a2, b)] = dict(B1[a][a2])                 # (R a2, R b) -> (K a, R b)
    for a in range(n1):
        for b in range(n2):
            for b2 in range(n2):
                if A2[b][b2]:
                    A[idx(a, b)][off + idx(a, b2)] = dict(A2[b][b2])           # (R a, K b2) -> (R a, R b)
                    B[idx(a, b)][off + idx(a, b2)] = neg(A2[b][b2])            # (K a, K b2) -> (K a, R b)
                if B2[b][b2]:
                    A[off + idx(a, b)][idx(a, b2)] = neg(B2[b][b2])            # (K a, R b2) -> (K a, K b)
                    B[off + idx(a, b)][idx(a, b2)] = dict(B2[b][b2])           # (R a, R b2) -> (R a, K b)
    rows, cols = SS.tensor_config((r1, k1), (r2, k2))
    return A, B, rows, cols


def tensor_solution(p, dx, fy, kd, psi_num, psi_den=1, split=None):
    """(3-cycle) x K_4(kd) at psi = psi_num / psi_den.  `split`: dict {source: weight}; the coefficient -6 psi of
    prod x is distributed proportionally to the weights over the sources 'cycle' (needs a deformable cycle) and the
    Koszul variables v in 2..5 with kd_v in {1, 5}.  Default: everything on the first admissible Koszul variable,
    else on the cycle.  Returns (A, B, rows, cols, split_used)."""
    tot = (-6 * psi_num * pow(psi_den, p - 2, p)) % p
    sources = [v for v in range(2, 6) if kd[v - 2] in (1, 5)] + (["cycle"] if cycle3_deformable(dx, fy) else [])
    if split is None:
        split = {sources[0]: 1} if sources else {}
    assert all(s in sources for s in split), f"inadmissible source in {split}; admissible: {sources}"
    wsum = sum(split.values()) % p
    coef = {}
    if tot:
        assert split and wsum, "psi != 0 needs a source of prod x"
        for s, wgt in split.items():
            coef[s] = (tot * wgt * pow(wsum, p - 2, p)) % p
    X = cycle3(p, dx, fy, coef.get("cycle", 0))
    for v in range(2, 6):
        X = tensor_mf(p, X, rank_one(p, v, kd[v - 2], coef.get(v, 0)))
    return X[0], X[1], X[2], X[3], {str(k): int(v) for k, v in coef.items()}


# ----------------------------------------------------------------------------------------------------------
# analysis
# ----------------------------------------------------------------------------------------------------------
def gauge_orbit_dimension(p, A, B, rows, cols):
    """rank of the infinitesimal gauge action (u, v) -> (u A - A v, v B - B u) over all graded equivariant
    endomorphisms u of the row module and v of the column module (entries of degree >= 0 in the component of the
    type difference).  Returns (orbit dimension, dimension of the automorphism Lie algebra)."""
    r = len(rows)
    gens = []
    for side, L in (("u", rows), ("v", cols)):
        for i, X in enumerate(L):
            for k, Y in enumerate(L):
                d = X[0] - Y[0]
                if d < 0:
                    continue
                for m in component(d, csub(X[1], Y[1])):
                    gens.append((side, i, k, m))
    # coordinates: monomials of all entries of (A', B')
    index = {}
    vecs = []
    for (side, i, k, m) in gens:
        vec = {}

        def add(tag, a, b, poly, sign):
            for mm, c in poly.items():
                key = (tag, a, b, tuple(x + y for x, y in zip(m, mm)))
                col = index.setdefault(key, len(index))
                vec[col] = (vec.get(col, 0) + sign * c) % p
        if side == "u":          # u = m E_{ik}: (uA)_{i j} = m A_{k j};  (-B u)_{j k} = -B_{j i} m
            for j in range(r):
                if A[k][j]:
                    add("A", i, j, A[k][j], 1)
                if B[j][i]:
                    add("B", j, k, B[j][i], -1)
        else:                    # v = m E_{ik} (columns): (-A v)_{j k} = -A_{j i} m;  (vB)_{i j} = m B_{k j}
            for j in range(r):
                if A[j][i]:
                    add("A", j, k, A[j][i], -1)
                if B[k][j]:
                    add("B", i, j, B[k][j], 1)
        vecs.append({c: x for c, x in vec.items() if x})
    M = np.zeros((len(gens), len(index)), dtype=np.int64)
    for a, vec in enumerate(vecs):
        for c, x in vec.items():
            M[a, c] = x
    from hlib import rank_mod
    return int(rank_mod(M, p)), len(gens)


def kl_class_cxx(p, F, A, B):
    from hlib import run_hlab
    r = len(A)
    jp = lambda P: [list(m) + [int(c) % p] for m, c in sorted(P.items())]  # noqa: E731
    blk = {"weight": 1, "rank": r, "A": [[jp(A[i][j]) for j in range(r)] for i in range(r)], "B": [[jp(B[i][j]) for j in range(r)] for i in range(r)]}
    res = run_hlab("kl", p, {"F_monomials": jp(F), "blocks": [blk]})
    if res.get("status") != "OK":
        # the C++ kernel only accepts entries of degree 1..5; one-sided entries of higher degree (for example the
        # adjugate of a deformed cycle) go through the pure Python supertrace of lib/dwork_kl.py
        from dwork_kl import kl_class
        return {m: c % p for m, c in kl_class(Fp(p), A, B).items() if c % p}
    return {tuple(t[:6]): t[6] % p for t in res["P_KL_monomials"]}


def analyse(p, A, B, rows, cols, psi: Fraction, with_kl=True, with_orbit=True):
    from gddeform import first_order_deformation, reconstruct_types
    R = Fp(p)
    F = dwork_F(R, psi)
    mf, msg = check_mf(R, A, B, F)
    out = {"p": p, "rank": len(A), "AB_eq_BA_eq_F": bool(mf)}
    if not mf:
        out["message"] = msg
        return out
    # types: reconstructed from (A, B) and compared with the stated configuration up to a common translation
    rr, cc = reconstruct_types(A, B)
    t = (rows[0][0] - rr[0][0], csub(rows[0][1], rr[0][1]))
    tr = lambda T: (T[0] + t[0], cadd(T[1], t[1]))  # noqa: E731
    out["types_match"] = bool([tr(T) for T in rr] == list(rows) and [tr(T) for T in cc] == list(cols))
    d = first_order_deformation(R, A, B, {PROD: 1}, rows, cols)
    out.update({"first_order_psi_deformable": bool(d["solvable"]), "tangent_dim": int(d["tangent_dim"]), "n_unknowns": int(d["n_unknowns"])})
    if with_orbit:
        orb, ng = gauge_orbit_dimension(p, A, B, rows, cols)
        out.update({"gauge_orbit_dim": orb, "automorphism_lie_dim": ng, "ext1_dim": int(d["tangent_dim"]) - orb})
    if with_kl:
        P = kl_class_cxx(p, F, A, B)
        out.update({"KL_support": len(P), "lam": int(lam_psi(R, P, psi))})
    return out
