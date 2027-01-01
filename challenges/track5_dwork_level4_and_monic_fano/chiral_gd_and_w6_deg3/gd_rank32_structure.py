#!/usr/bin/env python3
"""gd_rank32_structure.py: the two rank-32 structures named in the brief.

A. Koszul-support rigidity.  A G_D-equivariant MF whose nonzero cells are exactly those of the Euler Koszul
   factorisation (even subsets S as row types (c - 2|S|, e_S), odd subsets as column types (c - 2|S| - 3, e_S),
   cells (S, S - v) of degree 1 and (S, S + v) of degree 5) is gauge-equivalent to the Koszul factorisation of
   F = sum_v x_v (x_v^5 + c_v P_v), P_v = prod_{l != v} x_l, with sum_v c_v = -6 psi.  Proof (certified here):
   (1) every degree-1 cell is a monomial x_v with one coefficient attached to an edge of the hypercube Q_6; the
       x_v x_w coefficient of (A B)_{S+v+w, S} and of (B A)_{K+v+w, K} forces, on every square of Q_6, the product
       of the two edge coefficients along one path to equal minus the product along the other path.  The ratio
       of two solutions is a flat C^*-connection on Q_6; since H^1(Q_6) = 0 it is a gauge (coboundary).  We
       certify the combinatorial input: rank of the vertex-edge incidence of Q_6 is 63 = 64 - 1 and the kernel of
       the edge-square boundary (flat cochains) has dimension exactly 63, so flat cochains = coboundaries.
   (2) with the degree-1 cells standard, the x_v^6 equations fix the x_v^5 coefficients of the degree-5 cells and
       the remaining unknowns (the P_v coefficients, one per edge) satisfy a LINEAR system (x_v^5 P_w and
       x_w^5 P_v coefficients of the degree-10 off-diagonal entries and the prod x coefficient of the diagonal);
       we solve it over F_p and find the solution space is exactly {c_v constant along the v-direction,
       sum c_v = -6 psi}: dimension 5 (affine) for every psi, i.e. a psi-family (lam = 0 by Theorem 3; in fact
       P_KL = 0 identically).
B. Kummer-extension lemma.  Any G_D-equivariant MF of F_psi, psi != 0, whose types contain the sixteen Kummer row
   types (b, rho_i) and sixteen Kummer column types (b - 3, kappa_j) with the biplane pattern has rank >= 32:
   every Kummer row needs a Jacobian or prodx cell with a non-Kummer column (Kummer cells have degree 3 and the
   non-incident Kummer cells are empty), and every such column type serves exactly one Kummer row (certified by
   enumerating the 16 characters against all 62 Jacobian/prodx cell types); dually for the columns.
Writes receipts/gd_rank32_structure.json.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import NV, ZERO, cadd, canon, component, csub, e_set, e_vec  # noqa: E402
from hlib import rank_mod, rref  # noqa: E402


def hypercube_flatness():
    verts = [frozenset(s) for k in range(7) for s in itertools.combinations(range(NV), k)]
    vid = {v: i for i, v in enumerate(verts)}
    edges = []
    for S in verts:
        for v in range(NV):
            if v not in S:
                edges.append((S, S | {v}))
    eid = {e: i for i, e in enumerate(edges)}
    # vertex-edge incidence (coboundary C^0 -> C^1): d(f)(S, S+v) = f(S+v) - f(S)
    D0 = np.zeros((len(edges), len(verts)), dtype=np.int64)
    for (S, T), i in eid.items():
        D0[i, vid[T]] = 1
        D0[i, vid[S]] = -1
    # edge-square boundary (C^1 -> C^2): for the square S, S+v, S+w, S+v+w: path1 - path2
    squares = []
    for S in verts:
        for v, w in itertools.combinations([x for x in range(NV) if x not in S], 2):
            squares.append((S, v, w))
    D1 = np.zeros((len(squares), len(edges)), dtype=np.int64)
    for k, (S, v, w) in enumerate(squares):
        D1[k, eid[(S, S | {v})]] += 1
        D1[k, eid[(S | {v}, S | {v, w})]] += 1
        D1[k, eid[(S, S | {w})]] -= 1
        D1[k, eid[(S | {w}, S | {v, w})]] -= 1
    p = 1000003
    r0 = rank_mod(D0 % p, p)
    r1 = rank_mod(D1 % p, p)
    flat_dim = len(edges) - r1
    ok = r0 == 63 and flat_dim == 63 and len(edges) == 192 and len(squares) == 240 and np.count_nonzero((D1 @ D0) % p) == 0
    return ok, {"vertices": len(verts), "edges": len(edges), "squares": len(squares), "rank_coboundary": int(r0),
                "dim_flat_cochains": int(flat_dim), "H1_dim": int(flat_dim - r0), "d1_d0_zero": bool(np.count_nonzero((D1 @ D0) % p) == 0)}


def koszul_P_coefficients(p, psi):
    """With degree-1 cells standard (Koszul signs), unknown P_v coefficient c_e on each hypercube edge e = (S, S+v)
    (the quintic attached to the edge is +-(x_v^5 + c_e P_v)).  Equations: (i) diagonal prod x: for each vertex S,
    sum over its six edges of c_e = -6 psi; (ii) squares: for the square (S, v, w) the x_v^5 P_w coefficient of
    (A B)_{S, S+v+w} (or (B A)) forces c_{(S+v, S+v+w)} = c_{(S, S+w)} and the x_w^5 P_v coefficient forces
    c_{(S+w, S+v+w)} = c_{(S, S+v)} (signs cancel against the x^5 signs).  Solve over F_p."""
    verts = [frozenset(s) for k in range(7) for s in itertools.combinations(range(NV), k)]
    edges = []
    for S in verts:
        for v in range(NV):
            if v not in S:
                edges.append((S, S | {v}))
    eid = {e: i for i, e in enumerate(edges)}
    rows = []
    rhs = []
    target = (Fraction(-6) * psi)
    tnum = target.numerator * pow(target.denominator, p - 2, p) % p
    for S in verts:
        row = np.zeros(len(edges), dtype=np.int64)
        for v in range(NV):
            e = (S - {v}, S) if v in S else (S, S | {v})
            row[eid[e]] = 1
        rows.append(row)
        rhs.append(tnum)
    for S in verts:
        for v, w in itertools.combinations([x for x in range(NV) if x not in S], 2):
            for (e1, e2) in (((S | {v}, S | {v, w}), (S, S | {w})), ((S | {w}, S | {v, w}), (S, S | {v}))):
                row = np.zeros(len(edges), dtype=np.int64)
                row[eid[e1]] += 1
                row[eid[e2]] -= 1
                rows.append(row)
                rhs.append(0)
    A = np.array(rows, dtype=np.int64) % p
    b = np.array(rhs, dtype=np.int64) % p
    aug = np.hstack([A, b.reshape(-1, 1)])
    R, piv = rref(aug, p)
    n = A.shape[1]
    solvable = n not in piv
    rank = len([c for c in piv if c < n])
    # structure of the solution space: the parallel classes (6) are the only degrees of freedom, sum = -6 psi
    return {"solvable": bool(solvable), "unknowns": n, "rank": int(rank), "affine_solution_dim": int(n - rank), "expected_dim": 5}


def kummer_extension_lemma():
    b = json.load(open(HERE / "receipts" / "biplane16_search.json"))["biplanes"][0]
    sym = b["symbols"]
    rho, kappa = {}, {0: ZERO}
    cells = {(i, j): e_vec(sym[i][j], 3) for i in range(16) for j in range(16) if sym[i][j] >= 0}
    changed = True
    while changed:
        changed = False
        for (i, j), c in cells.items():
            if j in kappa and i not in rho:
                rho[i] = cadd(kappa[j], c); changed = True
            elif i in rho and j not in kappa:
                kappa[j] = csub(rho[i], c); changed = True
    rows = [(3, rho[i]) for i in range(16)]
    cols = [(0, kappa[j]) for j in range(16)]
    # (a) non-incident Kummer cells are empty
    empty = 0
    nonincident = 0
    for i in range(16):
        for j in range(16):
            if sym[i][j] < 0:
                nonincident += 1
                chi = csub(rho[i], kappa[j])
                if not component(3, chi) and not component(3, csub(ZERO, chi)):
                    empty += 1
    # (b) every Jacobian / prodx column type serving a Kummer row serves exactly one Kummer row
    options = [("J1", u) for u in range(NV)] + [("J5", u) for u in range(NV)] + [("P", T) for k in (2, 3, 4) for T in itertools.combinations(range(NV), k)]
    bad = 0
    n_types = 0
    for i in range(16):
        for kind, x in options:
            if kind == "J1":
                K = (3 - 1, csub(rho[i], e_vec(x, 1)))
            elif kind == "J5":
                K = (3 - 5, csub(rho[i], e_vec(x, 5)))
            else:
                K = (3 - len(x), csub(rho[i], e_set(x)))
            n_types += 1
            # which Kummer rows have a Jacobian or prodx cell with K?
            served = 0
            for ip in range(16):
                e = rows[ip][0] - K[0]
                chi = csub(rows[ip][1], K[1])
                if e in (1, 5) and any(chi == e_vec(u, e) for u in range(NV)):
                    served += 1
                elif 2 <= e <= 4 and any(chi == e_set(T) for T in itertools.combinations(range(NV), e)):
                    served += 1
            if served != 1:
                bad += 1
    # dual statement for columns: a Jacobian / prodx row type serving a Kummer column serves exactly one
    badc = 0
    for j in range(16):
        for kind, x in options:
            if kind == "J1":
                R = (0 + 1, cadd(kappa[j], e_vec(x, 1)))
            elif kind == "J5":
                R = (0 + 5, cadd(kappa[j], e_vec(x, 5)))
            else:
                R = (0 + len(x), cadd(kappa[j], e_set(x)))
            served = 0
            for jp in range(16):
                e = R[0] - cols[jp][0]
                chi = csub(R[1], cols[jp][1])
                if e in (1, 5) and any(chi == e_vec(u, e) for u in range(NV)):
                    served += 1
                elif 2 <= e <= 4 and any(chi == e_set(T) for T in itertools.combinations(range(NV), e)):
                    served += 1
            if served != 1:
                badc += 1
    ok = empty == nonincident == 160 and bad == 0 and badc == 0 and n_types == 16 * 62
    return ok, {"nonincident_kummer_cells": nonincident, "empty": empty, "column_types_tested": n_types, "serving_not_exactly_one_row": bad,
                "row_types_tested": n_types, "serving_not_exactly_one_column": badc, "conclusion": "psi != 0 extension of the Kummer biplane needs >= 16 new columns and >= 16 new rows: rank >= 32"}


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    ok, d = hypercube_flatness()
    rec["checks"]["A1_hypercube_flat_cochains_are_coboundaries"] = {"passed": ok, "detail": d}
    rec["all_passed"] &= ok
    print(f"[{'PASS' if ok else 'FAIL'}] A1 hypercube flatness: {d}")
    okP = True
    dP = {}
    for p in (13, 31, 1009):
        for psi in (Fraction(5, 3), Fraction(0), Fraction(7, 2)):
            r = koszul_P_coefficients(p, psi)
            dP[f"p{p}_psi{psi}"] = r
            okP &= r["solvable"] and r["affine_solution_dim"] == 5
    rec["checks"]["A2_koszul_P_coefficient_family_dim5"] = {"passed": okP, "detail": dP}
    rec["all_passed"] &= okP
    print(f"[{'PASS' if okP else 'FAIL'}] A2 Koszul P-coefficient family: {dP}")
    ok, d = kummer_extension_lemma()
    rec["checks"]["B_kummer_extension_rank_ge_32"] = {"passed": ok, "detail": d}
    rec["all_passed"] &= ok
    print(f"[{'PASS' if ok else 'FAIL'}] B Kummer extension lemma: {d}")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "gd_rank32_structure.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
