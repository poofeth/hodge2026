#!/usr/bin/env python3
"""gddeform.py: first-order psi-deformations and the V_0 functional for graded G_D-equivariant matrix
factorisations of the Dwork sextic, exactly over F_p.

Given (A, B) with A B = B A = F_psi I_r, a first-order deformation along psi -> psi + eps is a pair (A', B') with
    A' B + A B' = G I_r,   B' A + B A' = G I_r,    G = dF/dpsi = -6 x_0 ... x_5,
with A'_ij in the same isotypic component and degree as A_ij (equivariant, graded deformation).  Existence of
(A', B') is a LINEAR problem in the coefficients of A', B'.  If it is solvable, the MF deforms to first order
along the Dwork pencil; the Hodge theoretic theorem (REPORT_W3B, Theorem 3) says that an algebraic psi-family of
G_D-equivariant MFs has vanishing V_0 functional lam_psi identically.  The tangent test is the computable
shadow of that statement: a rigid (non-deformable) object is a necessary condition for lam != 0.

The isotypic components are taken from the actual support pattern: for each cell (i, j) the allowed monomials
of A'_ij are the monomials of degree deg(A_ij) in the character class of A_ij (the cell's type), and similarly
for B'.  Cells that are zero in (A, B) but whose type component is nonzero are ALSO allowed (the deformation may
switch on any equivariant entry of the right type); the row/column types are reconstructed from (A, B) by BFS.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gdtypes import NV, canon, cadd, csub, cneg, component  # noqa: E402
from hlib import rref  # noqa: E402


def entry_class_deg(P):
    cls = {canon(m) for m in P}
    degs = {sum(m) for m in P}
    assert len(cls) == 1 and len(degs) == 1, "entry not isotypic/homogeneous"
    return next(iter(cls)), next(iter(degs))


def reconstruct_types(A, B):
    """row types (b_i, rho_i) and column types (a_j, kappa_j) with rho_i - kappa_j = class(A_ij), b_i - a_j = deg A_ij,
    normalised by kappa_0 = 0, a_0 = 0.  Uses both A and B cells (B_ji has class -(rho_i - kappa_j), degree 6 - (b_i - a_j))."""
    r = len(A)
    rel = {}
    for i in range(r):
        for j in range(r):
            if A[i][j]:
                c, d = entry_class_deg(A[i][j])
                rel[(i, j)] = (c, d)
            elif B[j][i]:
                c, d = entry_class_deg(B[j][i])
                rel[(i, j)] = (cneg(c), 6 - d)
    rho, kappa = {}, {0: (0, canon([0] * NV))}
    changed = True
    while changed:
        changed = False
        for (i, j), (c, d) in rel.items():
            if j in kappa and i not in rho:
                rho[i] = (kappa[j][0] + d, cadd(kappa[j][1], c)); changed = True
            elif i in rho and j not in kappa:
                kappa[j] = (rho[i][0] - d, csub(rho[i][1], c)); changed = True
    assert len(rho) == r and len(kappa) == r, "support graph not connected"
    for (i, j), (c, d) in rel.items():
        assert rho[i][0] - kappa[j][0] == d and csub(rho[i][1], kappa[j][1]) == c, "inconsistent types"
    return [rho[i] for i in range(r)], [kappa[j] for j in range(r)]


def deformation_unknowns(rows, cols):
    """list of (side, i, j, monomial) for all allowed entries of A' (side 0) and B' (side 1)"""
    r = len(rows)
    unk = []
    for i in range(r):
        for j in range(r):
            e = rows[i][0] - cols[j][0]
            chi = csub(rows[i][1], cols[j][1])
            for m in component(e, chi) if e >= 1 else []:
                unk.append((0, i, j, m))
            for m in component(6 - e, cneg(chi)) if 6 - e >= 1 else []:
                unk.append((1, j, i, m))
    return unk


def first_order_deformation(R, A, B, G, rows=None, cols=None):
    """Solve A' B + A B' = G I and B' A + B A' = G I over F_p (R = Fp ring from dwork_kl).  Returns dict with
    solvable flag, number of unknowns, rank, and the dimension of the solution space of the homogeneous system
    (the tangent space of the MF variety at (A, B), including the gauge directions)."""
    p = R.p
    r = len(A)
    if rows is None:
        rows, cols = reconstruct_types(A, B)
    unk = deformation_unknowns(rows, cols)
    nu = len(unk)
    # equations: for each (i,k) and monomial of (A'B + AB')_{ik} and (B'A + BA')_{jl}
    eqs = {}   # key -> dict unknown index -> coeff

    def add(key, idx, c):
        d = eqs.setdefault(key, {})
        d[idx] = (d.get(idx, 0) + c) % p

    for t, (side, i, j, m) in enumerate(unk):
        if side == 0:
            # A'_{ij} = x^m contributes to (A'B)_{ik} = sum_j A'_{ij} B_{jk}
            for k in range(r):
                for m2, c2 in B[j][k].items():
                    mm = tuple(a + b for a, b in zip(m, m2))
                    add(("AB", i, k, mm), t, c2)
            # and to (BA')_{lk}? (B A')_{l j} = sum_i B_{li} A'_{ij}
            for l in range(r):
                for m2, c2 in B[l][i].items():
                    mm = tuple(a + b for a, b in zip(m2, m))
                    add(("BA", l, j, mm), t, c2)
        else:
            # stored as (1, J, I, m) with local names i = J (column index), j = I (row index): B'_{J I} = x^m.
            # It contributes to (A B')_{k I} = sum_J A_{k J} B'_{J I} ...
            for k in range(r):
                for m2, c2 in A[k][i].items():
                    mm = tuple(a + b for a, b in zip(m2, m))
                    add(("AB", k, j, mm), t, c2)
            # ... and to (B' A)_{J l} = sum_I B'_{J I} A_{I l}
            for l in range(r):
                for m2, c2 in A[j][l].items():
                    mm = tuple(a + b for a, b in zip(m, m2))
                    add(("BA", i, l, mm), t, c2)
    # right hand side: G on the diagonal
    keys = list(eqs.keys())
    for i in range(r):
        for m, c in G.items():
            for tag in ("AB", "BA"):
                key = (tag, i, i, m)
                if key not in eqs:
                    eqs[key] = {}
                    keys.append(key)
    keys = list(eqs.keys())
    ne = len(keys)
    Mx = np.zeros((ne, nu + 1), dtype=np.int64)
    for e, key in enumerate(keys):
        for idx, c in eqs[key].items():
            Mx[e, idx] = c % p
        tag, i, k, m = key
        if i == k and m in G:
            Mx[e, nu] = G[m] % p
    Rr, piv = rref(Mx, p)
    solvable = nu not in piv
    rank_hom = len([c for c in piv if c < nu])
    return {"solvable": bool(solvable), "n_unknowns": nu, "n_equations": ne, "rank_homogeneous": rank_hom,
            "tangent_dim": nu - rank_hom}


def gauge_dimension(rows, cols):
    """dimension of the gauge group action: degree-0 equivariant automorphisms of the two free modules modulo
    the common scalar: sum over types of (multiplicity)^2 for rows and columns, minus 1."""
    from collections import Counter
    cr = Counter(rows)
    cc = Counter(cols)
    return sum(n * n for n in cr.values()) + sum(m * m for m in cc.values()) - 1
