#!/usr/bin/env python3
"""ladder.py: the rank ladder predictor and the linkage pair upper bound.

For a Koszul atom Z = V(u) on X = V(F), writing F = sum_i u_i g_i exhibits the residual surface
Z' = V(g) and the transposed Koszul factorization, whose class is -P(Z) in R(F)_12.  Hence

        Ann(P(Z))  contains  I_Z + I_{Z'} + Jac(F)

and for a target P = sum_a c_a P(Z_a) with every c_a nonzero,

        Ann(P)_6  contains  intersection over a of (I_{Z_a} + I_{Z'_a} + Jac F)_6 ,

so rank(H_P) = 462 - dim Ann(P)_6 is at most

        B = 462 - dim ( intersection over a of (I_{Z_a} + I_{Z'_a} + Jac F)_6 ) .

`pair_bound` computes B from the planted data with linear algebra only, no Hessian and no C++
kernel, which makes a configuration search cheap.  `single_atom_bound` is the k = 1 case and gives
the per atom contribution used in the additivity analysis.
"""
from __future__ import annotations

import numpy as np

from hlib import (NV, ideal_degree_part, monomials, pdiff, pmul, poly_of, rank_mod, row_space,
                  vec_of)
from w3lib import solve_multipliers


def jac_degree6(F: dict, p: int) -> np.ndarray:
    rows = []
    for j in range(NV):
        d = pdiff(F, j, p)
        for i in range(NV):
            e = [0] * NV
            e[i] = 1
            rows.append(vec_of(pmul(d, {tuple(e): 1}, p), 6, p))
    return row_space(np.array(rows, dtype=np.int64), p)


def atom_pair_space(F: dict, gens: list[dict], p: int, jac: np.ndarray | None = None):
    """(I_Z + I_{Z'} + Jac F)_6 for one Koszul atom, with Z' the residual of Z in X."""
    part = solve_multipliers(gens, F, 6, p)
    if part is None:
        return None, None
    IZ = ideal_degree_part(gens, 6, p)
    IZp = ideal_degree_part(part, 6, p)
    J = jac if jac is not None else jac_degree6(F, p)
    blocks = [b for b in (IZ, IZp, J) if b is not None and b.size]
    return row_space(np.vstack(blocks), p), part


def intersect_many(spaces: list[np.ndarray], p: int) -> np.ndarray:
    from w3lib import complement  # noqa: F401  (kept for symmetry of imports)
    from hlib import intersect_rowspaces
    cur = spaces[0]
    for s in spaces[1:]:
        cur = intersect_rowspaces(cur, s, p)
        if cur.shape[0] == 0:
            break
    return cur


def pair_bound(F: dict, atoms: list[list[dict]], p: int) -> dict:
    """Upper bound on rank(H_P) for the sum of the atom classes, plus the per atom parts."""
    jac = jac_degree6(F, p)
    spaces, per = [], []
    for gens in atoms:
        S, part = atom_pair_space(F, gens, p, jac)
        if S is None:
            return {"status": "partner_solve_failed"}
        spaces.append(S)
        per.append({"ideal_dim6": int(row_space(ideal_degree_part(gens, 6, p), p).shape[0]),
                    "residual_dim6": int(row_space(ideal_degree_part(part, 6, p), p).shape[0]),
                    "pair_dim6": int(S.shape[0]),
                    "single_bound": int(462 - S.shape[0]),
                    "residual_degrees": sorted(_deg(f) for f in part)})
    inter = intersect_many(spaces, p)
    return {"status": "ok", "jac_dim6": int(jac.shape[0]),
            "intersection_dim6": int(inter.shape[0]),
            "rank_bound": int(462 - inter.shape[0]),
            "sum_of_single_bounds": int(sum(q["single_bound"] for q in per)),
            "per_atom": per}


def _deg(f: dict) -> int:
    return max(sum(m) for m in f) if f else -1
