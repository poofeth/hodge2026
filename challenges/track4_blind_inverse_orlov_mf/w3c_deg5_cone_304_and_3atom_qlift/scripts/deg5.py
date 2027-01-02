#!/usr/bin/env python3
"""deg5.py: degree 5 anchor machinery for the a_4 = 0 multi atom configurations.

The objects here are blind: every routine takes the graded annihilator of the target class,
which is computed from (F, P_target) alone, and returns hidden generators.

Central mechanism (Wave 3c): the "cone rank one" solver.  For k atoms of profile (1,2,2) the
product of the k linear generators lies in the annihilator, so for k = 5 the degree 5 anchor
a_5 contains the totally split quintic Pi = l_1 ... l_5.  Pi is a cone: its vertex is the single
point V(l_1,...,l_5) of P^5 and the directional derivative of Pi along that vertex vanishes
identically.  The set of (vertex, member) pairs is therefore the rank one locus of the kernel of
one explicit linear map, and that rank one locus is found by quadratic (Veronese) linearization
of the 2 x 2 minors, with no search over P(a_5) and no randomized row reduction.
"""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np

from hlib import (NV, left_kernel, mon_index, monomials, nullspace_right, pclean, pdiff, pmul,
                  poly_of, rank_mod, row_space, vec_of, inv_mod, rref)


# ---------------------------------------------------------------------------------------
# the cone tensor: z in S_1^* (x) a_d with sum_k D_{v_k} f_k = 0
# ---------------------------------------------------------------------------------------
def cone_tensor(anchor: np.ndarray, d: int, p: int):
    """Linear map F^{6 x n} -> S_{d-1} sending z to sum_{j,k} z[j,k] d f_k / d x_j.

    Returns (K, n) where the rows of K are a basis of the kernel, flattened in (j, k) order.
    A rank one kernel element v (x) c certifies that the member sum_k c_k f_k of the anchor is a
    cone with vertex v, which is exactly the shape of a totally split form.
    """
    n = int(anchor.shape[0])
    fb = [poly_of(r, d, p) for r in anchor]
    cols = []
    for j in range(NV):
        for k in range(n):
            cols.append(vec_of(pdiff(fb[k], j, p), d - 1, p))
    M = np.array(cols, dtype=np.int64).T % p
    K = nullspace_right(M, p)
    return K, n, int(rank_mod(M, p))


# ---------------------------------------------------------------------------------------
# rank one elements of a linear space of m x n matrices, by quadratic linearization
# ---------------------------------------------------------------------------------------
def _sym_index(k: int):
    idx, lab = {}, []
    for i in range(k):
        for j in range(i, k):
            idx[(i, j)] = len(lab)
            lab.append((i, j))
    return idx, lab


def rank_one_linearization(B: np.ndarray, m: int, n: int, p: int, max_minors: int = 20000,
                           rng: np.random.Generator | None = None):
    """B is (k, m*n): a basis of a space of m x n matrices.  Find the symmetric tensors
    Z = z (x) z with M(z) of rank <= 1, by solving the linear system that the 2 x 2 minors
    impose on Sym^2.  Returns (N, lab, k) with the rows of N a basis of the solution space."""
    k = int(B.shape[0])
    Bm = B.reshape(k, m, n) % p
    idx, lab = _sym_index(k)
    pairs_r = list(itertools.combinations(range(m), 2))
    pairs_c = list(itertools.combinations(range(n), 2))
    allm = [(r, rr, c, cc) for (r, rr) in pairs_r for (c, cc) in pairs_c]
    if len(allm) > max_minors:
        rng = rng or np.random.default_rng(20270112)
        sel = rng.choice(len(allm), size=max_minors, replace=False)
        allm = [allm[int(t)] for t in sel]
    rows = np.zeros((len(allm), len(lab)), dtype=np.int64)
    for t, (r, rr, c, cc) in enumerate(allm):
        a = Bm[:, r, c]
        b = Bm[:, rr, cc]
        e = Bm[:, r, cc]
        f = Bm[:, rr, c]
        # quadratic form a_i b_j - e_i f_j summed symmetrically
        Q = (np.outer(a, b) - np.outer(e, f)) % p
        Q = (Q + Q.T) % p
        for i in range(k):
            rows[t, idx[(i, i)]] = (Q[i, i] * ((p + 1) // 2)) % p
            for j in range(i + 1, k):
                rows[t, idx[(i, j)]] = Q[i, j] % p
    N = nullspace_right(rows % p, p)
    return N, lab, k


def sym_matrix(vec, lab, k: int, p: int) -> np.ndarray:
    Z = np.zeros((k, k), dtype=np.int64)
    for val, (i, j) in zip(vec, lab):
        Z[i, j] = int(val) % p
        Z[j, i] = int(val) % p
    return Z


def rank_one_points(B: np.ndarray, m: int, n: int, p: int, max_minors: int = 20000):
    """Full pipeline: solution space of the 2 x 2 minors on Sym^2, then the rank one symmetric
    members of that space, then the corresponding matrices.  Returns a list of dicts."""
    N, lab, k = rank_one_linearization(B, m, n, p, max_minors=max_minors)
    out = {"sym_solution_dim": int(N.shape[0]), "points": []}
    if N.shape[0] == 0:
        return out
    Zs = [sym_matrix(r, lab, k, p) for r in N]
    cands: list[np.ndarray] = []
    if len(Zs) == 1:
        cands = [Zs[0]]
    else:
        # rank one members of a small space of symmetric matrices: scan the pencil of the first
        # two generators, then the projective classes when the space is tiny.
        seen = set()
        for coef in _small_classes(len(Zs), p, cap=4000):
            Z = np.zeros_like(Zs[0])
            for c, Zi in zip(coef, Zs):
                Z = (Z + c * Zi) % p
            if rank_mod(Z, p) == 1:
                key = tuple(_normalize_vec(Z.reshape(-1), p).tolist())
                if key not in seen:
                    seen.add(key)
                    cands.append(Z)
    for Z in cands:
        z = _rank_one_vector(Z, p)
        if z is None:
            continue
        M = np.zeros((m, n), dtype=np.int64)
        Bm = B.reshape(k, m, n)
        for c, Bi in zip(z, Bm):
            M = (M + int(c) * Bi) % p
        if rank_mod(M, p) != 1:
            continue
        u = row_space(M, p)
        vv = row_space(M.T, p)
        out["points"].append({"z": z % p, "M": M, "c": u, "v": vv})
    return out


def _small_classes(k: int, p: int, cap: int = 4000):
    """Projective classes of F_p^k for tiny k, capped."""
    if k == 1:
        yield (1,)
        return
    count = 0
    for lead in range(k):
        tail = k - lead - 1
        for rest in itertools.product(range(p), repeat=tail):
            coef = [0] * lead + [1] + list(rest)
            yield tuple(coef)
            count += 1
            if count >= cap:
                return


def _normalize_vec(v, p: int) -> np.ndarray:
    v = np.asarray(v, dtype=np.int64) % p
    nz = np.nonzero(v)[0]
    if nz.size == 0:
        return v
    return (v * pow(int(v[nz[0]]), p - 2, p)) % p


def _rank_one_vector(Z: np.ndarray, p: int):
    """Z = lam z z^T of rank one: return z up to scale."""
    if rank_mod(Z, p) != 1:
        return None
    for i in range(Z.shape[0]):
        if np.any(Z[i] % p):
            return _normalize_vec(Z[i], p)
    return None


# ---------------------------------------------------------------------------------------
# splitting a totally split form into linear factors (deterministic, no factoring oracle)
# ---------------------------------------------------------------------------------------
def linear_factors_from_cone(g: dict, vertex: np.ndarray, p: int, k: int,
                             rng: np.random.Generator | None = None, tries: int = 60):
    """g is a degree k form that is a product of k independent linear forms whose common zero is
    the point `vertex`.  Restrict g to a generic line through the vertex, split the resulting
    univariate polynomial, and read off one hyperplane per root; the k hyperplanes are then
    certified by dividing g."""
    from katom import split_linear_factors
    res = split_linear_factors(g, p, rng or np.random.default_rng(20270113), k, tries=tries)
    return res
