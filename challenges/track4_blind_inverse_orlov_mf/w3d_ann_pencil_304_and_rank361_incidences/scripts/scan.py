#!/usr/bin/env python3
"""scan.py: exhaustive projective scans for the two small rank-drop systems of the blind solver.

Both searches have the same shape: a matrix whose entries are linear forms in m unknowns, and the
question of which projective points make a fixed square submatrix singular. Evaluating the
determinant candidate by candidate is wasteful. Instead the determinant is interpolated once as a
polynomial of degree at most n in the m unknowns (n is the submatrix size), chart by chart, and
then evaluated on the whole affine grid of each chart by contracting with Vandermonde matrices.
That replaces tens of millions of small determinants by a few hundred, plus dense matrix products.
"""
from __future__ import annotations

import itertools

import numpy as np


def det_mod_small(M: np.ndarray, p: int) -> int:
    """Determinant of a small square matrix mod p by Gaussian elimination."""
    A = np.array(M, dtype=np.int64) % p
    n = A.shape[0]
    det = 1
    for c in range(n):
        nz = np.nonzero(A[c:, c])[0]
        if nz.size == 0:
            return 0
        i = c + int(nz[0])
        if i != c:
            A[[c, i]] = A[[i, c]]
            det = (-det) % p
        piv = int(A[c, c])
        det = det * piv % p
        inv = pow(piv, p - 2, p)
        if c + 1 < n:
            f = (A[c + 1:, c] * inv) % p
            A[c + 1:] = (A[c + 1:] - np.outer(f, A[c])) % p
    return det % p


def _vandermonde(nodes: np.ndarray, deg: int, p: int) -> np.ndarray:
    V = np.ones((len(nodes), deg + 1), dtype=np.int64)
    for j in range(1, deg + 1):
        V[:, j] = (V[:, j - 1] * nodes) % p
    return V


def _inv_mod_matrix(A: np.ndarray, p: int) -> np.ndarray:
    n = A.shape[0]
    M = np.hstack([A % p, np.eye(n, dtype=np.int64)])
    r = 0
    for c in range(n):
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            raise RuntimeError("singular Vandermonde")
        i = r + int(nz[0])
        if i != r:
            M[[r, i]] = M[[i, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        col = M[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            M[nzr] = (M[nzr] - np.outer(col[nzr], M[r])) % p
        r += 1
    return M[:, n:]


def interpolate_poly(eval_fn, nvar: int, deg: int, p: int) -> np.ndarray:
    """Interpolate a polynomial of degree at most deg in nvar variables from black-box values.

    Returns the coefficient tensor C with shape (deg + 1,) * nvar, where the coefficient of
    x_0^{a_0} ... is C[a_0, ...]. Evaluation nodes are 0 .. deg in every variable.
    """
    nodes = np.arange(deg + 1, dtype=np.int64)
    vals = np.zeros((deg + 1,) * nvar, dtype=np.int64)
    for idx in itertools.product(range(deg + 1), repeat=nvar):
        vals[idx] = eval_fn(np.array([nodes[i] for i in idx], dtype=np.int64)) % p
    Vinv = _inv_mod_matrix(_vandermonde(nodes, deg, p), p)
    C = vals
    for axis in range(nvar):
        C = np.moveaxis(np.tensordot(Vinv, np.moveaxis(C, axis, 0), axes=(1, 0)) % p, 0, axis)
    return C % p


def eval_poly_grid(C: np.ndarray, p: int) -> np.ndarray:
    """Evaluate the interpolated polynomial on the full grid F_p^nvar (axis order matches C)."""
    nvar = C.ndim
    deg = C.shape[0] - 1
    nodes = np.arange(p, dtype=np.int64)
    V = _vandermonde(nodes, deg, p)          # (p, deg + 1)
    out = C
    for axis in range(nvar):
        out = np.moveaxis(np.tensordot(V, np.moveaxis(out, axis, 0), axes=(1, 0)) % p, 0, axis)
    return out % p


def projective_charts(m: int, p: int):
    """Yield (lead, nfree) for each chart of P^{m-1}: coordinates 0..lead-1 vanish, coordinate
    lead equals 1, and the remaining nfree coordinates run over F_p."""
    for lead in range(m):
        yield lead, m - lead - 1


def scan_singular_points(blocks: np.ndarray, rows, cols, p: int, max_hits: int = 200000):
    """All [c] in P^{m-1} with det( (sum_a c_a blocks[a])[rows, cols] ) == 0.

    blocks has shape (m, R, C). Returns an array of representative coefficient vectors and the
    number of candidates inspected. Raises if the determinant vanishes identically.
    """
    m = blocks.shape[0]
    sub = blocks[:, rows][:, :, cols] % p
    n = sub.shape[1]
    assert sub.shape[1] == sub.shape[2]
    hits = []
    identically_zero = True
    for lead, nfree in projective_charts(m, p):
        base = np.zeros(m, dtype=np.int64)
        base[lead] = 1

        def ev(x, base=base, lead=lead, nfree=nfree):
            c = base.copy()
            if nfree:
                c[lead + 1:] = x % p
            return det_mod_small(np.tensordot(c, sub, axes=(0, 0)) % p, p)

        if nfree == 0:
            val = ev(np.zeros(0, dtype=np.int64))
            if val % p == 0:
                hits.append(base.reshape(1, m))
            else:
                identically_zero = False
            continue
        C = interpolate_poly(ev, nfree, n, p)
        if C.any():
            identically_zero = False
        G = eval_poly_grid(C, p)
        idx = np.nonzero(G.reshape(-1) == 0)[0]
        if idx.size:
            if idx.size > max_hits:
                raise RuntimeError(f"chart {lead} has {idx.size} singular points, too many")
            coords = np.stack(np.unravel_index(idx, G.shape), axis=1)
            V = np.tile(base, (coords.shape[0], 1))
            V[:, lead + 1:] = coords
            hits.append(V)
    if identically_zero:
        raise RuntimeError("the selected minor vanishes identically")
    H = np.vstack(hits) if hits else np.zeros((0, m), dtype=np.int64)
    return H


def filter_singular(cand: np.ndarray, blocks: np.ndarray, rows, cols, p: int) -> np.ndarray:
    """Keep the candidates that also make a second square submatrix singular."""
    if cand.shape[0] == 0:
        return cand
    sub = blocks[:, rows][:, :, cols] % p
    keep = []
    for c in cand:
        if det_mod_small(np.tensordot(c % p, sub, axes=(0, 0)) % p, p) == 0:
            keep.append(c)
    return np.array(keep, dtype=np.int64).reshape(-1, blocks.shape[0])


def pick_rows_cols(blocks: np.ndarray, n: int, p: int, rng, tries: int = 40):
    """Pick a square n x n submatrix whose determinant is not identically zero in the parameters."""
    m, R, C = blocks.shape
    for _ in range(tries):
        rows = sorted(rng.choice(R, size=n, replace=False).tolist())
        cols = sorted(rng.choice(C, size=n, replace=False).tolist()) if C > n else list(range(C))
        ok = False
        for _ in range(6):
            c = rng.integers(0, p, size=m)
            M = np.tensordot(c, blocks[:, rows][:, :, cols], axes=(0, 0)) % p
            if det_mod_small(M, p) != 0:
                ok = True
                break
        if ok:
            return rows, cols
    raise RuntimeError("no nondegenerate square submatrix found")


def batched_det(M: np.ndarray, p: int) -> np.ndarray:
    """Determinants of a stack of n x n matrices mod p by a subset dynamic program (n <= 8)."""
    batch, n, n2 = M.shape
    assert n == n2 and n <= 8
    dp = np.zeros((1 << n, batch), dtype=np.int64)
    dp[0] = 1
    for mask in range(1 << n):
        k = bin(mask).count("1")
        if k == n:
            continue
        cur = dp[mask] % p
        if not cur.any():
            continue
        for i in range(n):
            bit = 1 << i
            if mask & bit:
                continue
            below = bin(mask & (bit - 1)).count("1")
            term = cur * M[:, i, k]
            if below % 2:
                dp[mask | bit] = dp[mask | bit] - term
            else:
                dp[mask | bit] = dp[mask | bit] + term
        dp[mask] = 0
    return dp[(1 << n) - 1] % p


def refine_by_minors(cand: np.ndarray, blocks: np.ndarray, p: int, rng,
                     want_kernel_dim: int = 1, extra_square: int = 3, extra_small: int = 4):
    """Keep candidates whose matrix has rank exactly C - want_kernel_dim.

    Several further C x C minors must vanish (rank at most C - want_kernel_dim) and at least one
    (C - want_kernel_dim) x (C - want_kernel_dim) minor must not vanish (rank at least that much).
    Both tests are batched over the candidate list.
    """
    if cand.shape[0] == 0:
        return cand
    m, R, C = blocks.shape
    Ms = np.tensordot(cand % p, blocks, axes=(1, 0)) % p      # (N, R, C)
    keep = np.ones(cand.shape[0], dtype=bool)
    for _ in range(extra_square):
        rows = sorted(rng.choice(R, size=C, replace=False).tolist())
        d = batched_det(Ms[:, rows, :], p)
        keep &= (d == 0)
        if not keep.any():
            return cand[keep]
    nsm = C - want_kernel_dim
    if nsm >= 1:
        alive = np.zeros(cand.shape[0], dtype=bool)
        for _ in range(extra_small):
            rows = sorted(rng.choice(R, size=nsm, replace=False).tolist())
            cols = sorted(rng.choice(C, size=nsm, replace=False).tolist())
            d = batched_det(Ms[:, rows][:, :, cols], p)
            alive |= (d != 0)
        keep &= alive
    return cand[keep]
