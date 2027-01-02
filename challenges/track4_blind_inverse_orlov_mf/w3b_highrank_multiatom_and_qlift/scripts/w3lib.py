#!/usr/bin/env python3
"""w3lib.py: Wave 3 Thread 3 shared machinery.

Three groups of helpers:

  1. build_residual_mf(u, w, F, p): from a triple of quadrics u cutting a Koszul complete
     intersection surface Z_1 = V(u) and a triple w of forms lying in (u), assemble the
     determinantal residual ideal I_R = (w, det N) with w = N u, together with the Eisenbud
     matrix factorization of any sextic F that lies in (I_R)_6. The quintic or sextic generator
     is always recomputed as det(N) for the N that solve_N returns, so the resolution identity
     adj(N) w = det(N) u holds on the nose and d1 d2 = 0 is exact.

  2. koszul_block(u, v, p): the rank 4 Koszul matrix factorization of F = u . v.

  3. split_commutant(forms, quotient_basis, p): simultaneous block diagonalization. Given a
     space U with a family of symmetric bilinear forms that are all block diagonal with respect
     to an unknown splitting U = T_1 (+) T_2, the operators that are self adjoint for every form
     in the family span a two dimensional space containing the identity and the two projections.
     The idempotents of that algebra hand over the splitting with no search.
"""
from __future__ import annotations

import numpy as np

from hlib import (ideal_degree_part, left_kernel, monomials, nullspace_right, padd, pclean, pdeg,
                  pmul, poly_of, pscale, rank_mod, row_space, rref, vec_of)
from linkage import adj3, det3, eisenbud_mf, full_resolution, solve_N


# ---------------------------------------------------------------------------------------
# linear helpers
# ---------------------------------------------------------------------------------------
def solve_affine(A: np.ndarray, rhs: np.ndarray, p: int):
    """One solution of A x = rhs plus a basis of the kernel, or (None, None) if inconsistent."""
    n = A.shape[1]
    aug = np.hstack([A % p, (rhs % p).reshape(-1, 1)])
    R, piv = rref(aug, p)
    if n in piv:
        return None, None
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        if c < n:
            x[c] = R[i, n]
    return x, nullspace_right(A, p)


def in_span(rows: np.ndarray, v: np.ndarray, p: int) -> bool:
    if rows.size == 0:
        return not (v % p).any()
    R = row_space(rows, p)
    return rank_mod(np.vstack([R, (v % p).reshape(1, -1)]), p) == R.shape[0]


def complement(big: np.ndarray, small: np.ndarray, p: int) -> np.ndarray:
    """Rows of big that extend small to a basis of small + rowspace(big)."""
    out = []
    cur = row_space(small, p) if small.size else np.zeros((0, big.shape[1]), dtype=np.int64)
    for r in big:
        if rank_mod(np.vstack([cur, r.reshape(1, -1)]), p) > cur.shape[0]:
            out.append(r)
            cur = row_space(np.vstack([cur, r.reshape(1, -1)]), p)
    return np.array(out, dtype=np.int64).reshape(len(out), big.shape[1])


def span_rows(forms: list[dict], d: int, p: int) -> np.ndarray:
    if not forms:
        return np.zeros((0, len(monomials(d))), dtype=np.int64)
    return row_space(np.array([vec_of(f, d, p) for f in forms], dtype=np.int64), p)


def solve_multipliers(gens: list[dict], target: dict, d: int, p: int):
    """Solve target = sum_j gens[j] c_j with c_j homogeneous of degree d - deg gens[j]."""
    cols, lab = [], []
    for j, g in enumerate(gens):
        dg = pdeg(g)
        if dg < 0 or dg > d:
            continue
        for m in monomials(d - dg):
            cols.append(vec_of(pmul(g, {m: 1}, p), d, p))
            lab.append((j, m))
    if not cols:
        return None
    A = np.array(cols, dtype=np.int64).T
    sol, _ = solve_affine(A, vec_of(target, d, p), p)
    if sol is None:
        return None
    out = [dict() for _ in gens]
    for val, (j, m) in zip(sol, lab):
        if val % p:
            out[j] = padd(out[j], {m: int(val) % p}, p)
    return out


# ---------------------------------------------------------------------------------------
# 1. determinantal residual ideal and its matrix factorization
# ---------------------------------------------------------------------------------------
def build_residual_mf(u: list[dict], w: list[dict], F: dict, p: int):
    """I_R = (w, det N) with w = N u, plus the Eisenbud matrix factorization of F.

    Returns (A, B, data) where data carries N, adj N, the determinant generator D, the
    multipliers s0 and the graded shifts. Raises on any failure of the linkage identities.
    """
    N = solve_N(u, w, p)
    adjN = adj3(N, p)
    D = det3(N, p)
    if not pclean(D, p):
        raise RuntimeError("det N vanishes, the linkage is degenerate")
    gens = list(w) + [D]
    mult = solve_multipliers(gens, F, 6, p)
    if mult is None:
        raise RuntimeError("F is not in (w, det N) in degree 6")
    d1, d2, d3, g1, g2, g3 = full_resolution(u, w, D, adjN, p)
    s0 = [[mult[0]], [mult[1]], [mult[2]], [mult[3]]]
    A, B, last_ok, s2_ok = eisenbud_mf(F, d1, d2, d3, g1, g2, g3, s0, p)
    data = {"N": N, "adjN": adjN, "D": D, "mult": mult,
            "E_degrees": {"E1": g1, "E2": g2, "E3": g3},
            "homotopy_identities": {"last": bool(last_ok), "s2": bool(s2_ok)},
            "betti": [1, len(d1[0]), len(d2[0]), len(d3[0])]}
    return A, B, data


def linkage_data(u: list[dict], up: list[dict], M: list[list[dict]], p: int):
    """w = M^T u, v = M u', D = det(M^T), F = u^T M u'."""
    w = [dict() for _ in range(3)]
    v = [dict() for _ in range(3)]
    F: dict = {}
    for i in range(3):
        for j in range(3):
            t = pmul(M[i][j], u[i], p)
            w[j] = padd(w[j], t, p)
            v[i] = padd(v[i], pmul(M[i][j], up[j], p), p)
            F = padd(F, pmul(t, up[j], p), p)
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    return w, v, det3(N, p), F


# ---------------------------------------------------------------------------------------
# 2. Koszul rank 4 block
# ---------------------------------------------------------------------------------------
def koszul_block(u: list[dict], v: list[dict], p: int):
    """A B = B A = (u_0 v_0 + u_1 v_1 + u_2 v_2) I_4, the convention of the evaluation kernel."""
    u0, u1, u2 = u
    v0, v1, v2 = v
    neg = lambda f: pscale(f, p - 1, p)  # noqa: E731
    A = [[v0, v1, v2, {}], [neg(u1), u0, {}, v2], [neg(u2), {}, u0, neg(v1)], [{}, neg(u2), u1, v0]]
    B = [[u0, neg(v1), neg(v2), {}], [u1, v0, {}, neg(v2)], [u2, {}, v0, v1], [{}, u2, neg(u1), u0]]
    return A, B


# ---------------------------------------------------------------------------------------
# 3. simultaneous block diagonalization ("syzygy primary splitting")
# ---------------------------------------------------------------------------------------
def self_adjoint_space(blocks: np.ndarray, p: int) -> np.ndarray:
    """Operators X on F^n with B X symmetric for every symmetric form B in blocks.

    blocks has shape (k, n, n). Returns a basis (rows of length n * n, row major) of
    {X : B_a X = (B_a X)^T for all a}. For a family that is block diagonal with respect to an
    unknown splitting F^n = T_1 (+) T_2 and is otherwise generic, this space is spanned by the
    identity and the projection onto T_1.
    """
    k, n, _ = blocks.shape
    rows = []
    for a in range(k):
        Ba = blocks[a] % p
        for i in range(n):
            for j in range(i + 1, n):
                # (B X)_{ij} - (B X)_{ji} = sum_t B_{it} X_{tj} - B_{jt} X_{ti}
                r = np.zeros(n * n, dtype=np.int64)
                for t in range(n):
                    r[t * n + j] = (r[t * n + j] + Ba[i, t]) % p
                    r[t * n + i] = (r[t * n + i] - Ba[j, t]) % p
                rows.append(r % p)
    Mrows = np.array(rows, dtype=np.int64) if rows else np.zeros((0, n * n), dtype=np.int64)
    return nullspace_right(Mrows, p)


def eigenspaces(Y: np.ndarray, p: int) -> list[tuple[int, np.ndarray]]:
    """All eigenspaces of an n by n matrix over F_p, as (eigenvalue, row basis of the kernel)."""
    n = Y.shape[0]
    out = []
    Idn = np.eye(n, dtype=np.int64)
    for c in range(p):
        K = nullspace_right((Y - c * Idn) % p, p)
        if K.shape[0]:
            out.append((c, row_space(K, p)))
    return out


def split_by_forms(blocks: np.ndarray, p: int, want: int | None = None, max_probe: int = 6,
                   seed: int = 20270101):
    """Candidate splittings of F^n from a family of simultaneously block diagonal symmetric forms.

    Returns (candidates, report). Each candidate is a row basis of a subspace. Every operator
    that is self adjoint for the whole family preserves the unknown splitting, so its eigenspaces
    refine it; the eigenspaces of the requested dimension are returned as candidates and the
    caller certifies them geometrically.
    """
    n = blocks.shape[1]
    basis = self_adjoint_space(blocks, p)
    rep = {"self_adjoint_dim": int(basis.shape[0])}
    cands: list[np.ndarray] = []
    if basis.shape[0] == 0:
        return cands, rep
    rng = np.random.default_rng(seed)
    probes = [b.reshape(n, n) % p for b in basis]
    for _ in range(max_probe):
        c = rng.integers(0, p, size=basis.shape[0])
        Y = np.zeros((n, n), dtype=np.int64)
        for ci, b in zip(c, basis):
            if ci:
                Y = (Y + int(ci) * b.reshape(n, n)) % p
        probes.append(Y)
    seen = set()
    nspaces = 0
    for Y in probes:
        for _, E in eigenspaces(Y, p):
            nspaces += 1
            if want is not None and E.shape[0] != want:
                continue
            key = tuple(E.reshape(-1).tolist())
            if key in seen:
                continue
            seen.add(key)
            cands.append(E)
    rep["eigenspaces_seen"] = nspaces
    rep["candidates"] = len(cands)
    return cands, rep


# ---------------------------------------------------------------------------------------
# 4. independent C++20 kernel: Kapustin-Li classes, weight fitting, acceptance
# ---------------------------------------------------------------------------------------
def canon_vec(mons, p: int) -> np.ndarray:
    """Dense degree-12 coefficient vector of a canonical normal form returned by the kernel."""
    idx = {m: i for i, m in enumerate(monomials(12))}
    v = np.zeros(len(idx), dtype=np.int64)
    for t in mons:
        v[idx[tuple(t[:6])]] = int(t[6]) % p
    return v


_KL_BATCH_CACHE: dict[str, list[list]] = {}


def compute_kl(F, blocks, p: int, tower: bool = False, timeout: int = 3600,
               emit_per_block: bool = False) -> dict:
    """blocks is a list of (A, B, weight). Returns the kernel report including the canonical
    normal form of the weighted Kapustin-Li sum in R(F)_12."""
    import hashlib as _hl
    import json as _json
    import subprocess as _sp
    import tempfile as _tf
    from hlib import KERNEL, mf_block_json, to_json_poly
    payload = {"F_monomials": to_json_poly(F),
               "blocks": [mf_block_json(A, B, weight=w) for (A, B, w) in blocks]}
    if tower:
        payload["check_smooth_and_hessian"] = True
    if emit_per_block:
        payload["emit_per_block"] = True
    raw_str = _json.dumps(payload, separators=(",", ":"))
    cache_key = f"{p}:{_hl.sha256(raw_str.encode()).hexdigest()}"
    if emit_per_block and not tower and cache_key in _KL_BATCH_CACHE:
        return {"status": "OK", "per_block_canonical_monomials": _KL_BATCH_CACHE[cache_key]}
    with _tf.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        fh.write(raw_str)
        path = fh.name
    try:
        proc = _sp.run([str(KERNEL), "--compute-kl", str(p), path],
                       capture_output=True, text=True, timeout=timeout)
        try:
            res = _json.loads(proc.stdout)
            if emit_per_block and not tower and res.get("status") == "OK" and "per_block_canonical_monomials" in res:
                _KL_BATCH_CACHE[cache_key] = res["per_block_canonical_monomials"]
            return res
        except Exception:
            return {"status": "FAIL", "raw": proc.stdout[:400], "err": proc.stderr[:400]}
    finally:
        __import__("pathlib").Path(path).unlink()


def kernel_eval(F_json, P_json, blocks, p: int, cid: str = "blind", timeout: int = 3600) -> dict:
    """Independent acceptance test: sum_k w_k P_KL(Q_k) == c_scale * P_target in R(F)_12."""
    import json as _json
    import subprocess as _sp
    import tempfile as _tf
    from hlib import KERNEL, mf_block_json
    chal = {"challenges": [{"challenge_id": cid, "p": p, "F_monomials": F_json,
                            "P_target_monomials": P_json}]}
    sol = {"blocks": [mf_block_json(A, B, weight=w) for (A, B, w) in blocks]}
    with _tf.NamedTemporaryFile("w", suffix=".json", delete=False) as f1:
        _json.dump(chal, f1)
        cp = f1.name
    with _tf.NamedTemporaryFile("w", suffix=".json", delete=False) as f2:
        _json.dump(sol, f2)
        sp_ = f2.name
    try:
        proc = _sp.run([str(KERNEL), "--eval", cp, cid, sp_],
                       capture_output=True, text=True, timeout=timeout)
        try:
            out = _json.loads(proc.stdout)
        except Exception:
            out = {"status": "FAIL", "raw": proc.stdout[:300]}
        out["_rc"] = proc.returncode
        return out
    finally:
        __import__("pathlib").Path(cp).unlink()
        __import__("pathlib").Path(sp_).unlink()


def fit_weights(class_vecs: list[np.ndarray], target: np.ndarray, p: int):
    """Solve sum_k c_k v_k = c * target with c nonzero, returning (c_k) normalized to c = 1."""
    M = np.array(class_vecs + [(-target) % p], dtype=np.int64).T % p
    K = nullspace_right(M, p)
    for row in K:
        if row[-1] % p:
            inv = pow(int(row[-1]) % p, p - 2, p)
            return [int(x) * inv % p for x in row[:-1]]
    return None
