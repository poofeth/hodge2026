#!/usr/bin/env python3
"""blind.py: the blind inverse Orlov solver for non-Koszul determinantal-linkage residual surfaces.

Input: the pair (F_1, P_target) only, where X_1 = V(F_1) is a smooth sextic fourfold over F_p and
P_target is a degree-12 form representing a class in R(F_1)_12. Nothing about the hidden linkage
data (the Koszul ideals, the matrix M, the quintic D, the deformation direction b) is used.

Cascade, with the stage that each step closes:

  A1  Graded annihilator a_d = Ann_{R(F_1)}(P_target)_d for d = 1 .. 6, by one Hessian dump
      followed by a downward multiplication recursion. The socle degree 24 of the Artinian
      Gorenstein ring R(F_1) makes the recursion exact: a form of degree d < 24 killed by every
      variable is zero.
  A2  The anchor. The minimal degree d0 with a_{d0} nonzero, together with dim a_{d0} = 1, hands
      over the lowest degree generator w_2 of the hidden residual ideal I_R exactly.
  A3  The relaxation ideal b = (a_3, a_4) and the two small quotients N_5 = a_5 / b_5 and
      Q_6 = a_6 / b_6. Because the hidden relation F_1 = w . u' + D b places every w_j inside b,
      the class of D b in Q_6 equals the class of F_1, which vanishes. That turns the recovery of
      the deformation direction into a rank-one problem for the bilinear map N_5 x S_1 -> Q_6, a
      4 by 6 problem solved by one exhaustive scan of P(N_5) = P^3.
  A4  The colon space U_D = {q in S_2 : q D in b_7}, which the non-Koszul syzygies adj(N) w = D u
      force to contain the hidden Koszul quadrics u. Measured splitting: U_D = u + b S_1 + u',
      where u' are the degree-2 generators of the second hidden Koszul ideal.
  A5  The plane in the anchor cubic. Writing w_2 = sum_a lambda_a q_a + b m over a complement of
      b S_1 inside U_D and asking the 5 by 6 coefficient matrix to have rank 3 recovers the three
      linear forms l with w_2 in (l), that is a plane inside the cubic fourfold V(w_2), and with it
      the Koszul quadrics up to the antisymmetric gauge u -> u + b (a x l).
  A6  Linear completion. The gauge acts trivially on the dimension of a_4 cap (U)_4, which is 8 for
      every gauge value, so any gauge representative yields a valid CI (w_2, w_0, w_1). The quintic
      D follows from F_1 - D b in (w)_6 and the multipliers u' from F_1 = sum w_j u'_j + D b.
  A7  The reduced rank-7 matrix factorization assembled from the length-3 resolution of S / I_R.

The gauge orbit is a genuine 3-parameter family of residual ideals on X_1 with one and the same
Kapustin-Li class; the planted ideal is the gauge-zero member.
"""
from __future__ import annotations

import json
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from hlib import (HLAB, from_json_poly, pdiff, peval, ideal_degree_part, intersect_rowspaces, left_kernel,
                  mon_index, monomials, nullspace_right, padd, pclean, pdeg, pmul, poly_of, pscale,
                  rank_mod, read_hdump, row_space, rref, to_json_poly, vec_of)
from linkage import adj3, det3, eisenbud_mf, full_resolution, solve_N
from scan import (det_mod_small, filter_singular, pick_rows_cols, refine_by_minors,
                  scan_singular_points)


# ---------------------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------------------
def complement(big: np.ndarray, small: np.ndarray, p: int) -> np.ndarray:
    """Rows of big that extend small to a basis of small + rowspace(big)."""
    out, cur = [], row_space(small, p) if small.size else small
    if cur.size == 0:
        cur = np.zeros((0, big.shape[1]), dtype=np.int64)
    for r in big:
        if rank_mod(np.vstack([cur, r.reshape(1, -1)]), p) > cur.shape[0]:
            out.append(r)
            cur = row_space(np.vstack([cur, r.reshape(1, -1)]), p)
    return np.array(out, dtype=np.int64).reshape(len(out), big.shape[1])


def solve_affine(A: np.ndarray, rhs: np.ndarray, p: int):
    """One solution of A x = rhs plus a basis of the kernel, or None if inconsistent."""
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


# ---------------------------------------------------------------------------------------
# A1: the graded annihilator of the class
# ---------------------------------------------------------------------------------------
def annihilator(F1_json, P_json, p: int, dump_path: str) -> dict:
    payload = {"F_monomials": F1_json, "P_list": [P_json], "kernel": False}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        inp = fh.name
    try:
        proc = subprocess.run([str(HLAB), "hdump", str(p), inp, dump_path],
                              capture_output=True, text=True, timeout=7200)
        meta = json.loads(proc.stdout)
    finally:
        Path(inp).unlink()
    if meta.get("status") != "OK" or not meta.get("smooth"):
        raise RuntimeError(f"hlab hdump failed or X_1 not smooth: {str(meta)[:200]}")
    _, C6, Hs = read_hdump(dump_path)
    A = {6: left_kernel((C6 @ Hs[0]) % p, p)}
    for k in range(5, 0, -1):
        Lf = nullspace_right(A[k + 1], p)
        idx = mon_index(k + 1)
        mons = monomials(k)
        blocks = []
        for i in range(6):
            Mi = np.zeros((len(mons), len(monomials(k + 1))), dtype=np.int64)
            for a, m in enumerate(mons):
                mm = list(m)
                mm[i] += 1
                Mi[a, idx[tuple(mm)]] = 1
            blocks.append((Mi @ Lf.T) % p)
        A[k] = left_kernel(np.hstack(blocks), p)
    return {"a": A, "hessian_rank": meta["results"][0]["rank"], "dims": meta["dims"],
            "smooth": bool(meta["smooth"])}


# ---------------------------------------------------------------------------------------
# A3: deformation direction and the class of the top generator
# ---------------------------------------------------------------------------------------
def recover_b_and_D(A, p, report):
    w2 = poly_of(A[3][0], 3, p)
    bgens = [w2] + [poly_of(r, 4, p) for r in A[4]]
    b5 = row_space(ideal_degree_part(bgens, 5, p), p)
    b6 = row_space(ideal_degree_part(bgens, 6, p), p)
    b7 = row_space(ideal_degree_part(bgens, 7, p), p)
    N5 = complement(A[5], b5, p)
    L6 = nullspace_right(b6, p)
    img = row_space(np.array([(L6 @ r) % p for r in A[6]], dtype=np.int64), p)

    # express the image of a vector of S_6 in coordinates relative to the basis img
    def to_img(v):
        x, _ = solve_affine(img.T % p, (L6 @ (v % p)) % p, p)
        return x
    PSI = np.zeros((N5.shape[0], 6, img.shape[0]), dtype=np.int64)
    for a in range(N5.shape[0]):
        da = poly_of(N5[a], 5, p)
        for k, m in enumerate(monomials(1)):
            c = to_img(vec_of(pmul(da, {m: 1}, p), 6, p))
            if c is None:
                raise RuntimeError("D times linear form leaves a_6")
            PSI[a, k] = c
    report["dim_b5_b6_b7"] = [int(b5.shape[0]), int(b6.shape[0]), int(b7.shape[0])]
    report["dim_N5"] = int(N5.shape[0])
    report["dim_Q6"] = int(img.shape[0])
    return w2, bgens, (b5, b6, b7), N5, img, PSI, L6


def _scan_kernel_points(blocks: np.ndarray, p: int, rng, report, label, picks: int = 3):
    """Exhaustively find [c] in P^{m-1} such that sum_a c_a blocks[a] has a nontrivial right
    kernel, where blocks has shape (m, R, C) with R >= C. One interpolated minor sweeps the whole
    projective space; further minors filter the survivors; the exact rank settles each one."""
    m, R, C = blocks.shape
    t0 = time.time()
    rows, cols = pick_rows_cols(blocks, C, p, rng)
    cand = scan_singular_points(blocks, rows, cols, p)
    report[f"{label}_scan_seconds"] = round(time.time() - t0, 1)
    report[f"{label}_first_minor_hits"] = int(cand.shape[0])
    # The singular locus of one minor also contains a large component on which the rank collapses
    # much further. The wanted solution has a kernel of dimension exactly 1, so keep that stratum.
    cand = refine_by_minors(cand, blocks, p, rng, want_kernel_dim=1)
    report[f"{label}_candidates"] = int(cand.shape[0])
    out = []
    for c in cand[:256]:
        M = np.tensordot(c % p, blocks, axes=(0, 0)) % p
        K = nullspace_right(M, p)
        if K.shape[0] >= 1:
            out.append((c % p, K))
    report[f"{label}_verified"] = len(out)
    report[f"{label}_seconds"] = round(time.time() - t0, 1)
    return out


def scan_rank_one(PSI, p, report, label):
    """Recover the deformation direction: find [c] in P(N_5) and h in S_1 with [c h] = 0 in Q_6."""
    blocks = np.transpose(PSI, (0, 2, 1)) % p           # (m, Q6, 6)
    rng = np.random.default_rng(20261231)
    return _scan_kernel_points(blocks, p, rng, report, label)


# ---------------------------------------------------------------------------------------
# A5: the plane inside the anchor cubic
# ---------------------------------------------------------------------------------------
def recover_plane(w2, qbas, b_form, UD, p, report):
    """Recover a plane inside the cubic fourfold V(w_2) and with it the Koszul quadrics.

    Write w_2 = sum_a lambda_a q_a + b m over a complement q of b S_1 inside the colon space. The
    only freedom is lambda_a -> lambda_a + s_a b with m corrected, so the coefficient matrix moves
    in the rank-one family L_0 + s b^T. Every plane that the construction can produce is cut by
    three forms of the shape zeta^T L_0 + t b, hence contains the line given by the right kernel of
    L_0. Finding the plane is then the classical step of locating a plane through a known line
    inside a cubic fourfold: writing the plane as the span of the line and one further point z,
    the coefficient of the first power of the new parameter gives three linear conditions on z,
    and the remaining three conditions are checked exactly.
    """
    cols, labels = [], []
    for a, q in enumerate(qbas):
        for m in monomials(1):
            cols.append(vec_of(pmul(q, {m: 1}, p), 3, p))
            labels.append(("l", a, m))
    for m in monomials(2):
        cols.append(vec_of(pmul(b_form, {m: 1}, p), 3, p))
        labels.append(("m", 0, m))
    A = np.array(cols, dtype=np.int64).T
    x0, K = solve_affine(A, vec_of(w2, 3, p), p)
    if x0 is None:
        raise RuntimeError("the anchor cubic is not in the ideal generated by the colon quadrics")
    nq = len(qbas)
    idx1 = {m: i for i, m in enumerate(monomials(1))}
    L0 = np.zeros((nq, 6), dtype=np.int64)
    for val, lab in zip(x0, labels):
        if lab[0] == "l":
            L0[lab[1], idx1[lab[2]]] = int(val) % p
    report["plane_affine_dim"] = int(K.shape[0])
    report["plane_L0_rank"] = int(rank_mod(L0, p))

    line = nullspace_right(L0, p)                    # points annihilated by every row of L_0
    report["line_dim"] = int(line.shape[0])
    if line.shape[0] < 2:
        raise RuntimeError("the coefficient matrix leaves no line to work with")
    # the anchor cubic must vanish on that line
    xv, yv = line[0] % p, line[1] % p

    def cub(a_, b_, c_=None, zv=None):
        pt = (a_ * xv + b_ * yv) % p if zv is None else (a_ * xv + b_ * yv + c_ * zv) % p
        return peval(w2, pt, p)

    line_vals = [cub(a_, b_) for a_ in range(3) for b_ in range(3)]
    report["anchor_vanishes_on_line"] = bool(all(v % p == 0 for v in line_vals))
    if not report["anchor_vanishes_on_line"]:
        raise RuntimeError("the anchor cubic does not vanish on the recovered line")

    # first order conditions on z: the coefficient of gamma in w_2(alpha x + beta y + gamma z) is a
    # quadratic form in (alpha, beta) whose three coefficients are linear in z
    grad = [pdiff(w2, v, p) for v in range(6)]

    def lin_rows():
        rows = []
        for (ca, cb) in ((2, 0), (1, 1), (0, 2)):
            r = np.zeros(6, dtype=np.int64)
            for v in range(6):
                # coefficient of alpha^ca beta^cb in (d w_2 / d x_v)(alpha x + beta y)
                acc = 0
                for mon, coef in grad[v].items():
                    # expand (alpha x + beta y)^mon
                    term = [1]
                    for k, e in enumerate(mon):
                        for _ in range(e):
                            term = _mul_ab(term, [int(xv[k]) % p, int(yv[k]) % p], p)
                    if ca < len(term):
                        acc = (acc + coef * term[ca]) % p
                r[v] = acc % p
            rows.append(r)
        return np.array(rows, dtype=np.int64)

    Lz = lin_rows()
    Z = nullspace_right(np.vstack([Lz, line % p]), p)
    if Z.shape[0] == 0:
        Z = nullspace_right(Lz, p)
    report["plane_z_candidates"] = int(Z.shape[0])
    for zv in Z:
        pts = [(a_, b_, c_) for a_ in range(4) for b_ in range(4) for c_ in range(4)]
        if not all(peval(w2, (a_ * xv + b_ * yv + c_ * (zv % p)) % p, p) % p == 0 for a_, b_, c_ in pts):
            continue
        plane = np.vstack([xv, yv, zv % p]) % p
        if rank_mod(plane, p) < 3:
            continue
        lf = [poly_of(r, 1, p) for r in nullspace_right(plane, p)]
        if len(lf) != 3:
            continue
        v = _solve_cofactors(w2, lf, UD, p)
        if v is not None:
            report["plane_found"] = True
            return lf, v
    raise RuntimeError("no plane through the recovered line lies inside the anchor cubic")


def _mul_ab(poly_list, pair, p):
    """Multiply a univariate list in alpha (coefficients of alpha^i beta^(n-i)) by (x_k alpha + y_k beta)."""
    out = [0] * (len(poly_list) + 1)
    for i, c in enumerate(poly_list):
        if c % p == 0:
            continue
        out[i + 1] = (out[i + 1] + c * pair[0]) % p
        out[i] = (out[i] + c * pair[1]) % p
    return out


def _solve_cofactors(w2, lf, UD, p):
    """Solve w_2 = sum_j l_j v_j with every v_j in the colon space."""
    cols, lab = [], []
    for j, l in enumerate(lf):
        for a in range(UD.shape[0]):
            cols.append(vec_of(pmul(l, poly_of(UD[a], 2, p), p), 3, p))
            lab.append((j, a))
    A = np.array(cols, dtype=np.int64).T
    sol, _ = solve_affine(A, vec_of(w2, 3, p), p)
    if sol is None:
        return None
    v = [dict() for _ in range(3)]
    for val, (j, a) in zip(sol, lab):
        if val % p:
            v[j] = padd(v[j], pscale(poly_of(UD[a], 2, p), int(val) % p, p), p)
    if any(not pclean(f, p) for f in v):
        return None
    if rank_mod(np.array([vec_of(f, 2, p) for f in v]), p) != 3:
        return None
    return v


# ---------------------------------------------------------------------------------------
# full cascade
# ---------------------------------------------------------------------------------------
def blind_solve(F1_json, P_json, p: int, dump_path: str, verbose=True) -> dict:
    rep: dict = {"p": p}
    t_start = time.time()
    F1 = from_json_poly(F1_json)

    # A1
    t0 = time.time()
    ann = annihilator(F1_json, P_json, p, dump_path)
    A = ann["a"]
    rep["annihilator_dims"] = {d: int(A[d].shape[0]) for d in range(1, 7)}
    rep["hessian_rank"] = int(ann["hessian_rank"])
    rep["macaulay_dims"] = ann["dims"]
    rep["annihilator_seconds"] = round(time.time() - t0, 1)
    if verbose:
        print(f"  A1 annihilator dims {rep['annihilator_dims']} "
              f"hessian rank {rep['hessian_rank']} ({rep['annihilator_seconds']} s)", flush=True)

    # A2 anchor
    d0 = min(d for d in range(1, 7) if A[d].shape[0] > 0)
    rep["anchor_degree"] = int(d0)
    rep["anchor_dim"] = int(A[d0].shape[0])
    if d0 != 3 or A[3].shape[0] != 1:
        rep["status"] = "profile_not_supported"
        return rep
    w2 = poly_of(A[3][0], 3, p)
    rep["anchor"] = to_json_poly(w2)

    # A3 relaxation quotients and the rank-one scan
    t0 = time.time()
    w2, bgens, (b5, b6, b7), N5, img, PSI, L6 = recover_b_and_D(A, p, rep)
    xF, _ = solve_affine(img.T % p, (L6 @ vec_of(F1, 6, p)) % p, p)
    rep["F1_class_in_Q6_is_zero"] = bool(xF is not None and not (xF % p).any())
    if not rep["F1_class_in_Q6_is_zero"]:
        rep["status"] = "unexpected_F1_class_in_Q6"
        return rep
    sols = scan_rank_one(PSI, p, rep, "bD")
    rep["bD_seconds"] = round(time.time() - t0, 1)
    if verbose:
        print(f"  A3 dim N5 {rep['dim_N5']} dim Q6 {rep['dim_Q6']} -> "
              f"{len(sols)} rank-one solutions ({rep['bD_seconds']} s)", flush=True)
    if not sols:
        rep["status"] = "no_rank_one_solution"
        return rep

    last_error = None
    for c, K in sols:
        for krow in K:
            try:
                out = _complete(F1, w2, A, b7, N5, c, krow, p, dict(rep), verbose)
            except Exception as exc:  # try the next candidate
                last_error = str(exc)
                continue
            if out is not None:
                out["total_seconds"] = round(time.time() - t_start, 1)
                return out
    rep["status"] = "completion_failed"
    rep["last_error"] = last_error
    return rep


def _complete(F1, w2, A, b7, N5, c, krow, p, rep, verbose):
    D0 = poly_of((c @ N5) % p, 5, p)
    b_form = poly_of(krow, 1, p)
    if not pclean(b_form, p):
        return None
    rep["recovered_b"] = to_json_poly(b_form)

    # A4 colon space
    t0 = time.time()
    L7 = nullspace_right(b7, p)
    rows = np.array([(L7 @ vec_of(pmul(D0, {m: 1}, p), 7, p)) % p for m in monomials(2)],
                    dtype=np.int64)
    UD = left_kernel(rows, p)
    bS1 = row_space(np.array([vec_of(pmul(b_form, {m: 1}, p), 2, p) for m in monomials(1)]), p)
    rep["dim_U_colon"] = int(UD.shape[0])
    rep["bS1_inside_colon"] = bool(rank_mod(np.vstack([UD, bS1]), p) == UD.shape[0])
    V5 = complement(UD, bS1, p)
    rep["dim_V5"] = int(V5.shape[0])
    rep["colon_seconds"] = round(time.time() - t0, 1)
    if verbose:
        print(f"  A4 colon dim {rep['dim_U_colon']} (b S_1 inside: {rep['bS1_inside_colon']}), "
              f"complement dim {rep['dim_V5']} ({rep['colon_seconds']} s)", flush=True)
    if not rep["bS1_inside_colon"] or V5.shape[0] < 3:
        return None

    # A5 plane in the cubic
    qbas = [poly_of(r, 2, p) for r in V5]
    lp, u_part = recover_plane(w2, qbas, b_form, UD, p, rep)
    chk = {}
    for i in range(3):
        chk = padd(chk, pmul(lp[i], u_part[i], p), p)
    rep["anchor_equals_l_dot_u"] = bool(pclean(chk, p) == pclean(w2, p))
    if not rep["anchor_equals_l_dot_u"]:
        return None
    if verbose:
        print(f"  A5 plane inside the anchor cubic found, anchor factors as l . u", flush=True)

    # A6 linear completion
    t0 = time.time()
    U4 = row_space(ideal_degree_part(u_part, 4, p), p)
    W4 = intersect_rowspaces(A[4], U4, p)
    rep["dim_a4_cap_U4"] = int(W4.shape[0])
    w2S1 = row_space(ideal_degree_part([w2], 4, p), p)
    extra = complement(W4, w2S1, p)
    rep["num_extra_quartics"] = int(extra.shape[0])
    if extra.shape[0] != 2:
        return None
    w_rec = [poly_of(extra[0], 4, p), poly_of(extra[1], 4, p), w2]
    W6 = row_space(ideal_degree_part(w_rec, 6, p), p)
    Lw = nullspace_right(W6, p)
    colsD = np.array([(Lw @ vec_of(pmul({m: 1}, b_form, p), 6, p)) % p for m in monomials(5)],
                     dtype=np.int64).T
    Dsol, Dker = solve_affine(colsD, (Lw @ vec_of(F1, 6, p)) % p, p)
    if Dsol is None:
        return None
    D_rec = poly_of(Dsol, 5, p)
    rep["D_solve_kernel_dim"] = int(Dker.shape[0])
    I_R = w_rec + [D_rec]
    IR6 = row_space(ideal_degree_part(I_R, 6, p), p)
    rep["F1_in_I_R"] = bool(in_span(IR6, vec_of(F1, 6, p), p))
    if not rep["F1_in_I_R"]:
        return None
    # A7 matrix factorization. The quintic that the resolution needs is det(N) for w = N u, which
    # may differ from the particular solution of the linear system above by an element of (w)_5.
    # The multipliers are solved for together with the coefficient of that quintic.
    t0 = time.time()
    N = solve_N(u_part, w_rec, p)
    adjN = adj3(N, p)
    D_mf = det3(N, p)
    rep["deg_D_from_det_N"] = int(pdeg(D_mf)) if pclean(D_mf, p) else -1
    if rep["deg_D_from_det_N"] != pdeg(D_rec):
        return None
    gens_mf = w_rec + [D_mf]
    cols5, lab5 = [], []
    for j, gf in enumerate(gens_mf):
        for mm in monomials(6 - pdeg(gf)):
            cols5.append(vec_of(pmul(gf, {mm: 1}, p), 6, p))
            lab5.append((j, mm))
    A5m = np.array(cols5, dtype=np.int64).T
    usol, _ = solve_affine(A5m, vec_of(F1, 6, p), p)
    rep["completion_seconds"] = round(time.time() - t0, 1)
    rep["F1_in_I_R_with_det_N"] = bool(usol is not None)
    if usol is None:
        return None
    mult = [dict() for _ in range(4)]
    for val, (j, mm) in zip(usol, lab5):
        if val % p:
            mult[j] = padd(mult[j], {mm: int(val) % p}, p)
    up_rec = mult[:3]
    beta = mult[3]
    if not pclean(beta, p):
        return None
    d1, d2, d3, g1, g2, g3 = full_resolution(u_part, w_rec, D_mf, adjN, p)
    s0 = [[up_rec[0]], [up_rec[1]], [up_rec[2]], [beta]]
    Amf, Bmf, last_ok, s2_ok = eisenbud_mf(F1, d1, d2, d3, g1, g2, g3, s0, p)
    rep["mf_seconds"] = round(time.time() - t0, 1)
    rep["E_degrees"] = {"E1": g1, "E2": g2, "E3": g3}
    rep["homotopy_identities"] = {"last": bool(last_ok), "s2": bool(s2_ok)}
    D_rec = D_mf
    I_R = w_rec + [D_rec]
    rep["status"] = "ok"
    rep["recovered"] = {
        "w": [to_json_poly(f) for f in w_rec], "D": to_json_poly(D_rec),
        "b": to_json_poly(b_form), "beta": to_json_poly(beta),
        "u": [to_json_poly(f) for f in u_part],
        "up": [to_json_poly(f) for f in up_rec],
        "l": [to_json_poly(f) for f in lp],
        "mf_A": [[to_json_poly(f) for f in r] for r in Amf],
        "mf_B": [[to_json_poly(f) for f in r] for r in Bmf],
    }
    if verbose:
        print(f"  A6/A7 recovered I_R with generator degrees "
              f"{[pdeg(f) for f in w_rec] + [pdeg(D_rec)]} and a rank-{len(Amf)} "
              f"factorization ({rep['completion_seconds']} + {rep['mf_seconds']} s)", flush=True)
    return rep
