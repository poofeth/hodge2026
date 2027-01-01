#!/usr/bin/env python3
"""h4_asym.py: Part 2(b) (H4.1) construction over F_p, p = 251 (p = 3 mod 4, F_{p^2} = F_p(i)).

X = V(F) contains k Frobenius-conjugate pairs of planes {Pi_j, conj(Pi_j)} defined over F_{p^2} and
no F_p-rational plane by construction intent (certified separately by plane_free.cpp).  The witness
is a sum of k Weil-restricted rank-8 Koszul blocks [[A_r, -A_i], [A_i, A_r]].

Aut(F) = {1} certificate (all F_p-rational):
  M_F = T^{-1} Theta_F on gl_6 satisfies M_{F o g} = Ad_g^{-1} M_F Ad_g, so Ad_g commutes with M_F
  for every g with F o g = lambda F.  If mu is a simple F_p-root of charpoly(M_F) with eigenvector Y0
  (not scalar) and tr(Y0^2), tr(Y0^3) != 0, then g Y0 g^{-1} = c Y0 forces c^2 = c^3 = 1, so g commutes
  with Y0.  If charpoly(Y0) is squarefree with an F_p-rational eigenvector q0, F(q0) != 0 and the
  covector dF(q0) is nonzero on every other primary component V_chi of Y0, then g is scalar.
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import *  # noqa: E402,F403
from autlib import catalecticant, covariant_operator, rho_matrices  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


# ---- F_{p^2} = F_p(i) polynomials as pairs (re, im) of dicts ----
def cmul(a, b, p):
    ar, ai = a
    br, bi = b
    return (padd(pmul(ar, br, p), pmul(ai, bi, p), p, p - 1), padd(pmul(ar, bi, p), pmul(ai, br, p), p))


def cadd(a, b, p, s=1):
    return (padd(a[0], b[0], p, s % p), padd(a[1], b[1], p, s % p))


def plane_conditions(Pr, Pi, p):
    """Rows (F_p-linear functionals on S_6 coefficients) expressing F(y0 P0 + y1 P1 + y2 P2) == 0 over F_{p^2}."""
    mons6 = monomials(6)
    tm = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]
    tidx = {m: i for i, m in enumerate(tm)}
    # linear forms x_i(y) = sum_k y_k (Pr[k][i] + i Pi[k][i]) as complex ternary polys
    lin = []
    for i in range(6):
        re = {}
        im = {}
        for k in range(3):
            e = [0, 0, 0]
            e[k] = 1
            if Pr[k][i] % p:
                re[tuple(e)] = Pr[k][i] % p
            if Pi[k][i] % p:
                im[tuple(e)] = Pi[k][i] % p
        lin.append((re, im))

    def tm_mul(a, b):
        h = {}
        for m1, c1 in a.items():
            for m2, c2 in b.items():
                mm = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
                h[mm] = (h.get(mm, 0) + c1 * c2) % p
        return {m: c for m, c in h.items() if c}

    def cm(a, b):
        return (
            {m: c for m, c in ((m, (a[0].get(m, 0) * 0)) for m in [])},
        )

    def cmul3(a, b):
        rr = tm_mul(a[0], b[0])
        ii = tm_mul(a[1], b[1])
        ri = tm_mul(a[0], b[1])
        ir = tm_mul(a[1], b[0])
        re = dict(rr)
        for m, c in ii.items():
            re[m] = (re.get(m, 0) - c) % p
        im = dict(ri)
        for m, c in ir.items():
            im[m] = (im.get(m, 0) + c) % p
        return ({m: c for m, c in re.items() if c}, {m: c for m, c in im.items() if c})

    pw = [[({(0, 0, 0): 1}, {})] for _ in range(6)]
    for i in range(6):
        for _ in range(6):
            pw[i].append(cmul3(pw[i][-1], lin[i]))
    rows = np.zeros((2 * len(tm), len(mons6)), dtype=np.int64)
    for j, m in enumerate(mons6):
        t = ({(0, 0, 0): 1}, {})
        for i in range(6):
            if m[i]:
                t = cmul3(t, pw[i][m[i]])
        for mm, c in t[0].items():
            rows[tidx[mm], j] = (rows[tidx[mm], j] + c) % p
        for mm, c in t[1].items():
            rows[len(tm) + tidx[mm], j] = (rows[len(tm) + tidx[mm], j] + c) % p
    return rows


def plane_linear_forms(Pr, Pi, p):
    """Three F_{p^2}-independent linear forms (alpha + i beta) vanishing on the plane."""
    rows = []
    for k in range(3):
        # alpha.A - beta.B = 0 ; alpha.B + beta.A = 0 over F_p, unknowns (alpha, beta) in F_p^12
        rows.append(list(Pr[k]) + [(-x) % p for x in Pi[k]])
        rows.append(list(Pi[k]) + list(Pr[k]))
    N = nullspace_right(np.array(rows, dtype=np.int64), p)  # 6 x 12 basis
    forms = []
    span = np.zeros((0, 12), dtype=np.int64)
    for v in N:
        cand = np.vstack([span, v.reshape(1, -1), np.concatenate([(-v[6:]) % p, v[:6]]).reshape(1, -1)])
        if rank_mod(cand, p) == span.shape[0] + 2:
            span = cand
            forms.append((linform(list(v[:6]), p), linform(list(v[6:]), p)))
        if len(forms) == 3:
            break
    assert len(forms) == 3
    return forms


def koszul_complex_rep(F, forms, p):
    """Solve F = sum_k l_k v_k with l_k = alpha_k + i beta_k, v_k = c_k + i d_k over F_p (real = F, imag = 0)."""
    cols, labels = [], []
    for k, (al, be) in enumerate(forms):
        for part in (0, 1):  # 0: c_k (real), 1: d_k (imag)
            for mon in monomials(5):
                mm = {mon: 1}
                if part == 0:
                    re = pmul(al, mm, p)
                    im = pmul(be, mm, p)
                else:
                    re = pscale(pmul(be, mm, p), p - 1, p)
                    im = pmul(al, mm, p)
                cols.append(np.concatenate([vec_of(re, 6, p), vec_of(im, 6, p)]))
                labels.append((k, part, mon))
    A = np.array(cols, dtype=np.int64).T
    b = np.concatenate([vec_of(F, 6, p), np.zeros(462, dtype=np.int64)])
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    n = A.shape[1]
    assert n not in piv, "F not in the plane ideal"
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, n]
    v = [({}, {}) for _ in range(3)]
    for val, (k, part, mon) in zip(x, labels):
        if val % p:
            v[k][part][mon] = int(val) % p
    return v


def weil_restricted_koszul(forms, v, p):
    u = [(al, be) for (al, be) in forms]
    neg = lambda z: (pscale(z[0], p - 1, p), pscale(z[1], p - 1, p))
    Z = ({}, {})
    u0, u1, u2 = u
    v0, v1, v2 = v
    A = [[v0, v1, v2, Z], [neg(u1), u0, Z, v2], [neg(u2), Z, u0, neg(v1)], [Z, neg(u2), u1, v0]]
    B = [[u0, neg(v1), neg(v2), Z], [u1, v0, Z, neg(v2)], [u2, Z, v0, v1], [Z, u2, neg(u1), u0]]

    def real8(M):
        R8 = [[{} for _ in range(8)] for _ in range(8)]
        for i in range(4):
            for j in range(4):
                re, im = M[i][j]
                R8[i][j] = re
                R8[i][4 + j] = pscale(im, p - 1, p)
                R8[4 + i][j] = im
                R8[4 + i][4 + j] = re
        return R8

    return real8(A), real8(B)


def aut_certificate(F, p, rho):
    from autlib import middle_form
    if rank_mod(middle_form(F, p), p) != 56:
        return {"certified": False, "reason": "middle catalecticant singular"}
    M = covariant_operator(F, p, rho)
    cp = charpoly_mod(M, p)
    mult, _ = fp_root_multiplicities(cp, p)
    for mu, m in mult.items():
        if m != 1 or mu == 84 % p:
            continue
        K = nullspace_right((M - mu * np.eye(36, dtype=np.int64)) % p, p)
        if K.shape[0] != 1:
            continue
        Y0 = K[0].reshape(6, 6) % p
        if np.all((Y0 - Y0[0, 0] * np.eye(6, dtype=np.int64)) % p == 0):
            continue
        t2 = int(np.trace((Y0 @ Y0) % p)) % p
        t3 = int(np.trace((Y0 @ Y0 @ Y0) % p)) % p
        if t2 == 0 or t3 == 0:
            continue
        cpy = charpoly_mod(Y0, p)
        sqf, _ = distinct_degree_profile(cpy, p)
        if not sqf:
            continue
        ym, _ = fp_root_multiplicities(cpy, p)
        for nu in ym:
            q0 = nullspace_right((Y0 - nu * np.eye(6, dtype=np.int64)) % p, p)[0]
            fq0 = peval(F, q0, p)
            if fq0 == 0:
                continue
            grad = np.array([peval(pdiff(F, i, p), q0, p) for i in range(6)], dtype=np.int64)
            # primary components of Y0 other than (x - nu): kernels of chi(Y0) for the cofactor blocks
            other = []
            # factor charpoly(Y0)/(x - nu) via distinct degree pieces: test grad on ker of each F_p-irreducible factor
            # simpler: grad must be nonzero on every Y0-invariant complement piece; use generalized kernels
            rest = [c for c in cpy]
            # divide by (x - nu)
            out = [0] * (len(rest) - 1)
            acc = 0
            for i in range(len(rest) - 1, 0, -1):
                acc = (acc * nu + rest[i]) % p
                out[i - 1] = acc
            rest = ptrim(out)
            # split rest into irreducible factors by brute-force gcd over degrees
            factors = []
            g = rest
            d = 0
            xpoly = [0, 1]
            while len(g) > 1:
                d += 1
                h = upoly_powmod(xpoly, p ** d, g, p)
                diff = ptrim([(a - b) % p for a, b in __import__('itertools').zip_longest(h, [0, 1], fillvalue=0)])
                gg = upoly_gcd(g, diff, p) if diff else list(g)
                if len(gg) > 1:
                    factors.append((d, gg))
                    # divide g by gg
                    a = list(g)
                    inv = pow(gg[-1], p - 2, p)
                    q = [0] * (len(a) - len(gg) + 1)
                    while len(a) >= len(gg):
                        f0 = a[-1] * inv % p
                        s = len(a) - len(gg)
                        q[s] = f0
                        for i, c in enumerate(gg):
                            a[s + i] = (a[s + i] - f0 * c) % p
                        a = ptrim(a)
                    g = ptrim(q)
            ok = True
            checked = []
            for d_, gg in factors:
                if d_ == 1:
                    roots = [t for t in range(p) if sum(c * pow(t, e, p) for e, c in enumerate(gg)) % p == 0]
                    if len(roots) != len(gg) - 1:
                        ok = False
                        break
                    for t in roots:
                        qj = nullspace_right((Y0 - t * np.eye(6, dtype=np.int64)) % p, p)[0]
                        val = int((qj @ grad) % p)
                        checked.append((1, int(t), val))
                        if val == 0:
                            ok = False
                else:
                    if len(gg) - 1 != d_:
                        ok = False  # several irreducible factors of equal degree: not handled, resample
                        break
                    P = np.zeros((6, 6), dtype=np.int64)
                    Pw = np.eye(6, dtype=np.int64)
                    for c in gg:
                        P = (P + c * Pw) % p
                        Pw = (Pw @ Y0) % p
                    Kc = nullspace_right(P, p)
                    vals = (Kc @ grad) % p
                    checked.append((d_, None, int(np.count_nonzero(vals))))
                    if not np.any(vals):
                        ok = False
                if not ok:
                    break
            if ok:
                return {"certified": True, "mu_M": int(mu), "trace_Y0_sq": t2, "trace_Y0_cube": t3,
                        "Y0": Y0.tolist(), "nu": int(nu), "q0": q0.tolist(), "F_q0": int(fq0),
                        "factor_degrees_rest": [d_ for d_, _ in factors], "checked_components": checked,
                        "charpoly_M_Fp_roots": mult}
    return {"certified": False, "charpoly_M_Fp_roots": mult}


def main(p: int = 251, npairs: int = 8, seed: int = 2026):
    rng = random.Random(seed)
    rho = rho_matrices(p)
    planes = []
    rows = []
    for _ in range(npairs):
        Pr = [[rng.randrange(p) for _ in range(6)] for _ in range(3)]
        Pi = [[rng.randrange(p) for _ in range(6)] for _ in range(3)]
        planes.append((Pr, Pi))
        rows.append(plane_conditions(Pr, Pi, p))
    Mrows = np.vstack(rows)
    N = nullspace_right(Mrows, p)
    info = {"p": p, "npairs": npairs, "conditions_rank": int(rank_mod(Mrows, p)), "family_dim": int(N.shape[0])}
    print(json.dumps(info), flush=True)
    best = None
    for trial in range(40):
        c = np.array([rng.randrange(p) for _ in range(N.shape[0])], dtype=np.int64)
        Fv = (c @ N) % p
        F = poly_of(Fv, 6, p)
        cats = [int(rank_mod(catalecticant(F, a, p), p)) for a in (1, 2, 3)]
        if cats != [6, 21, 56]:
            continue
        cert = aut_certificate(F, p, rho)
        if not cert["certified"]:
            continue
        tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
        print("trial", trial, "cats", cats, "aut", cert["certified"], "smooth", tw["smooth"], flush=True)
        if tw["smooth"]:
            best = (F, cats, cert, tw)
            break
    assert best is not None, "no smooth certified sample"
    F, cats, cert, tw = best
    blocks = []
    weights = []
    for (Pr, Pi) in planes:
        forms = plane_linear_forms(Pr, Pi, p)
        v = koszul_complex_rep(F, forms, p)
        A8, B8 = weil_restricted_koszul(forms, v, p)
        assert check_mf(A8, B8, F, p)
        w = rng.randrange(1, p)
        weights.append(w)
        blocks.append(mf_block_json(A8, B8, w))
    kl = run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": blocks})
    P = kl["P_KL_monomials"]
    # individual pair classes for rank bookkeeping
    indiv = []
    for b in blocks:
        bb = dict(b)
        bb["weight"] = 1
        indiv.append(run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": [bb]})["P_KL_monomials"])
    hk = run_hlab("hker", p, {"F_monomials": to_json_poly(F), "P_list": [P] + indiv, "kernel": False})
    ranks = [r["rank"] for r in hk["results"]]
    out = {"p": p, "npairs": npairs, "planes": [{"re": Pr, "im": Pi} for Pr, Pi in planes],
           "F": to_json_poly(F), "cats": cats, "aut_certificate": cert, "smooth_dims": tw["dims"],
           "weights": weights, "blocks": blocks, "P_target": P, "hessian_rank_total": ranks[0],
           "hessian_rank_pairs": ranks[1:], **info}
    (ROOT / "data" / f"h4_asym_p{p}_k{npairs}.json").write_text(json.dumps(out))
    print(json.dumps({k: v for k, v in out.items() if k in ("cats", "hessian_rank_total", "hessian_rank_pairs", "conditions_rank", "family_dim")}))
    print(json.dumps({k: v for k, v in cert.items() if k != "Y0"}))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 251, int(sys.argv[2]) if len(sys.argv) > 2 else 8)
