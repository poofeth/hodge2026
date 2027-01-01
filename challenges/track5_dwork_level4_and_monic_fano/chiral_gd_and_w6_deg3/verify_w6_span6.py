#!/usr/bin/env python3
"""verify_w6_span6.py: standalone verifier for Task 2 (Hypothesis H3.1) of Wave 3c Thread 2c.

Claim.  On the determinantal datum (u, M, w, D) of the Wave 3b integer sextic (data/w6_multi3_construction_Q.json,
so that R = V(w, D) is the same non-Koszul residual surface) there is a smooth integer x_5-even sextic
X = V(F), F = w . g + D h, containing SIX coplanar weighted complete intersections S_t = V(l, lam_t, Q_0)
(the faces of a hexahedron on the quadric threefold V(l, Q_0)) and R, and the certified span of tau-invariant
algebraic classes in R(F)_12^{tau = +1} (dimension 730) is 6 = 5 (faces, whose sum is 2 h^2) + 1 (R) at
p = 251, 1009 (and a third prime), against 4 = 3 + 1 for the Wave 3b sextic.

Checks (exit 0 iff all pass; receipt receipts/verify_w6_span6.json):
  S0  Wave 3b baseline recomputed from data/w6_multi3_construction_Q_p251.json: rank(CI) = 3, rank(CI + R) = 4,
      and the parameter count: three general CIs leave a 31-dimensional kernel (24 effective sextic parameters);
  S0b room left in the ORIGINAL Wave 3b planting family (datum plus its three general CIs, 24 effective sextic
      parameters): one further planted surface (a fourth general CI, or a CI sharing a conic with S_1) leaves at
      most 4 parameters and kills the x_5^6 coefficient (P_5 on X, singular); two further ones leave only F = 0.
      Hence a fifth and sixth class need a re-planting on the same datum;
  S1  same determinantal datum as Wave 3b; degrees, x_5-evenness, w = M^T u, D = det M, F = w . g + D h over Z,
      content 1;
  S2  exact identities over Z: c1 D = L1 Q_D - L0 A_D, D = dcoef lam_1 lam_2 lam_3 on V(l, Q_0), and
      F = l P_5 + Q_0 P_4 + c_prod lam_1 ... lam_6, hence all six faces lie on X in characteristic zero;
      g = l a + Q_0 a', h = c0 lam_4 lam_5 lam_6 + l b + Q_0 b';
  S3  the planting system over Q (Fraction RREF): 113 unknowns, 84 conditions, rank 54, kernel 59 (52 effective),
      coefficient of prod lam free, x_5^6 functional not identically zero on the kernel (no P_5 obstruction);
      the explicit 55-parameter family has effective dimension 52 (it is the whole solution space);
  S4  structural negative control: for a generic hexahedron (generic l, Q_0, lam_t) the same 84 conditions force
      the coefficient of prod lam to vanish (rank 54 -> 55), i.e. X would contain the threefold V(l, Q_0);
      and the hexahedron together with one general CI of the Wave 3b sextic also forces it;
  S5  per prime: reduction of the integer data, generic hexahedron (any four planes independent, smooth face
      conics, smooth double conics, triple points off the branch locus), smooth sextic (Macaulay tower
      426 / 1751 / 426 / 1 / 0), x_5-odd part of R(F)_12 of dimension 730, h != 0, F(P_5) != 0, F in none of
      (u), (w), (M g), D h not in (w), six faces on X by ideal membership with rank-4 Koszul factorisations,
      Eisenbud factorisation of R with one unit, reduced rank 6, entry degrees 1..5;
  S6  per prime: Kapustin-Li classes of the six faces and of R are x_5-odd, rank(faces) = 5, the six face
      classes sum to zero, rank(faces + R) = 6, and the independent C++ kernel accepts the rank-6 block;
  S7  per prime: residue pairing (socle of R(F) in degree 24) is perfect on the x_5-odd part (rank 730) and the
      Gram matrix of the seven classes is kappa0 times the intersection matrix predicted by geometry:
      faces 100/3 on the diagonal and -20/3 off it (S^2 = 34, S.S' = -6), R.S_t = (12, 24, 24, 0, 0, 0),
      R^2 = 282 (the same value as on the Wave 3b sextic, recomputed there);
  S8  independent geometric count: the scheme R cap S_t has length 12, 24, 24, 0, 0, 0 (Hilbert function);
  S9  planted faults: corrupted h breaks a face incidence; a corrupted factorisation is rejected by check_mf and
      by the C++ kernel; a face on a different quadric is not on X; dropping the prod lam term gives a sextic
      through the threefold V(l, Q_0) and the tower reports it singular; a seventh coplanar face is not on X;
      an x_5-even component is detected; a random x_5-odd vector raises the rank to 7.
  S10 bonus (data/w6_hexa8_construction_Q.json, same datum and same hexahedron): two further weighted complete
      intersections, each sharing a conic with one face, lie on a second smooth integer sextic (exact incidence
      over Z); at p = 251 and 1009 the ranks are 5 (faces), 7 (all eight planted CIs), 8 (with R), and
      the residue pairing reproduces S_7.S_f = -6, S_7.S_t = 2 (t != f), S_7^2 = 34, S_7.S_8 = 0, S_7.R = 0.
Usage: python3 verify_w6_span6.py [--quick] [--no-bonus]   (--quick skips the third prime)
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import (check_mf, from_json_poly, koszul_4x4, left_kernel, minimize_mf, monomials, nullspace_right, padd, pclean,  # noqa: E402
                  pdeg, pmul, rank_mod, run_hlab, to_json_poly)
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402

QCON = HERE / "data" / "w6_hexa6_construction_Q.json"
BASE_Q = HERE / "data" / "w6_multi3_construction_Q.json"
BASE_P = HERE / "data" / "w6_multi3_construction_Q_p251.json"
THIRD_PRIME = 509
T_START = time.time()
REC = {"checks": {}, "all_passed": True}


def check(name, ok, detail):
    REC["checks"][name] = {"passed": bool(ok), "detail": detail}
    REC["all_passed"] &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:520]}  ({time.time()-T_START:.1f}s)", flush=True)


# ---------------------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------------------
def v_of(M, g, p):
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], g[j], p), p)
    return v


def tower(p, F):
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
    dims = tw.get("dims", [None] * 26)
    par = tw.get("parity_dims", {}).get("12", {})
    odd12 = int(sum(v for k, v in par.items() if int(k) & 4))
    good = bool(tw.get("smooth")) and [dims[6], dims[12], dims[18], dims[24], dims[25]] == [426, 1751, 426, 1, 0] and odd12 == 730
    return good, {"smooth": tw.get("smooth"), "dims_6_12_18_24_25": [dims[i] if len(dims) > i else None for i in (6, 12, 18, 24, 25)], "x5_odd_dim_R12": odd12,
                  "aborted_singular": tw.get("aborted_singular")}


def hexa_genericity(l, lams, Q0, p):
    from hlib import det_mod
    t0 = H.T0(H.reduce_mod(l, p), H.reduce_mod(Q0, p), p)
    keep = t0.keep
    vecs = []
    for lam in lams:
        r = t0.restrict(H.reduce_mod(lam, p), 0)
        v = [0] * 4
        for m, c in r.items():
            v[keep.index(m.index(1))] = c % p
        vecs.append(v)
    V = np.array(vecs, dtype=np.int64)
    indep = all(rank_mod(V[list(S)], p) == 4 for S in itertools.combinations(range(len(lams)), 4))
    G2 = np.zeros((4, 4), dtype=np.int64)
    for m, c in t0.qr.items():
        a, b = [keep.index(i) for i in range(5) if m[i] for _ in range(m[i])]
        if a == b:
            G2[a, a] = (G2[a, a] + 2 * c) % p
        else:
            G2[a, b] = (G2[a, b] + c) % p
            G2[b, a] = (G2[b, a] + c) % p

    def nondeg(rows):
        K = nullspace_right(V[rows], p)
        return det_mod((K @ G2 @ K.T) % p, p) != 0
    faces = sum(nondeg([t]) for t in range(len(lams)))
    doubles = sum(nondeg([s, t]) for s, t in itertools.combinations(range(len(lams)), 2))
    triples = sum(nondeg([r, s, t]) for r, s, t in itertools.combinations(range(len(lams)), 3))
    ok = indep and faces == 6 and doubles == 15 and triples == 20
    return ok, {"any_four_planes_independent": bool(indep), "smooth_face_conics": int(faces), "smooth_double_conics": int(doubles), "triple_points_off_branch": int(triples)}


def linear_restriction(polys, forms, p):
    """restrict polynomials (6 variables) to the linear subspace cut out by the linear forms `forms` (mod p):
    substitute x = sum_i y_i v_i with v_i a basis of the common kernel; output polynomials in y_0..y_{k-1} stored
    with 6-tuple exponents (padded with zeros)."""
    A = np.array([H.lin_coeffs(H.reduce_mod(f, p)) for f in forms], dtype=np.int64) % p
    K = nullspace_right(A, p)                                    # rows v_i in F_p^6
    k = K.shape[0]
    subs = []
    for j in range(6):                                           # x_j = sum_i K[i][j] y_i
        f = {}
        for i in range(k):
            if K[i, j] % p:
                e = [0] * 6
                e[i] = 1
                f[tuple(e)] = int(K[i, j]) % p
        subs.append(f)
    pw = [[H.gpow(subs[j], e, p) for e in range(7)] for j in range(6)]
    out = []
    for f in polys:
        acc = {}
        for m, c in f.items():
            term = {(0,) * 6: c % p}
            for j in range(6):
                if m[j]:
                    term = H.gmul(term, pw[j][m[j]], p)
            acc = H.gadd(acc, term, p)
        out.append(acc)
    return out, k


def scheme_length(gens, nvars, p, degs=(9, 10, 11)):
    """length of the zero-dimensional scheme V(gens) in P^(nvars-1) from the Hilbert function of the ideal in the
    given degrees (must be constant); polynomials use the first nvars variables."""
    vals = []
    for d in degs:
        mons = H.monomials_n(d, range(nvars))
        idx = {m: i for i, m in enumerate(mons)}
        rows = []
        for g in gens:
            if not g:
                continue
            dg = H.gdeg(g)
            for m in H.monomials_n(d - dg, range(nvars)):
                v = np.zeros(len(mons), dtype=np.int64)
                for mm, c in g.items():
                    v[idx[tuple(a + b for a, b in zip(mm, m))]] = c % p
                rows.append(v)
        rk = rank_mod(np.array(rows, dtype=np.int64), p) if rows else 0
        vals.append(len(mons) - rk)
    return vals


def blocks_for(p, F, u, M, g, h, face_gens_list):
    blocks = {}
    ok = True
    for t, gens in enumerate(face_gens_list):
        rep = WC.ideal_rep(F, gens, p)
        if rep is None:
            ok = False
            continue
        A, B = koszul_4x4(gens, rep, p)
        ok &= check_mf(A, B, F, p)
        blocks[f"face_{t + 1}"] = (A, B)
    A7, B7, _, _, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    Am, Bm, canc = minimize_mf(A7, B7, p)
    degs = sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})
    okR = info["mf_ok"] and check_mf(Am, Bm, F, p) and canc == 1 and len(Am) == 6 and degs == [1, 2, 3, 4, 5]
    blocks["R"] = (Am, Bm)
    return blocks, ok, okR, {"eisenbud_ok": info["mf_ok"], "units_cancelled": int(canc), "reduced_rank": len(Am), "entry_degrees": degs}


def small(x, p):
    x %= p
    return x if x <= p // 2 else x - p


# ---------------------------------------------------------------------------------------------------------
# S0: Wave 3b baseline
# ---------------------------------------------------------------------------------------------------------
def baseline():
    con = json.loads(BASE_P.read_text())
    p = con["p"]
    P = from_json_poly
    F, u, M, w, D, g, h = P(con["F"]), [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["w"]], P(con["D"]), [P(f) for f in con["g"]], P(con["h"])
    gens_list = [[P(cd["l1"]), P(cd["l2"]), padd({(0, 0, 0, 0, 0, 2): 1}, P(cd["q"]), p, p - 1)] for cd in con["ci_data"]]
    blocks, okf, okR, infoR = blocks_for(p, F, u, M, g, h, gens_list)
    classes = WC.kl_classes(p, F, blocks)
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    cis = [n for n in blocks if n.startswith("face_")]
    r_ci, r_all = WC.span_rank(vecs, cis, p), WC.span_rank(vecs, cis + ["R"], p)
    # parameter count of the Wave 3b planting system (three general CIs)
    wq = [H.from_json(f) for f in json.loads(BASE_Q.read_text())["w"]]
    Dq = H.from_json(json.loads(BASE_Q.read_text())["D"])
    basis, labels = H.param_basis([H.reduce_mod(f, p) for f in wq], H.reduce_mod(Dq, p), p)
    C = general_ci_columns(basis, con["ci_data"], p)
    K = left_kernel(C, p)
    # pairing on the baseline: fixes the sign of the class vector of R and the value of R^2
    phi, res = WC.socle_table(p, F)
    Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
    names = cis + ["R"]
    G = WC.gram(vecs, names, odd_idx, Godd, p)
    off = int(G[0, 1])
    k0 = off * pow((-2 * pow(3, p - 2, p)) % p, p - 2, p) % p          # general CIs are disjoint: <S', S''> = -2/3
    k0i = pow(k0, p - 2, p)
    diag = [small(int(G[i, i]) * k0i * 3, p) for i in range(3)]         # 3 <S', S'> = 100
    rs = [small(-int(G[3, i]) * k0i, p) for i in range(3)]              # <R', S'> = 0 - 10 with vec(R) = -[R]
    rr = int(G[3, 3]) * k0i % p
    ok = okf and okR and r_ci == 3 and r_all == 4 and int(rank_mod(C, p)) == 81 and K.shape[0] == 31 and diag == [100, 100, 100] and rs == [-10, -10, -10] and rr == 132
    check("S0_wave3b_baseline_span_3_to_4", ok,
          {"p": p, "rank_ci": r_ci, "rank_ci_plus_R": r_all, "planting_rank_three_general_CIs": int(rank_mod(C, p)), "kernel": int(K.shape[0]),
           "effective_sextic_parameters": int(K.shape[0]) - 7, "pairing_3x_diag_CI": diag, "pairing_R_dot_S_minus_10": rs, "pairing_R_sq_minus_150_mod_p": rr})
    return rr


def general_ci_columns(basis, ci_data, p):
    """incidence matrix (rows = parameters) of the Wave 3b general CIs V(x_3 - c.x, x_4 - d.x, x_5^2 - q)"""
    mon3 = H.monomials_n(6, [0, 1, 2])
    idx3 = {m: i for i, m in enumerate(mon3)}
    C = np.zeros((len(basis), len(mon3) * len(ci_data)), dtype=np.int64)
    for t, cd in enumerate(ci_data):
        q = H.reduce_mod(H.from_json(cd["q"]), p)
        c3 = H.reduce_mod(H.lin(list(cd["c"]) + [0, 0, 0]), p)
        c4 = H.reduce_mod(H.lin(list(cd["d"]) + [0, 0, 0]), p)
        c3p = [H.gpow(c3, k, p) for k in range(7)]
        c4p = [H.gpow(c4, k, p) for k in range(7)]
        qp = [H.gpow(q, k, p) for k in range(4)]
        for k, f in enumerate(basis):
            acc = {}
            for m, coef in f.items():
                term = H.gmul(H.gmul(H.gmul({(m[0], m[1], m[2], 0, 0, 0): coef}, c3p[m[3]], p), c4p[m[4]], p), qp[m[5] // 2], p)
                acc = H.gadd(acc, term, p)
            for m, c in acc.items():
                C[k, t * len(mon3) + idx3[m]] = c % p
    return C


# ---------------------------------------------------------------------------------------------------------
# S0b: room left in the original Wave 3b planting family
# ---------------------------------------------------------------------------------------------------------
def original_family_room():
    import w6_hexa_build as WB
    p = 251
    B = json.loads(BASE_Q.read_text())
    w, D = [H.from_json(f) for f in B["w"]], H.from_json(B["D"])
    basis, labels = H.param_basis(w, D)
    x56 = np.array([f.get((0, 0, 0, 0, 0, 6), 0) % p for f in basis], dtype=np.int64)
    mon6 = H.even_monomials(6)
    idx6 = {m: i for i, m in enumerate(mon6)}
    FU = np.zeros((len(basis), len(mon6)), dtype=np.int64)
    for k, f in enumerate(basis):
        for m, c in f.items():
            FU[k, idx6[m]] = c % p

    def cols(S):
        return np.array([[int(x) % p for x in S.vec(S.restrict(f))] for f in basis], dtype=np.int64)

    def stat(Cs):
        C = np.hstack(Cs)
        K = left_kernel(C, p)
        eff = int(rank_mod((K @ FU) % p, p)) if K.shape[0] else 0
        return {"conditions": int(C.shape[1]), "rank": int(rank_mod(C, p)), "kernel": int(K.shape[0]), "effective_sextic_parameters": eff,
                "x5^6_nonzero_on_kernel": bool(np.any((K @ x56) % p)) if K.shape[0] else False}
    rng = random.Random(20270111)
    S = []
    for cd in B["ci_data"]:
        c, d = cd["c"], cd["d"]
        pts = [[1, 0, 0, c[0], d[0]], [0, 1, 0, c[1], d[1]], [0, 0, 1, c[2], d[2]]]
        Qc = H.gadd({(0, 0, 0, 0, 0, 2): 1}, H.from_json(cd["q"]), None, -1)
        S.append((WB.ParamCI(pts, Qc), pts, Qc))
    C3 = [cols(x[0]) for x in S]

    def general_ci():
        pts = [[1, 0, 0, rng.randint(-2, 2) or 1, rng.randint(-2, 2) or 1], [0, 1, 0, rng.randint(-2, 2) or 1, rng.randint(-2, 2) or 1],
               [0, 0, 1, rng.randint(-2, 2) or 1, rng.randint(-2, 2) or 1]]
        Qc = H.gadd({(0, 0, 0, 0, 0, 2): 1}, H.gclean({m: rng.randint(-2, 2) for m in H.monomials_n(2, [0, 1, 2])}), None, -1)
        return WB.ParamCI(pts, Qc)

    def conic_sharing_on(k):
        Sk, pts, Qc = S[k]
        while True:
            P = [[sum(rng.randint(-2, 2) * pts[j][i] for j in range(3)) for i in range(5)] for _ in range(2)]
            G = [rng.randint(-2, 2) for _ in range(5)]
            if rank_mod(np.array(P + [G], dtype=np.int64) % p, p) == 3 and rank_mod(np.array(pts + [G], dtype=np.int64) % p, p) == 4:
                break
        Qn = H.gadd(H.gadd(Qc, H.gmul(Sk.l1, WB.rand_lin(rng))), H.gmul(Sk.l2, WB.rand_lin(rng)))
        return WB.ParamCI(P + [G], Qn)
    base = stat(C3)
    fourth = [stat(C3 + [cols(general_ci())]) for _ in range(2)]
    c1_, c2_ = cols(conic_sharing_on(0)), cols(conic_sharing_on(1))
    one_conic = [stat(C3 + [c1_]), stat(C3 + [c2_])]
    two_conic = stat(C3 + [c1_, c2_])
    ok = (base["rank"] == 81 and base["kernel"] == 31 and base["effective_sextic_parameters"] == 24 and base["x5^6_nonzero_on_kernel"]
          and all(d["effective_sextic_parameters"] <= 4 and not d["x5^6_nonzero_on_kernel"] for d in fourth + one_conic)
          and two_conic["effective_sextic_parameters"] == 0)
    check("S0b_original_wave3b_family_has_no_room_for_two_more", ok,
          {"three_general_CIs": base, "plus_fourth_general_CI": fourth, "plus_one_conic_sharing_CI": one_conic, "plus_two_conic_sharing_CIs": two_conic})


# ---------------------------------------------------------------------------------------------------------
# S10: bonus, eight planted surfaces
# ---------------------------------------------------------------------------------------------------------
def bonus():
    import w6_hexa_build as WB
    path = HERE / "data" / "w6_hexa8_construction_Q.json"
    if not path.exists():
        check("S10_bonus_eight_classes", False, {"error": "data/w6_hexa8_construction_Q.json missing"})
        return
    Q8 = json.loads(path.read_text())
    Q6 = json.loads(QCON.read_text())
    J = H.from_json
    u, M, w, D = [J(f) for f in Q8["u"]], [[J(f) for f in r] for r in Q8["M"]], [J(f) for f in Q8["w"]], J(Q8["D"])
    g, h, F = [J(f) for f in Q8["g"]], J(Q8["h"]), J(Q8["F"])
    hx = Q8["hexa"]
    l, lams, Q0 = J(hx["l"]), [J(x) for x in hx["lam"]], J(hx["Q0"])
    same = (Q8["u"] == Q6["u"] and Q8["M"] == Q6["M"] and Q8["w"] == Q6["w"] and Q8["D"] == Q6["D"] and hx["l"] == Q6["hexa"]["l"]
            and hx["lam"] == Q6["hexa"]["lam"] and hx["Q0"] == Q6["hexa"]["Q0"] and Q8["F"] != Q6["F"])
    Fchk = {}
    for j in range(3):
        Fchk = H.gadd(Fchk, H.gmul(w[j], g[j]))
    Fchk = H.gadd(Fchk, H.gmul(D, h))
    F_ok = H.gclean(H.gadd(Fchk, F, None, -1)) == {}
    dec = H.gadd(H.gadd(H.gmul(l, J(hx["P5"])), H.gmul(Q0, J(hx["P4"]))), H.gscale(H.gprod(lams), hx["c_prod"]))
    dec_ok = H.gclean(H.gadd(dec, F, None, -1)) == {} and hx["c_prod"] != 0
    content = 0
    for c in F.values():
        content = gcd(content, abs(c))
    extras = [cd for cd in Q8["ci_data"] if not cd["name"].startswith("face_")]
    ex_ok, ex_detail = True, []
    for cd in extras:
        f = cd["shares_conic_with_face"] - 1
        pts = cd["points"]
        lf = H.lin_coeffs(lams[f])[:5]
        lc = H.lin_coeffs(l)[:5]
        on_face = all(sum(a * b for a, b in zip(lc, P)) == 0 and sum(a * b for a, b in zip(lf, P)) == 0 for P in pts[:2])
        off_face = sum(a * b for a, b in zip(lc, pts[2])) != 0 and sum(a * b for a, b in zip(lf, pts[2])) != 0
        l1, l2, Qc = J(cd["l"]), J(cd["lam"]), J(cd["Q0"])
        forms_ok = all(sum(a * b for a, b in zip(H.lin_coeffs(x)[:5], P)) == 0 for x in (l1, l2) for P in pts)
        # Q - Q_0 vanishes on the face plane {l = lam_f = 0}: test on a basis and all pairwise sums
        diff = H.gclean(H.gadd(Qc, Q0, None, -1))
        basis = WB.int_kernel([lc, lf])

        def ev(v):
            return sum(c * v[0] ** m[0] * v[1] ** m[1] * v[2] ** m[2] * v[3] ** m[3] * v[4] ** m[4] for m, c in diff.items())
        agree = all(m[5] == 0 for m in diff) and all(ev(b) == 0 for b in basis) and all(ev([x + y for x, y in zip(b1, b2)]) == 0 for b1, b2 in itertools.combinations(basis, 2))
        S = WB.ParamCI(pts, Qc)
        on_X = H.gclean(S.restrict(F)) == {}
        smooth_quadric = S.conic_disc() != 0
        ex_detail.append({"name": cd["name"], "face": f + 1, "two_points_on_face_plane": on_face, "third_point_off_it": off_face, "linear_forms_vanish_on_plane": forms_ok,
                          "quadric_agrees_with_Q0_on_face_plane": agree, "on_X_over_Z": on_X, "smooth_quadric_surface": smooth_quadric})
        ex_ok &= on_face and off_face and forms_ok and agree and on_X and smooth_quadric
    check("S10a_bonus_exact_two_conic_sharing_CIs_on_second_integer_sextic", same and F_ok and dec_ok and content == 1 and len(extras) == 2 and ex_ok,
          {"same_datum_and_hexahedron_as_hexa6": same, "F_eq_w_dot_g_plus_D_h_over_Z": F_ok, "F_eq_l_P5_plus_Q0_P4_plus_cprod_prod_lam": dec_ok, "F_content": content,
           "F_max_abs_coeff": max(abs(c) for c in F.values()), "extra": ex_detail, "extra_system": Q8.get("extra_system")})
    for p in Q8["primes"]:
        rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
        up, Mp, wp, Dp, gp, hp, Fp = [rp(f) for f in u], [[rp(f) for f in r] for r in M], [rp(f) for f in w], rp(D), [rp(f) for f in g], rp(h), rp(F)
        red = json.loads((HERE / "data" / f"w6_hexa8_construction_Q_p{p}.json").read_text())
        red_ok = from_json_poly(red["F"]) == Fp and [from_json_poly(f) for f in red["g"]] == gp and from_json_poly(red["h"]) == hp
        sm, dsm = tower(p, Fp)
        vp = v_of(Mp, gp, p)
        nk = {"F_in_u": WC.ideal_rep(Fp, up, p) is not None, "F_in_w": WC.ideal_rep(Fp, wp, p) is not None, "F_in_v": WC.ideal_rep(Fp, vp, p) is not None,
              "Dh_in_w": WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None}
        names_ci = [cd["name"] for cd in Q8["ci_data"]]
        gens_list = [[rp(J(cd["l"])), rp(J(cd["lam"])), rp(J(cd["Q0"]))] for cd in Q8["ci_data"]]
        blocks0, okf, okR, infoR = blocks_for(p, Fp, up, Mp, gp, hp, gens_list)
        blocks = {}
        for k, n in enumerate(names_ci):
            blocks[n] = blocks0[f"face_{k + 1}"]
        blocks["R"] = blocks0["R"]
        classes = WC.kl_classes(p, Fp, blocks)
        basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, Fp, classes)
        names = list(blocks)
        faces = names[:6]
        parity_ok = all(np.count_nonzero(vecs[n][even_idx] % p) == 0 and np.count_nonzero(vecs[n][odd_idx] % p) > 0 for n in names)
        r_f, r_ci, r_all = WC.span_rank(vecs, faces, p), WC.span_rank(vecs, names[:-1], p), WC.span_rank(vecs, names, p)
        phi, res = WC.socle_table(p, Fp)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        G = WC.gram(vecs, names, odd_idx, Godd, p)
        off = int(G[0, 1])
        k0i = pow(off * pow((-20 * pow(3, p - 2, p)) % p, p - 2, p) % p, p - 2, p)
        G3 = [[small(int(G[i, j]) * k0i * 3, p) for j in range(8)] for i in range(8)]
        pred = [[100 if i == j else -20 for j in range(6)] for i in range(6)]
        pred_ok = all(G3[i][j] == pred[i][j] for i in range(6) for j in range(6))
        ex_rows = {}
        for k, cd in enumerate(extras):
            f = cd["shares_conic_with_face"] - 1
            row = G3[6 + k]
            want = [(-20 if t == f else 4) for t in range(6)]
            ex_rows[cd["name"]] = {"three_times_pairing_with_faces": row[:6], "three_times_self_pairing": row[6 + k], "pairing_with_R": small(-int(G[8, 6 + k]) * k0i, p)}
            pred_ok &= row[:6] == want and row[6 + k] == 100 and ex_rows[cd["name"]]["pairing_with_R"] == -10
        pred_ok &= G3[6][7] == -2
        rs = [small(-int(G[8, i]) * k0i, p) + 10 for i in range(6)]
        rr = int(G[8, 8]) * k0i % p
        pred_ok &= rs == [12, 24, 24, 0, 0, 0] and rr == 132 % p and int(rank_mod(Godd, p)) == 730
        ok = red_ok and sm and bool(hp) and Fp.get((0, 0, 0, 0, 0, 6), 0) != 0 and not any(nk.values()) and okf and okR and len(blocks) == 9 and parity_ok \
            and r_f == 5 and r_ci == 7 and r_all == 8 and pred_ok
        check(f"S10b_p{p}_bonus_span_5_plus_2_plus_1", ok,
              {"reduction_file_matches": red_ok, **dsm, "F_at_P5": Fp.get((0, 0, 0, 0, 0, 6), 0), **nk, "planted_CIs_on_X_with_koszul_MF": len(blocks) - 1, "R": infoR,
               "all_classes_x5_odd": parity_ok, "rank_faces": r_f, "rank_all_eight_CIs": r_ci, "rank_with_R": r_all,
               "pairing_matches_geometry": bool(pred_ok), "extra_rows": ex_rows, "three_times_pairing_conic7_conic8": G3[6][7], "R_dot_S_t": rs, "R_sq_minus_150_mod_p": rr})


# ---------------------------------------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------------------------------------
def main():
    quick = "--quick" in sys.argv
    rr_base = baseline()
    original_family_room()

    Q = json.loads(QCON.read_text())
    B = json.loads(BASE_Q.read_text())
    J = H.from_json
    u, M, w, D = [J(f) for f in Q["u"]], [[J(f) for f in r] for r in Q["M"]], [J(f) for f in Q["w"]], J(Q["D"])
    g, h, F = [J(f) for f in Q["g"]], J(Q["h"]), J(Q["F"])
    hx = Q["hexa"]
    l, lams, Q0 = J(hx["l"]), [J(x) for x in hx["lam"]], J(hx["Q0"])
    # S1
    same = Q["u"] == B["u"] and Q["M"] == B["M"] and Q["w"] == B["w"] and Q["D"] == B["D"]
    degs = {"u": [H.gdeg(f) for f in u], "w": [H.gdeg(f) for f in w], "D": H.gdeg(D), "g": [H.gdeg(f) for f in g], "h": H.gdeg(h), "F": H.gdeg(F)}
    even = all(m[5] % 2 == 0 for f in [F, D, h] + u + w + g + [x for r in M for x in r] for m in f)
    Dchk = H.det3([[M[j][i] for j in range(3)] for i in range(3)])
    wchk = H.w_of(u, M)
    Fchk = {}
    for j in range(3):
        Fchk = H.gadd(Fchk, H.gmul(w[j], g[j]))
    Fchk = H.gadd(Fchk, H.gmul(D, h))
    content = 0
    for c in F.values():
        content = gcd(content, abs(c))
    ok1 = (same and degs == {"u": [2, 3, 3], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3, "F": 6} and even and bool(h)
           and H.gclean(H.gadd(Dchk, D, None, -1)) == {} and all(H.gclean(H.gadd(wchk[j], w[j], None, -1)) == {} for j in range(3))
           and H.gclean(H.gadd(Fchk, F, None, -1)) == {} and content == 1 and F != J(B["F"]))
    check("S1_same_determinantal_datum_integer_sextic", ok1,
          {"same_u_M_w_D_as_wave3b": same, "degrees": degs, "x5_even": even, "F_eq_w_dot_g_plus_D_h_over_Z": H.gclean(H.gadd(Fchk, F, None, -1)) == {},
           "F_monomials": len(F), "F_content": content, "F_max_abs_coeff": max(abs(c) for c in F.values()), "wave3b_F_max_abs_coeff_digits": len(str(B["F_max_abs_coeff"]))})
    # S2 exact identities
    s = H.split_D(M)
    split_ok = H.check_split(M, D)
    c1, g0, g1, kappa = s["c1"], hx["gamma0"], hx["gamma1"], hx["kappa"]
    l_ok = H.gclean(H.gadd(H.gscale(l, g0), s["L0"], None, -1)) == {} and H.gclean(H.gadd(H.gscale(lams[0], g1), s["L1"], None, -1)) == {}
    Q0_ok = H.gclean(H.gadd(H.gadd(s["QD"], H.gscale(H.gmul(lams[1], lams[2]), kappa)), Q0, None, -1)) == {}
    t0 = H.T0(l, Q0, None)
    dcoef = hx["D_on_T0_coefficient"]
    D_T0 = H.gclean(H.gadd(t0.restrict(D, 1), H.gscale(t0.restrict(H.gprod(lams[:3]), 0), dcoef * t0.e5), None, -1)) == {}
    P5, P4, cprod = J(hx["P5"]), J(hx["P4"]), hx["c_prod"]
    dec = H.gadd(H.gadd(H.gmul(l, P5), H.gmul(Q0, P4)), H.gscale(H.gprod(lams), cprod))
    dec_ok = H.gclean(H.gadd(dec, F, None, -1)) == {} and cprod != 0
    prm = hx["params"]
    a, ap, b, bp, c0 = [J(f) for f in prm["a"]], [J(f) for f in prm["ap"]], J(prm["b"]), J(prm["bp"]), prm["c0"]
    g_ok = all(H.gclean(H.gadd(H.gadd(H.gmul(l, a[j]), H.gmul(Q0, ap[j])), g[j], None, -1)) == {} for j in range(3))
    h_ok = H.gclean(H.gadd(H.gadd(H.gadd(H.gscale(H.gprod(lams[3:6]), c0), H.gmul(l, b)), H.gmul(Q0, bp)), h, None, -1)) == {}
    check("S2_exact_identities_six_faces_on_X_over_Z", split_ok and l_ok and Q0_ok and D_T0 and dec_ok and g_ok and h_ok and cprod == c0 * dcoef,
          {"c1_D_eq_L1_QD_minus_L0_AD": split_ok, "l_lam1_from_splitting": l_ok, "Q0_eq_QD_plus_kappa_lam2_lam3": Q0_ok, "D_eq_dcoef_lam1_lam2_lam3_on_T0": D_T0,
           "F_eq_l_P5_plus_Q0_P4_plus_cprod_prod_lam": dec_ok, "g_eq_l_a_plus_Q0_ap": g_ok, "h_eq_c0_lam456_plus_l_b_plus_Q0_bp": h_ok,
           "c1": c1, "kappa": kappa, "dcoef": dcoef, "c_prod": cprod, "l": H.lin_coeffs(l)[:5], "lam": [H.lin_coeffs(x)[:5] for x in lams]})
    # S3 exact planting system
    basis, labels, rows = H.hexa_system(w, D, t0, lams, None)
    rk_par, _ = H.left_kernel_Q(rows[:-1])
    rk_all, K = H.left_kernel_Q(rows)
    c_free = any(v[-1] != 0 for v in K)
    x56 = [f.get((0, 0, 0, 0, 0, 6), 0) for f in basis] + [0]
    x56_nz = any(sum(x * y for x, y in zip(v, x56)) != 0 for v in K)
    # the stored (g, h, c') is a solution
    sol = []
    for lab in labels:
        src = g[lab[1]] if lab[0] == "g" else h
        sol.append(src.get(lab[2], 0))
    sol.append(cprod * t0.e5 ** 3)
    resid = [sum(sol[k] * rows[k][c] for k in range(len(rows))) for c in range(len(rows[0]))]
    sol_ok = not any(resid)
    # explicit family dimension modulo 251
    import w6_hexa_build as WB
    fr = WB.adapted_frame(M, D)
    npar, fdim = WB.family_dimension(w, D, fr, lams, kappa, 251)
    ok3 = len(rows) == 113 and len(rows[0]) == 84 and rk_par == 54 and rk_all == 54 and len(K) == 59 and c_free and x56_nz and sol_ok and npar == 55 and fdim == 52
    check("S3_exact_planting_system_kernel_59_no_P5_obstruction", ok3,
          {"unknowns": len(rows), "conditions": len(rows[0]), "rank_params": rk_par, "rank_with_prod_lam_column": rk_all, "kernel_dim": len(K), "effective_dim": len(K) - 7,
           "prod_lam_coefficient_free": c_free, "x5^6_functional_nonzero_on_kernel": x56_nz, "stored_solution_in_kernel": sol_ok,
           "explicit_family_params": npar, "explicit_family_effective_dim_mod_251": fdim})
    # S4 generic hexahedron control and hexahedron + general CI
    p = 251
    rng = random.Random(20270108)
    wp, Dp = [H.reduce_mod(f, p) for f in w], H.reduce_mod(D, p)
    draws = []
    ok4 = True
    for k in range(3):
        lg = H.lin([1] + [rng.randint(-2, 2) for _ in range(4)] + [0])
        Qg = H.gadd({(0, 0, 0, 0, 0, 2): 1}, H.gclean({m: rng.randint(-2, 2) for m in H.monomials_n(2, range(5))}), None, -1)
        lg6 = [WB.rand_lin(rng) for _ in range(6)]
        tg = H.T0(H.reduce_mod(lg, p), H.reduce_mod(Qg, p), p)
        _, _, rws = H.hexa_system(wp, Dp, tg, [H.reduce_mod(x, p) for x in lg6], p)
        C = np.array(rws, dtype=np.int64) % p
        Kg = left_kernel(C, p)
        d = {"rank_params": int(rank_mod(C[:-1], p)), "rank_with_prod_lam_column": int(rank_mod(C, p)), "kernel": int(Kg.shape[0]), "prod_lam_coefficient_free": bool(np.any(Kg[:, -1] % p))}
        draws.append(d)
        ok4 &= d["rank_params"] == 54 and d["rank_with_prod_lam_column"] == 55 and not d["prod_lam_coefficient_free"]
    tp = H.T0(H.reduce_mod(l, p), H.reduce_mod(Q0, p), p)
    bas_p, lab_p, rws = H.hexa_system(wp, Dp, tp, [H.reduce_mod(x, p) for x in lams], p)
    Chex = np.array(rws, dtype=np.int64) % p
    Cci = general_ci_columns(bas_p, B["ci_data"][:1], p)
    Cboth = np.hstack([Chex, np.vstack([Cci, np.zeros((1, Cci.shape[1]), dtype=np.int64)])])
    Kb = left_kernel(Cboth, p)
    mixed = {"kernel": int(Kb.shape[0]), "prod_lam_coefficient_free": bool(np.any(Kb[:, -1] % p))}
    ok4 &= not mixed["prod_lam_coefficient_free"]
    check("S4_generic_hexahedron_forces_threefold_negative_control", ok4, {"generic_draws_p251": draws, "adapted_hexahedron_plus_one_wave3b_general_CI": mixed})

    # per prime pipeline
    primes = list(Q["primes"]) + ([] if quick else [THIRD_PRIME])
    for p in primes:
        rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
        up, Mp, wp, Dp, gp, hp, Fp = [rp(f) for f in u], [[rp(f) for f in r] for r in M], [rp(f) for f in w], rp(D), [rp(f) for f in g], rp(h), rp(F)
        lp, lamp, Q0p = rp(l), [rp(x) for x in lams], rp(Q0)
        red_path = HERE / "data" / f"w6_hexa6_construction_Q_p{p}.json"
        red_ok = True
        if red_path.exists():
            red = json.loads(red_path.read_text())
            red_ok = (from_json_poly(red["F"]) == Fp and from_json_poly(red["h"]) == hp and [from_json_poly(f) for f in red["g"]] == gp
                      and [from_json_poly(cd["lam"]) for cd in red["ci_data"]] == lamp and from_json_poly(red["ci_data"][0]["Q0"]) == Q0p)
        okg, dg = hexa_genericity(l, lams, Q0, p)
        sm, dsm = tower(p, Fp)
        vp = v_of(Mp, gp, p)
        nk = {"F_in_u": WC.ideal_rep(Fp, up, p) is not None, "F_in_w": WC.ideal_rep(Fp, wp, p) is not None, "F_in_v": WC.ideal_rep(Fp, vp, p) is not None,
              "Dh_in_w": WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None}
        gens_list = [[lp, lam, Q0p] for lam in lamp]
        blocks, okf, okR, infoR = blocks_for(p, Fp, up, Mp, gp, hp, gens_list)
        x56v = Fp.get((0, 0, 0, 0, 0, 6), 0)
        ok5 = red_ok and okg and sm and bool(hp) and x56v != 0 and not any(nk.values()) and okf and len(blocks) == 7 and okR
        check(f"S5_p{p}_smooth_sextic_six_faces_and_R", ok5,
              {"reduction_file_matches": red_ok if red_path.exists() else "computed on the fly", "hexahedron": dg, **dsm, "h_monomials": len(hp), "F_at_P5": x56v, **nk,
               "faces_on_X_with_koszul_MF": len(blocks) - 1, "R": infoR})
        # S6 classes
        classes = WC.kl_classes(p, Fp, blocks)
        basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, Fp, classes)
        names = list(blocks)
        faces = names[:6]
        parity_ok = all(np.count_nonzero(vecs[n][even_idx] % p) == 0 and np.count_nonzero(vecs[n][odd_idx] % p) > 0 for n in names)
        r_f, r_5, r_all = WC.span_rank(vecs, faces, p), WC.span_rank(vecs, faces[:5], p), WC.span_rank(vecs, names, p)
        sum_zero = not np.any(sum(vecs[n] for n in faces) % p)
        kev = WC.kernel_eval(p, Fp, blocks["R"][0], blocks["R"][1], classes["R"], f"w6_hexa6_R_p{p}")
        kev_ok = kev.get("status") == "PASS" and kev.get("total_rank") == 6 and kev.get("c_scale") == 1 and kev.get("r12_mismatches") == 0
        ok6 = parity_ok and r_f == 5 and r_5 == 5 and r_all == 6 and sum_zero and len(basis12) == 1751 and len(odd_idx) == 730 and kev_ok
        check(f"S6_p{p}_tau_invariant_classes_span_5_plus_1", ok6,
              {"all_classes_x5_odd": parity_ok, "rank_faces": r_f, "rank_first_five_faces": r_5, "rank_faces_plus_R": r_all, "sum_of_six_face_classes_is_zero": bool(sum_zero),
               "supports": {n: int(np.count_nonzero(vecs[n] % p)) for n in names}, "kernel_eval_R": {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches")}})
        # S7 pairing
        phi, res = WC.socle_table(p, Fp)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        rk_pair = int(rank_mod(Godd, p))
        G = WC.gram(vecs, names, odd_idx, Godd, p)
        off = int(G[0, 1])
        k0 = off * pow((-20 * pow(3, p - 2, p)) % p, p - 2, p) % p
        k0i = pow(k0, p - 2, p)
        face3 = [[small(int(G[i, j]) * k0i * 3, p) for j in range(6)] for i in range(6)]
        face_ok = all(face3[i][j] == (100 if i == j else -20) for i in range(6) for j in range(6))
        rs = [small(-int(G[6, i]) * k0i, p) + 10 for i in range(6)]
        rr = int(G[6, 6]) * k0i % p
        ok7 = rk_pair == 730 and off % p != 0 and face_ok and rs == [12, 24, 24, 0, 0, 0] and rr == 132 % p and rr == rr_base % p
        check(f"S7_p{p}_residue_pairing_matches_intersection_numbers", ok7,
              {"socle_monomial": res.get("socle_monomial"), "pairing_rank_on_x5_odd_part": rk_pair, "kappa0": int(k0), "three_times_face_gram": face3[0][:3] + ["..."],
               "face_block_is_100_3_diag_minus_20_3_off": face_ok, "R_dot_S_t": rs, "R_sq_minus_150_mod_p": rr, "R_sq": 282 if rr == 132 % p else None})
        # S8 scheme lengths of R cap S_t
        lens = []
        for t in range(6):
            polys, k = linear_restriction(wp + [Dp, Q0p], [lp, lamp[t]], p)
            lens.append(scheme_length(polys, k, p))
        ok8 = all(len(set(v)) == 1 for v in lens) and [v[0] for v in lens] == [12, 24, 24, 0, 0, 0]
        check(f"S8_p{p}_scheme_lengths_R_cap_faces", ok8, {"hilbert_function_in_degrees_9_10_11": lens})
        # S9 planted faults (first prime only for the expensive ones)
        if p == primes[0]:
            Fbad = padd(Fp, pmul(Dp, {(3, 0, 0, 0, 0, 0): 1}, p), p)
            f1 = WC.ideal_rep(Fbad, gens_list[3], p) is None
            Am, Bm = blocks["R"]
            Bbad = [row[:] for row in Bm]
            Bbad[1][1] = padd(Bbad[1][1], {tuple([pdeg(Bbad[1][1])] + [0] * 5): 1}, p) if pclean(Bbad[1][1], p) else {(0, 1, 0, 0, 0, 0): 1}
            f2 = not check_mf(Am, Bbad, Fp, p)
            kbad = WC.kernel_eval(p, Fp, Am, Bbad, classes["R"], "w6_hexa6_bad")
            f3 = kbad.get("status") != "PASS"
            Q0alt = padd(Q0p, {(2, 0, 0, 0, 0, 0): 1}, p)
            f4 = WC.ideal_rep(Fp, [lp, lamp[3], Q0alt], p) is None
            Fdrop = padd(Fp, H.reduce_mod(H.gprod(lams), p), p, (-cprod) % p)
            in_T0 = WC.ideal_rep(Fdrop, [lp, Q0p], p) is not None
            sm_drop, d_drop = tower(p, Fdrop)
            f5 = in_T0 and not d_drop["smooth"]
            rng7 = random.Random(7)
            sev = []
            for _ in range(5):
                mu = H.reduce_mod(WB.rand_lin(rng7, -5, 5), p)
                sev.append(WC.ideal_rep(Fp, [lp, mu, Q0p], p) is None)
            f6 = all(sev)
            vfake = vecs["R"].copy()
            vfake[even_idx[0]] = 1
            f7 = np.count_nonzero(vfake[even_idx] % p) > 0
            rnd = np.zeros(len(basis12), dtype=np.int64)
            rr_ = random.Random(11)
            for i in odd_idx:
                rnd[i] = rr_.randrange(p)
            f8 = int(rank_mod(np.array([vecs[n] for n in names] + [rnd], dtype=np.int64), p)) == 7
            check("S9_planted_faults", f1 and f2 and f3 and f4 and f5 and f6 and f7 and f8,
                  {"corrupted_h_breaks_face_incidence": f1, "corrupted_MF_rejected_check_mf": f2, "corrupted_MF_rejected_kernel": f3, "face_on_other_quadric_not_on_X": f4,
                   "dropping_prod_lam_term_gives_sextic_through_threefold": in_T0, "tower_reports_it_singular": not d_drop["smooth"], "tower_detail": d_drop,
                   "seventh_coplanar_faces_not_on_X": sev, "x5_even_component_detected": bool(f7), "random_odd_vector_raises_rank_to_7": f8})
    if "--no-bonus" not in sys.argv:
        bonus()
    REC["elapsed_s"] = round(time.time() - T_START, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_span6.json").write_text(json.dumps(REC, indent=1, default=str))
    print("ALL PASSED" if REC["all_passed"] else "SOME CHECKS FAILED", f"({REC['elapsed_s']}s)")
    return 0 if REC["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
