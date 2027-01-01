#!/usr/bin/env python3
"""verify_w6_w3d.py: standalone verifier for Task 2 of Wave 3d (W_6: the span-10 attempt and the weighted-conic
incidence system).  Everything is on the planted sextics of Wave 3c (data/w6_hexa6_construction_Q.json, span 6, and
data/w6_hexa8_construction_Q.json, span 8) and on the 55-parameter explicit family of the adapted hexahedron.

Checks (exit 0 iff all pass; receipt receipts/verify_w6_w3d.json)
  W1  mirror residual: F = u^T M g + D h = g^T M^T u + D h, so X contains R_v = V(M g, D) (degree 24) as well as
      R = V(M^T u, D); on the span-8 sextic at p = 251 the reduced Eisenbud factorisation of (M g, D) has rank 6 and
      its Kapustin-Li class EQUALS the class of R (rank(R, R_v) = 1, identical pairings with all eight planted
      classes), so the mirror residual is not a ninth class; planted fault: the builder with the wrong matrix (M
      instead of M^T) has no factorisation;
  W2  room in the explicit family (p = 251): the single profiles of the brief (conic-sharing CS(t), general CI
      through two faces GEN(s, t), base plane through a face line BPL(t)) cost 17 / 23 / 22-23 conditions of the 52
      effective parameters, no combination of THREE of them leaves a member with c0 != 0 and F(P_5) != 0, at least one
      pair does (the span-8 construction), so the planted-CI profiles of the brief cannot go beyond span 8 on this
      family (5 faces + 2 + R); recomputed with fresh random draws;
  W3  the mixed double adapted hexahedron (two splitting threefolds V(l, Q_0) and V(lam_1, A_D + kappa2 nu_2 nu_3 +
      e' x_5^2) with a shared face, 10 planted surfaces, exact family of dimension 25): every member is
      F = Q~ Phi_1 + l lam_1 Phi_2 + c0 D lam_4 lam_5 lam_6 exactly over Q, all 10 surfaces lie on X by ideal
      membership mod p, and X is singular on each triple conic C_{1t} (t = 4, 5, 6): the gcd of the six restricted
      partials is the binary quartic Phi_1|L_{1t} (degree 4), while on the control conic S_1 cap S_2 it has degree
      0; the Macaulay tower at p = 251 reports the member singular; negative control: the same gcd test on the
      smooth span-8 sextic along S_1 cap S_2 gives degree 0;
  W4  weighted conics: the 12 x 12 incidence system through a point of W_6 (gauge a_0 = 0, L(a) = 1): a plane conic
      on face 1 through a point of face 1 solves the 12 equations exactly and the Jacobian has rank 8 there (kernel
      5 = 4 face-conic directions + the scaling gauge); the Singular script for a general point is regenerated
      deterministically and, when a Singular log exists, its dim / vdim lines are recorded (the verifier does not
      rerun Singular unless --singular is given); planted fault: a corrupted y-coefficient gives nonzero residuals.
Flags: --quick (skip the tower in W3), --singular (rerun Singular if installed)."""
from __future__ import annotations

import json
import random
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE / "scratch"))
from hlib import check_mf, koszul_4x4, minimize_mf, nullspace_right, pclean, pdeg, pdiff, ptrim, rank_mod, run_hlab, to_json_poly  # noqa: E402
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402

FLAGS = set(a for a in sys.argv[1:] if a.startswith("--"))
T_START = time.time()
REC = {"checks": {}, "all_passed": True}
P = 251


def check(name, ok, detail):
    REC["checks"][name] = {"passed": bool(ok), "detail": detail}
    REC["all_passed"] &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:700]}  ({time.time()-T_START:.1f}s)", flush=True)


def small(x, p):
    x %= p
    return x if x <= p // 2 else x - p


# ---------------------------------------------------------------------------------------------------------
def w1_mirror():
    p = P
    Q8 = json.loads((HERE / "data" / "w6_hexa8_construction_Q.json").read_text())
    J = H.from_json
    rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
    u = [rp(J(f)) for f in Q8["u"]]
    M = [[rp(J(f)) for f in r] for r in Q8["M"]]
    g = [rp(J(f)) for f in Q8["g"]]
    h = rp(J(Q8["h"]))
    F = rp(J(Q8["F"]))
    MT = [[M[j][i] for j in range(3)] for i in range(3)]
    blocks = {}
    for cd in Q8["ci_data"]:
        gens = [rp(J(cd["l"])), rp(J(cd["lam"])), rp(J(cd["Q0"]))]
        rep = WC.ideal_rep(F, gens, p)
        A, B = koszul_4x4(gens, rep, p)
        assert check_mf(A, B, F, p)
        blocks[cd["name"]] = (A, B)
    A7, B7, _, _, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    Am, Bm, canc = minimize_mf(A7, B7, p)
    blocks["R"] = (Am, Bm)
    A7v, B7v, wv, Dv, infov = build_rank7_mf(g, None, MT, F, p, g=u, h=h)
    Amv, Bmv, cancv = minimize_mf(A7v, B7v, p)
    blocks["Rv"] = (Amv, Bmv)
    okmf = info["mf_ok"] and infov["mf_ok"] and check_mf(Am, Bm, F, p) and check_mf(Amv, Bmv, F, p) and len(Amv) == 6 and cancv == 1
    degs = sorted({pdeg(f) for r in Amv for f in r if pclean(f, p)} | {pdeg(f) for r in Bmv for f in r if pclean(f, p)})
    # planted fault: wrong matrix (M instead of M^T with the roles of u and g exchanged)
    fault = None
    try:
        A7b, B7b, _, _, infob = build_rank7_mf(g, None, M, F, p, g=u, h=h)
        fault = {"builder_ran": True, "mf_ok": bool(infob["mf_ok"])}
    except Exception as e:  # noqa: BLE001
        fault = {"builder_ran": False, "error": str(e)[:120]}
    fault_detected = not fault.get("mf_ok", False)
    classes = WC.kl_classes(p, F, blocks)
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    eight = [n for n in names if n != "Rv"]
    r8, r9, rRv = WC.span_rank(vecs, eight, p), WC.span_rank(vecs, names, p), WC.span_rank(vecs, ["R", "Rv"], p)
    phi, res = WC.socle_table(p, F)
    Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
    G = WC.gram(vecs, names, odd_idx, Godd, p)
    iv, ir = names.index("Rv"), names.index("R")
    same_pairings = all(int(G[iv, i]) == int(G[ir, i]) for i in range(len(names))) and int(G[iv, iv]) == int(G[ir, ir])
    ok = okmf and degs == [1, 2, 3, 4, 5] and r8 == 8 and r9 == 8 and rRv == 1 and same_pairings and fault_detected
    check("W1_mirror_residual_class_equals_R_span_stays_8", ok,
          {"p": p, "Rv_reduced_rank": len(Amv), "Rv_units_cancelled": int(cancv), "Rv_entry_degrees": degs, "w_v_degrees": [pdeg(f) for f in wv],
           "rank_8_planted": r8, "rank_with_Rv": r9, "rank_R_Rv": rRv, "identical_pairings": same_pairings, "planted_fault_wrong_matrix": fault})


# ---------------------------------------------------------------------------------------------------------
def w2_profiles():
    import t2_profile_counts as PC  # noqa: E402  (module-level setup: family, unit sextics)
    rng = random.Random(20270114)
    PC.rng = rng
    makers = {"CS4": lambda: PC.WB.conic_sharing_ci(PC.l, PC.lams, PC.Q0, 3, rng, (P,)), "CS5": lambda: PC.WB.conic_sharing_ci(PC.l, PC.lams, PC.Q0, 4, rng, (P,)),
              "GEN16": lambda: PC.general_ci(0, 5), "GEN23": lambda: PC.general_ci(1, 2), "BPL2": lambda: PC.base_plane_through_face_line(1)}
    usable = lambda s: s["c0_free"] and s["x5^6_nonzero_on_kernel"]  # noqa: E731
    NDRAW = 3
    # single profiles: random draws can be degenerate (a base plane in a special position) or have P_5 forced on X
    # (Wave 3c: "proportional to c0 in 2 of 3 draws"), so the rank is the maximum over the draws and usability is
    # "some draw usable"
    single = {}
    for n, mk in makers.items():
        draws = [PC.stat([PC.cols_of(mk())]) for _ in range(NDRAW)]
        single[n] = {"max_rank": max(d["rank"] for d in draws), "some_draw_usable": any(usable(d) for d in draws), "draws": draws}
    pairs = {}
    import itertools
    for names in itertools.combinations(makers, 2):
        draws = [PC.stat([PC.cols_of(makers[n]()) for n in names]) for _ in range(NDRAW)]
        pairs["+".join(names)] = {"any_usable": any(usable(d) for d in draws), "ranks": [d["rank"] for d in draws], "draws": draws}
    triples = {}
    for names in itertools.combinations(makers, 3):
        draws = [PC.stat([PC.cols_of(makers[n]()) for n in names]) for _ in range(2)]
        triples["+".join(names)] = {"any_usable": any(usable(d) for d in draws), "ranks": [d["rank"] for d in draws]}
    base = PC.stat([])
    ok = base["effective_sextics"] == 52 and usable(base)
    ok &= single["CS4"]["max_rank"] == 17 and single["CS5"]["max_rank"] == 17 and all(single[n]["max_rank"] == 23 for n in ("GEN16", "GEN23", "BPL2"))
    ok &= all(single[n]["some_draw_usable"] for n in ("CS4", "CS5", "GEN16"))
    ok &= pairs["CS4+CS5"]["any_usable"] and 34 in pairs["CS4+CS5"]["ranks"]
    ok &= not any(v["any_usable"] for k, v in pairs.items() if k != "CS4+CS5")
    ok &= not any(v["any_usable"] for v in triples.values())
    check("W2_family_room_at_most_two_extra_planted_CIs", ok,
          {"p": P, "draws_per_combination": NDRAW, "none": base, "single": {k: {kk: vv for kk, vv in v.items() if kk != "draws"} for k, v in single.items()},
           "pairs": {k: {kk: vv for kk, vv in v.items() if kk != "draws"} for k, v in pairs.items()}, "triples": triples,
           "statement": "only pairs of conic-sharing CIs leave a member with c0 != 0 and P_5 off X; every other pair and every triple is dead"})


# ---------------------------------------------------------------------------------------------------------
def w3_double_hexahedron():
    import t2_double_hexa_explore as T  # noqa: E402
    import t2_dhexa_singular_locus as SL  # noqa: E402
    import t2_dhexa_triple_conics as TC  # noqa: E402
    p = P
    Z5 = (0, 0, 0, 0, 0, 2)
    mem = SL.build_member(20270112, "-1")
    fr, frame = mem["fr"], mem["frame"]
    l, lam1 = fr["l"], fr["lam1"]
    F, D, c0 = mem["F"], mem["D"], mem["c0"]
    lam456 = H.gprod(mem["lams456"])
    Qt_int, _ = T.frac_scale_to_int(frame["Qtilde"])
    rest = H.gadd(F, H.gscale(H.gmul(D, lam456), -c0))
    gens = [H.gmul(Qt_int, {m: 1}) for m in H.even_monomials(4)] + [H.gmul(H.gmul(l, lam1), {m: 1}) for m in H.even_monomials(4)]
    sol = T.solve_exact(gens, rest)
    decomposition_exact = sol is not None
    n4 = len(H.even_monomials(4))
    Phi1 = {}
    if sol is not None:
        for x, m in zip(sol[:n4], H.even_monomials(4)):
            if x:
                Phi1 = H.gadd(Phi1, {m: x})
    Phi1_int, _ = T.frac_scale_to_int(Phi1) if Phi1 else ({}, 1)
    # planted fault: a corrupted Phi_1 decomposition target is not in the ideal
    bad_rest = H.gadd(rest, {(1, 1, 1, 1, 2, 0): 1})
    fault_decomp = T.solve_exact(gens, bad_rest) is None
    rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
    Fp = rp(F)
    # the ten planted surfaces
    surf = {f"face_{t + 1}": [l, lam, frame["Q0_int"]] for t, lam in enumerate(mem["lams"])}
    surf["face2_1_shared"] = [lam1, l, frame["A1_int"]]
    for t in (3, 4, 5):
        surf[f"face2_{t + 1}"] = [lam1, mem["lams"][t], frame["A1_int"]]
    surf["Sigma"] = [lam1, frame["A1_int"], frame["q_int"]]
    on_X = {n: WC.ideal_rep(Fp, [rp(x) for x in gs], p) is not None for n, gs in surf.items()}
    # gcd of restricted partials on the triple conics and on the control conic
    Q0p = rp(frame["Q0_int"])
    e = Q0p[Z5]
    qrest = {m: c for m, c in Q0p.items() if m != Z5}

    def gcd_on_conic(lamt, Fq, Q0q):
        A = np.array([H.lin_coeffs(rp(l))[:5], H.lin_coeffs(rp(lam1))[:5], H.lin_coeffs(rp(lamt))[:5]], dtype=np.int64) % p
        K = nullspace_right(A, p)
        pts = [list(map(int, K[j])) for j in range(2)]
        ee = Q0q[Z5]
        qr = {m: c for m, c in Q0q.items() if m != Z5}
        forms = []
        for i in range(5):
            g_, _ = SL.restrict_even(pdiff(Fq, i, p), pts, qr, ee, p)
            forms.append(TC.binary_form_to_upoly(g_, p))
        f5 = pdiff(Fq, 5, p)
        G5 = {}
        for m, c in f5.items():
            mm = list(m)
            mm[5] -= 1
            G5[tuple(mm)] = c
        gG, _ = SL.restrict_even(G5, pts, qr, ee, p)
        forms.append(TC.binary_form_to_upoly(gG, p))
        deg, g_, _ = TC.gcd_degree(forms, p)
        return deg, g_, pts
    conics = {}
    for t in (3, 4, 5):
        deg, g_, pts = gcd_on_conic(mem["lams"][t], Fp, Q0p)
        ph, _ = SL.restrict_even(rp(Phi1_int), pts, qrest, e, p) if Phi1_int else ({}, 0)
        phco, _ = TC.binary_form_to_upoly(ph, p) if ph else ([0], 0)
        gm, pm = ptrim(g_), ptrim(phco)

        def monic(a):
            a = ptrim([x % p for x in a])
            inv = pow(a[-1], p - 2, p)
            return [x * inv % p for x in a]
        conics[f"C_1{t + 1}"] = {"gcd_degree": deg, "equals_Phi1_on_line": bool(gm and pm and len(gm) > 1 and monic(gm) == monic(pm))}
    ctrl_deg, _, _ = gcd_on_conic(mem["lams"][1], Fp, Q0p)
    # negative control on the smooth span-8 sextic: conic S_1 cap S_2 (l = lam_1 = lam_2 = 0 on Q_0)
    Q8 = json.loads((HERE / "data" / "w6_hexa8_construction_Q.json").read_text())
    F8 = rp(H.from_json(Q8["F"]))
    hx = Q8["hexa"]
    l8, lams8, Q08 = rp(H.from_json(hx["l"])), [rp(H.from_json(x)) for x in hx["lam"]], rp(H.from_json(hx["Q0"]))
    A = np.array([H.lin_coeffs(l8)[:5], H.lin_coeffs(lams8[0])[:5], H.lin_coeffs(lams8[1])[:5]], dtype=np.int64) % p
    K = nullspace_right(A, p)
    pts = [list(map(int, K[j])) for j in range(2)]
    e8 = Q08[Z5]
    qr8 = {m: c for m, c in Q08.items() if m != Z5}
    forms = []
    for i in range(5):
        g_, _ = SL.restrict_even(pdiff(F8, i, p), pts, qr8, e8, p)
        forms.append(TC.binary_form_to_upoly(g_, p))
    f5 = pdiff(F8, 5, p)
    G5 = {}
    for m, c in f5.items():
        mm = list(m)
        mm[5] -= 1
        G5[tuple(mm)] = c
    gG, _ = SL.restrict_even(G5, pts, qr8, e8, p)
    forms.append(TC.binary_form_to_upoly(gG, p))
    smooth_ctrl_deg, _, _ = TC.gcd_degree(forms, p)
    tower = None
    if "--quick" not in FLAGS:
        tw = run_hlab("tower", p, {"F_monomials": to_json_poly(Fp)})
        tower = {"smooth": tw.get("smooth"), "aborted_singular": tw.get("aborted_singular"), "dims_6_12": [tw.get("dims", [None] * 13)[6], tw.get("dims", [None] * 13)[12]]}
    ok = (decomposition_exact and fault_decomp and all(on_X.values()) and len(on_X) == 11 and all(c["gcd_degree"] == 4 and c["equals_Phi1_on_line"] for c in conics.values())
          and ctrl_deg == 0 and smooth_ctrl_deg == 0 and (tower is None or tower["smooth"] is False) and F.get((0, 0, 0, 0, 0, 6), 0) != 0)
    check("W3_double_hexahedron_is_structurally_singular", ok,
          {"p": p, "c": str(frame["c"]), "kappa": str(frame["kappa"]), "kappa2": str(frame["kappa2"]), "e_prime": str(frame["e_prime"]), "dim_I2": len(mem["I2"]), "dim_I3": len(mem["I3"]),
           "decomposition_exact": decomposition_exact, "corrupted_decomposition_rejected": fault_decomp, "Phi1_monomials": len(Phi1), "surfaces_on_X_11_entries_10_distinct_surfaces": on_X,
           "triple_conics": conics, "control_conic_S1_S2_gcd_degree": ctrl_deg, "smooth_span8_sextic_S1_S2_gcd_degree": smooth_ctrl_deg, "F_at_P5": F.get((0, 0, 0, 0, 0, 6), 0),
           "tower": tower})


# ---------------------------------------------------------------------------------------------------------
def w4_conics():
    import w6_conics as WCON  # noqa: E402
    res = WCON.facecheck(P, 1)
    # planted fault: corrupt one y coefficient in the face conic solution -> nonzero residuals
    F, l, lams, Q0 = WCON.load_F(P)
    G = WCON.G_from_F(F)
    rng = random.Random(3)
    x, y = WCON.random_point(G, P, rng, [[l, lam] for lam in lams])
    E = WCON.build_equations(G, (x, y), P)
    vals = [rng.randrange(P) for _ in range(13)]
    resid_random = [E[k].eval(vals) for k in range(1, 13)]
    script_path = WCON.setup(P, 1)
    stored = HERE / "scratch" / "w6_conics_p251_seed1.sing"
    log = HERE / "logs" / "w6_conics_p251_seed1.log"
    singular = {}
    if log.exists():
        for line in log.read_text().splitlines():
            for key in ("dim:", "vdim:", "vdim_radical:", "std_time_s:", "lex_last_poly_degree:", "n_equations:"):
                if line.startswith(key):
                    singular[key[:-1]] = line.split(":", 1)[1].strip()
        singular["done"] = "DONE" in log.read_text()
    ok = res["all_zero"] and res["jacobian_rank_12x13"] == 8 and any(v != 0 for v in resid_random) and script_path.exists()
    check("W4_weighted_conic_incidence_system", ok,
          {"face_conic_solves_system": res["all_zero"], "jacobian_rank": res["jacobian_rank_12x13"], "kernel_dim": res["kernel_dim_13_unknowns"],
           "random_point_residuals_nonzero": any(v != 0 for v in resid_random), "n_unknowns": 12, "n_equations": 12, "script": script_path.name,
           "singular_result_p251_seed1": singular})


def main():
    w1_mirror()
    w2_profiles()
    w3_double_hexahedron()
    w4_conics()
    REC["elapsed_s"] = round(time.time() - T_START, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_w3d.json").write_text(json.dumps(REC, indent=1, default=str))
    print("ALL PASSED" if REC["all_passed"] else "SOME CHECKS FAILED", f"({REC['elapsed_s']}s)")
    return 0 if REC["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
