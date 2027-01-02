#!/usr/bin/env python3
"""verify_w6_rsmall_w3h.py: verifier of Wave 3h Thread 2h, Task 2 item 2 (H3.1 WITH the non-Koszul determinantal residual R
on smooth integer x_5-even sextics X -> W_6).  Statements and exact identities: lib/w6rsmall.py; data: data/w6_rsmall_*.

Checks (quick mode uses the stored class files; full mode recomputes towers, classes, ranks and pairings):
  V1   the obstruction inside grid16r: every member of a coupling data set with a column node V(l_i, a', l_4, x) over which two
       of the three scaled quadrics agree is singular there (exact list lib/w6rsmall.forced_double_roots); the stored Wave 3g
       coupling is admissible, the smallest couplings are not, only 64 of 1168 are admissible and all have size >= 29 (full
       mode rescreens all 1168; quick mode the first 120 and the admissible ones); positive control: a member of the smallest
       coupling is singular modulo 251 exactly over the predicted nodes.
  V2   the small member grid16e (uncoupled design): rebuilt from its parts, F equal to the stored form, 52 cofactor identities,
       F = w . g + D h, content, F(P_5), evenness, coefficient profile (largest coefficient below 10^4), exact general position
       (hidden planes, row nodes, column nodes), stored reductions modulo 251 and 1009 smooth with odd part 730.
  V3   span: the 52 classes have rank 33 at both primes, 34 with R, 21 line relations hold, x_5-even parts vanish.
  V4   intersection form: predicted 52 x 52 matrix of exact rank 33, positive definite minor, relations in the kernel, residue
       pairing equal to k times the prediction in all entries at both primes, 3 <R', S'> the same integers at both primes,
       exact Gram matrix with R positive definite.
  V5   the residual scheme: the six planted components S_{Q_D}(a_i, b_j) of V(w, D) (ideal membership, recomputed), Jacobian
       rank 3 at random points (reducedness), the class of the non-Koszul part R_nk = [R] - sum of the six, and the exact
       intersection dimensions: 0 for span([R]) against the grid span (rank 33 + 1 = 34), 6 for the span of all residual-type
       classes (rank 7) against the grid span; the same on the Wave 3g member grid16r (36 + 1, intersection 0 and 6);
       R_nk . R_nk and R_nk . S consistent with bilinearity at both primes.
  V6   planted faults and controls: a corrupted coefficient of F, a surface on the wrong quadric, a random odd vector (rank
       34) against a dependent one (33), the E-matching cyclically shifted, l_3 through a special point (column double roots).
  V7   (full mode) recomputation of towers, classes, normal forms and pairings of the stored small member at both primes, and
       of the second stored member if present.
Receipt: receipts/verify_w6_rsmall_w3h.json (and a copy _quick / _full); exit 0 iff all checks pass.
"""
from __future__ import annotations

import json
import platform
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
import hlib as ML  # noqa: E402
import w6hexa as H  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
import w6rsmall as RS  # noqa: E402

DATA = HERE / "data"
QUICK = "--quick" in sys.argv
PRIMES = (251, 1009)
P5 = (0, 0, 0, 0, 0, 6)
MAIN_STEM = "w6_rsmall_construction_Q"
SECOND_STEM = "w6_rsmall_1_construction_Q"
R16_STEM = "w6_rsmall_r16_construction_Q"
CHECKS = {}
T0 = time.time()


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail, "seconds": round(time.time() - T0, 1)}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1500]}", flush=True)


def P(lst):
    return H.from_json(lst)


def same(f, g):
    return WG.is_zero(WG.sub(f, g))


def present(stem):
    return (DATA / f"{stem}.json").exists() and all((DATA / f"{stem}_p{p}.json").exists() and (DATA / f"{stem}_p{p}_classes.json").exists() for p in PRIMES)


def load(stem):
    con = json.loads((DATA / f"{stem}.json").read_text())
    reds = {p: json.loads((DATA / f"{stem}_p{p}.json").read_text()) for p in con["primes"]}
    cls = {p: json.loads((DATA / f"{stem}_p{p}_classes.json").read_text()) for p in con["primes"]}
    return con, reds, cls


def vectors(c):
    return {n: np.array(c["nf_odd"][n], dtype=np.int64) for n in c["nf_odd"]}


def rank_of(V, names, p, extra=()):
    rows = [V[n] for n in names] + list(extra)
    return int(ML.rank_mod(np.array(rows, dtype=np.int64) % p, p)) if rows else 0


def crt_small(residues, primes):
    """the integer of smallest absolute value with the given residues"""
    M = 1
    for q in primes:
        M *= q
    x = 0
    for r, q in zip(residues, primes):
        Mi = M // q
        x += r * Mi * pow(Mi, -1, q)
    x %= M
    return x if x <= M // 2 else x - M


# ---------------------------------------------------------------------------------------------------------
# V1: the obstruction
# ---------------------------------------------------------------------------------------------------------
def check_obstruction():
    t1 = time.time()
    cds = RS.load_couplings(compute_if_missing=False)
    adm_file = json.loads((DATA / "w6_rsmall_admissible.json").read_text())
    stored_adm = adm_file["admissible"]
    ok = len(cds) == 1168
    sizes_all = sorted(RS.coupling_size(cd) for cd in cds)
    if QUICK:
        sample = cds[:120] + [cd for cd in cds if RS.coupling_size(cd) >= 29]
    else:
        sample = cds
    adm = [cd for cd in sample if not RS.forced_double_roots(cd)]
    adm_sizes = sorted(RS.coupling_size(cd) for cd in adm)
    det = {"n_couplings": len(cds), "screened_now": len(sample), "admissible_now": len(adm), "admissible_sizes_now": sorted(set(adm_sizes)),
           "stored_admissible": len(stored_adm), "stored_stats": adm_file["stats"], "sizes_below_29_total": sum(1 for s in sizes_all if s < 29)}
    # the admissible set found now must agree with the stored record on the screened sample
    key = lambda cd: (cd["ci"], cd["which"], cd["alpha"], cd["sigma1"])  # noqa: E731
    stored_keys = {key(cd) for cd in stored_adm}
    now_keys = {key(cd) for cd in adm}
    sample_keys = {key(cd) for cd in sample}
    det["agrees_with_stored_record"] = now_keys == (stored_keys & sample_keys)
    ok = ok and det["agrees_with_stored_record"] and len(stored_adm) == 64 and min(adm_sizes) >= 29 and all(RS.coupling_size(cd) >= 29 for cd in stored_adm)
    # the stored Wave 3g coupling is admissible
    ref = json.loads((DATA / "w6_ruledR_construction_Q.json").read_text())["coupling"]
    ref["cand"]["lines"] = [tuple(l) for l in ref["cand"]["lines"]]
    det["wave3g_coupling_admissible"] = not RS.forced_double_roots(ref)
    ok = ok and det["wave3g_coupling_admissible"]
    # the mechanism on the smallest coupling: predicted nodes versus singular points modulo 251
    cd0 = cds[0]
    bad0 = RS.forced_double_roots(cd0)
    det["smallest_coupling"] = {"ci": cd0["ci"], "size": RS.coupling_size(cd0), "forced_double_roots": len(bad0),
                                "points": sorted({str(b[4]) for b in bad0}), "kinds": sorted({b[2] for b in bad0})}
    from w6_quad_det import special_points_16r
    from w6_quad_build import singular_over_points_all_y
    WQ.set_kappa(cd0["kappa_eff"])
    rng = random.Random(7)
    Z = WQ.special_points_y()
    rows = RS.rand_rows(rng, Z, -3, 3)
    Q = H.gadd({WG.X5SQ: 1}, WG.rand_quad5(rng, -2, 2))
    d, mem = WQ.build_16r(cd0, rows[0], rows[1], Q, WG.rand_lin(rng, -2, 2), WG.rand_lin(rng, -2, 2), sig0=1, mu0=0, b=1)
    pts = special_points_16r(mem)
    forms = {**mem["A"], **mem["B"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    # the nodes predicted singular: V(l_i, a', l_4, x) whose y-image is a listed point
    pred_pts = {tuple(WQ._primitive(list(b[4]))) for b in bad0 if b[2] in ("b", "bc")}
    predicted_nodes = {lab for lab, pt in pts.items() if any(pt[1:]) and lab.split(",")[0] in ("a1", "a2") and tuple(WQ._primitive(pt[1:])) in pred_pts}
    # actual singular points modulo 251 over the listed nodes
    p = 251
    X = np.array([pts[k] for k in pts], dtype=np.int64) % p
    labels = list(pts)
    from w6_quad_build import y_coefficients
    parts = WT.gradient_parts(mem["F"])
    Ys = np.arange(p, dtype=np.int64)
    Ypow = np.stack([np.ones(p, dtype=np.int64), Ys, (Ys * Ys) % p, (Ys * Ys % p) * Ys % p])

    def values(G):
        C = y_coefficients(G, X, p)
        return (C.T @ Ypow) % p
    okm = values(mem["F"]) == 0
    for j in range(5):
        okm &= values(parts[j]) == 0
    okm &= (Ys[None, :] == 0) | (values(parts[5]) == 0)
    singular_nodes = {labels[i] for i in range(len(labels)) if okm[i].any()}
    det["mechanism_control_p251"] = {"predicted_singular_nodes": len(predicted_nodes), "singular_nodes_found": len(singular_nodes),
                                     "predicted_subset_of_found": predicted_nodes <= singular_nodes, "found_subset_of_predicted": singular_nodes <= predicted_nodes,
                                     "total_singular_pairs": int(singular_over_points_all_y(mem["F"], list(pts.values()), p))}
    ok = ok and bool(bad0) and predicted_nodes and predicted_nodes <= singular_nodes and singular_nodes <= predicted_nodes
    det["seconds"] = round(time.time() - t1, 1)
    return ok, det


# ---------------------------------------------------------------------------------------------------------
# V2: the small member, exact
# ---------------------------------------------------------------------------------------------------------
def check_member_exact(con, reds, limit=10 ** 4):
    t1 = time.time()
    d, mem = RS.rebuild_16e(con)
    F = mem["F"]
    ok = same(F, P(con["F"]))
    forms = {**mem["A"], **mem["B"]}
    ncof = 0
    for s in con["surfaces"]:
        Pa, Pb, PQ = [P(x) for x in s["cof"]]
        ncof += int(same(WG.add(WG.mul(forms[s["a"]], Pa), WG.mul(forms[s["b"]], Pb), WG.mul(mem["quads"][s["q"]], PQ)), F))
    Fwg = WG.add(*[WG.mul(P(con["w"][j]), P(con["g"][j])) for j in range(3)], WG.mul(P(con["D"]), P(con["h"])))
    maxc = max(abs(x) for x in F.values())
    det = {"F_equals_stored": ok, "cofactor_identities": f"{ncof}/{len(con['surfaces'])}", "n_surfaces": len(con["surfaces"]), "F_equals_w_dot_g_plus_D_h": same(Fwg, F),
           "content": WG.content(F), "F_at_P5": F.get(P5, 0), "x5_even": all(mm[5] % 2 == 0 for mm in F), "max_abs_coeff": maxc, "below_limit": maxc < limit,
           "monomials": len(F), "coefficient_profile": con.get("coefficient_profile"), "roles": con["roles"], "tau": con["tau"], "erho": con["erho"], "kappa_eff": con["kappa_eff"]}
    ok = ok and ncof == len(con["surfaces"]) == 52 and det["F_equals_w_dot_g_plus_D_h"] and det["content"] == 1 and det["F_at_P5"] != 0 and det["x5_even"] and maxc < limit
    # exact general position
    old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})
    WQ.set_kappa(con["kappa_eff"])
    Z = WQ.special_points_y()
    rv = [H.lin_coeffs(f)[:5] for f in d["l"][:2]]
    det["general_position"] = {"hidden_pairs": len(WT.hidden_pairs(forms, mem["surfaces"])), "row_nodes_two_quadrics_agree": len(WT.three_quadric_points_bad(d, old)),
                               "column_double_roots": len(RS.member_column_double_roots(mem)), "rows_avoid_special_points": WQ.rows_compatible(rv[0], rv[1], Z),
                               "n_special_points": len(Z), "scalings_not_all_equal": not (con["kappa_eff"][0] == con["kappa_eff"][1] == con["kappa_eff"][2])}
    ok = ok and all(v == 0 for k, v in det["general_position"].items() if isinstance(v, int) and not isinstance(v, bool) and k != "n_special_points")
    ok = ok and det["general_position"]["rows_avoid_special_points"] and det["general_position"]["scalings_not_all_equal"]
    # reductions
    rd = {}
    for p, red in reds.items():
        Fp = H.reduce_mod(F, p)
        rec = con["reductions"][str(p)]
        r = {"F_reduction_equals_stored": Fp == {tuple(t[:6]): t[6] for t in red["F"]}, "F_at_P5": Fp.get(P5, 0),
             "recorded_tower": {"dim_R12": (red.get("tower_dims") or [None] * 13)[12], "x5_odd": rec.get("x5_odd_dim_R12"), "smooth": rec.get("smooth")},
             "non_koszul": {k: rec.get(k) for k in ("F_in_u", "F_in_w", "F_in_v", "Dh_in_w", "h_nonzero", "surfaces_on_X")}}
        good = (r["F_reduction_equals_stored"] and r["F_at_P5"] != 0 and r["recorded_tower"] == {"dim_R12": 1751, "x5_odd": 730, "smooth": True}
                and r["non_koszul"] == {"F_in_u": False, "F_in_w": False, "F_in_v": False, "Dh_in_w": False, "h_nonzero": True, "surfaces_on_X": len(con["surfaces"])})
        rd[str(p)] = r
        ok = ok and good
    det["reductions"] = rd
    det["seconds"] = round(time.time() - t1, 1)
    return ok, det, mem, d


# ---------------------------------------------------------------------------------------------------------
# V3, V4: span and intersection form
# ---------------------------------------------------------------------------------------------------------
def check_span(con, cls, expect_surf, expect_all, expect_lines):
    out, ok = {}, True
    groups = WQ.lines_16r(con["surfaces"])
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    for p, c in cls.items():
        V = vectors(c)
        surf = [s["name"] for s in con["surfaces"]]
        r_s, r_a = rank_of(V, surf, p), rank_of(V, surf + ["R"], p)
        lines = {label: bool(not np.any(sum(V[n] for n in memb) % p)) for label, memb in groups.items()}
        byq = {q: rank_of(V, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
        out[str(p)] = {"dim_R12": c["dim_R12"], "dim_x5_odd": c["dim_R12_x5_odd"], "rank_surfaces": r_s, "rank_with_R": r_a, "x5_even_parts_zero": c["x5_even_components_zero"],
                       "lines_summing_to_zero": f"{sum(lines.values())}/{len(lines)}", "rank_by_quadric": byq, "R_reduced_rank": (c.get("R_info") or {}).get("reduced_rank"),
                       "kernel_eval_R": (c.get("kernel_eval_R") or {}).get("status")}
        ok = (ok and r_s == expect_surf and r_a == expect_all and c["x5_even_components_zero"] and all(lines.values()) and len(lines) == expect_lines
              and c["dim_R12_x5_odd"] == 730 and c["dim_R12"] == 1751 and len(c["odd_idx"]) == 730 and out[str(p)]["R_reduced_rank"] == 6 and out[str(p)]["kernel_eval_R"] == "PASS")
    return ok, out


def check_gram(con, cls, expect_rank):
    t1 = time.time()
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WQ.predicted_gram_16r(triples, con["match"])
    r_pred = WT.rank_int(pred)
    idx = WT.independent_subset(pred)
    mins = WT.leading_minors([[Fraction(pred[i][j], 3) for j in idx] for i in idx])
    # relations: the line groups as vectors
    groups = WQ.lines_16r(con["surfaces"])
    names = [s["name"] for s in con["surfaces"]]
    rel = []
    for label, memb in groups.items():
        v = [0] * len(names)
        for n in memb:
            v[names.index(n)] = 1
        rel.append(v)
    r_rel = WT.rank_int(rel) if rel else 0
    in_kernel = all(sum(pred[i][j] * v[j] for j in range(len(names))) == 0 for v in rel for i in range(len(names)))
    det = {"predicted_rank": r_pred, "independent_subset": len(idx), "positive_definite": mins is not None, "determinant_over_3": str(mins[-1]) if mins else None,
           "n_relations": len(rel), "rank_relations": r_rel, "relations_in_kernel": in_kernel}
    ok = r_pred == expect_rank and len(idx) == expect_rank and mins is not None and in_kernel and r_rel == len(names) - expect_rank
    rdots = {}
    for p, c in cls.items():
        G = c["pairing"]["gram"]
        ns = len(names)
        k = int(G[0][1]) * pow(pred[0][1] % p, p - 2, p) % p
        mism = sum(1 for i in range(ns) for j in range(ns) if (int(G[i][j]) - k * pred[i][j]) % p)
        sym = all((int(G[i][j]) - int(G[j][i])) % p == 0 for i in range(len(G)) for j in range(len(G)))
        rdots[p] = c["pairing"]["three_times_R_dot_surfaces_over_k"]
        det[f"pairing_p{p}"] = {"scale_k": k, "entries_different_from_k_times_prediction": mism, "symmetric": sym, "n_classes": len(G)}
        ok = ok and k != 0 and mism == 0 and sym
    ps = sorted(cls)
    same_R = all(rdots[ps[0]] == rdots[q] for q in ps)
    RR = crt_small([cls[q]["pairing"]["three_times_R_dot_R_over_k_mod_p"] for q in ps], ps)
    Gm = [[Fraction(pred[i][j], 3) for j in idx] + [Fraction(rdots[ps[0]][i], 3)] for i in idx]
    Gm.append([Fraction(rdots[ps[0]][i], 3) for i in idx] + [Fraction(RR, 3)])
    minsR = WT.leading_minors(Gm)
    det["gram_with_R"] = {"R_pairings_equal_at_both_primes": same_R, "three_R_dot_R": RR, "R_squared_if_R_dot_h2_is_30": str(Fraction(RR, 3) + 150),
                          "size": len(idx) + 1, "positive_definite": minsR is not None, "determinant": str(minsR[-1]) if minsR else None,
                          "three_R_dot_surfaces": dict(zip(names, rdots[ps[0]]))}
    ok = ok and same_R and minsR is not None and RR == 396
    det["seconds"] = round(time.time() - t1, 1)
    return ok, det, pred


# ---------------------------------------------------------------------------------------------------------
# V5: the residual scheme and the intersection dimensions
# ---------------------------------------------------------------------------------------------------------
SAME_Q, DIFF_Q = WT.SAME_Q, WT.DIFF_Q


def check_residual(con, reds, cls, expect_grid, label):
    t1 = time.time()
    out, ok = {}, True
    names = [s["name"] for s in con["surfaces"]]
    for p in con["primes"]:
        red, c = reds[p], cls[p]
        comps = RS.residual_components(red, p)
        jr = {cn: RS.jacobian_ranks_on_component(red, next(s for s in red["surfaces"] if s["name"] == cn), p, 8, p) for cn in comps}
        red2 = dict(red, residual_components={str(p): comps})
        sa = RS.span_analysis(c, red2, p)
        expected = sorted(f"S_{q}({a},{b})" for q in ("Q2", "QD") for a in ("a1", "a2") for b in ("b1", "b2", "b3") if any(s["name"] == f"S_{q}({a},{b})" for s in con["surfaces"]))
        r = {"components": comps, "expected_six": sorted(comps) == expected and len(comps) == 6,
             "jacobian_ranks": {cn: [x["rank"] for x in v] for cn, v in jr.items()},
             "rank_2_points_explained": {cn: [{k: x[k] for k in ("on_other_component", "on_quartic_curve", "Q_and_L1_zero")} for x in v if x["rank"] < 3] for cn, v in jr.items()},
             "all_components_reduced": all(RS.component_reduced(v) for v in jr.values()), "span": sa}
        good = (r["expected_six"] and r["all_components_reduced"] and sa["rank_grid"] == expect_grid and sa["rank_R"] == 1 and sa["rank_grid_plus_R"] == expect_grid + 1
                and sa["intersection_single_R"] == 0 and sa["rank_components"] == 6 and sa["rank_residual_type_span"] == 7
                and sa["rank_grid_plus_residual_type_span"] == expect_grid + 1 and sa["intersection_residual_type_span"] == 6 and not sa["Rnk_in_grid_span"] and sa["Rnk_nonzero"])
        # bilinearity of the pairings of R_nk (when the class file carries them)
        if "pairing" in c and "three_times_Rnk_dot_surfaces_over_k" in c["pairing"]:
            G = c["pairing"]
            rs, rn = G["three_times_R_dot_surfaces_over_k"], G["three_times_Rnk_dot_surfaces_over_k"]
            triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
            pred = WQ.predicted_gram_16r(triples, con["match"])
            ci = [names.index(cn) for cn in comps]
            predicted_rn = [rs[i] - sum(pred[j][i] for j in ci) for i in range(len(names))]
            r["Rnk_pairings_bilinear"] = all((predicted_rn[i] - rn[i]) % p == 0 for i in range(len(names)))
            # R_nk . R_nk: 3 <R', R'> - 2 sum 3 <R', S_c'> + sum_{c, c'} 3 <S_c', S_c''>
            RR = G["three_times_R_dot_R_over_k_mod_p"]
            val = (RR - 2 * sum(rs[i] for i in ci) + sum(pred[i][j] for i in ci for j in ci)) % p
            r["Rnk_self_pairing_bilinear"] = val == G["three_times_Rnk_dot_Rnk_over_k_mod_p"] % p
            r["three_Rnk_dot_Rnk_mod_p"] = G["three_times_Rnk_dot_Rnk_over_k_mod_p"]
            good = good and r["Rnk_pairings_bilinear"] and r["Rnk_self_pairing_bilinear"]
        out[str(p)] = r
        ok = ok and good
    if all("three_Rnk_dot_Rnk_mod_p" in out[str(p)] for p in con["primes"]):
        ps = sorted(con["primes"])
        v = crt_small([out[str(p)]["three_Rnk_dot_Rnk_mod_p"] for p in ps], ps)
        out["three_Rnk_dot_Rnk"] = v
        out["Rnk_squared_if_Rnk_dot_h2_is_18"] = str(Fraction(v, 3) + Fraction(18 * 18, 6))
    out["label"] = label
    out["seconds"] = round(time.time() - t1, 1)
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# V6: planted faults
# ---------------------------------------------------------------------------------------------------------
def check_faults(con, cls, mem, d, pred):
    t1 = time.time()
    F = mem["F"]
    forms = {**mem["A"], **mem["B"]}
    s = con["surfaces"][0]
    Pa, Pb, PQ = [P(x) for x in s["cof"]]
    Fbad = dict(F)
    m0 = next(iter(Fbad))
    Fbad[m0] += 1
    f1 = not same(WG.add(WG.mul(forms[s["a"]], Pa), WG.mul(forms[s["b"]], Pb), WG.mul(mem["quads"][s["q"]], PQ)), Fbad)
    p = 251
    Fp = H.reduce_mod(F, p)
    from w6classes import ideal_rep
    rp_ = lambda f: H.reduce_mod(f, p)  # noqa: E731
    on_wrong = ideal_rep(Fp, [rp_(forms["a1"]), rp_(forms["c1"]), rp_(mem["quads"]["Q"])], p) is not None        # V(a1, c1, Q) is not on X
    on_wrong2 = ideal_rep(Fp, [rp_(forms["a3"]), rp_(forms["b1"]), rp_(mem["quads"]["QD"])], p) is not None      # V(a3, b1, Q_D) is not on X (column l_4 only on Q)
    on_right = ideal_rep(Fp, [rp_(forms["a1"]), rp_(forms["c1"]), rp_(mem["quads"]["E"])], p) is not None
    c = cls[p]
    V = vectors(c)
    names = [x["name"] for x in con["surfaces"]]
    rng = random.Random(5)
    rnd = np.array([rng.randrange(p) for _ in range(730)], dtype=np.int64)
    dep = (3 * V[names[0]] + 5 * V[names[1]]) % p
    r_base = rank_of(V, names, p)
    r_rnd, r_dep = rank_of(V, names, p, [rnd]), rank_of(V, names, p, [dep])
    # the E-matching cyclically shifted: Q -> QD -> rho -> Q
    shift = {"Q": "QD", "QD": "rho", "rho": "Q"}
    match2 = {cm: {bk: shift[q] for bk, q in row.items()} for cm, row in con["match"].items()}
    triples = [(x["a"], x["b"], x["q"]) for x in con["surfaces"]]
    pred2 = WQ.predicted_gram_16r(triples, match2)
    G = c["pairing"]["gram"]
    k = c["pairing"]["scale_k"]
    ns = len(names)
    mism2 = sum(1 for i in range(ns) for j in range(ns) if (int(G[i][j]) - k * pred2[i][j]) % p)
    # l_3 through a special point: column double roots appear
    WQ.set_kappa(con["kappa_eff"])
    Z = WQ.special_points_y()
    z = Z[0]
    # a y-form through z (and not in a pencil): two coordinates from z
    nz = [i for i in range(4) if z[i] != 0]
    v = [0, 0, 0, 0]
    if len(nz) >= 2:
        v[nz[0]], v[nz[1]] = z[nz[1]], -z[nz[0]]
    else:
        j = next(i for i in range(4) if i != nz[0])
        v[j] = 1
    rl, pr = con["roles"], con["params"]
    ls = [P(f) for f in con["l"]]
    try:
        d2, mem2 = RS.build_16e(rl, ls[0], ls[1], WQ.yform(v), P(con["L1"]), P(con["E"]), P(con["M10"]), P(con["M11"]), pr["c2"], pr["alpha"], pr["cp"], pr["b"],
                                pr["mu0"], pr["mu1"], pr["erho"], con["tau"], pr["sgn"])
        cdr = len(RS.member_column_double_roots(mem2))
    except AssertionError:
        cdr = -1
    det = {"corrupted_coefficient_breaks_cofactor_identity": f1, "V(a1,c1,Q)_on_X": on_wrong, "V(a3,b1,QD)_on_X": on_wrong2, "T(a1,c1)_on_X": on_right,
           "rank_base": r_base, "rank_with_random_vector": r_rnd, "rank_with_dependent_vector": r_dep, "shifted_matching_mismatches": mism2,
           "l3_through_special_point": {"point": list(z), "l3": v, "column_double_roots": cdr}, "seconds": round(time.time() - t1, 1)}
    ok = f1 and not on_wrong and not on_wrong2 and on_right and r_rnd == r_base + 1 and r_dep == r_base and mism2 > 0 and cdr > 0
    return ok, det


# ---------------------------------------------------------------------------------------------------------
# V2c: the grid16r member with an admissible coupling and the smallest parameter ranges (coupled design, large
#      coefficients forced by the coupling forms): exact rebuild, span 36 / 37, intersection form, residual scheme
# ---------------------------------------------------------------------------------------------------------
def check_r16_member(con, reds, cls):
    t1 = time.time()
    cdj = con["coupling"]
    c = dict(cdj["cand"])
    c["lines"] = [tuple(l) for l in c["lines"]]
    cd = WQ.coupling_data(c, cdj["which"], cdj["alpha"], cdj["sigma1"])
    ls = [P(f) for f in con["l"]]
    d, mem = WQ.build_16r(cd, ls[0], ls[1], P(con["Q"]), P(con["M10"]), P(con["M11"]), sig0=con["par"]["sig0"], mu0=con["par"]["mu0"], b=con["par"]["b"], mu1=con["mu1"])
    F = mem["F"]
    ok = same(F, P(con["F"]))
    forms = {**mem["A"], **mem["B"]}
    ncof = sum(int(same(WG.add(WG.mul(forms[s["a"]], P(s["cof"][0])), WG.mul(forms[s["b"]], P(s["cof"][1])), WG.mul(mem["quads"][s["q"]], P(s["cof"][2]))), F)) for s in con["surfaces"])
    Fwg = WG.add(*[WG.mul(P(con["w"][j]), P(con["g"][j])) for j in range(3)], WG.mul(P(con["D"]), P(con["h"])))
    det = {"F_equals_stored": ok, "cofactor_identities": f"{ncof}/{len(con['surfaces'])}", "F_equals_w_dot_g_plus_D_h": same(Fwg, F), "content": WG.content(F), "F_at_P5": F.get(P5, 0),
           "max_abs_coeff": max(abs(x) for x in F.values()), "monomials": len(F), "coupling_size": RS.coupling_size(cd), "coupling_admissible": not RS.forced_double_roots(cd),
           "coefficient_profile": con.get("coefficient_profile"), "recorded_towers": {str(p): {"smooth": con["reductions"][str(p)].get("smooth"), "x5_odd": con["reductions"][str(p)].get("x5_odd_dim_R12")} for p in con["primes"]}}
    ok = ok and ncof == len(con["surfaces"]) == 60 and det["F_equals_w_dot_g_plus_D_h"] and det["content"] == 1 and det["F_at_P5"] != 0 and det["coupling_admissible"]
    ok = ok and all(v == {"smooth": True, "x5_odd": 730} for v in det["recorded_towers"].values())
    oks, dets = check_span(con, cls, 36, 37, 27)
    okg, detg, _ = check_gram(con, cls, 36)
    okr, detr = check_residual(con, reds, cls, 36, R16_STEM)
    det.update({"span": dets, "gram": {k: detg[k] for k in ("predicted_rank", "positive_definite", "determinant_over_3", "rank_relations", "relations_in_kernel", "pairing_p251", "pairing_p1009")},
                "gram_with_R": {k: v for k, v in detg["gram_with_R"].items() if k != "three_R_dot_surfaces"}, "residual": {k: v for k, v in detr.items() if k != "label"}, "seconds": round(time.time() - t1, 1)})
    return ok and oks and okg and okr, det


# ---------------------------------------------------------------------------------------------------------
# V7: full recomputation
# ---------------------------------------------------------------------------------------------------------
def full_recompute(stems):
    import w6_rsmall_build as RB
    import w6_tri_build as TB
    out, ok = {}, True
    for stem in stems:
        con = json.loads((DATA / f"{stem}.json").read_text())
        F = P(con["F"])
        for p in con["primes"]:
            t1 = time.time()
            tw = TB.tower(H.reduce_mod(F, p), p)
            cpath = DATA / f"{stem}_p{p}_classes.json"
            stored = json.loads(cpath.read_text())
            keep = cpath.read_text()
            res = RB.classes_main(str(DATA / f"{stem}_p{p}.json"), log=lambda *a, **k: None)
            cpath.write_text(keep)                                    # the stored record is not replaced
            r = {"smooth": tw["smooth"], "x5_odd": tw["x5_odd_dim_R12"], "rank_surfaces": res["rank_surfaces"], "rank_all": res["rank_all"],
                 "normal_forms_equal_stored": res["nf_odd"] == stored["nf_odd"], "pairing_equal_stored": res["pairing"]["gram"] == stored["pairing"]["gram"],
                 "pairing_matches_prediction": res["pairing"]["surface_block_matches_prediction"], "components_equal_stored": res["residual_components"] == stored["residual_components"],
                 "seconds": round(time.time() - t1, 1)}
            out[f"{stem} p={p}"] = r
            ok = ok and tw["smooth"] and tw["x5_odd_dim_R12"] == 730 and r["normal_forms_equal_stored"] and r["pairing_equal_stored"] and r["pairing_matches_prediction"] and r["components_equal_stored"]
    return ok, out


def grid16e_stems():
    """the stored grid16e members with complete files, smallest largest coefficient first"""
    out = []
    for path in sorted(DATA.glob("w6_rsmall*_construction_Q.json")):
        stem = path.name[:-len(".json")]
        try:
            con = json.loads(path.read_text())
        except Exception:  # noqa: BLE001
            continue
        if con.get("kind") == "grid16e" and present(stem):
            out.append((con["F_max_abs_coeff"], stem))
    return [s for _, s in sorted(out)]


def main():
    global MAIN_STEM
    record("V1_obstruction_in_grid16r", *check_obstruction())
    # the Wave 3g reference member grid16r: components of the residual scheme and intersection dimensions (36 + 1, 0 and 6)
    if all((DATA / f"w6_rsmall_ref_ruledR_p{p}.json").exists() and (DATA / f"w6_rsmall_ref_ruledR_p{p}_classes.json").exists() for p in PRIMES):
        rcon = json.loads((DATA / "w6_ruledR_construction_Q.json").read_text())
        rreds = {p: json.loads((DATA / f"w6_rsmall_ref_ruledR_p{p}.json").read_text()) for p in PRIMES}
        rcls = {p: json.loads((DATA / f"w6_rsmall_ref_ruledR_p{p}_classes.json").read_text()) for p in PRIMES}
        record("V5b_wave3g_reference_residual_scheme", *check_residual(rcon, rreds, rcls, 36, "wave3g_grid16r"))
    else:
        record("V5b_wave3g_reference_residual_scheme", False, {"error": "reference files missing"})
    if present(R16_STEM):
        record("V2c_grid16r_small_range_member", *check_r16_member(*load(R16_STEM)))
    stems = grid16e_stems()
    if not stems:
        record("V2_small_member_exact", False, {"error": "no stored grid16e member with reductions and class files (data/w6_rsmall*_construction_Q.json)"})
    else:
        MAIN_STEM = stems[0]
        con, reds, cls = load(MAIN_STEM)
        ok2, det2, mem, d = check_member_exact(con, reds)
        record("V2_small_member_exact", ok2, det2)
        record("V3_small_member_span_33_34", *check_span(con, cls, 33, 34, 21))
        ok4, det4, pred = check_gram(con, cls, 33)
        record("V4_small_member_intersection_form", ok4, det4)
        record("V5_residual_components_and_intersection_dimensions", *check_residual(con, reds, cls, 33, MAIN_STEM))
        record("V6_planted_faults", *check_faults(con, cls, mem, d, pred))
        for i, stem2 in enumerate(stems[1:], start=1):
            con2, reds2, cls2 = load(stem2)
            okb, detb, _, _ = check_member_exact(con2, reds2)
            oks, dets = check_span(con2, cls2, 33, 34, 21)
            okg, detg, _ = check_gram(con2, cls2, 33)
            okr, detr = check_residual(con2, reds2, cls2, 33, stem2)
            record(f"V2b_further_small_member_{i}", okb and oks and okg and okr,
                   {"stem": stem2, "exact": {k: detb[k] for k in ("F_equals_stored", "cofactor_identities", "max_abs_coeff", "monomials", "general_position", "reductions")},
                    "span": dets, "gram": {k: detg[k] for k in ("predicted_rank", "positive_definite", "gram_with_R")}, "residual": {k: v for k, v in detr.items() if k != "label"}})
        if not QUICK:
            record("V7_full_recomputation", *full_recompute(stems))
    ok = all(v["passed"] for v in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": ok, "mode": "quick" if QUICK else "full", "elapsed_s": round(time.time() - T0, 1),
           "platform": f"{platform.system()} {platform.machine()}, python {platform.python_version()}"}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_rsmall_w3h.json").write_text(json.dumps(rec, indent=1, default=str))
    (HERE / "receipts" / f"verify_w6_rsmall_w3h_{rec['mode']}.json").write_text(json.dumps(rec, indent=1, default=str))
    print(f"{'ALL PASSED' if ok else 'SOME CHECKS FAILED'}: {sum(1 for v in CHECKS.values() if v['passed'])}/{len(CHECKS)} checks, {rec['elapsed_s']}s ({rec['mode']} mode)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
