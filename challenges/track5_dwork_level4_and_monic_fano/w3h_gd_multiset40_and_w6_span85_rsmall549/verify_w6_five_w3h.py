#!/usr/bin/env python3
"""verify_w6_five_w3h.py: verifier of Wave 3h Thread 2h, Task 2a (H3.1 on smooth integer x_5-even sextics X -> W_6, the part
without the residual R): the two quadric-factor nodes of Theorem 37 raise the certified span of planted surface classes in
R(F)_12^{tau = +1} from 75 to 85.

Checks (quick mode uses the stored class files; full mode recomputes towers, classes, ranks and pairings at both primes):
  V1  Theorem 37 exactly (lib/w6five.node_forms): the three pairings with a linear relation (and the other twelve without),
      r_1 r_2 r_3 + s_1 s_2 s_3 = 0, the identities G(gamma_n) = nu_1 P_1 q_n Q_n and q_n = scalar * c_plane * l_n for the
      parameter c = 1/2 of the construction and for four other values, the old factors reproduce old surfaces, the new planes
      are new; the degenerate parameters c = -1 (kappa proportional to (1, 1, 1)) and c = 2 (two Q coincide on V(b_1, b_4))
  V2  the stored construction exactly: F rebuilt from its parts, 144 + 24 cofactor identities over Z, content, F(P_5),
      evenness, general position of the fourteen column planes, special points avoided, x_5^2 coefficients
  V3  reductions modulo 251 and 1009: stored towers (1751 / 730, smooth), F reductions equal the stored ones
  V4  span: the 156 surfaces of type (1,1,2) have rank 85 at both primes (old 144: 75; old + N_1: 80; old + N_3: 80),
      all 168 (with the twelve (1,2,2) surfaces): 85; every line sum (100 lines, the twelve node rows included) is zero
  V5  intersection form: predicted 156 x 156 matrix of exact rank 85 with a positive definite 85 x 85 minor, relations of
      rank 71, residue pairing equal to a multiple of the predicted matrix in all entries at both primes
  V6  planted faults and controls: corrupted coefficient of F, a new surface on the wrong quadric, a new surface with a
      wrong column plane, the node relation without the M surface, shifted class assignment in the predicted matrix,
      rank controls (86 with a random vector, 85 with a dependent one), the 144 g144 surfaces alone (rank 75) as baseline
  V7  (full mode) recomputation of towers, classes, ranks and pairings from the integer sextic
Receipt: receipts/verify_w6_five_w3h.json (and a copy _quick / _full); exit 0 iff all checks pass.
"""
from __future__ import annotations

import itertools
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
import w6five as FV  # noqa: E402

QUICK = "--quick" in sys.argv
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")), None)
DATA = HERE / "data"
STEM = "w6_five_construction_Q"
CHECKS = {}
T0 = time.time()
P5 = (0, 0, 0, 0, 0, 6)


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1500]}", flush=True)


def P(lst):
    return H.from_json(lst)


def same(f, g):
    return WG.is_zero(WG.sub(f, g))


def load():
    con = json.loads((DATA / f"{STEM}.json").read_text())
    reds = {p: json.loads((DATA / f"{STEM}_p{p}.json").read_text()) for p in con["primes"]}
    cls = {p: json.loads((DATA / f"{STEM}_p{p}_classes.json").read_text()) for p in con["primes"]}
    return con, reds, cls


def vectors(c):
    return {n: np.array(c["nf_odd"][n], dtype=np.int64) for n in c["names"]}


def rank_of(V, names, p):
    return ML.rank_mod(np.array([V[n] for n in names], dtype=np.int64), p) if names else 0


# ---------------------------------------------------------------------------------------------------------
# V1: Theorem 37
# ---------------------------------------------------------------------------------------------------------
def pairings6():
    def rec(rest):
        if not rest:
            yield []
            return
        a = rest[0]
        for b in rest[1:]:
            rem = [x for x in rest if x not in (a, b)]
            for p in rec(rem):
                yield [(a, b)] + p
    return list(rec(list(range(6))))


def quad_vec(f):
    mons = [tuple(1 if t == i else 0 for t in range(5)) for i in range(5)]
    keys = []
    for i in range(5):
        for j in range(i, 5):
            e = [0] * 6
            e[i] += 1
            e[j] += 1
            keys.append(tuple(e))
    return [Fraction(f.get(k, 0)) for k in keys]


def rank_Q(vecs):
    return WG.rank_Q([[Fraction(x) for x in v] for v in vecs])


def check_theorem37():
    Y = WQ.default_Y()
    B, C, betas = FV.base_forms(Y)
    dependent = {}
    for part in pairings6():
        Pp = [WG.mul(B[a], B[b]) for a, b in part]
        r = rank_Q([quad_vec(f) for f in betas + Pp])
        if r < 6:
            dependent[str(part)] = r
    expected = {str(FV.PAIRINGS[k]) for k in (1, 2, 3)}
    three_ok = set(dependent) == expected
    # the relations and r1 r2 r3 + s1 s2 s3 = 0
    rel_ok = True
    for k in (1, 2, 3):
        r, s = FV.RELATIONS[k]
        Pp = [WG.mul(B[a], B[b]) for a, b in FV.PAIRINGS[k]]
        comb = {}
        for coef, f in list(zip(r, betas)) + list(zip(s, Pp)):
            comb = WG.add(comb, FV._rscale(f, coef))
        rel_ok &= WG.is_zero(comb) and (r[0] * r[1] * r[2] + s[0] * s[1] * s[2] == 0)
    # the nodes for several parameters
    params = {}
    for c in (Fraction(1, 2), Fraction(3), Fraction(-2), Fraction(-1, 2), Fraction(5)):
        nd = FV.node_forms(c, Y, check=True)
        params[str(c)] = {"kappa": nd["par"]["kappa"], "nu": {str(n): v for n, v in nd["par"]["nu"].items()}, "l": {str(n): v for n, v in nd["par"]["l"].items()},
                          "Q_terms": {str(n): len(nd["nodes"][n]["Q"]) for n in FV.NODES}, "s_total": {str(n): str(nd["nodes"][n]["s_total"]) for n in FV.NODES}}
    # degenerate parameters: c = -1 gives kappa proportional to (1, 1, 1); c = 2 gives kappa_1 beta_1 = kappa_3 beta_3 on V(b_1, b_4)
    k_m1 = FV.node_parameters(-1)["kappa_primitive"]
    par2 = FV.node_parameters(2)
    kap2 = par2["kappa"]
    coincide = [(k, l, j, j2) for (k, l) in itertools.combinations(range(3), 2) for (j, j2) in itertools.combinations(range(6), 2)
                if FV.vanishes_on(WG.sub(WG.scale(betas[k], kap2[k]), WG.scale(betas[l], kap2[l])), [B[j], B[j2]])]
    par_half = FV.node_parameters(Fraction(1, 2))
    kh = par_half["kappa"]
    coincide_half = [(k, l, j, j2) for (k, l) in itertools.combinations(range(3), 2) for (j, j2) in itertools.combinations(range(6), 2)
                     if FV.vanishes_on(WG.sub(WG.scale(betas[k], kh[k]), WG.scale(betas[l], kh[l])), [B[j], B[j2]])]
    # control: a wrong pairing has no node (the relation test fails)
    wrong = [(0, 2), (1, 3), (4, 5)]
    Pw = [WG.mul(B[a], B[b]) for a, b in wrong]
    wrong_rank = rank_Q([quad_vec(f) for f in betas + Pw])
    det = {"dependent_pairings": dependent, "exactly_the_three_class_pairings": three_ok, "relations_and_scalar_condition": rel_ok, "parameters": params,
           "kappa_at_c_minus_1": list(k_m1), "coincidences_at_c_2": coincide, "coincidences_at_c_half": coincide_half, "wrong_pairing_rank": wrong_rank}
    ok = three_ok and rel_ok and tuple(abs(x) for x in k_m1) == (1, 1, 1) and coincide == [(0, 2, 0, 3)] and not coincide_half and wrong_rank == 6
    return ok, det


# ---------------------------------------------------------------------------------------------------------
# V2, V3: the construction and its reductions
# ---------------------------------------------------------------------------------------------------------
def check_construction(con):
    t1 = time.time()
    conx = FV.load_five(con)                                      # asserts F = c_a prod a + G(E), the node identities
    F = conx["F"]
    ok = same(F, P(con["F"]))
    forms, quads = FV.five_forms_and_quads(conx)
    parts_ok = all(same(forms[k], P(con["forms"][k])) for k in con["forms"]) and all(same(quads[k], P(con["quads"][k])) for k in con["quads"])
    surfaces = FV.five_surfaces(conx)                             # asserts the 24 new cofactor identities over Z
    names = {s["name"] for s in surfaces}
    stored = {s["name"]: s for s in con["surfaces"]}
    ncof_old = 0
    for (name, a, col, qk) in WQ.g144_surfaces():
        WQ.g144_cofactors(conx, a, col, qk)
        ncof_old += 1
    cof_stored = all(all(same(c, P(sc)) for c, sc in zip(s["cof"], stored[s["name"]]["cof"])) for s in surfaces if "cof" in s)
    gen = FV.five_general(conx)
    Z = WQ.special_points_y(with_kinds=True)
    rows = [H.lin_coeffs(conx["A"][k])[:5] for k in WQ.AKEYS]
    compat = all(WQ.rows_compatible(a, a2) for a, a2 in itertools.combinations(rows, 2))
    x5 = [WT.quad_parts(q)[0] for q in conx["Qs"]] + [WT.quad_parts(conx["E"])[0]] + [WT.quad_parts(conx["node"][n]["E"])[0] for n in FV.NODES]
    det = {"F_equals_stored": ok, "parts_equal_stored": parts_ok, "old_cofactor_identities": ncof_old, "new_cofactor_identities": sum(1 for s in surfaces if "cof" in s),
           "new_cofactors_equal_stored": cof_stored, "kappa": con["kappa"], "c": con["c"], "content": WG.content(F), "F_at_P5": F.get(P5, 0),
           "max_abs_coeff": max(abs(v) for v in F.values()), "monomials": len(F), "even_in_x5": all(m[5] % 2 == 0 for m in F), "general_position_failures": len(gen),
           "special_points": len(Z), "row_planes_avoid_all_special_points": compat, "x5sq_coefficients": x5, "n_surfaces": len(surfaces), "names_equal_stored": names == set(stored),
           "seconds": round(time.time() - t1, 1)}
    good = (ok and parts_ok and ncof_old == 144 and det["new_cofactor_identities"] == 24 and cof_stored and det["content"] == 1 and det["F_at_P5"] == 1 and det["even_in_x5"]
            and not gen and compat and all(v == 1 for v in x5) and len(surfaces) == 168 and det["names_equal_stored"] and list(con["kappa"]) == [4, 1, -2])
    return good, det, conx, surfaces


def check_reductions(con, reds, F):
    out, ok = {}, True
    for p, red in reds.items():
        Fp = H.reduce_mod(F, p)
        rec = con["reductions"][str(p)]
        r = {"F_reduction_equals_stored": Fp == {tuple(t[:6]): t[6] for t in red["F"]}, "F_at_P5": Fp.get(P5, 0),
             "recorded_tower": {"dim_R12": (red.get("tower_dims") or [None] * 13)[12], "x5_odd": rec.get("x5_odd_dim_R12"), "smooth": rec.get("smooth")}}
        good = r["F_reduction_equals_stored"] and r["F_at_P5"] != 0 and r["recorded_tower"] == {"dim_R12": 1751, "x5_odd": 730, "smooth": True}
        out[str(p)] = r
        ok = ok and good
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# V4, V5: span and intersection form
# ---------------------------------------------------------------------------------------------------------
def check_span(con, cls, groups):
    out, ok = {}, True
    kinds = {s["name"]: s["kind"] for s in con["surfaces"]}
    for p, c in cls.items():
        V = vectors(c)
        names = c["names"]
        old = [n for n in names if kinds[n] in ("S", "T")]
        s112 = [n for n in names if not kinds[n].startswith("M")]
        r = {"rank_old_144": rank_of(V, old, p), "rank_156": rank_of(V, s112, p), "rank_168": rank_of(V, names, p),
             "rank_old_plus_N1": rank_of(V, old + [n for n in names if kinds[n] == "N1"], p), "rank_old_plus_N3": rank_of(V, old + [n for n in names if kinds[n] == "N3"], p),
             "rank_N1": rank_of(V, [n for n in names if kinds[n] == "N1"], p), "rank_N3": rank_of(V, [n for n in names if kinds[n] == "N3"], p)}
        lines = {label: bool(not np.any(sum(V[n] for n in memb) % p)) for label, memb in groups.items()}
        r.update({"dim_R12": c["dim_R12"], "dim_x5_odd": c["dim_R12_x5_odd"], "x5_even_parts_zero": c["x5_even_components_zero"],
                  "lines_summing_to_zero": f"{sum(lines.values())}/{len(lines)}", "node_rows_zero": f"{sum(v for k, v in lines.items() if k.startswith('noderow'))}/{sum(1 for k in lines if k.startswith('noderow'))}",
                  "rank_by_quadric": c.get("rank_by_quadric")})
        out[str(p)] = r
        ok = (ok and r["rank_old_144"] == 75 and r["rank_156"] == 85 and r["rank_168"] == 85 and r["rank_old_plus_N1"] == 80 and r["rank_old_plus_N3"] == 80
              and r["rank_N1"] == 5 and r["rank_N3"] == 5 and c["x5_even_components_zero"] and all(lines.values()) and len(lines) == 100
              and c["dim_R12_x5_odd"] == 730 and c["dim_R12"] == 1751 and len(c["odd_idx"]) == 730)
    return ok, out


def relation_rank(names, groups):
    idx = {n: i for i, n in enumerate(names)}
    rows = []
    for memb in groups.values():
        if all(n in idx for n in memb):
            r = [0] * len(names)
            for n in memb:
                r[idx[n]] = 1
            rows.append(r)
    return WT.rank_int(rows), len(rows)


def check_gram(conx, con, cls, groups):
    t1 = time.time()
    surfs = [s for s in con["surfaces"] if not s["kind"].startswith("M")]
    pred = FV.predicted_gram_five(conx, surfs)
    rk = WT.rank_int(pred)
    sub = WT.independent_subset(pred)
    minors = WT.leading_minors([[pred[i][j] for j in sub] for i in sub])
    pd = minors is not None and all(m > 0 for m in minors)
    det85 = minors[-1] if minors else None
    names = [s["name"] for s in surfs]
    rel_rank, n_rel = relation_rank(names, groups)
    pairing = {}
    ok = rk == 85 and len(sub) == 85 and pd and rel_rank == 156 - 85
    for p, c in cls.items():
        pr = c.get("pairing")
        if not pr:
            pairing[str(p)] = "no pairing stored"
            ok = False
            continue
        order = pr["surface_order_112"]
        assert order == names, "surface order of the stored pairing differs"
        G = pr["gram"]
        allnames = c["names"]
        idx = [allnames.index(n) for n in names]
        k = int(G[idx[0]][idx[1]]) * pow(pred[0][1] % p, p - 2, p) % p
        mism = sum(1 for i in range(156) for j in range(156) if (int(G[idx[i]][idx[j]]) - k * pred[i][j]) % p)
        sym = all((int(G[i][j]) - int(G[j][i])) % p == 0 for i in range(len(G)) for j in range(len(G)))
        pairing[str(p)] = {"scale_k": k, "mismatches": mism, "symmetric": sym, "rank_gram_all_mod_p": pr.get("rank_gram_all"), "stored_match_flag": pr.get("surface_block_matches_prediction")}
        ok = ok and mism == 0 and k != 0 and sym and pr.get("rank_gram_all") == 85
    det = {"predicted_rank": rk, "independent_subset": len(sub), "positive_definite_minor": pd, "determinant_of_the_85_minor": str(det85),
           "on_E1_or_E3_in_subset": sum(1 for i in sub if surfs[i]["q"] in ("E1", "E3")), "relation_rank": rel_rank, "n_relations_used": n_rel, "pairing": pairing,
           "seconds": round(time.time() - t1, 1)}
    return ok, det, pred


# ---------------------------------------------------------------------------------------------------------
# V6: planted faults and controls
# ---------------------------------------------------------------------------------------------------------
def fault_checks(conx, con, cls, pred):
    out = {}
    F = conx["F"]
    # corrupted coefficient of F: a cofactor identity fails
    Fbad = dict(F)
    m0 = next(iter(Fbad))
    Fbad[m0] += 1
    node = conx["node"][1]
    a = "a1"
    Pa = WG.scale(WG.mul(*[conx["A"][x] for x in WQ.AKEYS if x != a]), conx["ca"])
    s = next(s for s in FV.five_surfaces(conx) if s["name"] == "N1(a1)")
    lhs = WG.add(WG.mul(conx["A"][a], s["cof"][0]), WG.mul(node["l"], s["cof"][1]), WG.mul(node["E"], s["cof"][2]))
    out["corrupted_F_detected"] = not same(lhs, Fbad) and same(lhs, F)
    # a new surface on the wrong quadric (E instead of E_1) or with a wrong column (l_3 with E_1): identities fail
    out["wrong_quadric_detected"] = not same(WG.add(WG.mul(conx["A"][a], s["cof"][0]), WG.mul(node["l"], s["cof"][1]), WG.mul(conx["E"], s["cof"][2])), F)
    out["wrong_column_detected"] = not same(WG.add(WG.mul(conx["A"][a], s["cof"][0]), WG.mul(conx["node"][3]["l"], s["cof"][1]), WG.mul(node["E"], s["cof"][2])), F)
    # the node relation needs the M surface: without it the sum is not zero (at both primes)
    rels = {}
    for p, c in cls.items():
        V = vectors(c)
        memb = FV.node_row_members(conx, "a1", 1)
        full = not np.any(sum(V[n] for n in memb) % p)
        without = not np.any(sum(V[n] for n in memb[:-1]) % p)
        rels[str(p)] = {"with_M": full, "without_M": without}
    out["node_relation_needs_M"] = all(v["with_M"] and not v["without_M"] for v in rels.values())
    out["node_relation_detail"] = rels
    # shifted class assignment in the predicted matrix: pairing mismatches appear
    p = list(cls)[0]
    c = cls[p]
    surfs = [sd for sd in con["surfaces"] if not sd["kind"].startswith("M")]
    names = [sd["name"] for sd in surfs]
    idx = [c["names"].index(n) for n in names]
    G = c["pairing"]["gram"]
    k = int(G[idx[0]][idx[1]]) * pow(pred[0][1] % p, p - 2, p) % p
    # swap the roles of the two nodes in the prediction: treat N1 columns as if on E3 and vice versa
    swapped = []
    for sd in surfs:
        d = dict(sd)
        if d["kind"] == "N1":
            d["q"] = "E3"
        elif d["kind"] == "N3":
            d["q"] = "E1"
        swapped.append(d)
    pred_sw = FV.predicted_gram_five(conx, swapped)
    mism_sw = sum(1 for i in range(156) for j in range(156) if (int(G[idx[i]][idx[j]]) - k * pred_sw[i][j]) % p)
    out["swapped_node_quadrics_mismatches"] = mism_sw
    # rank controls
    V = vectors(c)
    rng = random.Random(5)
    vecs = [V[n] for n in names]
    rnd = np.array([rng.randrange(p) for _ in range(len(c["odd_idx"]))], dtype=np.int64)
    dep = (V[names[0]] * 2 + V[names[7]] * 3) % p
    out["rank_with_random_vector"] = ML.rank_mod(np.array(vecs + [rnd], dtype=np.int64), p)
    out["rank_with_dependent_vector"] = ML.rank_mod(np.array(vecs + [dep], dtype=np.int64), p)
    # baseline: the 144 surfaces of g144 alone (the Wave 3g configuration) have rank 75 on this member as well
    kinds = {sd["name"]: sd["kind"] for sd in con["surfaces"]}
    out["g144_baseline_rank"] = rank_of(V, [n for n in c["names"] if kinds[n] in ("S", "T")], p)
    ok = (out["corrupted_F_detected"] and out["wrong_quadric_detected"] and out["wrong_column_detected"] and out["node_relation_needs_M"] and mism_sw > 0
          and out["rank_with_random_vector"] == 86 and out["rank_with_dependent_vector"] == 85 and out["g144_baseline_rank"] == 75)
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# V7: full recomputation
# ---------------------------------------------------------------------------------------------------------
def full_recompute(con):
    import w6_five_build as FB
    import w6_tri_build as TB
    out, ok = {}, True
    F = P(con["F"])
    for p in con["primes"]:
        t1 = time.time()
        Fp = TB.rp(F, p)
        tw = TB.tower(Fp, p)
        red = json.loads((DATA / f"{STEM}_p{p}.json").read_text())
        stored = json.loads((DATA / f"{STEM}_p{p}_classes.json").read_text())
        res = FB.classes_main(DATA / f"{STEM}_p{p}.json", log=lambda *a, **k: None)
        rec = {"tower_smooth": tw["smooth"], "x5_odd": tw["x5_odd_dim_R12"], "rank_156": res["rank_surfaces_112"], "rank_168": res["rank_all"], "rank_old": res["rank_old_144"],
               "lines": f"{sum(res['line_sums_zero'].values())}/{len(res['line_sums_zero'])}", "pairing_match": res["pairing"]["surface_block_matches_prediction"],
               "normal_forms_equal_stored": res["nf_odd"] == stored["nf_odd"], "seconds": round(time.time() - t1, 1)}
        out[str(p)] = rec
        ok = ok and tw["smooth"] and tw["x5_odd_dim_R12"] == 730 and res["rank_surfaces_112"] == 85 and res["rank_all"] == 85 and res["rank_old_144"] == 75 and all(res["line_sums_zero"].values()) and rec["pairing_match"] and rec["normal_forms_equal_stored"]
    return ok, out


# ---------------------------------------------------------------------------------------------------------
def main():
    def want(k):
        return ONLY is None or k in ONLY
    if want("V1"):
        ok, det = check_theorem37()
        record("V1_theorem37_nodes_exact", ok, det)
    con, reds, cls = load()
    groups = dict()
    conx, surfaces = None, None
    if want("V2") or want("V5") or want("V6") or want("V4"):
        ok, det, conx, surfaces = check_construction(con)
        record("V2_construction_exact", ok, det)
        groups = FV.five_lines(conx, surfaces)
    if want("V3"):
        ok, det = check_reductions(con, reds, P(con["F"]))
        record("V3_reductions_251_1009", ok, det)
    if want("V4"):
        ok, det = check_span(con, cls, groups)
        record("V4_span_85_and_line_sums", ok, det)
    pred = None
    if want("V5"):
        ok, det, pred = check_gram(conx, con, cls, groups)
        record("V5_intersection_form_rank_85_and_pairing", ok, det)
    if want("V6"):
        if pred is None:
            pred = FV.predicted_gram_five(conx, [s for s in con["surfaces"] if not s["kind"].startswith("M")])
        ok, det = fault_checks(conx, con, cls, pred)
        record("V6_planted_faults_and_controls", ok, det)
    if not QUICK and want("V7"):
        ok, det = full_recompute(con)
        record("V7_full_recomputation", ok, det)
    allok = all(v["passed"] for v in CHECKS.values()) and bool(CHECKS)
    rec = {"checks": CHECKS, "n_checks": len(CHECKS), "n_passed": sum(1 for v in CHECKS.values() if v["passed"]), "all_passed": allok, "mode": "quick" if QUICK else "full",
           "platform": f"{platform.system()} {platform.machine()}, python {platform.python_version()}", "elapsed_s": round(time.time() - T0, 1), "partial": ONLY is not None}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_five_w3h.json").write_text(json.dumps(rec, indent=1, default=str))
    if ONLY is None:
        (HERE / "receipts" / f"verify_w6_five_w3h_{rec['mode']}.json").write_text(json.dumps(rec, indent=1, default=str))
    print(f"{'ALL PASSED' if allok else 'SOME CHECKS FAILED'}: {rec['n_passed']}/{rec['n_checks']} checks, {rec['elapsed_s']}s ({rec['mode']} mode)")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
