#!/usr/bin/env python3
"""verify_w6_twoquadric_w3f.py: verifier of Wave 3f Task 2, three-quadric grids on smooth integer x_5-even sextics
(lib/w6tri.py, w6_tri_build.py).

Constructions (data/<stem>.json, reductions <stem>_p251.json / _p1009.json, classes <stem>_p<p>_classes.json):
  tri108    stem w6_tri108_construction_Q: F = c_a prod a_i + c_b prod b_j + c_q Q_1 Q_2 Q_3, 108 weighted complete
            intersections S_k(a_i, b_j) = V(a_i, b_j, Q_k); span 5 * 5 * 2 = 50 in R(F)_12^{tau = +1}.
  grid16tt  stem w6_tri_R_construction_Q (present only if a smooth member was found): member of the deg(D) = 3
            determinantal family with two complete rows and one complete column on three quadrics (48 surfaces,
            rank 26) and the non-Koszul determinantal residual R.
  grid16t   stem w6_tri_R16_construction_Q (optional): two complete rows on three quadrics, the column on Q
            (40 surfaces, rank 23), and R.

Checks
  Q1  tri108, exact over Z: F is rebuilt from the forms, quadrics and constants and equals the stored F; the 108
      cofactor identities F = a P_a + b P_b + Q_k P_Q; the three eliminations Phi_{Q_k} are the same grid threefold
      and contain the 36 planes; x_5-even, content 1, F(P_5) != 0; no dependent quadruple among the twelve linear
      forms; over no node of the grid threefold two quadrics vanish together (exact necessary condition for smoothness).
  Q2  tri108 modulo 251 and 1009: stored reductions equal the reductions of the integer data; recorded smoothness tower
      (dim R(F)_12 = 1751, x_5-odd part 730, smooth).
  Q3  tri108 span, from the stored normal forms in R(F)_12 at both primes: rank(108 classes) = 50; each quadric alone 25,
      each pair of quadrics 50 (the two-quadric statement); all 72 line sums vanish (18 + 18 sums of six, 36 sums of three).
  Q4  tri108 intersection form: the stored residue pairing of the 108 classes equals k times the predicted integer
      matrix (34 / -6 / 2 on one quadric, -16 / 4 / 0 across two quadrics), all 108 x 108 entries, at both primes;
      exact certificate: 6 G is the Kronecker product (12 I - 2 J)_6 (x) (12 I - 2 J)_6 (x) (3 I - J)_3, G^2 = 72 G,
      rank = trace / 72 = 50; an explicit 50-element subset has a positive definite exact Gram matrix.
  Q5  two quadrics only: the 72 x 72 predicted block of the surfaces on Q_1 and Q_2 has exact rank 50, and
      [S_3] = h^2 - [S_1] - [S_2] on every plane (stored vectors).
  Q6  determinantal members with R (for each stem present): exact rebuild from the parameters, F = w . g + D h, the
      three-quadric identities and all cofactor identities; non-Koszul tests modulo both primes (F in none of (u), (w),
      (M g); D h not in (w)); recorded towers; ranks with and without R; line sums; pairing against the prediction;
      pairings with R equal at both primes; exact Gram matrix of a maximal independent set with R positive definite.
  Q7  obstructions, exact: (i) the grid21t subfamily (two rows on three quadrics next to the third row of grid21)
      is singular at the points of V(Q) over V(L_0, L_1, m_k, m_3), k = 1, 2, for every member (two fresh designs, all
      six partial derivatives vanish in exact arithmetic, control points are smooth); (ii) the first coupling of
      grid16tt (Q_D tied to g_1) has B' in (l_3, l_4, Q, Q_D, n_1 n_2 n_3), which forces singular points on
      V(l_3, n_k, l_4, Q, Q_D); the identity is checked on the plane V(l_3, l_4), and it fails for the final coupling;
      (iii) the first version of the ruled grid has Q_2 = Q_3 over sixty nodes of the grid threefold (120 singular points).
  Q8  planted faults: a corrupted coefficient of F; a surface on a wrong quadric; a wrong intersection number (-6 in
      place of -16 for two quadrics over one plane); a hidden-dependence design; rank controls (a random odd vector
      raises the rank to 51, a dependent vector does not).
  Q10 the ruled grid (stem w6_tri132_construction_Q, present only if a smooth member was found): the quadrics are
      Q_1 = E - b_1 b_2, Q_2 = E - b_3 b_4 + kappa pi_B pi_C, Q_3 = E - b_5 b_6 - kappa pi_B pi_C with the ruling identity
      b_5 b_6 - b_3 b_4 = kappa (pi_A pi_D - pi_B pi_C); modulo the fourth quadric E the sextic is a second grid with the
      same rows and the columns b_1, b_2, pi_A, .., pi_D.  132 surfaces: exact identities, reductions, span 65 at both
      primes, 82 line sums, the pairing against the predicted matrix (exact rank 65, positive definite 65 x 65 minor).
  Q9  (full mode only) live recomputation at both primes: smoothness towers, Kapustin-Li classes, normal forms equal to
      the stored ones, ranks, residue pairing equal to the stored one, kernel --eval of the block of R.
Options: --quick (skips Q9), --no-pairing (Q9 without the socle pairing), --primes=251,1009.
Receipt: receipts/verify_w6_twoquadric_w3f.json (and a copy _quick / _full); exit 0 iff all checks pass.
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import modlin as ML  # noqa: E402
import w6grid as WG  # noqa: E402
import w6hexa as H  # noqa: E402
import w6tri as WT  # noqa: E402

DATA = HERE / "data"
P5 = (0, 0, 0, 0, 0, 6)
CHECKS = {}
T0 = time.time()
DET_STEMS = [("grid16tt", "w6_tri_R_construction_Q", 26), ("grid16t", "w6_tri_R16_construction_Q", 23)]


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1100]}", flush=True)


def P(lst):
    return H.from_json(lst)


def same(f, g):
    return WG.is_zero(WG.sub(f, g))


def load(stem):
    con = json.loads((DATA / f"{stem}.json").read_text())
    reds = {p: json.loads((DATA / f"{stem}_p{p}.json").read_text()) for p in con["primes"]}
    cls = {p: json.loads((DATA / f"{stem}_p{p}_classes.json").read_text()) for p in con["primes"]}
    return con, reds, cls


def present(stem):
    return (DATA / f"{stem}.json").exists() and all((DATA / f"{stem}_p{p}_classes.json").exists() for p in (251, 1009))


def vectors(c):
    return {n: np.array(c["nf_odd"][n], dtype=np.int64) for n in c["names"]}


def rank_of(V, names, p):
    return ML.rank_mod(np.array([V[n] for n in names], dtype=np.int64), p) if names else 0


# ---------------------------------------------------------------------------------------------------------
# tri108
# ---------------------------------------------------------------------------------------------------------
def rebuild_tri(con):
    A = [P(con["forms"][k]) for k in WT.AKEYS]
    B = [P(con["forms"][k]) for k in WT.BKEYS]
    Qs = [P(con["quads"][f"Q{k+1}"]) for k in range(3)]
    return WT.tri_from_parts(A, B, Qs, con["ca"], con["cb"], con["cq"])


def check_tri_exact(con):
    t1 = time.time()
    tri = rebuild_tri(con)
    F = tri["F"]
    ok = same(F, P(con["F"]))
    det = {"F_equals_stored": ok}
    names = {(s["a"], s["b"], s["q"]): s["name"] for s in con["surfaces"]}
    ncof = 0
    for (name, a, b, k) in WT.tri_surfaces():
        WT.tri_cofactors(tri, a, b, k)                    # asserts F = a P_a + b P_b + Q_k P_Q over Z
        ncof += int(names.get((a, b, f"Q{k+1}")) == name)
    Phi0 = WT.phi_of_tri(tri)
    elim = 0
    for k in range(3):
        e, _ = WT.quad_parts(tri["Qs"][k])
        elim += int(same(WG.phi_Q(F, tri["Qs"][k]), WG.scale(Phi0, e ** 3)))
    forms = {**tri["A"], **tri["B"]}
    planes = sum(1 for a in WT.AKEYS for b in WT.BKEYS if WG.plane_on_threefold(Phi0, forms[a], forms[b]))
    dep = WT.dependent_quadruples(forms)
    bad = WT.tri_bad_nodes(tri)
    det.update({"cofactor_identities": ncof, "eliminations_equal_to_the_grid_threefold": elim, "planes_on_the_grid_threefold": planes,
                "content": WG.content(F), "F_at_P5": F.get(P5, 0), "max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F),
                "even_in_x5": all(m[5] % 2 == 0 for m in F), "dependent_quadruples_of_forms": len(dep), "nodes_with_two_quadrics_vanishing": len(bad),
                "x5sq_coefficients": [WT.quad_parts(q)[0] for q in tri["Qs"]], "seconds": round(time.time() - t1, 1)})
    ok = (ok and ncof == 108 and elim == 3 and planes == 36 and det["content"] == 1 and det["F_at_P5"] != 0 and det["even_in_x5"] and not dep and not bad
          and det["F_at_P5"] == con["cq"] * det["x5sq_coefficients"][0] * det["x5sq_coefficients"][1] * det["x5sq_coefficients"][2])
    return ok, det, tri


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


def check_span(con, cls, expect_surf, expect_all, expect_lines):
    out, ok = {}, True
    groups = WT.line_groups(con["surfaces"])
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    for p, c in cls.items():
        V = vectors(c)
        names = c["names"]
        surf = [n for n in names if n != "R"]
        r_s, r_a = rank_of(V, surf, p), rank_of(V, names, p)
        lines = {label: bool(not np.any(sum(V[n] for n in memb) % p)) for label, memb in groups.items()}
        byq = {q: rank_of(V, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
        bypair = {f"{q}+{q2}": rank_of(V, [s["name"] for s in con["surfaces"] if s["q"] in (q, q2)], p) for i, q in enumerate(qkeys) for q2 in qkeys[i + 1:]}
        out[str(p)] = {"dim_R12": c["dim_R12"], "dim_x5_odd": c["dim_R12_x5_odd"], "rank_surfaces": r_s, "rank_all": r_a, "x5_even_parts_zero": c["x5_even_components_zero"],
                       "lines_summing_to_zero": f"{sum(lines.values())}/{len(lines)}", "rank_by_quadric": byq, "rank_by_pair_of_quadrics": bypair}
        ok = (ok and r_s == expect_surf and r_a == expect_all and c["x5_even_components_zero"] and all(lines.values()) and len(lines) == expect_lines
              and c["dim_R12_x5_odd"] == 730 and c["dim_R12"] == 1751 and len(c["odd_idx"]) == 730)
    return ok, out


def pairing_match(G, pred, p, ns):
    k = int(G[0][1]) * pow(pred[0][1] % p, p - 2, p) % p
    match = k != 0 and all((int(G[i][j]) - k * pred[i][j]) % p == 0 for i in range(ns) for j in range(ns))
    sym = all((int(G[i][j]) - int(G[j][i])) % p == 0 for i in range(len(G)) for j in range(len(G)))
    return k, bool(match), bool(sym)


def check_tri_gram(con, cls):
    out, ok = {}, True
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WT.predicted_gram3(triples)
    for p, c in cls.items():
        k, match, sym = pairing_match(c["pairing"]["gram"], pred, p, len(triples))
        out[str(p)] = {"scale_k": k, "all_entries_equal_k_times_prediction": match, "symmetric": sym, "rank_odd_pairing": c["pairing"]["rank_on_x5_odd_part"]}
        ok = ok and match and sym and c["pairing"]["rank_on_x5_odd_part"] == 730
    cert, order, T = WT.tri_gram_certificate()
    out["certificate"] = cert
    ok = ok and cert["kronecker_identity"] and cert["symmetric"] and cert["T_squared_equals_216_T"] and cert["rank"] == 50 and cert["rank_factor_A6"] == 5 and cert["rank_factor_C3"] == 2
    Tp = np.array(pred, dtype=np.int64)                   # the same matrix in the stored order of the surfaces
    out["stored_order_T_squared_equals_216_T"] = bool(((Tp @ Tp) == 216 * Tp).all())
    out["stored_order_rank_from_trace"] = int(np.trace(Tp)) // 216
    ok = ok and out["stored_order_T_squared_equals_216_T"] and out["stored_order_rank_from_trace"] == 50
    idx = [i for i, (a, b, q) in enumerate(triples) if a != "a6" and b != "b6" and q != "Q3"]
    mins = WT.leading_minors([[Fraction(pred[i][j], 3) for j in idx] for i in idx])
    out["independent_subset"] = {"size": len(idx), "rule": "a_1..a_5, b_1..b_5, Q_1 and Q_2", "positive_definite": mins is not None, "gram_determinant": str(mins[-1]) if mins else None}
    ok = ok and len(idx) == 50 and mins is not None and mins[-1] > 0
    return ok, out, pred


def check_two_quadrics(con, cls):
    out, ok = {}, True
    sub = [(s["a"], s["b"], s["q"]) for s in con["surfaces"] if s["q"] in ("Q1", "Q2")]
    T72 = WT.predicted_gram3(sub)
    out["surfaces_on_Q1_and_Q2"] = len(sub)
    out["exact_rank_of_the_predicted_72x72_block"] = WT.rank_int(T72)
    ok = ok and len(sub) == 72 and out["exact_rank_of_the_predicted_72x72_block"] == 50
    for p, c in cls.items():
        V = vectors(c)
        names12 = [s["name"] for s in con["surfaces"] if s["q"] in ("Q1", "Q2")]
        r12 = rank_of(V, names12, p)
        third = 0
        for a in WT.AKEYS:
            for b in WT.BKEYS:
                v = (V[f"S1({a},{b})"] + V[f"S2({a},{b})"] + V[f"S3({a},{b})"]) % p
                third += int(not np.any(v))
        out[str(p)] = {"rank_of_the_72_classes": r12, "planes_with_S3_equal_to_h2_minus_S1_minus_S2": third}
        ok = ok and r12 == 50 and third == 36
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# the ruled grid (fourth quadric E)
# ---------------------------------------------------------------------------------------------------------
def check_quad(con, reds, cls):
    t1 = time.time()
    A = [P(con["forms"][k]) for k in WT.AKEYS]
    B = [P(con["forms"][k]) for k in WT.BKEYS]
    (v1, v2), (w1, w2) = con["v"], con["w"]
    quad = WT.quad_from_parts(A, B, P(con["quads"]["E"]), tuple(v1), tuple(v2), tuple(w1), tuple(w2), con["ca"])     # asserts the ruling identity and F = c_a prod a - b_1 b_2 prod pi + E W
    F = quad["F"]
    ok = same(F, P(con["F"]))
    quads_ok = all(same(quad["Qs"][k], P(con["quads"][f"Q{k+1}"])) for k in range(3)) and all(same(quad["P"][x], P(con["forms"][x])) for x in WT.PKEYS)
    names = {(s["a"], s["b"], s["q"]): s["name"] for s in con["surfaces"]}
    ncof = 0
    for (name, a, c, qk) in WT.quad_surfaces():
        WT.quad_cofactors(quad, a, c, qk)                   # asserts F = a P_a + c P_c + Q P_Q over Z
        ncof += int(names.get((a, c, qk)) == name)
    grid2 = WG.add(WG.scale(WG.mul(*A), con["ca"]), WG.mul(B[0], B[1], *[quad["P"][x] for x in WT.PKEYS]))
    elimE = same(WG.phi_Q(F, quad["E"]), grid2)
    cols2 = {"b1": B[0], "b2": B[1], **quad["P"]}
    planes2 = sum(1 for a in A for c in cols2.values() if WG.plane_on_threefold(grid2, a, c))
    gp = WT.quad_general(quad)
    bad = WT.tri_bad_nodes(quad)
    exact = {"F_equals_stored": ok, "stored_quadrics_and_ruling_forms_equal_rebuilt": quads_ok, "cofactor_identities": ncof,
             "elimination_modulo_E_is_the_second_grid_threefold": elimE, "planes_of_the_second_grid_on_it": planes2, "general_position_failures": len(gp),
             "nodes_with_two_of_Q1_Q2_Q3_vanishing": len(bad),
             "kappa": quad["kappa"], "content": WG.content(F), "F_at_P5": F.get(P5, 0), "max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F),
             "even_in_x5": all(m[5] % 2 == 0 for m in F), "seconds": round(time.time() - t1, 1)}
    ok = ok and quads_ok and ncof == 132 and elimE and planes2 == 36 and not gp and not bad and exact["content"] == 1 and exact["F_at_P5"] != 0 and exact["even_in_x5"]
    okr, detr = check_reductions(con, reds, F)
    oks, dets = check_span(con, cls, 65, 65, 82)
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WT.predicted_gram_quad(triples)
    gram, okg = {}, True
    for p, c in cls.items():
        k, match, sym = pairing_match(c["pairing"]["gram"], pred, p, len(triples))
        gram[str(p)] = {"scale_k": k, "all_entries_equal_k_times_prediction": match, "symmetric": sym, "rank_odd_pairing": c["pairing"]["rank_on_x5_odd_part"]}
        okg = okg and match and sym and c["pairing"]["rank_on_x5_odd_part"] == 730
    gram["exact_rank_of_the_predicted_132x132_matrix"] = WT.rank_int(pred)
    idx = WT.independent_subset(pred)
    mins = WT.leading_minors([[Fraction(pred[i][j], 3) for j in idx] for i in idx])
    gram["independent_subset"] = {"size": len(idx), "positive_definite": mins is not None, "gram_determinant": str(mins[-1]) if mins else None,
                                  "surfaces_on_E_in_it": sum(1 for i in idx if triples[i][2] == "E")}
    okg = okg and gram["exact_rank_of_the_predicted_132x132_matrix"] == 65 and len(idx) == 65 and mins is not None and mins[-1] > 0
    return ok and okr and oks and okg, {"exact": exact, "reductions": detr, "span": dets, "intersection_form": gram}


# ---------------------------------------------------------------------------------------------------------
# determinantal members with R
# ---------------------------------------------------------------------------------------------------------
def theta_from_json(tj):
    return {k: (P(v) if isinstance(v, list) else v) for k, v in tj.items()}


def rebuild_det(con):
    kind = con["kind"]
    Q, ls, ms, L1 = P(con["Q"]), [P(f) for f in con["l"]], [P(f) for f in con["m"]], P(con["L1"])
    if kind == "grid16tt":
        d, mem = WT.build_16tt(Q, ls, ms, L1, con["beta"], con["par"], P(con["free_quad"]), P(con["ell"]), P(con["M10"]), P(con["M11"]), coupling=con["coupling"])
        cof = WT.cofactors16tt
    elif kind == "grid16t":
        d = WT.design16t_from_parts(Q, ls, ms, L1, con["beta"], con["c2"], con["alpha"], P(con["M00"]), P(con["M10"]), P(con["M11"]))
        mem = WT.member16t(d, theta_from_json(con["theta"]))
        cof = WT.cofactors16t
    else:
        raise ValueError(kind)
    return d, mem, cof


def check_det_exact(con):
    t1 = time.time()
    d, mem, cof = rebuild_det(con)                         # asserts the three-quadric identities over Z
    F = mem["F"]
    forms = {**mem["A"], **mem["B"]}
    ok = same(F, P(con["F"]))
    ok_g = all(same(a, P(b)) for a, b in zip(mem["g"], con["g"])) and same(mem["h"], P(con["h"]))
    wg = WG.add(*[WG.mul(P(con["w"][j]), P(con["g"][j])) for j in range(3)], WG.mul(P(con["D"]), P(con["h"])))
    ok_w = all(same(a, P(b)) for a, b in zip(d["w"], con["w"])) and same(d["D"], P(con["D"]))
    ok_q = all(same(mem["quads"][k], P(con["quads"][k])) for k in con["quads"]) and set(mem["quads"]) == set(con["quads"])
    ncof = 0
    for s in con["surfaces"]:
        cof(d, mem, s["a"], s["b"], s["q"])                 # asserts F = a P_a + b P_b + Q_k P_Q
        stored = [P(c) for c in s["cof"]]
        chk = WG.add(WG.mul(forms[s["a"]], stored[0]), WG.mul(forms[s["b"]], stored[1]), WG.mul(mem["quads"][s["q"]], stored[2]))
        ncof += int(same(chk, F) and same(forms[s["a"]], P(con["forms"][s["a"]])) and same(forms[s["b"]], P(con["forms"][s["b"]])))
    hidden = WT.hidden_pairs(forms, [(s["name"], s["a"], s["b"], s["q"]) for s in con["surfaces"]])
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WT.predicted_gram3(triples)
    es = {k: WT.quad_parts(q)[0] for k, q in mem["quads"].items()}
    det = {"F_equals_stored": ok, "g_h_equal_stored": ok_g, "F_equals_w.g_plus_D_h_from_stored_data": same(wg, F), "stored_w_D_equal_rebuilt": ok_w,
           "stored_quadrics_equal_rebuilt": ok_q, "n_surfaces": len(con["surfaces"]), "stored_cofactor_identities": ncof,
           "content": WG.content(F), "F_at_P5": F.get(P5, 0), "x5sq_coefficients_of_the_three_quadrics": es, "max_abs_coeff": max(abs(c) for c in F.values()),
           "monomials": len(F), "even_in_x5": all(m[5] % 2 == 0 for m in F), "hidden_dependences": len(hidden), "predicted_gram_rank_over_Q": WT.rank_int(pred),
           "h_nonzero": not WG.is_zero(mem["h"]), "seconds": round(time.time() - t1, 1)}
    ok = (ok and ok_g and det["F_equals_w.g_plus_D_h_from_stored_data"] and ok_w and ok_q and ncof == len(con["surfaces"]) and det["content"] == 1
          and det["F_at_P5"] != 0 and det["even_in_x5"] and not hidden and det["h_nonzero"] and all(e != 0 for e in es.values()))
    return ok, det, (d, mem, pred, triples)


def check_det_reductions(con, reds, d, mem):
    ok, out = check_reductions(con, reds, mem["F"])
    u, w, D = [P(f) for f in con["u"]], [P(f) for f in con["w"]], P(con["D"])
    for p in reds:
        r = out[str(p)]
        r["F_in_u"] = ML.in_ideal(mem["F"], u, p)
        r["F_in_w"] = ML.in_ideal(mem["F"], w, p)
        r["F_in_Mg"] = ML.in_ideal(mem["F"], mem["v"], p)
        r["Dh_in_w"] = ML.in_ideal(WG.mul(D, mem["h"]), w, p)
        ok = ok and not (r["F_in_u"] or r["F_in_w"] or r["F_in_Mg"] or r["Dh_in_w"])
    return ok, out


def check_det_gram(con, cls, pred, expect_rank):
    out, ok = {}, True
    ns = len(pred)
    rows_R = {}
    for p, c in cls.items():
        G = c["pairing"]["gram"]
        k, match, sym = pairing_match(G, pred, p, ns)
        rec = {"scale_k": k, "surface_block_equals_k_times_prediction": match, "symmetric": sym, "rank_odd_pairing": c["pairing"]["rank_on_x5_odd_part"],
               "kernel_eval_R": (c.get("kernel_eval_R") or {}).get("status"), "R_reduced_rank": (c.get("R_info") or {}).get("reduced_rank"),
               "R_entry_degrees": (c.get("R_info") or {}).get("entry_degrees")}
        r = c["names"].index("R")
        kinv = pow(k, p - 2, p)
        small = lambda x: (x % p) if (x % p) <= p // 2 else (x % p) - p  # noqa: E731
        rows_R[p] = ([small(int(G[r][i]) * kinv) for i in range(ns)], int(G[r][r]) * kinv % p)
        out[str(p)] = rec
        ok = ok and match and sym and rec["rank_odd_pairing"] == 730 and rec["kernel_eval_R"] == "PASS"
    rk = WT.rank_int(pred)
    out["predicted_rank_over_Q"] = rk
    ok = ok and rk == expect_rank
    idx = WT.independent_subset(pred)
    ps = sorted(rows_R)
    same_rows = all(rows_R[p][0] == rows_R[ps[0]][0] for p in ps)
    x, mod = rows_R[ps[0]][1], ps[0]
    for p in ps[1:]:
        while x % p != rows_R[p][1]:
            x += mod
        mod *= p
    rr = rows_R[ps[0]][0]
    out["three_R_dot_S"] = {con["surfaces"][i]["name"]: rr[i] for i in range(ns)}
    out["three_R_dot_R"] = x
    out["R_pairings_equal_at_all_primes"] = bool(same_rows)
    out["R_squared"] = str(Fraction(x, 3) + 150)
    Gm = [[Fraction(pred[a][b], 3) for b in idx] + [Fraction(rr[a], 3)] for a in idx] + [[Fraction(rr[i], 3) for i in idx] + [Fraction(x, 3)]]
    mins = WT.leading_minors(Gm)
    out["exact_gram_size"] = len(Gm)
    out["positive_definite"] = mins is not None
    out["exact_gram_det"] = str(mins[-1]) if mins else None
    ok = ok and same_rows and mins is not None and mins[-1] > 0 and len(Gm) == expect_rank + 1
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# obstructions and planted faults
# ---------------------------------------------------------------------------------------------------------
def obstruction_checks():
    import random
    t1 = time.time()
    det = {"grid21t_forced_singular_points": [], "first_coupling_identity": []}
    ok = True
    for seed in (5, 6):
        d = WT.make_design21t(seed)
        mem = WT.member21t(d, WT.rand_theta21t(random.Random(seed + 100), d))
        m1, m2, m3 = d["m"]
        pts = {f"V(L0,L1,m{k},m3)": WT.point_of([d["L0"], d["L1"], mk, m3]) for k, mk in ((1, m1), (2, m2))}
        forced = WT.singular_over_points(mem["F"], pts, {"Q": mem["quads"]["Q"]}, None)
        ctrl_pts = {"V(a1,a2,b2,b3)": WT.point_of([mem["A"]["a1"], mem["A"]["a2"], mem["B"]["b2"], mem["B"]["b3"]]),
                    "V(L0,L1,m1,m2)": WT.point_of([d["L0"], d["L1"], m1, m2])}
        ctrl = WT.singular_over_points(mem["F"], ctrl_pts, {"Q": mem["quads"]["Q"]}, None)
        # at the forced points Q and g_0 vanish together
        both = 0
        for pt in pts.values():
            e, q = WT.quad_parts(mem["quads"]["Q"])
            y = -WT.ev5(q, pt) / e
            both += int(WT.ev5(mem["quads"]["g0"], pt, y) == 0)
        det["grid21t_forced_singular_points"].append({"seed": seed, "singular": len(forced), "g0_vanishes_with_Q": both, "control_points_singular": len(ctrl)})
        ok = ok and len(forced) == 2 and both == 2 and len(ctrl) == 0
    for seed in (1, 2):
        for coupling in ("QD", "g0"):
            d, mem = WT.make_16tt(seed, coupling=coupling)
            l1, l2, l3, l4, l5, l6 = d["l"]
            par = mem["par"]
            lamp = mem["theta"]["lamp"]
            l12 = WG.mul(l1, l2)
            Q, Q2 = mem["quads"]["Q"], mem["quads"]["Q2"]
            ell_term = WG.mul(l12, mem["ell"]) if coupling == "QD" else WG.scale(WG.mul(l12, mem["ell"]), par["alpha"] * par["kappa"])
            rhs = WG.add(WG.scale(WG.mul(l5, l6, d["N3"]), par["c2"] * par["cp"]),
                         WG.mul(Q, WG.sub(WG.scale(WG.mul(l5, l6, lamp), par["c2"]), ell_term)),
                         WG.mul(Q2, d["L1"], WG.sub(WG.scale(l12, par["b"]), WG.scale(WG.mul(l5, l6), par["alpha"]))))
            diff = WT.restrict_to_plane(WG.sub(mem["Bp"], rhs), l3, l4)
            det["first_coupling_identity"].append({"seed": seed, "coupling": coupling, "B'_in_(l3,l4,Q,Q2,n1n2n3)_by_the_stated_combination": diff == {}})
            ok = ok and ((diff == {}) == (coupling == "QD"))
    # (iii) first version of the ruled grid: Q_3 - Q_2 = b_3 b_4 - b_5 b_6 vanishes at the sixty nodes V(a, a', b_j, b_j'),
    # j in {3, 4}, j' in {5, 6}; the final version separates the quadrics there
    det["ruled_grid_first_version"] = []
    for seed in (1, 3):
        for first in (True, False):
            quad = WT.make_quad(seed, first_version=first)
            bad = WT.tri_bad_nodes(quad)
            forced = [x for x in bad if len(x) == 6 and x[2] in ("b3", "b4") and x[3] in ("b5", "b6") and (x[4], x[5]) == (1, 2)]
            det["ruled_grid_first_version"].append({"seed": seed, "first_version": first, "nodes_with_Q2_equal_Q3": len(forced)})
            ok = ok and (len(forced) == 60 if first else len(forced) < 6)       # a random design may have a few accidental coincidences; the stored one has none (Q10)
    det["seconds"] = round(time.time() - t1, 1)
    return ok, det


def fault_checks(con, cls, tri, pred):
    det, ok = {}, True
    F = tri["F"]
    forms = {**tri["A"], **tri["B"]}
    # (a) a corrupted coefficient of F: the cofactor identity fails and planes leave the eliminated threefold
    Fbad = WG.add(F, {(6, 0, 0, 0, 0, 0): 1})
    Pa, Pb, PQ = WT.tri_cofactors(tri, "a1", "b1", 0)
    ident = same(WG.add(WG.mul(tri["A"]["a1"], Pa), WG.mul(tri["B"]["b1"], Pb), WG.mul(tri["Qs"][0], PQ)), Fbad)
    Phib = WG.phi_Q(Fbad, tri["Qs"][0])
    lost = sum(1 for a in WT.AKEYS[:2] for b in WT.BKEYS[:3] if not WG.plane_on_threefold(Phib, forms[a], forms[b]))
    det["corrupted_coefficient"] = {"cofactor_identity_holds": ident, "planes_lost_of_6_tested": lost}
    ok = ok and not ident and lost > 0
    # (b) a surface on a wrong quadric is not on X
    p = 251
    wrongQ = WG.add(tri["Qs"][0], {(2, 0, 0, 0, 0, 0): 1})
    det["wrong_quadric"] = {"V(a1,b1,Q1)_on_X": ML.in_ideal(F, [tri["A"]["a1"], tri["B"]["b1"], tri["Qs"][0]], p),
                            "V(a1,b1,Q1+x0^2)_on_X": ML.in_ideal(F, [tri["A"]["a1"], tri["B"]["b1"], wrongQ], p)}
    ok = ok and det["wrong_quadric"]["V(a1,b1,Q1)_on_X"] and not det["wrong_quadric"]["V(a1,b1,Q1+x0^2)_on_X"]
    # (c) a wrong intersection number: -6 in place of -16 for two quadrics over the same plane
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    bad = WT.predicted_gram3(triples, diff_same_plane=-20)
    G = cls[p]["pairing"]["gram"]
    _, match_bad, _ = pairing_match(G, bad, p, len(triples))
    _, match_good, _ = pairing_match(G, pred, p, len(triples))
    det["wrong_intersection_number"] = {"prediction_with_minus_6_matches": match_bad, "correct_prediction_matches": match_good}
    ok = ok and not match_bad and match_good
    # (d) a hidden dependence: b_6 replaced by a_1 + b_1
    forms_bad = dict(forms)
    forms_bad["b6"] = WG.add(forms["a1"], forms["b1"])
    dep = WT.dependent_quadruples(forms_bad)
    det["hidden_dependence"] = {"dependent_quadruples_detected": len(dep), "original_design": len(WT.dependent_quadruples(forms))}
    ok = ok and len(dep) > 0 and det["hidden_dependence"]["original_design"] == 0
    # (e) rank controls on the stored vectors
    c = cls[p]
    V = vectors(c)
    names = c["names"]
    rng = np.random.default_rng(7)
    rnd = rng.integers(0, p, size=len(c["odd_idx"]))
    base = np.array([V[n] for n in names], dtype=np.int64)
    r_plus = ML.rank_mod(np.vstack([base, rnd]), p)
    fake = np.vstack([base[:-1], (base[0] + base[50]) % p])
    det["rank_controls"] = {"with_a_random_odd_vector": r_plus, "one_class_replaced_by_a_sum_of_two_others": ML.rank_mod(fake, p)}
    ok = ok and r_plus == 51 and det["rank_controls"]["one_class_replaced_by_a_sum_of_two_others"] == 50
    return ok, det


def live_check(stem, con, reds, cls, with_pairing=True, primes=None):
    """full mode: towers, classes, normal forms, ranks, pairing, all recomputed and compared with the stored data"""
    import w6classes as WC
    import w6_tri_build as WB
    from hlib import rank_mod
    out, ok = {}, True
    for p, red in reds.items():
        if primes and p not in primes:
            continue
        t1 = time.time()
        F, blocks, info = WB.build_blocks(red, p)
        tw = WB.tower(F, p)
        classes = WC.kl_classes(p, F, blocks)
        basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
        names = list(blocks)
        stored = cls[p]
        same_vec = all([int(vecs[n][i]) for i in odd_idx] == stored["nf_odd"][n] for n in names) and [int(i) for i in odd_idx] == stored["odd_idx"]
        even_zero = all(not np.any(vecs[n][even_idx] % p) for n in names)
        surf = [n for n in names if n != "R"]
        rec = {"smooth": tw["smooth"], "dim_R12": tw["tower_dims"][12], "x5_odd": tw["x5_odd_dim_R12"], "normal_forms_equal_stored": bool(same_vec),
               "x5_even_parts_zero": bool(even_zero), "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p)}
        good = (tw["smooth"] and rec["dim_R12"] == 1751 and rec["x5_odd"] == 730 and same_vec and even_zero
                and rec["rank_surfaces"] == stored["rank_surfaces"] and rec["rank_all"] == stored["rank_all"])
        if "R" in blocks:
            kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], f"{stem}_residual")
            rec["kernel_eval_R"] = kev.get("status")
            rec["R_reduced_rank"] = info["R"]["reduced_rank"]
            good = good and kev.get("status") == "PASS"
        if with_pairing:
            phi, res = WC.socle_table(p, F)
            Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
            G = WB.gram_int64(vecs, names, odd_idx, Godd, p)
            rec["pairing_equals_stored"] = bool(G.tolist() == stored["pairing"]["gram"])
            rec["rank_odd_pairing"] = int(rank_mod(Godd, p))
            good = good and rec["pairing_equals_stored"] and rec["rank_odd_pairing"] == 730
        rec["seconds"] = round(time.time() - t1, 1)
        out[str(p)] = rec
        ok = ok and bool(good)
        print(f"   live {stem} p={p}: {rec}", flush=True)
    return ok, out


def main(argv):
    quick = "--quick" in argv
    with_pairing = "--no-pairing" not in argv
    primes = next(([int(x) for x in a.split("=")[1].split(",")] for a in argv if a.startswith("--primes=")), None)
    stem = "w6_tri108_construction_Q"
    con, reds, cls = load(stem)
    ok1, det1, tri = check_tri_exact(con)
    record("Q1_tri108_exact_identities_over_Z", ok1, det1)
    record("Q2_tri108_reductions_and_recorded_smoothness", *check_reductions(con, reds, tri["F"]))
    record("Q3_tri108_span_50_line_sums_and_ranks_by_quadric", *check_span(con, cls, 50, 50, 72))
    ok4, det4, pred = check_tri_gram(con, cls)
    record("Q4_tri108_intersection_form_and_exact_rank_50", ok4, det4)
    record("Q5_two_quadrics_alone_span_50", *check_two_quadrics(con, cls))
    live = [(stem, con, reds, cls)]
    any_det = False
    for kind, dstem, expect in DET_STEMS:
        if not present(dstem):
            continue
        any_det = True
        dcon, dreds, dcls = load(dstem)
        okx, detx, (d, mem, dpred, triples) = check_det_exact(dcon)
        okr, detr = check_det_reductions(dcon, dreds, d, mem)
        oks, dets = check_span(dcon, dcls, expect, expect + 1, len(WT.line_groups(dcon["surfaces"])))
        okg, detg = check_det_gram(dcon, dcls, dpred, expect)
        record(f"Q6_{kind}_with_R_span_{expect}_plus_1", okx and okr and oks and okg and dcon["kind"] == kind,
               {"exact": detx, "reductions": detr, "span": dets, "intersection_form": detg})
        live.append((dstem, dcon, dreds, dcls))
    if not any_det:
        record("Q6_determinantal_member_with_R", True, {"present": False, "note": "no data file of a three-quadric member with R: the construction is not claimed"})
    record("Q7_obstructions_forced_singular_points", *obstruction_checks())
    record("Q8_planted_faults", *fault_checks(con, cls, tri, pred))
    qstem = "w6_tri132_construction_Q"
    if present(qstem):
        qcon, qreds, qcls = load(qstem)
        record("Q10_quad132_ruled_grid_fourth_quadric_span_65", *check_quad(qcon, qreds, qcls))
        live.append((qstem, qcon, qreds, qcls))
    if not quick:
        det, ok = {}, True
        for (s, c, r, cl) in live:
            o, dd = live_check(s, c, r, cl, with_pairing, primes)
            det[s] = dd
            ok = ok and o
        record("Q9_live_smoothness_classes_normal_forms_ranks_pairing", ok, det)
    allok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allok, "mode": "quick" if quick else "full", "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    txt = json.dumps(rec, indent=1, default=str)
    (HERE / "receipts" / "verify_w6_twoquadric_w3f.json").write_text(txt)
    (HERE / "receipts" / f"verify_w6_twoquadric_w3f_{rec['mode']}.json").write_text(txt)
    print("ALL PASSED" if allok else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
