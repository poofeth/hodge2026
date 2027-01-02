#!/usr/bin/env python3
"""verify_w6_span_w3g.py: verifier of Wave 3g Thread 2g, Task 2 (H3.1 on smooth integer x_5-even sextics X -> W_6).

(A) THEOREM 34 (twelve-plane identity) and THEOREM 35 (span 75).  With the twelve linear forms b_1..b_6, c_1..c_6 and the
    three quadrics beta_1, beta_2, beta_3 of lib/w6quad.py (the twelve points k P of an elliptic normal quartic with a
    rational point of order 12, read as planes of the dual space):   prod b - prod c = beta_1 beta_2 beta_3.
    For Q_k = E - kappa_k beta_k the sextic
        F = c_a prod a_i + kappa prod b_j + Q_1 Q_2 Q_3 = c_a prod a_i + kappa prod c_m + E W      (kappa = kappa_1 kappa_2 kappa_3)
    carries a triple grid (108 surfaces S_k(a_i, b_j) = V(a_i, b_j, Q_k)) and a second complete grid with six new columns on
    the fourth quadric E (36 surfaces T(a_i, c_m) = V(a_i, c_m, E)).  The predicted 144 x 144 intersection matrix has exact
    rank 75 with a positive definite 75 x 75 minor, the 84 line relations have rank 69 = 144 - 75, and on the stored smooth
    members the Kapustin-Li classes have rank 75 in R(F)_12^{tau = +1} at p = 251 and 1009 with the residue pairing equal to a
    multiple of the predicted matrix in all entries.
(B) grid16r (the same second grid on the two complete rows of the determinantal member grid16tt, next to the non-Koszul
    residual R): the coupling statement is verified exactly; the stored member, if present, is verified like (A) with R.

Checks (quick mode uses the stored class files; full mode recomputes towers, classes, ranks and pairings):
  S1   Theorem 34: the identity over Z, the elliptic origin (exact rational arithmetic), tangency and partner factorisations
  S2   g144 exact: F rebuilt from its parts, 144 cofactor identities, evenness, content, F(P_5), general position, special points
  S3   g144 reductions modulo 251 and 1009 (stored towers)
  S4   g144 span: rank 75, each quadric 25, each pair of quadrics 50, 84 / 84 line sums zero
  S5   g144 intersection form: predicted matrix, exact rank 75, positive definite minor, rank of the relations, pairing match
  S6   second member g144b (other scalings kappa): the same statements
  S7   the scalings kappa = (1, 1, 1): forced singular points (one without vanishing column on each V(a, a'))
  S8   planted faults and rank controls
  S9   grid16r: the coupling identity of the stored data (and, if a smooth member is stored, its identities, span and Gram matrix)
  S10  (full mode) recomputation of towers, classes, ranks and pairings from the integer sextics
Receipt: receipts/verify_w6_span_w3g.json (and a copy _quick / _full); exit 0 iff all checks pass.
"""
from __future__ import annotations

import itertools
import json
import random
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
import w6quad as WQ  # noqa: E402

DATA = HERE / "data"
P5 = (0, 0, 0, 0, 0, 6)
CHECKS = {}
T0 = time.time()
G144_STEMS = [("g144", "w6_g144_construction_Q"), ("g144b", "w6_g144b_construction_Q")]
R_STEM = "w6_ruledR_construction_Q"


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1200]}", flush=True)


def P(lst):
    return H.from_json(lst)


def same(f, g):
    return WG.is_zero(WG.sub(f, g))


def present(stem):
    return (DATA / f"{stem}.json").exists() and all((DATA / f"{stem}_p{p}_classes.json").exists() for p in (251, 1009))


def load(stem):
    con = json.loads((DATA / f"{stem}.json").read_text())
    reds = {p: json.loads((DATA / f"{stem}_p{p}.json").read_text()) for p in con["primes"]}
    cls = {p: json.loads((DATA / f"{stem}_p{p}_classes.json").read_text()) for p in con["primes"]}
    return con, reds, cls


def vectors(c):
    return {n: np.array(c["nf_odd"][n], dtype=np.int64) for n in c["names"]}


def rank_of(V, names, p):
    return ML.rank_mod(np.array([V[n] for n in names], dtype=np.int64), p) if names else 0


def pairing_match(G, pred, p, ns):
    k = int(G[0][1]) * pow(pred[0][1] % p, p - 2, p) % p
    mism = sum(1 for i in range(ns) for j in range(ns) if (int(G[i][j]) - k * pred[i][j]) % p)
    sym = all((int(G[i][j]) - int(G[j][i])) % p == 0 for i in range(len(G)) for j in range(len(G)))
    return k, mism, bool(sym)


# ---------------------------------------------------------------------------------------------------------
# S1: Theorem 34
# ---------------------------------------------------------------------------------------------------------
def check_identity():
    WQ.set_kappa([1, 1, 1])
    PB, PC, P3 = WQ.twelve_plane_identity()
    ell = WQ.elliptic_certificate()
    tan = WQ.tangency_certificate()
    per_quadric = [sum(1 for j in range(6) for m in range(6) if WQ.KMAP[j][m] == k) for k in range(3)]
    rows_ok = all(sorted(WQ.KMAP[j]) == [0, 0, 1, 1, 2, 2] for j in range(6)) and all(sorted(WQ.KMAP[j][m] for j in range(6)) == [0, 0, 1, 1, 2, 2] for m in range(6))
    # the identity with general y-forms (a random unimodular-free choice of four forms in x_0..x_4)
    rng = random.Random(7)
    Y = [WG.rand_lin(rng, -3, 3) for _ in range(4)]
    WQ.twelve_plane_identity(Y)
    det = {"identity_prod_b_minus_prod_c_equals_beta1_beta2_beta3": True, "terms": [len(PB), len(PC), len(P3)],
           "max_coefficients": [max(abs(c) for c in PB.values()), max(abs(c) for c in PC.values()), max(abs(c) for c in P3.values())],
           "identity_with_random_y_forms": True, "elliptic_origin": ell, "tangency": tan, "lines_per_quadric": per_quadric,
           "each_plane_has_two_partners_per_quadric": rows_ok}
    ok = (ell["ok"] and tan["ok"] and tan["lines_on_quadrics"] == 36 and tan["lines_off_with_two_points"] == 72 and tan["partner_factorisations"] == 36
          and tan["bb_cc_lines_ok"] == 30 and tan["collinear_triples"] == 0 and per_quadric == [12, 12, 12] and rows_ok)
    return ok, det


# ---------------------------------------------------------------------------------------------------------
# g144
# ---------------------------------------------------------------------------------------------------------
def rebuild_g144(con):
    WQ.set_kappa(list(con["kappa"]))
    A = [P(con["forms"][k]) for k in WQ.AKEYS]
    Y = [P(y) for y in con["Y"]]
    return WQ.g144_from_parts(A, Y, P(con["quads"]["E"]), con["ca"])


def check_g144_exact(con):
    t1 = time.time()
    g = rebuild_g144(con)                                  # asserts the identity and F = c_a prod a + kappa prod c + E W
    F = g["F"]
    ok = same(F, P(con["F"]))
    parts_ok = (all(same(g["B"][k], P(con["forms"][k])) for k in WQ.BKEYS) and all(same(g["C"][k], P(con["forms"][k])) for k in WQ.CKEYS)
                and all(same(g["Qs"][k], P(con["quads"][f"Q{k+1}"])) for k in range(3)) and same(g["W"], P(con["W"])))
    names = {(s["a"], s["b"], s["q"]): s["name"] for s in con["surfaces"]}
    ncof = 0
    for (name, a, c, qk) in WQ.g144_surfaces():
        WQ.g144_cofactors(g, a, c, qk)                     # asserts F = a P_a + col P_col + Q P_Q over Z
        ncof += int(names.get((a, c, qk)) == name)
    gen = WQ.g144_general(g)
    Z = WQ.special_points_y(with_kinds=True)
    kinds = {}
    for z, kk in Z.items():
        kinds["+".join(kk)] = kinds.get("+".join(kk), 0) + 1
    rows = [H.lin_coeffs(g["A"][k])[:5] for k in WQ.AKEYS]
    compat = all(WQ.rows_compatible(a, a2) for a, a2 in itertools.combinations(rows, 2))
    det = {"F_equals_stored": ok, "parts_equal_stored": parts_ok, "cofactor_identities": ncof, "kappa": con["kappa"], "content": WG.content(F), "F_at_P5": F.get(P5, 0),
           "max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F), "even_in_x5": all(m[5] % 2 == 0 for m in F),
           "general_position_failures": len(gen), "special_points": len(Z), "special_points_by_kind": kinds, "row_planes_avoid_all_special_points": compat,
           "x5sq_coefficients": [WT.quad_parts(q)[0] for q in g["Qs"]] + [WT.quad_parts(g["E"])[0]], "seconds": round(time.time() - t1, 1)}
    ok = (ok and parts_ok and ncof == 144 and det["content"] == 1 and det["F_at_P5"] == 1 and det["even_in_x5"] and not gen and compat
          and det["x5sq_coefficients"] == [1, 1, 1, 1] and con["kappa"] != [1, 1, 1] and con["kappa"] != [-1, -1, -1])
    return ok, det, g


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


def check_span(con, cls, groups, expect_surf, expect_all, expect_lines, expect_by_quadric=None):
    out, ok = {}, True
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
        if expect_by_quadric is not None:
            ok = ok and all(v == expect_by_quadric for v in byq.values())
    return ok, out


def relation_rank(surfaces, groups):
    names = [s["name"] for s in surfaces]
    idx = {n: i for i, n in enumerate(names)}
    rows = []
    for memb in groups.values():
        r = [0] * len(names)
        for n in memb:
            r[idx[n]] = 1
        rows.append(r)
    return WT.rank_int(rows)


def check_g144_gram(con, cls, light=False):
    out, ok = {}, True
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WQ.predicted_gram_g144(triples)
    for p, c in cls.items():
        k, mism, sym = pairing_match(c["pairing"]["gram"], pred, p, len(triples))
        out[str(p)] = {"scale_k": k, "entries_different_from_k_times_prediction": mism, "symmetric": sym, "rank_odd_pairing": c["pairing"]["rank_on_x5_odd_part"]}
        ok = ok and k != 0 and mism == 0 and sym and c["pairing"]["rank_on_x5_odd_part"] == 730
    if light:
        return ok, out, pred
    out["exact_rank_of_the_predicted_144x144_matrix"] = WT.rank_int(pred)
    sym_pred = all(pred[i][j] == pred[j][i] for i in range(len(pred)) for j in range(len(pred)))
    idx = WT.independent_subset(pred)
    mins = WT.leading_minors([[Fraction(pred[i][j], 3) for j in idx] for i in idx])
    out["independent_subset"] = {"size": len(idx), "on_E": sum(1 for i in idx if triples[i][2] == "E"), "positive_definite": mins is not None,
                                 "gram_determinant": str(mins[-1]) if mins else None}
    groups = WQ.g144_lines(con["surfaces"])
    out["line_relations"] = {"number": len(groups), "rank": relation_rank(con["surfaces"], groups)}
    # every relation vector is in the kernel of the predicted matrix (exact)
    names = [s["name"] for s in con["surfaces"]]
    pos = {n: i for i, n in enumerate(names)}
    kern = all(all(sum(pred[i][pos[n]] for n in memb) == 0 for i in range(len(pred))) for memb in groups.values())
    out["relations_in_the_kernel_of_the_predicted_matrix"] = kern
    sub108 = [t for t in triples if t[2] != "E"]
    out["rank_of_the_108_triple_grid_block"] = WT.rank_int(WQ.predicted_gram_g144(sub108))
    out["rank_of_the_36_block_on_E"] = WT.rank_int(WQ.predicted_gram_g144([t for t in triples if t[2] == "E"]))
    ok = (ok and sym_pred and out["exact_rank_of_the_predicted_144x144_matrix"] == 75 and len(idx) == 75 and mins is not None and mins[-1] > 0
          and out["line_relations"] == {"number": 84, "rank": 69} and kern and out["rank_of_the_108_triple_grid_block"] == 50 and out["rank_of_the_36_block_on_E"] == 25)
    return ok, out, pred


# ---------------------------------------------------------------------------------------------------------
# S7: the scalings (1, 1, 1)
# ---------------------------------------------------------------------------------------------------------
def singular_points_on_row_pairs(con_g, p):
    """(number of singular points of X modulo p on the fifteen linear spaces V(a, a'), number of them without a vanishing
    column form, number of the fifteen spaces that contain a singular point)"""
    F = con_g["F"]
    parts = WT.gradient_parts(F)
    cols = {**con_g["B"], **con_g["C"]}

    def evaluate(G, Pm):
        N = Pm.shape[0]
        pw = np.ones((6, 7, N), dtype=np.int64)
        for i in range(6):
            for e in range(1, 7):
                pw[i, e] = (pw[i, e - 1] * Pm[:, i]) % p
        tot = np.zeros(N, dtype=np.int64)
        for mm, c in G.items():
            t = np.full(N, c % p, dtype=np.int64)
            for i in range(5):
                if mm[i]:
                    t = (t * pw[i, mm[i]]) % p
            if mm[5]:
                t = (t * pw[5, mm[5] // 2]) % p
            tot = (tot + t) % p
        return tot
    tot = pure = spaces = 0
    S = np.array([(1, s, t) for s in range(p) for t in range(p)] + [(0, 1, t) for t in range(p)] + [(0, 0, 1)], dtype=np.int64)
    for a, a2 in itertools.combinations(WQ.AKEYS, 2):
        K = np.array(H.left_kernel_Q([[H.lin_coeffs(con_g["A"][a])[i], H.lin_coeffs(con_g["A"][a2])[i]] for i in range(5)])[1], dtype=np.int64) % p
        X = (S @ K) % p
        Pm = np.hstack([np.repeat(X, p, axis=0), np.tile(np.arange(p, dtype=np.int64), X.shape[0]).reshape(-1, 1)])
        ok = evaluate(F, Pm) == 0
        for j in range(5):
            ok &= evaluate(parts[j], Pm) == 0
        ok &= (Pm[:, 5] == 0) | (evaluate(parts[5], Pm) == 0)
        Sg = Pm[ok]
        tot += int(Sg.shape[0])
        spaces += int(Sg.shape[0] > 0)
        for row in Sg:
            one = np.array([[int(x) for x in row]], dtype=np.int64)
            if not any(int(evaluate(f, one)[0]) == 0 for f in cols.values()):
                pure += 1
    return tot, pure, spaces


def check_kappa_111(con, quick):
    primes = (23,) if quick else (53, 101)
    out, ok, pure_of = {}, True, {}
    A = [P(con["forms"][k]) for k in WQ.AKEYS]
    Y = [P(y) for y in con["Y"]]
    E = P(con["quads"]["E"])
    for kap in ([1, 1, 1], list(con["kappa"])):
        WQ.set_kappa(kap)
        g = WQ.g144_from_parts(A, Y, E, con["ca"])
        for p in primes:
            tot, pure, spaces = singular_points_on_row_pairs(g, p)
            out[f"kappa={kap} p={p}"] = {"singular_points_on_the_15_spaces": tot, "without_vanishing_column": pure, "spaces_with_a_singular_point": spaces}
            pure_of[(tuple(kap), p)] = pure
            if kap == [1, 1, 1]:
                ok = ok and spaces == 15 and (quick or pure >= 12)
            elif not quick:
                ok = ok and pure <= 1
    for p in primes:
        ok = ok and pure_of[((1, 1, 1), p)] >= pure_of[(tuple(con["kappa"]), p)] + 8
    WQ.set_kappa(list(con["kappa"]))
    out["statement"] = ("with the rows, y-forms and E of the stored member: for kappa = (1, 1, 1) every one of the fifteen spaces V(a_i, a_i') contains a "
                        "singular point of X modulo p, in general without any vanishing column form (a forced singular point, T2); for the stored scalings "
                        "the singular points modulo these small primes lie over special points (accidental coincidences modulo p; the member is smooth "
                        "modulo 251 and 1009)")
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# S8: planted faults
# ---------------------------------------------------------------------------------------------------------
def fault_checks(con, cls, g, pred):
    out, ok = {}, True
    F = g["F"]
    # (i) a corrupted coefficient of F breaks the cofactor identities
    Fb = dict(F)
    mm = sorted(Fb)[7]
    Fb[mm] += 1
    bad = dict(g, F=Fb)
    try:
        WQ.g144_cofactors(bad, "a1", "b1", "Q1")
        caught = False
    except AssertionError:
        caught = True
    out["corrupted_coefficient_detected"] = caught
    ok = ok and caught
    # (ii) a surface on a wrong quadric is not on X: V(a_1, c_1, Q_1) and V(a_1, b_1, E)
    for p in (251,):
        Fp = H.reduce_mod(F, p)
        w1 = ML.in_ideal(Fp, [H.reduce_mod(g["A"]["a1"], p), H.reduce_mod(g["C"]["c1"], p), H.reduce_mod(g["Qs"][0], p)], p)
        w2 = ML.in_ideal(Fp, [H.reduce_mod(g["A"]["a1"], p), H.reduce_mod(g["B"]["b1"], p), H.reduce_mod(g["E"], p)], p)
        r1 = ML.in_ideal(Fp, [H.reduce_mod(g["A"]["a1"], p), H.reduce_mod(g["C"]["c1"], p), H.reduce_mod(g["E"], p)], p)
        out["wrong_quadric_surfaces_on_X"] = [bool(w1), bool(w2)]
        out["control_T(a1,c1)_on_X"] = bool(r1)
        ok = ok and not w1 and not w2 and r1
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    c251 = cls[251]
    # (iii) a wrong pairing of the secant classes (cyclic shift of the three quadrics) does not match the residue pairing
    shifted = WQ.predicted_gram_g144(triples, lambda b, c: (WQ.kmap(b, c) + 1) % 3)
    _, mism_shift, _ = pairing_match(c251["pairing"]["gram"], shifted, 251, len(triples))
    out["wrong_pairing_of_classes_mismatches"] = mism_shift
    ok = ok and mism_shift > 0
    # (iv) a wrong entry: the common conic value -20 replaced by the different-quadric value 10 for one matched pair
    wrong = [row[:] for row in pred]
    i0 = next(i for i, t in enumerate(triples) if t[2] == "E")
    j0 = next(j for j, t in enumerate(triples) if t[2] != "E" and t[0] == triples[i0][0] and WQ.same_quadric_g144(triples[i0][1], "E", t[1], t[2]))
    wrong[i0][j0] = wrong[j0][i0] = WT.DIFF_Q[1]
    _, mism_wrong, _ = pairing_match(c251["pairing"]["gram"], wrong, 251, len(triples))
    out["wrong_entry_mismatches"] = mism_wrong
    ok = ok and mism_wrong == 2
    # (v) rank controls
    V = vectors(c251)
    surf = [n for n in c251["names"] if n != "R"]
    rng = np.random.default_rng(5)
    rnd = rng.integers(0, 251, size=len(next(iter(V.values()))), dtype=np.int64)
    Mx = np.array([V[n] for n in surf] + [rnd], dtype=np.int64)
    dep = (V[surf[0]] + 3 * V[surf[5]] + 7 * V[surf[110]]) % 251
    Md = np.array([V[n] for n in surf] + [dep], dtype=np.int64)
    out["rank_with_a_random_odd_vector"] = int(ML.rank_mod(Mx, 251))
    out["rank_with_a_dependent_vector"] = int(ML.rank_mod(Md, 251))
    ok = ok and out["rank_with_a_random_odd_vector"] == 76 and out["rank_with_a_dependent_vector"] == 75
    # (vi) a design whose rows pass through a special point fails the exact general-position test
    Z = WQ.special_points_y()
    z = Z[0]
    a1 = H.lin_coeffs(g["A"]["a1"])[:5]
    # a second row through the line over z with the first: a2 = a1 + t * (form vanishing at the lift of z chosen with x_0 = -abar1.z / a1_0)
    hit = None
    for cand in itertools.product(range(-3, 4), repeat=5):
        if cand[0] == 0 or sum(1 for x in cand if x) < 3:
            continue
        nu = [cand[0] * a1[i + 1] - a1[0] * cand[i + 1] for i in range(4)]
        if any(nu) and sum(nu[i] * z[i] for i in range(4)) == 0:
            hit = cand
            break
    A = [g["A"][k] for k in WQ.AKEYS]
    A[1] = H.lin(list(hit) + [0])
    gb = WQ.g144_from_parts(A, g["Y"], g["E"], g["ca"])
    fails = WQ.g144_general(gb)
    out["design_through_a_special_point"] = {"special_point": list(z), "failures_of_the_exact_test": len(fails), "first": [str(x) for x in fails[0]] if fails else None}
    ok = ok and len(fails) > 0
    return ok, out


# ---------------------------------------------------------------------------------------------------------
# S9: grid16r (determinantal member with the second grid on its two rows)
# ---------------------------------------------------------------------------------------------------------
STORED_COUPLING = {"cand": {"p": 4, "m": [0, 1, 2], "sgn": [-1, -1, -1], "ka": 0, "kc": 1, "th1": 1, "th3": -1, "u0": -1, "lines": [[0, 0, 0, 1], [29, 12, 18, -6]]},
                   "which": 1, "alpha": 1, "sigma1": -1}               # the coupling of the stored member (number 312 of the list, second line)


def check_coupling(quick):
    """the coupling of one stored candidate: Theta = th1 beta_ka - th3 beta_kc - u0 e_2 lies in (L_1, l_4), and a member built
    from it satisfies all identities of lib/w6quad.build_16r (asserted exactly), including the twelve cofactor identities"""
    c = dict(STORED_COUPLING["cand"])
    c["lines"] = [tuple(l) for l in c["lines"]]
    cd = WQ.coupling_data(c, STORED_COUPLING["which"], STORED_COUPLING["alpha"], STORED_COUPLING["sigma1"])
    out = {"coupling_data": None if cd is None else {k: cd[k] for k in ("L1", "l3", "ell", "tau", "eps3", "kappa_eff")}}
    ok = cd is not None
    if ok:
        rng = random.Random(11)
        WQ.set_kappa(cd["kappa_eff"])
        Z = WQ.special_points_y()
        rows = []
        while len(rows) < 2:
            f = WG.rand_lin(rng, -3, 3)
            v = H.lin_coeffs(f)[:5]
            if v[0] != 0 and sum(1 for x in v if x) >= 3 and all(WQ.rows_compatible(v, H.lin_coeffs(g)[:5], Z) for g in rows):
                rows.append(f)
        Q = H.gadd({WG.X5SQ: 1}, WG.rand_quad5(rng, -2, 2))
        d, mem = WQ.build_16r(cd, rows[0], rows[1], Q, WG.rand_lin(rng, -2, 2), WG.rand_lin(rng, -2, 2), seed=11)          # asserts every identity
        F = mem["F"]
        out["member"] = {"surfaces": len(mem["surfaces"]), "new_surfaces_on_E": sum(1 for s in mem["surfaces"] if s[3] == "E"), "F_at_P5": F.get(P5, 0),
                         "monomials": len(F), "max_abs_coeff": max(abs(x) for x in F.values()), "mu1": mem["mu1"]}
        triples = [(a, b, q) for (_, a, b, q) in mem["surfaces"]]
        pred = WQ.predicted_gram_16r(triples, mem["match"])
        out["predicted_rank_of_the_60_surfaces"] = WT.rank_int(pred)
        out["predicted_rank_of_the_48_old_surfaces"] = WT.rank_int(WQ.predicted_gram_16r([t for t in triples if t[2] != "E"], mem["match"]))
        # with mu_1 = 0 the member is singular at the points of the vertex line with E = 0 (exact)
        d0, mem0 = WQ.build_16r(cd, rows[0], rows[1], Q, WG.rand_lin(rng, -2, 2), WG.rand_lin(rng, -2, 2), mu1=0, seed=11)
        F0 = mem0["F"]
        e, q = WT.quad_parts(mem0["E"])
        vertex = [1, 0, 0, 0, 0]
        y0 = -WT.ev5(q, vertex) / e
        parts = WT.gradient_parts(F0)
        vals0 = [WT.ev5(G, vertex, y0) for G in parts]
        sing0 = WT.ev5(F0, vertex, y0) == 0 and all(v == 0 for v in vals0[:5]) and (y0 == 0 or vals0[5] == 0)
        e1, q1 = WT.quad_parts(mem["E"])
        y1 = -WT.ev5(q1, vertex) / e1
        parts1 = WT.gradient_parts(F)
        vals1 = [WT.ev5(G, vertex, y1) for G in parts1]
        sing1 = WT.ev5(F, vertex, y1) == 0 and all(v == 0 for v in vals1[:5]) and (y1 == 0 or vals1[5] == 0)
        out["mu1_zero_member_singular_over_the_vertex"] = bool(sing0)
        out["mu1_nonzero_member_singular_over_the_vertex"] = bool(sing1)
        ok = ok and out["member"]["surfaces"] == 60 and out["member"]["new_surfaces_on_E"] == 12 and sing0 and not sing1
    if not quick:
        cands = WQ.coupling_candidates()
        out["coupling_candidates"] = len(cands)
        ok = ok and len(cands) == 544
    return ok, out


def check_ruled_member(con, reds, cls):
    """the stored grid16r member: exact identities, reductions, span with R, exact Gram matrix"""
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
    ncof = 0
    for s in con["surfaces"]:
        Pa, Pb, PQ = [P(x) for x in s["cof"]]
        ncof += int(same(WG.add(WG.mul(forms[s["a"]], Pa), WG.mul(forms[s["b"]], Pb), WG.mul(mem["quads"][s["q"]], PQ)), F))
    Fwg = WG.add(*[WG.mul(P(con["w"][j]), P(con["g"][j])) for j in range(3)], WG.mul(P(con["D"]), P(con["h"])))
    det = {"F_equals_stored": ok, "cofactor_identities": f"{ncof}/{len(con['surfaces'])}", "F_equals_w_dot_g_plus_D_h": same(Fwg, F), "content": WG.content(F),
           "F_at_P5": F.get(P5, 0), "max_abs_coeff": max(abs(x) for x in F.values()), "monomials": len(F), "mu1": con["mu1"], "seconds": round(time.time() - t1, 1)}
    ok = ok and ncof == len(con["surfaces"]) and det["F_equals_w_dot_g_plus_D_h"] and det["content"] == 1 and det["F_at_P5"] != 0
    okr, detr = check_reductions(con, reds, F)
    det["reductions"] = detr
    for p in con["primes"]:
        rec = con["reductions"][str(p)]
        nk = {k: rec.get(k) for k in ("F_in_u", "F_in_w", "F_in_v", "Dh_in_w", "h_nonzero", "surfaces_on_X")}
        det[f"non_koszul_p{p}"] = nk
        okr = okr and nk == {"F_in_u": False, "F_in_w": False, "F_in_v": False, "Dh_in_w": False, "h_nonzero": True, "surfaces_on_X": len(con["surfaces"])}
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    pred = WQ.predicted_gram_16r(triples, con["match"])
    r_pred = WT.rank_int(pred)
    groups = WQ.lines_16r(con["surfaces"])
    oks, dets = check_span(con, cls, groups, r_pred, r_pred + 1, len(groups))
    det["span"] = dets
    det["predicted_rank"] = r_pred
    okg, rdots = True, {}
    for p, cc in cls.items():
        k, mism, sym = pairing_match(cc["pairing"]["gram"], pred, p, len(triples))
        rdots[p] = cc["pairing"]["three_times_R_dot_surfaces_over_k"]
        det[f"pairing_p{p}"] = {"scale_k": k, "entries_different_from_k_times_prediction": mism, "symmetric": sym, "kernel_eval_R": cc.get("kernel_eval_R"),
                                "R_reduced_rank": (cc.get("R_info") or {}).get("reduced_rank")}
        okg = okg and k != 0 and mism == 0 and sym and (cc.get("kernel_eval_R") or {}).get("status") == "PASS" and (cc.get("R_info") or {}).get("reduced_rank") == 6
    ps = sorted(cls)
    same_R = rdots[ps[0]] == rdots[ps[1]]
    rr = [cls[p]["pairing"]["three_times_R_dot_R_over_k_mod_p"] for p in ps]
    # the integer of absolute value below 251 * 1009 / 2 with the two residues (Chinese remainder theorem)
    M = ps[0] * ps[1]
    RR = (rr[0] * ps[1] * pow(ps[1], -1, ps[0]) + rr[1] * ps[0] * pow(ps[0], -1, ps[1])) % M
    RR = RR if RR <= M // 2 else RR - M
    idx = WT.independent_subset(pred)
    n = len(idx)
    Gm = [[Fraction(pred[i][j], 3) for j in idx] + [Fraction(rdots[ps[0]][i], 3)] for i in idx]
    Gm.append([Fraction(rdots[ps[0]][i], 3) for i in idx] + [Fraction(RR or 0, 3)])
    mins = WT.leading_minors(Gm)
    det["gram_with_R"] = {"R_pairings_equal_at_both_primes": same_R, "three_R_dot_R": RR, "R_squared_if_R_dot_h2_is_30": str(Fraction(RR, 3) + 150),
                          "size": n + 1, "positive_definite": mins is not None, "determinant": str(mins[-1]) if mins else None,
                          "three_R_dot_surfaces": {s["name"]: rdots[ps[0]][i] for i, s in enumerate(con["surfaces"])}}
    okg = okg and same_R and RR == 396 and mins is not None and mins[-1] > 0
    det["rank_surfaces_plus_R"] = r_pred + 1
    return ok and okr and oks and okg, det


# ---------------------------------------------------------------------------------------------------------
# S10: full recomputation
# ---------------------------------------------------------------------------------------------------------
def full_recompute(stems):
    import w6_quad_build as QB
    out, ok = {}, True
    for stem in stems:
        con = json.loads((DATA / f"{stem}.json").read_text())
        F = P(con["F"])
        for p in con["primes"]:
            t1 = time.time()
            tw = QB.TB.tower(H.reduce_mod(F, p), p)
            stored = json.loads((DATA / f"{stem}_p{p}_classes.json").read_text())
            keep = (DATA / f"{stem}_p{p}_classes.json").read_text()
            res = QB.classes_main(str(DATA / f"{stem}_p{p}.json"), log=lambda *a, **k: None)
            (DATA / f"{stem}_p{p}_classes.json").write_text(keep)                 # the stored record is not replaced
            same_nf = res["nf_odd"] == stored["nf_odd"]
            same_gram = res["pairing"]["gram"] == stored["pairing"]["gram"]
            r = {"smooth": tw["smooth"], "x5_odd": tw["x5_odd_dim_R12"], "rank_surfaces": res["rank_surfaces"], "rank_all": res["rank_all"],
                 "normal_forms_equal_stored": same_nf, "pairing_equal_stored": same_gram, "pairing_matches_prediction": res["pairing"]["surface_block_matches_prediction"],
                 "seconds": round(time.time() - t1, 1)}
            out[f"{stem} p={p}"] = r
            ok = ok and tw["smooth"] and tw["x5_odd_dim_R12"] == 730 and same_nf and same_gram and res["pairing"]["surface_block_matches_prediction"]
    return ok, out


def main():
    quick = "--quick" in sys.argv
    ok1, det1 = check_identity()
    record("S1_theorem34_twelve_plane_identity", ok1, det1)
    have = [(tag, stem) for tag, stem in G144_STEMS if present(stem)]
    if not have or have[0][0] != "g144":
        record("S2_g144_exact", False, {"error": "data/w6_g144_construction_Q.json or its class files are missing"})
    else:
        con, reds, cls = load(have[0][1])
        ok2, det2, g = check_g144_exact(con)
        record("S2_g144_exact", ok2, det2)
        record("S3_g144_reductions", *check_reductions(con, reds, g["F"]))
        record("S4_g144_span_75", *check_span(con, cls, WQ.g144_lines(con["surfaces"]), 75, 75, 84, expect_by_quadric=25))
        ok5, det5, pred = check_g144_gram(con, cls)
        record("S5_g144_intersection_form", ok5, det5)
        if len(have) > 1:
            conb, redsb, clsb = load(have[1][1])
            okb, detb, gb = check_g144_exact(conb)
            okr, detr = check_reductions(conb, redsb, gb["F"])
            oks, dets = check_span(conb, clsb, WQ.g144_lines(conb["surfaces"]), 75, 75, 84, expect_by_quadric=25)
            okg, detg, _ = check_g144_gram(conb, clsb, light=True)            # the predicted matrix is the same as for g144 (S5)
            record("S6_second_member_g144b", okb and okr and oks and okg,
                   {"exact": {k: detb[k] for k in ("F_equals_stored", "cofactor_identities", "kappa", "F_at_P5", "max_abs_coeff", "monomials", "general_position_failures")},
                    "reductions_ok": okr, "span": {p: {k: v[k] for k in ("rank_surfaces", "lines_summing_to_zero")} for p, v in dets.items()},
                    "pairing": {p: detg[p] for p in ("251", "1009")}})
        record("S7_scalings_111_forced_singular_points", *check_kappa_111(con, quick))
        WQ.set_kappa(list(con["kappa"]))
        record("S8_planted_faults", *fault_checks(con, cls, rebuild_g144(con), pred))
    ok9, det9 = check_coupling(quick)
    if present(R_STEM):
        conr, redsr, clsr = load(R_STEM)
        okm, detm = check_ruled_member(conr, redsr, clsr)
        det9["stored_member"] = detm
        ok9 = ok9 and okm
    else:
        det9["stored_member"] = "none (no smooth member of grid16r was certified; see logs/notes_task2_w6.md)"
    record("S9_grid16r_coupling", ok9, det9)
    if not quick:
        stems = [stem for _, stem in have] + ([R_STEM] if present(R_STEM) else [])
        record("S10_full_recomputation", *full_recompute(stems))
    allok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allok, "mode": "quick" if quick else "full", "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    txt = json.dumps(rec, indent=1, default=str)
    (HERE / "receipts" / "verify_w6_span_w3g.json").write_text(txt)
    (HERE / "receipts" / f"verify_w6_span_w3g_{rec['mode']}.json").write_text(txt)
    print(f"{'ALL PASS' if allok else 'FAILURES'}: {sum(c['passed'] for c in CHECKS.values())}/{len(CHECKS)} checks, {rec['elapsed_s']} s", flush=True)
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
