#!/usr/bin/env python3
"""verify_w6_span_w3e.py: verifier of Wave 3e Task 2(A), certified tau-invariant span on smooth integer x_5-even
sextics (grid plantings, lib/w6grid.py, w6_grid_build.py).

Constructions (data/w6_<kind>_construction_Q.json, reductions _p251 / _p1009, classes _p<p>_classes.json):
  grid16  grid datum inside the deg(D) = 3 determinantal family: 16 weighted CIs (two complete rows, one complete
          column) and the non-Koszul determinantal residual R; span 13 + 1 = 14.
  grid21  (present only if a smooth member was found) three complete rows and one complete column, and R; span 17 + 1.
  grid66  complete 6 x 6 grid in the full family of x_5-even sextics, no residual; span 25.

Checks
  G1  grid16, exact over Z: the design and the member are rebuilt from their parameters; F = w . g + D h equals the
      stored F; the sixteen cofactor identities F = a P_a + b P_b + Q P_Q; plane lemma (the sixteen planes lie on the
      sextic threefold Y_Q, the two unplanted planes of row a3 do not); content 1; F(P_5) != 0.
  G2  grid16 modulo 251 and 1009 (numpy only): stored reductions equal the reductions of the integer data; F not in
      (u), (w), (M g); D h not in (w); recorded smoothness tower (dim R(F)_12 = 1751, x_5-odd part 730).
  G3  grid16 span: from the stored normal forms in R(F)_12: x_5-even parts zero, rank(surfaces) = 13,
      rank(surfaces + R) = 14, the three complete lines sum to zero, at both primes.
  G4  grid16 intersection form: the stored residue pairing of the surfaces equals k times the predicted matrix
      (S^2 = 34, -6 for a common conic, 2 otherwise; exact rank 13 over Q); the pairings with R are the same integers at
      both primes; the exact Gram matrix of 13 independent surfaces and R is positive definite (Hodge-Riemann) with
      nonzero determinant: independence over Q by intersection numbers.
  G5  grid66: exact identities, plane lemma for the 36 planes, stored span 25 and intersection form at both primes.
  G6  grid21 (if present): the same checks, span 17 + 1 = 18; G6b: a second, independently drawn grid21 sextic with the
      same span and the same intersection numbers with R.
  G7  obstructions, exact: (i) forced nodes of the complete grid with R: for every member of the grid36 family G_4
      vanishes over the points V(l_o, n_k, l_4, m_k), k = 1, 2 (two fresh designs); (ii) a hidden dependence of four forms
      makes three planted surfaces pass through one conic (the incidence rule detects it); (iii) the column rule of
      Theorem 16 (a) on the stored grid21 sextic: at thirty points where three planted surfaces meet, grad F equals
      v_0 grad Q, and v_0 is given by the stated formula in W_D, in exact rational arithmetic; v_0 != 0 there.
  G8  planted faults: a wrong h, a corrupted g, an unplanted plane, rank controls, a wrong incidence matrix.
  G9  (full mode only) live recomputation: smoothness towers at both primes, Kapustin-Li classes and normal forms of
      all blocks, equality with the stored vectors, ranks, and the residue pairing.
Options: --quick (skips G9), --no-pairing (G9 without the socle pairing), --primes=251,1009.
Receipt: receipts/verify_w6_span_w3e.json; exit 0 iff all checks pass.
"""
from __future__ import annotations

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

DATA = HERE / "data"
P5 = (0, 0, 0, 0, 0, 6)
CHECKS = {}
T0 = time.time()


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:900]}", flush=True)


def P(lst):
    return H.from_json(lst)


def same(f, g):
    return WG.is_zero(WG.sub(f, g))


def theta_from_json(tj):
    return {k: (P(v) if isinstance(v, list) else v) for k, v in tj.items()}


def load(kind):
    con = json.loads((DATA / f"w6_{kind}_construction_Q.json").read_text())
    reds = {p: json.loads((DATA / f"w6_{kind}_construction_Q_p{p}.json").read_text()) for p in con["primes"]}
    cls = {p: json.loads((DATA / f"w6_{kind}_construction_Q_p{p}_classes.json").read_text()) for p in con["primes"]}
    return con, reds, cls


# ---------------------------------------------------------------------------------------------------------
# exact rebuilds
# ---------------------------------------------------------------------------------------------------------
def rebuild(con):
    kind = con["kind"]
    if kind == "grid16":
        M = [[P(f) for f in r] for r in con["M"]]
        d = WG.design_from_parts(P(con["Q"]), [P(f) for f in con["l"]], [P(f) for f in con["m"]], P(con["L1"]), con["beta"], con["c2"],
                                 M[0][0], M[0][1], M[0][2], M[1][0], M[1][1])
        mem = WG.member(d, theta_from_json(con["theta"]))
        forms = {**d["A"], **d["B"]}
        pairs = [(a, b) for (_, a, b) in WG.surface_index(d)]
        cof = lambda a, b: WG.cofactors(d, mem, a, b)  # noqa: E731
        unplanted = [("a3", "b2"), ("a3", "b3")]
    elif kind == "grid21":
        d = WG.design21_from_parts(P(con["Q"]), [P(f) for f in con["l"]], [P(f) for f in con["m"]], P(con["L1"]), con["beta"], con["betap3"], con["x1"],
                                   con["c2"], con["cp"], con["b"], P(con["zeta1"]), P(con["eta"]), P(con["AD"]), P(con["M02"]), P(con["M10"]), P(con["M11"]))
        mem = WG.member21(d, theta_from_json(con["theta"]))
        forms = {**mem["A"], **mem["B"]}
        pairs = list(WG.GRID21_PAIRS)
        cof = lambda a, b: WG.grid21_cofactors(mem, a, b)  # noqa: E731
        unplanted = [("a4", "b2"), ("a6", "b3")]
    elif kind == "grid66":
        A = {k: P(v) for k, v in con["forms"].items() if k.startswith("a")}
        B = {k: P(v) for k, v in con["forms"].items() if k.startswith("b")}
        Q, G4 = P(con["Q"]), P(con["G4"])
        F = WG.add(WG.scale(WG.mul(*A.values()), con["ca"]), WG.scale(WG.mul(*B.values()), con["cb"]), WG.mul(Q, G4))
        d = {"Q": Q}
        mem = {"F": H.gclean(F), "A": A, "B": B, "ca": con["ca"], "cb": con["cb"], "G4": G4, "Q": Q}
        forms = {**A, **B}
        pairs = [(a, b) for a in A for b in B]
        cof = lambda a, b: WG.grid_cofactors(mem, a, b)  # noqa: E731
        unplanted = []
    else:
        raise ValueError(kind)
    return d, mem, forms, pairs, cof, unplanted


def exact_check(kind, con):
    t1 = time.time()
    d, mem, forms, pairs, cof, unplanted = rebuild(con)
    F = mem["F"]
    ok = same(F, P(con["F"]))
    det = {"F_equals_stored": ok, "n_surfaces": len(pairs)}
    if kind != "grid66":
        ok_g = all(same(a, P(b)) for a, b in zip(mem["g"], con["g"])) and same(mem["h"], P(con["h"]))
        wg = WG.add(*[WG.mul(P(con["w"][j]), P(con["g"][j])) for j in range(3)], WG.mul(P(con["D"]), P(con["h"])))
        det.update({"g_h_equal_stored": ok_g, "F_equals_w.g_plus_D_h_from_stored_data": same(wg, F),
                    "stored_w_D_equal_rebuilt": all(same(a, P(b)) for a, b in zip(d["w"], con["w"])) and same(d["D"], P(con["D"]))})
        ok = ok and ok_g and det["F_equals_w.g_plus_D_h_from_stored_data"] and det["stored_w_D_equal_rebuilt"]
    ncof = 0
    for s in con["surfaces"]:
        Pa, Pb, PQ = cof(s["a"], s["b"])                     # asserts F = a P_a + b P_b + Q P_Q
        stored = [P(c) for c in s["cof"]]
        chk = WG.add(WG.mul(forms[s["a"]], stored[0]), WG.mul(forms[s["b"]], stored[1]), WG.mul(d["Q"], stored[2]))
        ncof += int(same(chk, F) and same(forms[s["a"]], P(con["forms"][s["a"]])) and same(forms[s["b"]], P(con["forms"][s["b"]])))
    Phi = WG.phi_Q(F, d["Q"])
    on = sum(1 for (a, b) in pairs if WG.plane_on_threefold(Phi, forms[a], forms[b]))
    off = sum(1 for (a, b) in unplanted if not WG.plane_on_threefold(Phi, forms[a], forms[b]))
    pred, hidden = WG.predicted_gram_forms(forms, pairs)
    det.update({"stored_cofactor_identities": ncof, "planes_on_Y_Q": on, "unplanted_planes_off_Y_Q": f"{off}/{len(unplanted)}",
                "content": WG.content(F), "F_at_P5": F.get(P5, 0), "max_abs_coeff": max(abs(c) for c in F.values()), "monomials": len(F),
                "even_in_x5": all(m[5] % 2 == 0 for m in F), "hidden_conic_pairs": len(hidden), "predicted_gram_rank_over_Q": WG.rank_Q(pred),
                "seconds": round(time.time() - t1, 1)})
    ok = ok and ncof == len(pairs) and on == len(pairs) and off == len(unplanted) and det["content"] == 1 and det["F_at_P5"] != 0 and det["even_in_x5"] and not hidden
    return ok, det, (d, mem, forms, pairs, pred)


def reduction_check(kind, con, reds, mem, d):
    out, ok = {}, True
    for p, red in reds.items():
        Fp = H.reduce_mod(mem["F"], p)
        r = {"F_reduction_equals_stored": Fp == {tuple(t[:6]): t[6] for t in red["F"]}, "F_at_P5": Fp.get(P5, 0),
             "recorded_tower": {"dim_R12": (red.get("tower_dims") or [None] * 13)[12], "x5_odd": con["reductions"][str(p)].get("x5_odd_dim_R12"),
                                "smooth": con["reductions"][str(p)].get("smooth")}}
        good = r["F_reduction_equals_stored"] and r["F_at_P5"] != 0 and r["recorded_tower"] == {"dim_R12": 1751, "x5_odd": 730, "smooth": True}
        if kind != "grid66":
            u, w, D = [P(f) for f in con["u"]], [P(f) for f in con["w"]], P(con["D"])
            r["F_in_u"] = ML.in_ideal(mem["F"], u, p)
            r["F_in_w"] = ML.in_ideal(mem["F"], w, p)
            r["F_in_Mg"] = ML.in_ideal(mem["F"], mem["v"], p)
            r["Dh_in_w"] = ML.in_ideal(WG.mul(D, mem["h"]), w, p)
            good = good and not (r["F_in_u"] or r["F_in_w"] or r["F_in_Mg"] or r["Dh_in_w"])
        out[str(p)] = r
        ok = ok and good
    return ok, out


def span_check(con, cls, expect_surf, expect_all):
    out, ok = {}, True
    for p, c in cls.items():
        names = c["names"]
        V = {n: np.array(c["nf_vectors"][n], dtype=np.int64) for n in names}
        odd = set(c["odd_idx"])
        even_idx = [i for i in range(c["dim_R12"]) if i not in odd]
        surf = [n for n in names if n != "R"]
        r_s = ML.rank_mod(np.array([V[n] for n in surf]), p)
        r_a = ML.rank_mod(np.array([V[n] for n in names]), p)
        even_zero = all(not np.any(V[n][even_idx] % p) for n in names)
        lines = {}
        for key in sorted({s["a"] for s in con["surfaces"]} | {s["b"] for s in con["surfaces"]}):
            memb = [s["name"] for s in con["surfaces"] if key in (s["a"], s["b"])]
            if len(memb) == 6:
                lines[key] = bool(not np.any(sum(V[n] for n in memb) % p))
        out[str(p)] = {"dim_R12": c["dim_R12"], "dim_x5_odd": len(odd), "rank_surfaces": r_s, "rank_all": r_a, "x5_even_parts_zero": even_zero,
                       "complete_lines_sum_to_zero": lines}
        ok = ok and r_s == expect_surf and r_a == expect_all and even_zero and all(lines.values()) and len(odd) == 730 and c["dim_R12"] == 1751
    return ok, out


def gram_check(con, cls, pred, pairs, expect_rank):
    """stored pairing against the predicted intersection matrix; exact Gram of a maximal independent set (with R)"""
    out, ok = {}, True
    ns = len(pairs)
    rows_R = {}
    for p, c in cls.items():
        G = np.array(c["pairing"]["gram"], dtype=object)
        k = int(G[0][1]) * pow(pred[0][1] % p, p - 2, p) % p
        match = k != 0 and all((int(G[i][j]) - k * pred[i][j]) % p == 0 for i in range(ns) for j in range(ns))
        sym = all((int(G[i][j]) - int(G[j][i])) % p == 0 for i in range(len(G)) for j in range(len(G)))
        rec = {"scale_k": k, "surface_block_equals_k_times_prediction": bool(match), "symmetric": bool(sym), "rank_odd_pairing": c["pairing"]["rank_on_x5_odd_part"]}
        if "R" in c["names"]:
            r = c["names"].index("R")
            kinv = pow(k, p - 2, p)
            small = lambda x: (x % p) if (x % p) <= p // 2 else (x % p) - p  # noqa: E731
            rows_R[p] = ([small(int(G[r][i]) * kinv) for i in range(ns)], int(G[r][r]) * kinv % p)
            rec["three_R_dot_S"] = rows_R[p][0]
            rec["three_R_dot_R_mod_p"] = rows_R[p][1]
        out[str(p)] = rec
        ok = ok and match and sym and rec["rank_odd_pairing"] == 730
    rk = WG.rank_Q(pred)
    out["predicted_rank_over_Q"] = rk
    ok = ok and rk == expect_rank
    # a maximal independent set of surfaces (exact), then R
    idx = []
    for i in range(ns):
        if WG.rank_Q([[pred[a][b] for b in idx + [i]] for a in idx + [i]]) == len(idx) + 1:
            idx.append(i)
    Gm = [[Fraction(pred[a][b], 3) for b in idx] for a in idx]
    if rows_R:
        ps = sorted(rows_R)
        rowsR = [rows_R[p][0] for p in ps]
        same_rows = all(r == rowsR[0] for r in rowsR)
        # 3 <R', R'>: the integer in [0, lcm) congruent to the recorded values (primes are coprime); small by construction
        x = rows_R[ps[0]][1]
        mod = ps[0]
        for p in ps[1:]:
            while x % p != rows_R[p][1]:
                x += mod
            mod *= p
        out["three_R_dot_R"] = x
        out["R_pairings_equal_at_all_primes"] = bool(same_rows)
        out["R_squared"] = str(Fraction(x, 3) + 150)
        ok = ok and same_rows
        rr = rowsR[0]
        Gm = [row + [Fraction(rr[idx[a]], 3)] for a, row in enumerate(Gm)] + [[Fraction(rr[i], 3) for i in idx] + [Fraction(x, 3)]]
    n = len(Gm)
    minors = [ML.det_Q([row[:k] for row in Gm[:k]]) for k in range(1, n + 1)]
    out["exact_gram_size"] = n
    out["exact_gram_det"] = str(minors[-1])
    out["positive_definite"] = bool(all(m > 0 for m in minors))
    ok = ok and minors[-1] != 0 and out["positive_definite"] and n == expect_rank + (1 if rows_R else 0)
    return ok, out


# ---------------------------------------------------------------------------------------------------------
def check_kind(kind, tag, expect_surf, expect_all, expect_pred):
    con, reds, cls = load(kind)
    ok1, det1, (d, mem, forms, pairs, pred) = exact_check(kind, con)
    ok2, det2 = reduction_check(kind, con, reds, mem, d)
    ok3, det3 = span_check(con, cls, expect_surf, expect_all)
    ok4, det4 = gram_check(con, cls, pred, pairs, expect_pred)
    return con, reds, cls, d, mem, forms, pairs, pred, (ok1, det1), (ok2, det2), (ok3, det3), (ok4, det4)



def column_rule_check(con21):
    """Theorem 16 (a), exact, on the stored grid21 sextic.  At the points p of V(Q, l_i, l_4, a*, beta) (i = 1, 2; a* one
    of the three extra column faces; beta one of the five other column forms) three planted surfaces meet, and
        grad F(p) = v_0(p) grad Q                                                   (Lemma),
        v_0(p) = W_D [g_0 - b n_3 (c_2 A_D + L_1 M_02) / l_3] - A_D v_2 / L_1        when L_1(p) != 0,
    with v_2(p) = 0 when beta is one of m_1, m_2, m_3.  The points have x_5^2 = -q(p), so every component is evaluated
    as an even function of x_5 (the fifth one after division by x_5)."""
    d, mem, forms, pairs, cof, unplanted = rebuild(con21)
    Q, F = d["Q"], mem["F"]
    q = {m: c for m, c in Q.items() if m != WG.X5SQ}
    e = Q[WG.X5SQ]

    assert e in (1, -1), "the designs use e = 1: the points are then integral and the evaluation is in integers"

    def ev(G, pt, y):
        pw = [[1] * 13 for _ in range(5)]
        for i in range(5):
            for k in range(1, 13):
                pw[i][k] = pw[i][k - 1] * pt[i]
        yp = [1] * 7
        for k in range(1, 7):
            yp[k] = yp[k - 1] * y
        tot = 0
        for m, c in G.items():
            tot += c * pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]] * pw[4][m[4]] * yp[m[5] // 2]
        return tot

    def dpart(G, j):
        out = {}
        for m, c in G.items():
            if m[j]:
                mm = list(m)
                mm[j] -= 1
                out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[j]
        return out
    dF = [dpart(F, j) for j in range(5)]
    dq = [dpart(q, j) for j in range(5)]
    dF5 = {}                                              # (dF/dx_5) / x_5
    for m, c in F.items():
        if m[5]:
            mm = list(m)
            mm[5] -= 2
            dF5[tuple(mm)] = dF5.get(tuple(mm), 0) + c * m[5]
    l3, L1 = d["l"][2], d["L1"]
    v0, v1, v2 = mem["v"]
    n_pts = n_lemma = n_formula = n_formula_pts = n_v2_zero = n_nonzero = 0
    for a_i in ("a1", "a2"):
        for a_s in ("a4", "a5", "a6"):
            for b in ("b2", "b3", "b4", "b5", "b6"):
                K = H.left_kernel_Q([[H.lin_coeffs(x)[i] for x in (forms[a_i], forms["b1"], forms[a_s], forms[b])] for i in range(5)])[1]
                if len(K) != 1:
                    continue
                pt = K[0]
                y = -ev(q, pt, 0) * e                  # x_5^2 at the point (e = +-1)
                v = lambda G: ev(G, pt, y)  # noqa: E731
                kappa = v(v0)
                n_pts += 1
                n_lemma += int(all(v(dF[j]) == kappa * v(dq[j]) for j in range(5)) and v(dF5) == 2 * e * kappa)
                n_nonzero += int(kappa != 0)
                if v(L1) != 0 and v(l3) != 0:
                    n_formula_pts += 1
                    rhs = (v(d["WD"]) * (v(mem["g"][0]) - Fraction(d["b"] * v(d["n3"]) * (d["c2"] * v(d["AD"]) + v(L1) * v(d["M02"])), v(l3)))
                           - Fraction(v(d["AD"]) * v(v2), v(L1)))
                    n_formula += int(rhs == kappa)
                    if b in ("b4", "b5", "b6"):
                        n_v2_zero += int(v(v2) == 0)
    ok = n_pts == 30 and n_lemma == n_pts and n_formula == n_formula_pts and n_nonzero == n_pts and n_v2_zero == 14
    return ok, {"points": n_pts, "gradient_equals_v0_grad_Q": n_lemma, "points_with_L1_nonzero": n_formula_pts, "formula_for_v0_holds": n_formula,
                "points_with_beta_in_m_and_v2_zero": n_v2_zero, "v0_nonzero_smooth_there": n_nonzero}


def obstruction_checks(con21=None):
    t1 = time.time()
    det = {"forced_nodes": [], "controls": []}
    ok = True
    for seed in (11, 12):
        rng = random.Random(seed)
        d = WG.make_design36(rng.randrange(10 ** 9))
        for _ in range(2):
            mem = WG.member36(d, WG.rand_theta36(rng))
            forced = [WG.node_G4(mem, "a3", "a4", "b1", "b4"), WG.node_G4(mem, "a3", "a5", "b1", "b5")]
            control = [WG.node_G4(mem, "a1", "a2", "b2", "b3"), WG.node_G4(mem, "a3", "a6", "b1", "b6")]
            det["forced_nodes"].append([str(x) for x in forced])
            det["controls"].append(["nonzero" if (x is not None and x != 0) else str(x) for x in control])
            ok = ok and all(x == 0 for x in forced) and all(x is not None and x != 0 for x in control)
    # hidden dependence: n_k = m_k + beta_k L_1 without the L_0 terms makes V(n_j, m_j) and V(n_k, m_k) meet in a line
    rng = random.Random(5)
    ls = [WG.rand_lin(rng, -3, 3) for _ in range(6)]
    ms = [WG.rand_lin(rng, -3, 3) for _ in range(3)]
    L1 = WG.rand_lin(rng, -3, 3)
    d0 = WG.design36_from_parts(H.gadd({WG.X5SQ: 1}, WG.rand_quad5(rng)), ls, ms, L1, [1, -1, 1], [0, 0, 0], 1, 1, 2, WG.rand_lin(rng), WG.rand_lin(rng), WG.rand_lin(rng),
                                WG.rand_lin(rng), WG.rand_lin(rng))
    mem0 = WG.member36(d0, WG.rand_theta36(rng))
    forms0 = {**mem0["A"], **mem0["B"]}
    pairs0 = [(a, b) for a in mem0["A"] for b in mem0["B"]]
    pred0, hidden0 = WG.predicted_gram_forms(forms0, pairs0)
    det["hidden_pairs_when_eps_k_are_proportional"] = len(hidden0)
    det["its_incidence_matrix_rank_over_Q"] = WG.rank_Q(pred0)
    ok = ok and len(hidden0) >= 6 and WG.rank_Q(pred0) > 25          # rank > 25 contradicts the 11 line relations: X cannot be smooth
    if con21 is not None:
        okc, detc = column_rule_check(con21)
        det["column_rule_on_the_grid21_sextic"] = detc
        ok = ok and okc
    det["seconds"] = round(time.time() - t1, 1)
    return ok, det


def fault_checks(con16, cls16, d, mem, forms, pairs, pred):
    det, ok = {}, True
    Q = d["Q"]
    l1, l2, l3, l4, l5, l6 = d["l"]
    th = mem["theta"]
    # (a) wrong h = b l_1 l_2 l_5: the column surface S(a3, b1) leaves X, the rows stay
    Fbad = WG.add(mem["F"], WG.mul(d["D"], WG.sub(WG.scale(WG.mul(l1, l2, l5), th["b"]), mem["h"])))
    Phi = WG.phi_Q(Fbad, Q)
    det["wrong_h"] = {"S(a3,b1)_on_X": WG.plane_on_threefold(Phi, forms["a3"], forms["b1"]), "S(a1,b2)_on_X": WG.plane_on_threefold(Phi, forms["a1"], forms["b2"])}
    ok = ok and not det["wrong_h"]["S(a3,b1)_on_X"] and det["wrong_h"]["S(a1,b2)_on_X"]
    # (b) corrupted g_2: F changes and planted planes leave X
    g2 = dict(mem["g"][2])
    m0 = sorted(g2)[0]
    g2[m0] = g2[m0] + 1
    Fc = WG.add(mem["F"], WG.mul(d["w"][2], {m0: 1}))
    Phic = WG.phi_Q(Fc, Q)
    lost = sum(1 for (a, b) in pairs if not WG.plane_on_threefold(Phic, forms[a], forms[b]))
    det["corrupted_g"] = {"F_changed": not same(Fc, mem["F"]), "planted_planes_lost": lost}
    ok = ok and det["corrupted_g"]["F_changed"] and lost > 0
    # (c) rank controls on the stored vectors
    p = sorted(cls16)[0]
    c = cls16[p]
    names = c["names"]
    V = {n: np.array(c["nf_vectors"][n], dtype=np.int64) for n in names}
    rng = np.random.default_rng(7)
    rnd = np.zeros(c["dim_R12"], dtype=np.int64)
    rnd[c["odd_idx"]] = rng.integers(0, p, size=len(c["odd_idx"]))
    base = np.array([V[n] for n in names])
    r_plus = ML.rank_mod(np.vstack([base, rnd]), p)
    fake = np.array([V[n] for n in names if n != "R"] + [(V[names[0]] + V[names[7]]) % p])
    det["rank_controls"] = {"with_a_random_odd_vector": r_plus, "R_replaced_by_a_sum_of_two_surfaces": ML.rank_mod(fake, p)}
    ok = ok and r_plus == 15 and det["rank_controls"]["R_replaced_by_a_sum_of_two_surfaces"] == 13
    # (d) wrong incidence: declaring one conic-sharing pair transversal breaks the agreement with the stored pairing
    G = c["pairing"]["gram"]
    k = int(G[0][1]) * pow(pred[0][1] % p, p - 2, p) % p
    bad = [row[:] for row in pred]
    bad[0][1] = bad[1][0] = 4
    kb = int(G[0][2]) * pow(bad[0][2] % p, p - 2, p) % p
    det["wrong_incidence_rejected"] = not all((int(G[i][j]) - kb * bad[i][j]) % p == 0 for i in range(len(pairs)) for j in range(len(pairs)))
    ok = ok and det["wrong_incidence_rejected"] and k != 0
    return ok, det


def live_check(kind, con, reds, cls, with_pairing=True, primes=None):
    """full mode: towers, classes, normal forms, ranks, pairing, all recomputed and compared with the stored data"""
    import w6classes as WC
    import w6_grid_build as WB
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
        same_vec = all([int(x) for x in vecs[n]] == stored["nf_vectors"][n] for n in names)
        surf = [n for n in names if n != "R"]
        rec = {"smooth": tw["smooth"], "dim_R12": tw["tower_dims"][12], "x5_odd": tw["x5_odd_dim_R12"], "normal_forms_equal_stored": bool(same_vec),
               "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p)}
        good = tw["smooth"] and rec["dim_R12"] == 1751 and rec["x5_odd"] == 730 and same_vec and rec["rank_surfaces"] == stored["rank_surfaces"] and rec["rank_all"] == stored["rank_all"]
        if "R" in blocks:
            kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], f"w6_{kind}_residual")
            rec["kernel_eval_R"] = kev.get("status")
            rec["R_reduced_rank"] = info["R"]["reduced_rank"]
            good = good and kev.get("status") == "PASS"
        if with_pairing:
            phi, res = WC.socle_table(p, F)
            Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
            G = WC.gram(vecs, names, odd_idx, Godd, p)
            rec["pairing_equals_stored"] = bool(G.tolist() == stored["pairing"]["gram"])
            rec["rank_odd_pairing"] = int(rank_mod(Godd, p))
            good = good and rec["pairing_equals_stored"] and rec["rank_odd_pairing"] == 730
        rec["seconds"] = round(time.time() - t1, 1)
        out[str(p)] = rec
        ok = ok and bool(good)
        print(f"   live {kind} p={p}: {rec}", flush=True)
    return ok, out


def main(argv):
    quick = "--quick" in argv
    with_pairing = "--no-pairing" not in argv
    primes = next(([int(x) for x in a.split("=")[1].split(",")] for a in argv if a.startswith("--primes=")), None)
    # grid16
    con16, reds16, cls16, d, mem, forms, pairs, pred, r1, r2, r3, r4 = check_kind("grid16", "G", 13, 14, 13)
    record("G1_grid16_exact_identities_over_Z", *r1)
    record("G2_grid16_reductions_nonKoszul_tests_recorded_smoothness", *r2)
    record("G3_grid16_span_13_plus_R_equals_14", *r3)
    record("G4_grid16_intersection_form_and_independence_over_Q", *r4)
    # grid66
    con66, reds66, cls66, d66, mem66, forms66, pairs66, pred66, s1, s2, s3, s4 = check_kind("grid66", "G", 25, 25, 25)
    record("G5_grid66_exact_identities_reductions_span_25_intersection_form", s1[0] and s2[0] and s3[0] and s4[0],
           {"exact": s1[1], "reductions": s2[1], "span": s3[1], "intersection_form": s4[1]})
    # grid21 (optional)
    have21 = (DATA / "w6_grid21_construction_Q.json").exists() and all((DATA / f"w6_grid21_construction_Q_p{p}_classes.json").exists() for p in (251, 1009))
    if have21:
        con21, reds21, cls21, d21, mem21, forms21, pairs21, pred21, t1_, t2_, t3_, t4_ = check_kind("grid21", "G", 17, 18, 17)
        record("G6_grid21_exact_identities_reductions_span_17_plus_R_equals_18", t1_[0] and t2_[0] and t3_[0] and t4_[0],
               {"exact": t1_[1], "reductions": t2_[1], "span": t3_[1], "intersection_form": t4_[1]})
        if (DATA / "w6_grid21b_construction_Q.json").exists():
            _, _, clsb, _, _, _, _, _, b1_, b2_, b3_, b4_ = check_kind("grid21b", "G", 17, 18, 17)
            same_numbers = all(cls21[p]["pairing"]["three_times_R_dot_surfaces_over_k"] == clsb[p]["pairing"]["three_times_R_dot_surfaces_over_k"] for p in cls21)
            record("G6b_grid21_second_independent_sextic_same_span_and_same_intersection_numbers", b1_[0] and b2_[0] and b3_[0] and b4_[0] and same_numbers,
                   {"exact": b1_[1], "span": b3_[1], "intersection_form": {k: v for k, v in b4_[1].items() if not k.isdigit()}, "pairings_with_R_equal_to_those_of_the_first_sextic": bool(same_numbers)})
    else:
        record("G6_grid21_exact_identities_reductions_span_17_plus_R_equals_18", True, {"present": False, "note": "no grid21 data file: the construction is not claimed"})
    record("G7_obstructions_forced_nodes_and_hidden_dependences", *obstruction_checks(con21 if have21 else None))
    record("G8_planted_faults", *fault_checks(con16, cls16, d, mem, forms, pairs, pred))
    if not quick:
        det, ok = {}, True
        for kind, con, reds, cls in [("grid16", con16, reds16, cls16), ("grid66", con66, reds66, cls66)] + ([("grid21", con21, reds21, cls21)] if have21 else []):
            o, dd = live_check(kind, con, reds, cls, with_pairing, primes)
            det[kind] = dd
            ok = ok and o
        record("G9_live_smoothness_classes_normal_forms_ranks_pairing", ok, det)
    allok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allok, "mode": "quick" if quick else "full", "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_span_w3e.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if allok else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
