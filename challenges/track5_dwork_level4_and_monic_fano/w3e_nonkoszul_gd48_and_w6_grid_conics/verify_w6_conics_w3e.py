#!/usr/bin/env python3
"""verify_w6_conics_w3e.py: verifier of Task 2(B) of Wave 3e, the count N of weighted conics (O(1)-degree 2 rational
curves) through a point of an index-1 hypersurface W_{n+1} in P(1^n, 2), n = 3, 4, 5 (n = 5 is W_6 = X / tau).

Claim checked (proof: logs/notes_task2b_conics.md).  The eliminated incidence system E_5..E_{2n+2} in P(1^(n-1), 2^n)
has weighted Bezout number a_2; its only non-genuine solution is the constant map, an orbifold point with stabiliser
mu_2 and local multiplicity a_1^2 (graded ring B (x) B, B the algebra of the weighted lines through P, dim B = a_1);
hence N = a_2 - a_1^2 / 2 = 138, 7650, 558900 whenever the system is finite.

Checks
  C1  the engine: normal-form mode against plain Macaulay matrices on random ideals; a planted corrupted ideal
  C2  the arithmetic of the formula (a_d, Bezout, residue of the Hilbert series, Sym^2 / Lambda^2 predictions)
  C3  rung n = 3, p = 251, complete and live: smooth, complete intersection (total 210), local algebra of the
      degenerate point (144 = 12^2, complete), N = 138 by subtraction AND directly (rank of a generic multiplication),
      138 distinct reduced conics (characteristic polynomial); four planted faults
  C4  rung n = 3 at the second prime p = 241, live
  C5  rung n = 4, p = 251: complete intersection (total 9450), local algebra 3600 = 60^2 (complete), N = 7650 by
      subtraction and directly (ranks of the powers of a generic operator on the 9480-dimensional stable piece)
      (quick: stored data re-verified against recomputed series and predictions, light parts live;
       full: the Artinian reduction and the local truncations T <= 8 recomputed live; --deep: all T recomputed)
  C6  rung n = 5, the span-8 sextic of Wave 3c modulo 251: hypotheses of the theorem at the point (smooth, G_y != 0,
      line algebra of length 360, a = 0 locus a single point of multiplicity 360, initial forms = line forms), the
      local truncations T <= Tmax against B (x) B, the Hilbert function against the complete-intersection series up
      to the stored degree bound (quick: stored data and light parts live; full: bounded parts recomputed)
  C7  rung n = 5, a random smooth x_5-even sextic modulo 251 (control), stored data (full: light parts live)
  C8  rung n = 4 at the second prime p = 241 (stored, local truncations T <= 8)
Options: --quick (default is full), --deep (complete recomputation of rung 4), --threads=N
Receipt: receipts/verify_w6_conics_w3e.json; exit code 0 iff every check passes.
"""
from __future__ import annotations

import json
import random
import sys
import time
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
import w6conics as C  # noqa: E402
import w6_conic_count as W  # noqa: E402

QUICK = "--quick" in sys.argv
DEEP = "--deep" in sys.argv
THREADS = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--threads=")), "4"))
RESULTS = {}
T_START = time.time()


def record(name, passed, detail):
    RESULTS[name] = {"passed": bool(passed), "detail": detail}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:900]}", flush=True)


def quiet(*a, **k):
    pass


# ---------------------------------------------------------------------------------------------------------
def rand_poly(nv, weights, d, p, rng, density=1.0):
    f = {}
    for e in product(*[range(d // w + 1) for w in weights]):
        if sum(w * x for w, x in zip(weights, e)) == d and rng.random() < density:
            f[C.pack(e)] = rng.randrange(1, p)
    return f


def check_engine():
    rng = random.Random(20270101)
    p = 251
    cases = [("ci_112", [1, 1, 2], [2, 3, 4], [], 12, 1.0), ("ci_1122", [1, 1, 2, 2], [3, 4, 5, 6], [], 16, 1.0),
             ("positive_dimensional", [1, 1, 2, 2], [3, 4, 5], [], 14, 1.0), ("overdetermined", [1, 1, 1, 2], [3, 3, 4, 4, 5], [], 12, 1.0),
             ("with_monomials", [1, 1, 2, 2], [3, 4, 6], [(3, 0, 0, 0), (1, 1, 1, 0), (0, 0, 2, 1), (0, 4, 0, 1)], 14, 1.0),
             ("sparse", [1, 1, 1, 2, 2], [4, 4, 5, 6], [(2, 2, 0, 0, 0)], 12, 0.4)]
    per, ok = {}, True
    for name, weights, degs, monos, maxdeg, dens in cases:
        nv = len(weights)
        sysd = {"nv": nv, "weights": weights, "gens": [rand_poly(nv, weights, d, p, rng, dens) for d in degs], "monos": monos}
        a = C.run_engine(sysd, p, maxdeg, mode="nf", tag="v_self")["hf_list"]
        b = C.run_engine(sysd, p, maxdeg, mode="plain", tag="v_self")["result"]["hf"]
        ci = C.series_ci(degs, weights, maxdeg)
        per[name] = {"nf_equals_plain": a == b, "equals_ci_series": a == ci}
        ok &= a == b
    ok &= per["ci_112"]["equals_ci_series"] and per["ci_1122"]["equals_ci_series"] and per["positive_dimensional"]["equals_ci_series"]
    ok &= not per["overdetermined"]["equals_ci_series"] and not per["with_monomials"]["equals_ci_series"]
    # planted fault: three forms through a common point (positive-dimensional zero set in the cone), against the
    # same system with one coefficient changed: both methods must see the difference
    weights = [1, 1, 2]
    gens = []
    for d in (3, 4, 5):
        f = rand_poly(3, weights, d, p, rng)
        f.pop(C.pack((0, 0, 0)), None)
        # remove the pure power of the last variable when it exists, so that (0 : 0 : 1) is a common zero
        if d % 2 == 0:
            f.pop(C.pack((0, 0, d // 2)), None)
        gens.append(f)
    good = {"nv": 3, "weights": weights, "gens": gens, "monos": []}
    bad_gens = [dict(g) for g in gens]
    bad_gens[1][C.pack((0, 0, 2))] = 1
    bad = {"nv": 3, "weights": weights, "gens": bad_gens, "monos": []}
    hg = C.run_engine(good, p, 16, tag="v_self")["hf_list"]
    hb = C.run_engine(bad, p, 16, tag="v_self")["hf_list"]
    hbp = C.run_engine(bad, p, 16, mode="plain", tag="v_self")["result"]["hf"]
    fault = {"common_zero_tail": hg[-4:], "corrupted_tail": hb[-4:], "corrupted_nf_equals_plain": hb == hbp}
    ok &= max(hg[-2:]) > 0 and hb[-1] == 0 and hb[-2] == 0 and hb == hbp          # the common zero is an orbifold point: even degrees only
    record("C1_engine_normal_form_mode_equals_plain_macaulay", ok, {"cases": per, "planted_fault_corrupted_generator": fault})


def check_formulas():
    per, ok = {}, True
    for n in (3, 4, 5):
        a1, a2 = C.a_coeff(n, 1), C.a_coeff(n, 2)
        degs = C.conic_degs(n)
        wts = [1] * (n - 1) + [2] * n
        top = sum(degs) - sum(wts)
        s = C.series_ci(degs, wts, top + 6)
        ev = s[top + 2] if (top + 2) % 2 == 0 else s[top + 3]
        od = s[top + 3] if (top + 3) % 2 == 1 else s[top + 2]
        h = C.line_hf(n)
        plus, minus = C.tensor_square_parts(h)
        rec = {"a1": a1, "a2": a2, "bezout": C.bezout(n), "N": a2 - a1 * a1 // 2, "stable_even": ev, "stable_odd": od,
               "line_algebra_length": sum(h), "sym2": sum(plus), "lambda2": sum(minus)}
        good = (a2 == C.bezout(n) and sum(h) == a1 == factorial_half(n) and ev + od == 2 * a2 and ev - od == a1 and sum(plus) + sum(minus) == a1 * a1
                and sum(plus) - sum(minus) == a1 and ev - sum(plus) == od - sum(minus) == a2 - a1 * a1 // 2)
        rec["consistent"] = bool(good)
        per[str(n)] = rec
        ok &= good
    ok &= [per[str(n)]["N"] for n in (3, 4, 5)] == [138, 7650, 558900]
    # quantum period: G(t) = exp(-a_1 t) sum a_d t^d has t^2 coefficient a_2 - a_1^2 / 2
    record("C2_formula_arithmetic", ok, per)


def factorial_half(n):
    f = 1
    for k in range(2, n + 2):
        f *= k
    return f // 2


# ---------------------------------------------------------------------------------------------------------
def rung3_faults(p, seed):
    """four planted faults on the rung n = 3"""
    n = 3
    G, desc, cs = W.build(n, p, seed, "random")
    out = {}
    # (a) a point that is not on W is rejected
    try:
        C.ConicSystem(n, p, G, cs.P, (cs.Py + 1) % p, seed=seed)
        out["point_off_W_rejected"] = False
    except AssertionError:
        out["point_off_W_rejected"] = True
    # (b) a corrupted equation: the constant map is no longer a solution, the local truncation collapses and the
    #     rank of the generic multiplication is no longer 138
    top = max(cs.E)
    bad = {j: dict(f) for j, f in cs.E.items()}
    key = C.pack([0] * (cs.nv - 1) + [top // 2])                 # the monomial L^(top/2)
    bad[top][key] = (bad[top].get(key, 0) + 1) % p
    sysd = {"nv": cs.nv, "weights": cs.weights, "gens": [bad[j] for j in sorted(bad)], "monos": []}
    r = C.run_engine(sysd, p, 36, tag="v_fault", extra=["--chain=20:14"])
    monos = [tuple(e) + (0,) for e in product(range(4), repeat=cs.nv - 1) if sum(e) == 3]
    rl = C.run_engine({**sysd, "monos": monos}, p, 30, tag="v_fault")
    out["corrupted_equation"] = {"chain_rank": r["chain"]["ranks"][-1], "local_T3_tail": rl["hf_list"][-2:], "predicted_T3": list(C.local_prediction(n, 3))}
    out["corrupted_equation_detected"] = r["chain"]["ranks"][-1] != 138 and tuple(rl["hf_list"][-2:]) != tuple(reversed(C.local_prediction(n, 3))) \
        and tuple(rl["hf_list"][-2:]) != C.local_prediction(n, 3)
    # (c) a wrong complete-intersection series is rejected
    art = C.run_engine(cs.system_artin(), p, 23, tag="v_fault")["hf_list"]
    out["wrong_series_rejected"] = art != C.series_ci([5, 6, 7, 9], cs.weights[:-1], 23) and art == C.series_ci([5, 6, 7, 8], cs.weights[:-1], 23)
    # (d) a wrong local prediction (the line algebra of a different degree type) is rejected
    plus, minus = C.tensor_square_parts([1, 2, 3, 4, 3, 2, 1])
    loc = C.run_engine(cs.system_local(5), p, 31, tag="v_fault")["hf_list"]
    out["wrong_local_prediction_rejected"] = (loc[30], loc[31]) != (sum(plus[:5]), sum(minus[:5])) and (loc[30], loc[31]) == C.local_prediction(n, 5)
    return out


def check_rung3(p, name, with_faults):
    d = W.run_rung(3, p=p, seed=1, threads=THREADS, level="full", log=quiet)
    c = d["conclusions"]
    ok = (d["all_ok"] and c.get("complete_intersection_certified") and c.get("orbifold_degree") == 210 and c.get("degenerate_local_multiplicity") == 144
          and c.get("N_by_subtraction") == 138 and c.get("N_direct") == 138 and d["charpoly"]["ok"] and d["jacobian"]["ok"] and d["builder"]["ok"])
    detail = {"p": p, "point": d["P"] + [d["Py"]], "jacobian_length": d["jacobian"]["sum"], "artinian_sum": d["artin"]["sum"],
              "artinian_equals_ci_series": d["artin"]["equals_ci_series"], "full_hf_stable": [d["full"]["stable_even"], d["full"]["stable_odd"]],
              "line_hf": d["line"]["hf"][:6], "a0_length": d["a0"]["stable"], "local_even_odd_by_T": {T: [v["even"], v["odd"]] for T, v in d["local"]["per_T"].items()},
              "local_multiplicity": c.get("degenerate_local_multiplicity"), "N_by_subtraction": c.get("N_by_subtraction"), "N_direct": c.get("N_direct"),
              "chain_ranks": d["chain"]["ranks"], "charpoly": {k: d["charpoly"].get(k) for k in ("x_valuation", "cofactor_degree", "cofactor_squarefree")},
              "plain_crosscheck": d["plain_crosscheck"]["ok"], "initial_forms_are_line_forms": d["builder"]["initial_forms_are_line_forms"]}
    if with_faults:
        f = rung3_faults(p, 1)
        detail["planted_faults"] = f
        ok = ok and f["point_off_W_rejected"] and f["corrupted_equation_detected"] and f["wrong_series_rejected"] and f["wrong_local_prediction_rejected"]
    record(name, ok, detail)
    return d


# ---------------------------------------------------------------------------------------------------------
def stored_consistency(path, n, p, source, need_complete_artin, need_complete_local):
    """re-verification of a stored rung file without the heavy engine runs: the system is rebuilt and its hash
    compared; every stored Hilbert function is compared with the recomputed series or prediction"""
    d = json.loads(Path(path).read_text())
    G, desc, cs = W.build(n, p, d["seed"], source)
    a1, a2 = C.a_coeff(n, 1), C.a_coeff(n, 2)
    degs = C.conic_degs(n)
    out = {"file": Path(path).name, "system_hash_matches": W.sys_hash(cs.system_full(), p) == d["system"]["sha256"],
           "point_matches": cs.P == d["P"] and cs.Py == d["Py"]}
    ok = out["system_hash_matches"] and out["point_matches"] and d["n"] == n and d["p"] == p
    top = W.artin_top(n)
    art = d["artin"]
    ci = C.series_ci(degs, cs.weights[:-1], art["maxdeg"])
    out["artin"] = {"maxdeg": art["maxdeg"], "equals_ci_series": art["hf"] == ci, "sum": sum(art["hf"]),
                    "complete": art["maxdeg"] >= top + 2 and art["hf"][top + 1] == 0 and art["hf"][top + 2] == 0 if art["maxdeg"] >= top + 2 else False}
    ok &= art["hf"] == ci
    if need_complete_artin:
        ok &= out["artin"]["complete"] and sum(art["hf"]) == 2 * a2
    if "full" in d:
        cif = C.series_ci(degs, cs.weights, d["full"]["maxdeg"])
        out["full"] = {"maxdeg": d["full"]["maxdeg"], "equals_ci_series": d["full"]["hf"] == cif}
        ok &= d["full"]["hf"] == cif
    loc = d["local"]["per_T"]
    bad_T = [T for T, v in loc.items() if (v["even"], v["odd"]) != C.local_prediction(n, int(T))]
    short = [T for T, v in loc.items() if v["rigorous_stable_degree"] is not None and v["maxdeg"] < v["rigorous_stable_degree"] + 1]
    periodic = {T: v["maxdeg"] - v["two_periodic_from_degree"] for T, v in loc.items()}
    out["local"] = {"tmax": d["local"]["tmax"], "mismatching_T": bad_T, "runs_shorter_than_the_rigorous_stable_degree": short,
                    "shortest_two_periodic_window": min(periodic.values()),
                    "even_odd_at_tmax": [loc[str(d["local"]["tmax"])]["even"], loc[str(d["local"]["tmax"])]["odd"]]}
    ok &= not bad_T and not short
    if need_complete_local:
        Tf = d["local"]["T_full"]
        comp = str(Tf) in loc and str(Tf + 1) in loc
        mult = (loc[str(Tf)]["even"] + loc[str(Tf)]["odd"]) if comp else None
        nil = comp and (loc[str(Tf)]["even"], loc[str(Tf)]["odd"]) == (loc[str(Tf + 1)]["even"], loc[str(Tf + 1)]["odd"])
        out["local"]["complete"] = {"T_full": Tf, "multiplicity": mult, "nilpotent": bool(nil), "a1_squared": a1 * a1}
        ok &= bool(comp) and mult == a1 * a1 and bool(nil)
        out["N_by_subtraction"] = a2 - mult // 2 if comp else None
        ok &= out["N_by_subtraction"] == a2 - a1 * a1 // 2
    if "pchain" in d:
        pc = d["pchain"]
        cif = C.series_ci(degs, cs.weights, pc["maxdeg"])
        ev, od = (cif[pc["D0"]], cif[pc["D0"] + 1])
        out["direct_count"] = {"stable_quotient_equals_ci_series_to_degree": pc["maxdeg"] if pc["hf"] == cif else None, "dimension": pc["dim"],
                               "exponents": pc["exponents"], "ranks": pc["ranks"], "N_direct": pc["ranks"][-1],
                               "stabilised": pc["ranks"][-1] == pc["ranks"][-2]}
        ok &= pc["hf"] == cif and pc["dim"] == ev and pc["dim_next"] == od and pc["ranks"][-1] == pc["ranks"][-2] == a2 - a1 * a1 // 2
        ok &= ev - pc["ranks"][-1] == a1 * (a1 + 1) // 2
    out["line"] = {"hf_ok": d["line"]["hf"][:len(C.line_hf(n))] == C.line_hf(n) and sum(d["line"]["hf"]) == a1}
    out["a0_single_point_of_multiplicity_a1"] = d["a0"]["ok"] and d["a0"]["stable"] == a1
    out["jacobian_length"] = d["jacobian"]["sum"]
    ok &= out["line"]["hf_ok"] and out["a0_single_point_of_multiplicity_a1"] and d["jacobian"]["ok"] and d["builder"]["ok"]
    return bool(ok), out, d, cs


def light_live(n, p, seed, source, parts=("jacobian", "builder", "line", "a0")):
    d = W.run_rung(n, p=p, seed=seed, source=source, threads=THREADS, level="quick", log=quiet, parts=parts)
    return all(d[k]["ok"] for k in parts), {k: d[k]["ok"] for k in parts}, d


def check_rung4():
    path = HERE / "data" / "w6_conic_rung_n4_p251.json"
    ok, out, d, cs = stored_consistency(path, 4, 251, "random", True, True)
    lok, lout, ld = light_live(4, 251, 1, "random")
    out["live_light_parts"] = lout
    out["live_line_hf_equals_stored"] = ld["line"]["hf"] == d["line"]["hf"]
    ok &= lok and out["live_line_hf_equals_stored"]
    out["direct_count_present"] = "direct_count" in out                            # optional block; when present it is checked above
    if not QUICK:
        tmax = d["local"]["tmax"] if DEEP else 8
        live = W.run_rung(4, p=251, seed=1, threads=THREADS, level="full", tmax=tmax, log=quiet, parts=("artin", "local", "full"))
        same_art = live["artin"]["hf"] == d["artin"]["hf"]
        same_loc = all([live["local"]["per_T"][str(T)]["even"], live["local"]["per_T"][str(T)]["odd"]] == [d["local"]["per_T"][str(T)]["even"], d["local"]["per_T"][str(T)]["odd"]]
                       for T in range(1, tmax + 1))
        out["live_recomputation"] = {"artinian_reduction_complete": live["artin"]["complete"], "artinian_equals_stored": same_art, "local_T_recomputed": tmax,
                                     "local_equals_stored": same_loc, "full_to_degree": live["full"]["maxdeg"], "full_equals_ci": live["full"]["ok"],
                                     "plain_crosscheck": live["plain_crosscheck"]["ok"]}
        ok &= same_art and same_loc and live["artin"]["ok"] and live["local"]["ok"] and live["full"]["ok"] and live["plain_crosscheck"]["ok"]
    record("C5_rung4_p251_complete_intersection_9450_local_3600_N_7650", ok, out)


def check_rung5(source, name, live_full):
    path = HERE / "data" / f"w6_conic_rung_n5_p251_{source}.json"
    ok, out, d, cs = stored_consistency(path, 5, 251, source, False, False)
    out["N_if_finite"] = C.a_coeff(5, 2) - C.a_coeff(5, 1) ** 2 // 2
    out["artin_bound_reached"] = d["artin"]["maxdeg"]
    out["theorem_hypotheses_at_the_point"] = {"G_y_nonzero": d["G_y_at_P"] % 251 != 0, "smooth": d["jacobian"]["ok"], "line_algebra_length_360": sum(d["line"]["hf"]) == 360,
                                              "a0_locus_single_point_of_multiplicity_360": d["a0"]["ok"], "initial_forms_are_line_forms": d["builder"]["initial_forms_are_line_forms"]}
    ok &= all(out["theorem_hypotheses_at_the_point"].values())
    if source == "span8" or live_full:
        parts = ("line", "a0") if QUICK else ("jacobian", "builder", "line", "a0")
        lok, lout, ld = light_live(5, 251, d["seed"], source, parts=parts)
        out["live_light_parts"] = lout
        ok &= lok and ld["line"]["hf"] == d["line"]["hf"]
    if live_full and not QUICK:
        tmax = min(7, d["local"]["tmax"])
        artdeg = min(14, d["artin"]["maxdeg"])
        fulldeg = min(11, d["full"]["maxdeg"])
        live = W.run_rung(5, p=251, seed=d["seed"], source=source, threads=THREADS, level="full", tmax=tmax, artdeg=artdeg, fulldeg=fulldeg, log=quiet,
                          parts=("artin", "local", "full"))
        same_art = live["artin"]["hf"] == d["artin"]["hf"][:artdeg + 1]
        same_loc = all([live["local"]["per_T"][str(T)]["even"], live["local"]["per_T"][str(T)]["odd"]] == [d["local"]["per_T"][str(T)]["even"], d["local"]["per_T"][str(T)]["odd"]]
                       for T in range(1, tmax + 1))
        out["live_recomputation"] = {"artinian_to_degree": artdeg, "artinian_equals_stored": same_art, "local_T_recomputed": tmax, "local_equals_stored": same_loc,
                                     "full_to_degree": fulldeg, "full_equals_ci": live["full"]["ok"], "plain_crosscheck": live["plain_crosscheck"]["ok"]}
        ok &= same_art and same_loc and live["artin"]["ok"] and live["local"]["ok"] and live["full"]["ok"] and live["plain_crosscheck"]["ok"]
    record(name, ok, out)


def check_rung4_second_prime():
    path = HERE / "data" / "w6_conic_rung_n4_p241.json"
    ok, out, d, cs = stored_consistency(path, 4, 241, "random", True, False)
    out["local_T_reached"] = d["local"]["tmax"]
    record("C8_rung4_p241_complete_intersection_9450_local_truncations", ok, out)


def guarded(name, fn, *args):
    """a missing data file or an engine failure is a failed check, not a crash"""
    try:
        fn(*args)
    except Exception as exc:  # noqa: BLE001
        if name not in RESULTS:
            record(name, False, {"error": f"{type(exc).__name__}: {exc}".replace(str(HERE), ".")[:400]})


def main():
    guarded("C1_engine_normal_form_mode_equals_plain_macaulay", check_engine)
    guarded("C2_formula_arithmetic", check_formulas)
    guarded("C3_rung3_p251_complete_live_210_equals_138_plus_72", check_rung3, 251, "C3_rung3_p251_complete_live_210_equals_138_plus_72", True)
    guarded("C4_rung3_p241_complete_live", check_rung3, 241, "C4_rung3_p241_complete_live", False)
    guarded("C5_rung4_p251_complete_intersection_9450_local_3600_N_7650", check_rung4)
    guarded("C6_rung5_W6_span8_sextic_hypotheses_local_structure_bounded_series", check_rung5, "span8",
            "C6_rung5_W6_span8_sextic_hypotheses_local_structure_bounded_series", True)
    guarded("C7_rung5_random_sextic_control", check_rung5, "random", "C7_rung5_random_sextic_control", False)
    guarded("C8_rung4_p241_complete_intersection_9450_local_truncations", check_rung4_second_prime)
    allp = all(v["passed"] for v in RESULTS.values())
    rec = {"checks": RESULTS, "all_passed": bool(allp), "mode": "quick" if QUICK else ("deep" if DEEP else "full"), "threads": THREADS,
           "elapsed_s": round(time.time() - T_START, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_w6_conics_w3e.json").write_text(json.dumps(rec, indent=1, default=str))
    print(("ALL PASSED" if allp else "SOME CHECKS FAILED") + f" ({len(RESULTS)} checks, {rec['elapsed_s']}s, mode {rec['mode']})")
    return 0 if allp else 1


if __name__ == "__main__":
    sys.exit(main())
