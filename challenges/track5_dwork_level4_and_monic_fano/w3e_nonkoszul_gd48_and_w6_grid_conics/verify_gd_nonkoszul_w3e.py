#!/usr/bin/env python3
"""verify_gd_nonkoszul_w3e.py: verifier of the constructive part of Task 1 of Wave 3e (non-Koszul, multiplicity-free,
repeat-free G_D type configurations of rank 32..48 and their psi-gradability).

Checks (each with positive and planted-fault controls; exit code 0 iff all pass):
  N1 gate_cxx_vs_exact_python     src/gd_gate.cpp against lib/gdsolve.py on known configurations: sizes of the
                                  coefficient systems, verdicts, and the C++ certificates re-verified in Python
  N2 gate_planted_faults          a corrupted certificate and a gate without the prod x constraints are rejected by
                                  the exact verification
  N3 f1_family                    family F1 rebuilt from scratch: 2380 configurations, 440 symmetry classes, verdicts
                                  of a sample (quick) or of all (full) recomputed and compared with the stored table
  N4 sliced_gate_certificates     certificates of the gate modulo unipotent gauge replayed from the definitions;
                                  corrupted certificates rejected; full mode recomputes every sliced verdict
  N5 torsion_certificates         exact integer combinations of nu-constraints equal to m N_P (m = 6)
  N6 nsym_classification          n-symbol enumerations (n = 2, 3 live; n = 4, 5 stored and, in full mode, rerun) and
                                  node-for-node identity of src/gd_enum_w3e.cpp with src/gd_enum_ss.cpp (full mode)
  N7 f3_block_configurations      biplane blocks: the two-translate case reproduces the Wave 3c extensions; stored
                                  verdict tables; a stored union rebuilt and re-gated
  N8 f4_seeded_searches           stored searches: positive controls recovered, caps reported
  N9 coefficient_controls         explicit rank-48 factorisations at psi = 5/3 over F_61, F_73: A B = B A = F,
                                  first-order deformable, lam = 0 (stored; one rebuilt live), planted fault
Usage: python3 verify_gd_nonkoszul_w3e.py [--quick] [--threads=N]
Receipt: receipts/verify_gd_nonkoszul_w3e.json (last run; a full run is also kept as receipts/verify_gd_nonkoszul_w3e_full.json)
"""
from __future__ import annotations

import collections
import gzip
import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
import gdfamilies as F  # noqa: E402
import gdgate as GG  # noqa: E402
import gdslice as SL  # noqa: E402
import kummer32 as K32  # noqa: E402
from gdsolve import System  # noqa: E402

DATA = HERE / "data"
QUICK = "--quick" in sys.argv
THREADS = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--threads=")), 4)
T0 = time.time()
CHECKS = {}


def check(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name} ({time.time() - T0:.1f}s): {json.dumps(detail)[:900]}", flush=True)


def cfg_from_json(js):
    return [(int(t[0]), tuple(int(x) for x in t[1])) for t in js["rows"]], [(int(t[0]), tuple(int(x) for x in t[1])) for t in js["cols"]]


def load(name):
    return json.loads((DATA / name).read_text())


# ----------------------------------------------------------------------------------------------------------
def n1_n2():
    cases = [("biplane", *G.biplane_config()), ("K133335", *G.koszul_config((1, 3, 3, 3, 3, 5))), ("KumExt012", *K32.constant_config((0, 1, 2))),
             ("F1_c123_123_k1234", *F.f1_config((1, 2, 3), (1, 2, 3), (1, 2, 3, 4))), ("F1_c114_411_k3333", *F.f1_config((1, 1, 4), (4, 1, 1), (3, 3, 3, 3)))]
    if not QUICK:
        cases += [("K555555", *G.koszul_config()), ("K123455", *G.koszul_config((1, 2, 3, 4, 5, 5))), ("K223344", *G.koszul_config((2, 2, 3, 3, 4, 4))),
                  ("KumExt01", *K32.constant_config((0, 1))), ("F1_c222_222_k5555", *F.f1_config((2, 2, 2), (2, 2, 2), (5, 5, 5, 5))),
                  ("F1_c222_222_k1122", *F.f1_config((2, 2, 2), (2, 2, 2), (1, 1, 2, 2)))]
    res = GG.run_gate(cases, threads=THREADS, dump=True)
    rows_out, ok = {}, True
    for (name, rows, cols), r in zip(cases, res):
        py = GG.python_gate(rows, cols)
        same = all(py.get(k) == r.get(k) for k in ("n_vars", "n_eqs", "n_terms", "unsat_one", "unsat_psi", "verdict")) and py.get("n_constraints") in (None, r.get("n_constraints"))
        cert = GG.verify_certificate(rows, cols, r["nu"], r["scale"]) if r["verdict"] == "gradable" else None
        same = same and cert in (None, 0)
        ok &= same
        rows_out[name] = {"n_vars": r["n_vars"], "n_constraints": r.get("n_constraints"), "verdict": r["verdict"], "python_verdict": py["verdict"], "certificate_violations_python": cert, "agree": same}
    want = {"biplane": "no_P_term", "K133335": "gradable", "KumExt012": "gradable", "F1_c123_123_k1234": "NOT_GRADABLE", "F1_c114_411_k3333": "gradable"}
    ok &= all(rows_out[k]["verdict"] == v for k, v in want.items())
    if not QUICK:
        ok &= rows_out["K555555"]["n_vars"] == 3052 and rows_out["K555555"]["n_constraints"] == 49719 and rows_out["K555555"]["verdict"] == "gradable"
    check("N1_gate_cxx_vs_exact_python", ok, {"cases": rows_out})
    # planted faults
    gcase = [c for c in cases if c[0] in ("K133335", "F1_c114_411_k3333")]
    f1 = GG.run_gate(gcase, fault=1)
    ncase = [c for c in cases if c[0] == "F1_c123_123_k1234"]
    f2 = GG.run_gate(ncase, fault=2)
    good = next(r for (n, _, _), r in zip(cases, res) if n == "K133335")
    bad = [list(x) for x in good["nu"]]
    bad[0][9] += 1
    pyfault = GG.verify_certificate(*G.koszul_config((1, 3, 3, 3, 3, 5)), bad, good["scale"])
    ok2 = all(r["verdict"] == "unresolved" and r["verify_violations"] > 0 for r in f1) and all(r["verdict"] == "unresolved" and r["verify_violations"] > 0 for r in f2) and pyfault > 0
    check("N2_gate_planted_faults", ok2, {"fault1_corrupted_certificate": [[r["verdict"], r["verify_violations"]] for r in f1],
                                           "fault2_gate_without_prodx_constraints_on_a_non_gradable_configuration": [[r["verdict"], r["verify_violations"]] for r in f2],
                                           "python_check_of_corrupted_certificate_violations": pyfault})


# ----------------------------------------------------------------------------------------------------------
def n3():
    f1 = load("gd_w3e_f1.json")
    stored = {r["id"]: r for r in f1["configurations"]}
    items = list(F.f1_configs())
    ids_ok = [m["id"] for m, _ in items] == [r["id"] for r in f1["configurations"]]
    classes = collections.defaultdict(list)
    for m, _ in items:
        p = m["params"]
        classes[F.f1_class(p["dx"], p["fy"], p["kd"])].append(m["id"])
    cons = all(len({(stored[i]["verdict_full_gate"], stored[i]["n_vars"], stored[i]["n_constraints"], stored[i]["in_class"]) for i in ids}) == 1 for ids in classes.values())
    if QUICK:
        step = len(items) // 12
        sample = items[::step][:12]
    else:
        sample = items
    res = GG.run_gate([(m["id"], r, c) for m, (r, c) in sample], threads=THREADS)
    mism = [m["id"] for (m, _), r in zip(sample, res) if (r["verdict"], r["n_vars"], r["n_constraints"], r["complete_repeat_free"]) !=
            (stored[m["id"]]["verdict_full_gate"], stored[m["id"]]["n_vars"], stored[m["id"]]["n_constraints"], stored[m["id"]]["complete_repeat_free"])]
    census_ok = True
    for m, (rows, cols) in sample[:6]:
        cen = F.census(rows, cols)
        census_ok &= cen["repeat_free_multiplicity_free"] == stored[m["id"]]["in_class"] and cen["n_jacobian"] == stored[m["id"]]["n_jacobian"] and cen["n_prodx"] == stored[m["id"]]["n_prodx"]
    tab = collections.Counter()
    for r in f1["configurations"]:
        v = r["sliced"]["verdict"] if r["verdict_full_gate"] == "NOT_GRADABLE" else r["verdict_full_gate"]
        tab[("in_class" if r["in_class"] else "outside_class") + ":" + v] += 1
    want = {"in_class:gradable": 1422, "in_class:gradable_after_slice": 510, "in_class:no_P_term": 159}
    tab_ok = all(tab.get(k) == v for k, v in want.items()) and dict(tab) == f1["verdicts_configurations"] and not any(k.startswith("in_class:NOT") for k in tab)
    none_koszul = not any(F.is_koszul_type(r, c) for _, (r, c) in items[:: max(1, len(items) // 20)])
    # duality: the transposed configuration (degrees d -> 6 - d; a 3-cycle of degree sums 12 tensor K_4(6 - d)) must get
    # the same verdict from the full gate, and from the sliced gate where the full gate fails
    dsample = sample[:2] if QUICK else sample[::199]
    dres = GG.run_gate([(m["id"], *F.dual(r, c)) for m, (r, c) in dsample], threads=THREADS)
    dual_mism = [m["id"] for (m, _), r in zip(dsample, dres) if (r["verdict"], r["n_vars"]) != (stored[m["id"]]["verdict_full_gate"], stored[m["id"]]["n_vars"])]
    dual_sliced = {}
    ng_ids = [m["id"] for m, _ in items if stored[m["id"]]["verdict_full_gate"] == "NOT_GRADABLE" and stored[m["id"]]["in_class"]]
    cfgd = dict(items_by_id(items))
    for i in (ng_ids[:1] if QUICK else ng_ids[::101]):
        dual_sliced[i] = SL.sliced_gate(*F.dual(*cfgd[i]))["verdict"]
    dual_ok = not dual_mism and all(v == "gradable_after_slice" for v in dual_sliced.values())
    ok = ids_ok and len(items) == 2380 and len(classes) == 440 and cons and not mism and census_ok and tab_ok and none_koszul and f1["exact_confirmation"]["all_NOT_GRADABLE"] and dual_ok
    check("N3_f1_family", ok, {"n_configurations": len(items), "n_classes": len(classes), "ids_match_stored": ids_ok, "classes_consistent": cons, "regated": len(sample), "mismatches": mism[:5],
                               "census_matches": census_ok, "verdict_table": dict(sorted(tab.items())), "no_in_class_configuration_left_non_gradable": tab_ok, "sample_not_koszul": none_koszul,
                               "exact_confirmation": f1["exact_confirmation"], "duality_full_gate_checked": len(dsample), "duality_mismatches": dual_mism, "duality_sliced_gate": dual_sliced})
    return f1, stored, dict(items_by_id(items))


def items_by_id(items):
    for m, rc in items:
        yield m["id"], rc


# ----------------------------------------------------------------------------------------------------------
def n4(f1, stored, cfg_of):
    with gzip.open(DATA / "gd_w3e_slice_certificates.json.gz", "rt") as fh:
        certs = json.load(fh)
    ids = sorted(certs, key=lambda i: stored[i]["n_vars"])
    todo = ids[:3] if QUICK else ids
    bad = []
    for i in todo:
        rows, cols = cfg_from_json(certs[i]["config"])
        same_cfg = set(rows) == set(cfg_of[i][0]) and set(cols) == set(cfg_of[i][1])
        chk = SL.verify_slice_certificate(rows, cols, certs[i]["certificate"])
        if not (chk["valid"] and same_cfg and stored[i]["verdict_full_gate"] == "NOT_GRADABLE" and stored[i]["sliced"]["verdict"] == "gradable_after_slice"):
            bad.append(i)
    # planted faults on the smallest certificate
    i0 = ids[0]
    rows, cols = cfg_from_json(certs[i0]["config"])
    S = System(rows, cols)
    S.build_equations()
    c0 = certs[i0]["certificate"]
    f_nu = json.loads(json.dumps(c0))
    f_nu["nu"][0][9] += 1
    f_forced = json.loads(json.dumps(c0))
    k = next(n for n, st in enumerate(f_forced["steps"]) if st[0] == "f")
    f_forced["steps"][k][13 + 0] += 1                      # wrong equation monomial
    f_piv = json.loads(json.dumps(c0))
    k = next(n for n, st in enumerate(f_piv["steps"]) if st[0] == "p")
    f_piv["steps"][k][10:19], f_piv["steps"][k][19:28] = f_piv["steps"][k][19:28], f_piv["steps"][k][10:19]   # pivot and source exchanged
    f_drop = json.loads(json.dumps(c0))
    f_drop["steps"] = []                                   # no slice at all: the grading must fail on the full system
    faults = {"corrupted_weight": not SL.verify_slice_certificate(rows, cols, f_nu, S)["valid"],
              "forced_zero_with_wrong_equation": not SL.verify_slice_certificate(rows, cols, f_forced, S)["valid"],
              "pivot_and_source_exchanged": not SL.verify_slice_certificate(rows, cols, f_piv, S)["valid"],
              "grading_without_the_slice": not SL.verify_slice_certificate(rows, cols, f_drop, S)["valid"]}
    detail = {"stored_certificates": len(certs), "verified": len(todo), "invalid": bad, "planted_faults_rejected": faults}
    ok = not bad and all(faults.values()) and len(certs) >= 80 and f1["all_slice_certificates_valid"]
    if not QUICK:
        # recompute the sliced gate of every configuration that fails the full gate
        import multiprocessing as mp
        from gd_nonkoszul_families import _sliced_worker
        ng = [r["id"] for r in f1["configurations"] if r["verdict_full_gate"] == "NOT_GRADABLE"]
        with mp.Pool(THREADS) as pool:
            out = dict((res["id"], res) for res, _ in pool.imap_unordered(_sliced_worker, [(i, *cfg_of[i], False) for i in ng], chunksize=4))
        mism = [i for i in ng if (out[i]["verdict"], out[i].get("certificate_sha256")) != (stored[i]["sliced"]["verdict"], stored[i]["sliced"].get("certificate_sha256"))]
        notv = [i for i in ng if out[i]["verdict"] == "gradable_after_slice" and not out[i].get("certificate_valid")]
        detail.update({"recomputed": len(ng), "recomputed_mismatches": mism[:5], "recomputed_invalid": notv[:5],
                       "recomputed_verdicts": dict(collections.Counter(("in_class:" if stored[i]["in_class"] else "outside_class:") + out[i]["verdict"] for i in ng))})
        ok = ok and not mism and not notv
    check("N4_sliced_gate_certificates", ok, detail)


# ----------------------------------------------------------------------------------------------------------
def n5():
    tc = load("gd_w3e_torsion_certificates.json")
    ids = sorted(tc)[:1] if QUICK else sorted(tc)
    res, ok = {}, True
    for i in ids:
        rows, cols = cfg_from_json(tc[i]["config"])
        S = System(rows, cols)
        S.build_equations()
        valid, m = GG.verify_torsion_certificate(rows, cols, tc[i]["certificate"], S)
        bad = json.loads(json.dumps(tc[i]["certificate"]))
        bad["rows"][0][0] += 1
        fault_rejected = not GG.verify_torsion_certificate(rows, cols, bad, S)[0]
        res[i] = {"valid": valid, "m": m, "n_rows": len(tc[i]["certificate"]["rows"]), "corrupted_multiplier_rejected": fault_rejected}
        ok &= valid and m == 6 and fault_rejected
    check("N5_torsion_certificates", ok and len(tc) == 3, {"certificates": res, "stored": len(tc)})


# ----------------------------------------------------------------------------------------------------------
def n6():
    ns = load("gd_w3e_nsym.json")
    live = {}
    ok = True
    for nsym, rmax in ((2, 3), (3, 6)) + (() if QUICK else ((4, 12),)):
        summ, cfgs = F.enum_nsym(nsym, rmax, threads=THREADS)
        cls = F.canonical_classes(cfgs, nsym, use_dual=False)
        kz, c3 = F.koszul_keys(nsym), F.cycle3_tensor_keys(nsym)
        other = sum(1 for k in cls if k not in kz and k not in c3)
        st = ns["n"][str(nsym)]
        live[str(nsym)] = {"rmax": rmax, "nodes": summ["nodes"], "classes": len(cls), "other": other}
        ok &= summ["nodes"] == st["summary"]["nodes"] and len(cls) == st["classes"] and other == 0 and st["other"] == 0 and st["complete"]
    st4 = ns["n"]["4"]
    ok &= st4["other"] == 0 and st4["complete"] and st4["by_rank_and_kind"] == {"rank12_cycle3_tensor_koszul": 198, "rank8_koszul": 20}
    ok &= ns["n"]["3"]["by_rank_and_kind"] == {"rank4_koszul": 14, "rank6_cycle3_tensor_koszul": 110} and ns["n"]["2"]["by_rank_and_kind"] == {"rank2_koszul": 9, "rank3_cycle3_tensor_koszul": 44}
    five = ns["n"]["5"]["runs"]
    five_ok = all(r["complete"] and r["all_koszul"] and r["wcases_closed_form"] and r["configurations_by_rank"] == {"16": 126} for r in five.values())
    top5 = max((int(k) for k in five), default=0)
    ok &= five_ok and top5 >= 19
    detail = {"live": live, "stored_n4": st4["by_rank_and_kind"], "five_symbols_complete_rank_bounds": sorted(int(k) for k in five), "five_symbols_only_koszul": five_ok,
              "five_symbol_nodes": {k: r["summary"]["nodes"] for k, r in sorted(five.items())}}
    # planted fault: the enumerator with a wrong pruning rule loses the 3-cycles
    txt = F.run_enum(["msets", 3, 2, "--nsym=2", "--orbits=1", "--branch=2", "--fault=1"])
    lost = G.parse_enum_output(txt)["summary"]["unique_raw"]
    detail["fault1_budget_too_small_n2_rmax3_raw_configurations"] = lost
    ok &= lost < ns["n"]["2"]["raw_configurations"]
    if not QUICK:
        # node-for-node identity with the Wave 3d enumerator at the defaults, and a live 5-symbol run
        import subprocess
        ssbin = GG.build(HERE / "src" / "gd_enum_ss.cpp", HERE / ".build_cache" / "gd_enum_ss")
        same = {}
        for rmax, br in ((19, 0), (19, 2), (20, 2)):
            a = subprocess.run([str(ssbin), "msets", str(rmax), str(THREADS), "--orbits=1", "--ss=1", f"--branch={br}"], capture_output=True, text=True).stdout
            b = F.run_enum(["msets", rmax, THREADS, "--orbits=1", "--ss=1", f"--branch={br}"])
            sa, sb = G.parse_enum_output(a), G.parse_enum_output(b)
            same[f"rmax{rmax}_branch{br}"] = [sa["summary"]["nodes"], sb["summary"]["nodes"], sa["prune"] == sb["prune"], sorted(map(str, sa["configs"])) == sorted(map(str, sb["configs"]))]
            ok &= sa["summary"]["nodes"] == sb["summary"]["nodes"] and sa["prune"] == sb["prune"] and sorted(map(str, sa["configs"])) == sorted(map(str, sb["configs"]))
        detail["identity_with_gd_enum_ss"] = same
        s5, c5 = F.enum_nsym(5, 16, threads=THREADS)
        detail["five_symbols_rmax16_live"] = {"nodes": s5["nodes"], "configs": len(c5), "all_koszul": all(F.is_koszul_n(r, c, 5) for r, c in c5)}
        ok &= len(c5) == 126 and detail["five_symbols_rmax16_live"]["all_koszul"] and ("16" not in five or five["16"]["summary"]["nodes"] == s5["nodes"])
        # node cap: a capped run must say so
        txt = F.run_enum(["msets", 12, THREADS, "--nsym=4", "--orbits=1", "--branch=2", "--maxnodes=50"])
        capped = G.parse_enum_output(txt)["summary"]["capped_cases"]
        detail["capped_cases_with_maxnodes_50"] = capped
        ok &= capped > 0
    check("N6_nsym_classification", ok, detail)


# ----------------------------------------------------------------------------------------------------------
def n7():
    f3 = load("gd_w3e_f3.json")
    a = f3["a_two_biplanes"]
    ok = a["n_shifts_modulo_stabiliser"] == 50 and a["classes_reached"] == 35 and a["shifts_not_a_wave3c_extension"] == 0 and a["reached_by_min_size_of_U"] == {"2": 15, "3": 20}
    c = f3["c_biplane_plus_koszul"]
    b = f3.get("b_three_biplanes", {"n_configurations": 0, "verdicts": {}, "configurations": []})
    blind_verdicts = {"gradable", "no_P_term", "gradable_after_slice"}
    ok &= set(c["verdicts"]) <= blind_verdicts and set(b["verdicts"]) <= blind_verdicts and c["n_configurations"] > 0
    ok &= all(r["in_class"] and r["P_cell_everywhere"] for r in c["configurations"]) and all(r["in_class"] and r["P_cell_everywhere"] for r in b["configurations"])
    # rebuild stored unions and re-gate them
    B = G.biplane_config()
    todo = c["configurations"][:2] if QUICK else c["configurations"][::7]
    cfgs = []
    for r in todo:
        d, tau = tuple(r["params"]["d"]), (r["params"]["tau"][0], tuple(r["params"]["tau"][1]))
        rows, cols = F.union(B, F.shift(G.koszul_config(d), tau))
        cfgs.append((r["id"], rows, cols))
    tb = b["configurations"][:1] if QUICK else b["configurations"][::11]
    for r in tb:
        t1, t2 = (r["params"]["tau1"][0], tuple(r["params"]["tau1"][1])), (r["params"]["tau2"][0], tuple(r["params"]["tau2"][1]))
        cfgs.append((r["id"], *F.union(B, F.shift(B, t1), F.shift(B, t2))))
    res = GG.run_gate(cfgs, threads=THREADS)
    st = {r["id"]: r for r in c["configurations"] + b["configurations"]}
    mism = [i for (i, rows, cols), r in zip(cfgs, res) if r["verdict"] != st[i]["verdict_full_gate"] or r["n_vars"] != st[i]["n_vars"] or not F.valid_union((rows, cols))]
    ok &= not mism
    detail = {"two_biplanes": a, "biplane_plus_koszul": {k: v for k, v in c.items() if k != "configurations"}, "three_biplanes": {k: v for k, v in b.items() if k != "configurations"},
              "rebuilt_and_regated": len(cfgs), "mismatches": mism}
    if not QUICK:
        taus = F.pair_extensions(B, B)
        detail["two_biplanes_live_shifts"] = len(taus)
        ok &= len(taus) == a["n_shifts"]
    # planted fault: a shift that is not admissible must be rejected by the union test
    bad_tau = (1, F.e_vec(0, 1))
    detail["fault_power_cell_shift_rejected"] = not F.valid_union(B, F.shift(B, bad_tau))
    ok &= detail["fault_power_cell_shift_rejected"]
    check("N7_f3_block_configurations", ok, detail)


# ----------------------------------------------------------------------------------------------------------
def n8():
    f4 = load("gd_w3e_f4.json")
    pos = [s for s in f4["searches"] if s["kind"] == "positive_control"]
    rec = [bool(s["n_found"] >= 1 and any(f["invariant_sha"] == s["expect"] for f in s["found"])) for s in pos]
    others = [s for s in f4["searches"] if s["kind"] != "positive_control"]
    bip = [s for s in others if s["kind"] == "biplane_seed" and not s["capped"]]
    # every COMPLETE search from the biplane plus one prodx partner column finds exactly the rank-32 extension (and it is
    # not a Koszul configuration); capped searches are not used
    bip_ok = len(bip) >= 2 and all(s["n_found"] == 1 and s["found"][0]["rank"] == 32 and not s["found"][0]["is_koszul"] for s in bip)
    detail = {"positive_controls": {s["name"]: {"nodes": s["nodes"], "capped": s["capped"], "recovered": r} for s, r in zip(pos, rec)},
              "complete_biplane_seed_searches": {s["name"]: s["nodes"] for s in bip}, "complete_biplane_seed_searches_find_only_the_rank32_extension": bip_ok,
              "exploratory": {s["name"]: {"nodes": s["nodes"], "capped": s["capped"], "found": s["n_found"], "ranks": sorted({f["rank"] for f in s["found"]})} for s in others},
              "non_koszul_found": {k: v for k, v in f4["non_koszul_found"].items() if k != "configurations"}}
    ok = len(pos) >= 3 and all(rec) and bip_ok and all(("capped" in s) for s in f4["searches"])
    nk = f4["non_koszul_found"]
    if nk.get("n_configurations"):
        ok &= set(nk["verdicts"]) <= {"gradable", "no_P_term", "gradable_after_slice"}
    if not QUICK:
        from gd_nonkoszul_families import state_go
        s = pos[0]
        # rerun the first positive control (same seed construction as the driver)
        import random
        rng = random.Random(20270101)
        rows, cols = F.f1_config((1, 1, 4), (4, 1, 1), (2, 2, 2, 2))
        rr, cc = list(rows), list(cols)
        rng.shuffle(rr)
        rng.shuffle(cc)
        res, cfgs = state_go(48, rr[3:], cc[3:], f4["maxnodes"])
        detail["positive_control_rerun"] = {"nodes": res["nodes"], "found": len(cfgs), "same_nodes": res["nodes"] == s["nodes"]}
        ok &= len(cfgs) >= 1 and res["nodes"] == s["nodes"]
    check("N8_f4_seeded_searches", ok, detail)


# ----------------------------------------------------------------------------------------------------------
def n9():
    ctl = load("gd_w3e_controls.json")
    objs = ctl["objects"]
    ok = ctl["all_blind"] and len(objs) >= 10
    ok &= all(e["AB_eq_BA_eq_F"] and e["types_match"] and e["first_order_psi_deformable"] and e["lam"] == 0 and e["KL_support"] == 0 for o in objs for e in o["primes"].values())
    kinds = collections.Counter(o["type_verdict"] for o in objs)
    ext = sorted({e["ext1_dim"] for o in objs for e in o["primes"].values()})
    detail = {"n_objects": len(objs), "by_type_verdict": dict(kinds), "all_first_order_deformable_and_lam_zero": bool(ok), "ext1_dimensions": ext}
    try:
        import gdtensor as T
        from dwork_kl import Fp, check_mf, dwork_F
        psi = Fraction(5, 3)
        o = next(o for o in objs if o["type_verdict"] == "gradable_after_slice")
        f1 = {r["id"]: r for r in load("gd_w3e_f1.json")["configurations"]}
        pr = f1[o["id"]]["params"]
        split = {(int(k) if k != "cycle" else k): v for k, v in o["split"].items()}
        A, B, rows, cols, used = T.tensor_solution(61, tuple(pr["dx"]), tuple(pr["fy"]), tuple(pr["kd"]), 5, 3, split)
        R = Fp(61)
        Fpsi = dwork_F(R, psi)
        mf = check_mf(R, A, B, Fpsi)[0]
        # planted fault: one coefficient changed
        i, j = next((i, j) for i in range(len(A)) for j in range(len(A)) if A[i][j])
        m = next(iter(A[i][j]))
        A[i][j][m] = (A[i][j][m] + 1) % 61
        mf_bad = check_mf(R, A, B, Fpsi)[0]
        detail["live"] = {"id": o["id"], "AB_eq_BA_eq_F": bool(mf), "corrupted_entry_rejected": not mf_bad}
        ok &= mf and not mf_bad
        if not QUICK:
            n_live = 0
            for o in objs[::5]:
                pr = f1[o["id"]]["params"]
                split = {(int(k) if k != "cycle" else k): v for k, v in o["split"].items()}
                for p in (61, 73):
                    A, B, rows, cols, used = T.tensor_solution(p, tuple(pr["dx"]), tuple(pr["fy"]), tuple(pr["kd"]), 5, 3, split)
                    an = T.analyse(p, A, B, rows, cols, psi)
                    st = o["primes"][str(p)]
                    ok &= all(an[k] == st[k] for k in ("AB_eq_BA_eq_F", "types_match", "first_order_psi_deformable", "tangent_dim", "gauge_orbit_dim", "lam", "KL_support"))
                    n_live += 1
            detail["recomputed_objects"] = n_live
    except ImportError as e:
        detail["live"] = f"skipped: {e}"
    check("N9_coefficient_controls", ok, detail)


def main():
    n1_n2()
    f1, stored, cfg_of = n3()
    n4(f1, stored, cfg_of)
    n5()
    n6()
    n7()
    n8()
    n9()
    allp = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": bool(allp), "mode": "quick" if QUICK else "full", "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_nonkoszul_w3e.json").write_text(json.dumps(rec, indent=1))
    if not QUICK:
        (HERE / "receipts" / "verify_gd_nonkoszul_w3e_full.json").write_text(json.dumps(rec, indent=1))
    print(("ALL PASSED" if allp else "SOME CHECKS FAILED") + f" ({rec['elapsed_s']}s, {rec['mode']} mode, {len(CHECKS)} checks)")
    return 0 if allp else 1


if __name__ == "__main__":
    sys.exit(main())
