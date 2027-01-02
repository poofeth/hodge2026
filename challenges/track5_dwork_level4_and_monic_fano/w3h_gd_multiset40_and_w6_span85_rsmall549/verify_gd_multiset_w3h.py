#!/usr/bin/env python3
"""verify_gd_multiset_w3h.py: verifier of Wave 3h Thread 2h, Task 1 (Hypothesis H2: G_D-equivariant matrix
factorisations of the Dwork sextic F_psi = sum x_j^6 - 6 psi x_0 ... x_5).

  M1  the multiset enumerator src/gd_ms_enum.cpp in set mode (--maxmult=1, no floors, no deficiency bound)
      reproduces the Wave 3g enumerator src/gd_ra_enum.cpp node for node (root seeds at rank bound 31: 52116 nodes;
      forty repeat seeds at rank bound 32: 850487 nodes, identical RESULT lines); with the floors of Corollary 28b
      the same configurations are found in fewer nodes (root seeds at 31: 35308; the forty repeat seeds: 23702),
      and with the slot bound as well in fewer still (34354; the sample below 23702)
  M2  small symbol sets: double-row seeds in two symbols at rank bound 4 give 169 classes, equal to an independent
      brute force; in three symbols at rank bound 8 the runs with and without the level rules give the same 1424
      classes (the level rules prune but never lose); four symbols at rank bound 16: 9455 classes (stored record,
      live in full mode)
  M3  six symbols: the 38760 double-row seeds at rank bounds 32, 36, 38 (and 40, stored; live in full mode) return
      exactly one configuration, the doubled biplane (the fold of K(3^6)), and its 768 superset seeds at rank bound
      40 return nothing: Theorem 37 (every multiset RA-configuration of rank <= 40 with a type of multiplicity two
      is the doubled biplane)
  M4  planted faults of the enumerator (lowest candidate only; strict doubling bound; wrong nested rank set; floors
      one power too strong) each lose the doubled biplane at rank bound 32; in three symbols the first fault changes
      the class count
  M5  the doubled biplane: Theorem 28 with multiplicities and the floors hold on it, it has no Jacobian and no prodx
      cell, the Wave 3c gate reports 64 diagonal P equations without term (no factorisation with psi != 0 exists);
      the stored gate record of the 38 known classes (biplane, 34 in-class classes of rank 32, the two repeat
      classes of rank 32, the doubled biplane): 27 gradable, 11 without P term, none isolated; three recomputed live
  M6  repeat-allowing configurations: the 1260 repeat seeds with floors at rank bounds 35..40 (stored digests; 39 live
      in full mode; 40 on the node with the split runner, 1891 result lines, 2.45e9 nodes) return exactly K(1,3^5) and
      K(2,3^5); the Wave 3g binary without floors at rank bound 39 (node record, 1.47e9 nodes) agrees; rank bounds
      above 40 and the superset seeds at 42 are read if present
  M7  in-class configurations from the 210 root seeds (no repeats, floors) at rank bounds 32, 36 and 40..44 and the
      superset seeds of the 35 connected classes of rank <= 32 at rank bound 44 (stored digests, 32 live in full
      mode): the classes found and their ranks
  M8  gates on every configuration class met in the windows: P cell in every generator, Wave 3c gate, sliced gate;
      the list of isolated configurations; the homotopy gate of Theorem 23 on the explicit rank-48 objects at
      psi = 5/3 over F_61 and F_73 (stored record; two objects live at p = 61), the control (Kummer biplane at
      psi = 0 is not null-homotopic) and the planted fault (a corrupted entry is detected)

Options: --quick, --threads=N, --only=M1,M3.  Receipt: receipts/verify_gd_multiset_w3h.json (+ _quick / _full copy).
Exit code 0 iff every check passes.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
import gdrep as G  # noqa: E402
import gdmulti as MU  # noqa: E402
import gdtypes as GT  # noqa: E402
import gdgate as GG  # noqa: E402
import gd_ms_seeds as SEEDS  # noqa: E402
import gd_ms_collect as COL  # noqa: E402

QUICK = "--quick" in sys.argv
THREADS = int(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--threads=")), "6"))
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")), None)
CHECKS = {}
T0 = time.time()
SCR = HERE / "scratch" / "verify_ms"


def record(name, passed, detail):
    CHECKS[name] = {"passed": bool(passed), "detail": detail}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1200]}", flush=True)


def build(src, name):
    binp = HERE / ".build_cache" / name
    srcp = HERE / "src" / src
    if binp.exists() and binp.stat().st_mtime >= srcp.stat().st_mtime:
        return binp
    binp.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    tmp = binp.with_suffix(f".tmp{os.getpid()}")
    subprocess.run([cxx, "-std=c++20", "-O3", "-pthread", str(srcp), "-o", str(tmp)], check=True)
    tmp.replace(binp)
    return binp


def run_enum(binp, seedfile, threads, opts, logname):
    SCR.mkdir(parents=True, exist_ok=True)
    log = SCR / logname
    with open(log, "w") as f:
        subprocess.run([str(binp), str(seedfile), str(threads)] + opts, stdout=f, stderr=subprocess.DEVNULL, check=True)
    return log


def summary_of(log):
    for line in Path(log).read_text().splitlines()[::-1]:
        if line.startswith("SUMMARY"):
            return {k: (int(v) if v.lstrip("-").isdigit() else v) for k, v in (x.split("=", 1) for x in line.split()[1:])}
    return None


def results_of(log):
    return sorted(l for l in Path(log).read_text().splitlines() if l.startswith("RESULT"))


def cfgs_of(log, ns=6):
    out = set()
    for l in Path(log).read_text().splitlines():
        if l.startswith("SEEDCFG"):
            r, c = G.parse_cfg(l)
            out.add(MU.canonical_form(r, c, range(ns)))
    return out


def seedfile(kind, ns, rmax):
    SCR.mkdir(parents=True, exist_ok=True)
    p = SCR / f"{kind}_n{ns}_r{rmax}.txt"
    gen = {"double": SEEDS.double_seeds, "root": SEEDS.root_seeds, "repeat": SEEDS.repeat_seeds}[kind]
    p.write_text("\n".join(gen(ns, rmax)) + "\n")
    return p


def load_runs():
    return json.loads((HERE / "data" / "gd_w3h_ms_runs.json").read_text())


def gbound_of(run):
    """the deficiency-bound option of a stored run: the SUMMARY line of the log (absent in the logs of the first
    binary, which had no such bound: option 0); split runs of the node chains were made with the default 2"""
    opts = (run or {}).get("options") or {}
    if "gbound" in opts:
        return [f"--gbound={opts['gbound']}"]
    if str(opts.get("split", "0")) == "1":
        return ["--gbound=2"]
    return ["--gbound=0"]


# ----------------------------------------------------------------------------------------------------------
def m1_regression():
    ms = build("gd_ms_enum.cpp", "gd_ms_enum")
    ra = build("gd_ra_enum.cpp", "gd_ra_enum")
    root31 = seedfile("root", 6, 31)
    l1 = run_enum(ms, root31, THREADS, ["--maxmult=1", "--dbl=0", "--gbound=0"], "m1_ms_root31.log")
    l2 = run_enum(ra, root31, THREADS, [], "m1_ra_root31.log")
    l3 = run_enum(ms, root31, THREADS, ["--maxmult=1", "--dbl=1", "--gbound=0"], "m1_ms_root31_dbl.log")
    l3b = run_enum(ms, root31, THREADS, ["--maxmult=1", "--dbl=1"], "m1_ms_root31_dbl_g2.log")
    s1, s2, s3, s3b = summary_of(l1), summary_of(l2), summary_of(l3), summary_of(l3b)
    same_results = results_of(l1) == results_of(l2)
    rep = seedfile("repeat", 6, 32)
    blocks = [b + "END\n" for b in rep.read_text().split("END\n") if b.strip()]
    sample = SCR / "repeat_n6_r32_s40.txt"
    sample.write_text("".join(blocks[:40]))
    l4 = run_enum(ms, sample, THREADS, ["--maxmult=1", "--dbl=0", "--gbound=0"], "m1_ms_rep40.log")
    l5 = run_enum(ra, sample, THREADS, [], "m1_ra_rep40.log")
    l6 = run_enum(ms, sample, THREADS, ["--maxmult=1", "--dbl=1", "--gbound=0"], "m1_ms_rep40_dbl.log")
    l6b = run_enum(ms, sample, THREADS, ["--maxmult=1", "--dbl=1"], "m1_ms_rep40_dbl_g2.log")
    s4, s5, s6, s6b = summary_of(l4), summary_of(l5), summary_of(l6), summary_of(l6b)
    same_rep = results_of(l4) == results_of(l5)
    ok = (s1["nodes"] == s2["nodes"] == 52116 and s1["found"] == s2["found"] == 1 and same_results and s3["nodes"] == 35308 and cfgs_of(l3) == cfgs_of(l1)
          and s3b["nodes"] == 34354 and cfgs_of(l3b) == cfgs_of(l1)
          and s4["nodes"] == s5["nodes"] == 850487 and same_rep and s6["nodes"] == 23702 and cfgs_of(l6) == cfgs_of(l4) and s6b["nodes"] < s6["nodes"] and cfgs_of(l6b) == cfgs_of(l4))
    return ok, {"root31": {"ms_set_no_bounds": s1["nodes"], "ra": s2["nodes"], "ms_floors": s3["nodes"], "ms_floors_and_slot_bound": s3b["nodes"], "identical_result_lines": same_results, "found": s1["found"]},
                "repeat40": {"ms_set_no_bounds": s4["nodes"], "ra": s5["nodes"], "ms_floors": s6["nodes"], "ms_floors_and_slot_bound": s6b["nodes"], "identical_result_lines": same_rep, "found": s4["found"]}}


def m2_small():
    ms = build("gd_ms_enum.cpp", "gd_ms_enum")
    d2 = seedfile("double", 2, 4)
    l = run_enum(ms, d2, THREADS, [], "m2_double_n2_r4.log")
    kn = {}
    dg2 = COL.digest(l, 2, kn)
    # independent brute force (scratch/ms_bruteforce_n2.py logic inlined)
    Z = G.ZERO
    classes, raw = set(), 0
    import itertools
    for d1 in range(1, 6):
        for d2_ in range(d1, 6):
            for d3 in range(1, 6):
                for d4 in range(d3, 6):
                    cols = [G.add_e(Z, 0, -d1), G.add_e(Z, 0, -d2_), G.add_e(Z, 1, -d3), G.add_e(Z, 1, -d4)]
                    for perm in itertools.permutations(range(2)):
                        rows = [Z, Z]
                        for a in range(2):
                            da, db = [d1, d2_][a], [d3, d4][perm[a]]
                            rows.append(G.add_e(G.add_e(Z, 0, -da), 1, 6 - db))
                        if G.is_ra_configuration(rows, cols, range(2)):
                            raw += 1
                            classes.add(MU.canonical_form(rows, cols, syms=range(2)))
    enum_classes = cfgs_of(l, 2)
    d3 = seedfile("double", 3, 8)
    la = run_enum(ms, d3, THREADS, [], "m2_double_n3_r8.log")
    lb = run_enum(ms, d3, THREADS, ["--levels=0"], "m2_double_n3_r8_nolev.log")
    ca, cb = cfgs_of(la, 3), cfgs_of(lb, 3)
    sa, sb = summary_of(la), summary_of(lb)
    runs = load_runs()
    r4 = runs.get("double_n4_r16", {})
    n4 = {"stored": {k: r4.get(k) for k in ("complete", "seeds", "nodes", "n_classes")}}
    if not QUICK:
        d4 = seedfile("double", 4, 16)
        lc = run_enum(ms, d4, THREADS, gbound_of(r4), "m2_double_n4_r16.log")
        n4["live"] = {"nodes": summary_of(lc)["nodes"], "n_classes": len(cfgs_of(lc, 4))}
        n4["agrees"] = n4["live"]["nodes"] == r4.get("nodes") and n4["live"]["n_classes"] == r4.get("n_classes")
    ok = (dg2["n_classes"] == 169 == len(classes) and enum_classes == classes and len(ca) == len(cb) == 1424 and ca == cb and sa["nodes"] < sb["nodes"]
          and r4.get("complete") and r4.get("n_classes") == 9455 and n4.get("agrees", True))
    return ok, {"two_symbols": {"enumerator_classes": dg2["n_classes"], "brute_force_raw": raw, "brute_force_classes": len(classes), "equal_sets": enum_classes == classes},
                "three_symbols": {"classes_with_rules": len(ca), "classes_without_level_rules": len(cb), "equal_sets": ca == cb, "nodes": [sa["nodes"], sb["nodes"]]},
                "four_symbols": n4}


def m3_six_symbols():
    ms = build("gd_ms_enum.cpp", "gd_ms_enum")
    dbl_key = MU.canonical_form(*MU.doubled_biplane())
    live = {}
    runs0 = load_runs()
    for r in ((32, 36) if QUICK else (32, 36, 38, 40)):
        s = seedfile("double", 6, r)
        l = run_enum(ms, s, THREADS, gbound_of(runs0.get(f"double_n6_r{r}")), f"m3_double_n6_r{r}.log")
        sm = summary_of(l)
        c = cfgs_of(l)
        live[r] = {"nodes": sm["nodes"], "found": sm["found"], "capped": sm["capped"], "only_doubled_biplane": c == {dbl_key}}
    runs = load_runs()
    stored = {r: {k: runs.get(f"double_n6_r{r}", {}).get(k) for k in ("complete", "nodes", "raw_found", "names", "results_sha256")} for r in (32, 36, 38, 40)}
    # superset seeds of the doubled biplane at rank bound 40
    cfg = SCR / "doubled_biplane.cfg"
    cfg.write_text(MU.cfg_line(*MU.doubled_biplane()) + "\n")
    sup = SCR / "msuperset_dbl_r40.txt"
    rows, cols = MU.doubled_biplane()
    sup.write_text("\n".join(SEEDS.superset_seeds(rows, cols, 40, "c0", 2)) + "\n")
    l = run_enum(ms, sup, THREADS, [], "m3_msuperset_dbl_r40.log")
    ss = summary_of(l)
    stored_ok = all(stored[r]["complete"] and stored[r]["raw_found"] == 1 and stored[r]["names"] == {"doubled biplane": 1} for r in (32, 36, 38, 40))
    live_ok = all(v["found"] == 1 and v["capped"] == 0 and v["only_doubled_biplane"] for v in live.values())
    nodes_match = all(live[r]["nodes"] == stored[r]["nodes"] for r in live)
    ok = stored_ok and live_ok and nodes_match and ss["seeds"] == 768 and ss["found"] == 0 and ss["capped"] == 0
    return ok, {"live": live, "stored": stored, "live_nodes_equal_stored": nodes_match, "superset_seeds_r40": ss,
                "theorem_37": "every multiset RA-configuration of rank <= 40 with a type of multiplicity two is the doubled biplane"}


def m4_faults():
    ms = build("gd_ms_enum.cpp", "gd_ms_enum")
    s = seedfile("double", 6, 32)
    out = {}
    for f in (1, 2, 4, 8):
        l = run_enum(ms, s, THREADS, [f"--fault={f}"], f"m4_fault{f}.log")
        out[f"fault_{f}_found"] = summary_of(l)["found"]
    d3 = seedfile("double", 3, 8)
    l = run_enum(ms, d3, THREADS, ["--fault=1"], "m4_n3_fault1.log")
    out["three_symbols_fault_1_found"] = summary_of(l)["found"]
    ok = all(out[f"fault_{f}_found"] == 0 for f in (1, 2, 4, 8)) and out["three_symbols_fault_1_found"] not in (0, 1615)
    return ok, out


def m5_doubled_biplane_and_gates():
    rows, cols = MU.doubled_biplane()
    lt = MU.check_level_theorem(rows, cols)
    rd, cd = Counter(rows), Counter(cols)
    everywhere = GT.has_prodx_everywhere(dict(rd), dict(cd))[0]
    g = GG.python_gate(rows, cols)
    desc = MU.describe(rows, cols)
    gates = json.loads((HERE / "data" / "gd_w3h_gates_known.json").read_text())
    summ = gates["summary"]
    # three live recomputations
    import gd_w3h_gates as GW
    live = []
    for it in gates["items"][:2] + gates["items"][-1:]:
        r2, c2 = G.parse_cfg(it["rep"])
        v = GW.gate_one(r2, c2)
        live.append({"rank": it["rank"], "stored": it["verdict"], "live": v["verdict"]})
    ok = (lt["ok"] and set(lt["profiles"].values()) == {(16, 16)} and not everywhere and g["verdict"] == "no_P_term" and g["unsat_psi"] == 64 and desc["max_mult"] == 2
          and desc["rank"] == 32 and summ["n"] == 38 and summ["verdicts"] == {"no_P_term": 11, "gradable": 27} and summ["isolated"] == [] and all(x["stored"] == x["live"] for x in live))
    return ok, {"doubled_biplane": {"describe": desc, "theorem28_floors": lt["ok"], "profiles": sorted(set(lt["profiles"].values())), "P_cell_in_every_generator": everywhere,
                                    "gate_w3c": {k: g[k] for k in ("n_vars", "n_eqs", "unsat_one", "unsat_psi", "verdict")}},
                "known_classes_gate_record": summ, "live_recomputed": live}


def m6_repeat():
    runs = load_runs()
    kos = {"K(1,3,3,3,3,3)": 1, "K(2,3,3,3,3,3)": 1}
    table = {}
    for r in (35, 36, 37, 38, 39, 40, 41, 42):
        d = runs.get(f"repeat_n6_r{r}_set_dbl")
        table[r] = None if d is None else {k: d.get(k) for k in ("complete", "seeds", "nodes", "raw_found", "names", "heaviest")}
    w3g = runs.get("w3g_nofloor_repeat_n6_r39", {})
    sup = runs.get("superset_repeat_r42")
    live = None
    if not QUICK:
        ms = build("gd_ms_enum.cpp", "gd_ms_enum")
        s = seedfile("repeat", 6, 39)
        l = run_enum(ms, s, THREADS, ["--maxmult=1", "--dbl=1"] + gbound_of(runs.get("repeat_n6_r39_set_dbl")), "m6_repeat_r39.log")
        live = {"nodes": summary_of(l)["nodes"], "found": summary_of(l)["found"], "equals_stored": summary_of(l)["nodes"] == table[39]["nodes"]}
    present = [r for r in table if table[r]]
    # a split run (node chain) has one RESULT line per original seed completed under the cap plus one per sub-seed;
    # its digest carries "split": "1" in the options and at least 1260 result lines
    def seeds_ok(d):
        return d["seeds"] == 1260 or (str((d.get("options") or {}).get("split", "0")) == "1" and d["seeds"] >= 1260)
    for r in present:
        table[r]["options"] = runs[f"repeat_n6_r{r}_set_dbl"].get("options")
    ok = (all(table[r] and table[r]["complete"] and seeds_ok(table[r]) and table[r]["names"] == kos for r in present) and set(present) >= {35, 36, 37, 38, 39, 40} and table[40]["nodes"] > 2_000_000_000 and table[40]["seeds"] == 1891
          and w3g.get("complete") and w3g.get("names") == kos and (live is None or live["equals_stored"]) and (sup is None or (sup["complete"] and sup["raw_found"] == 0)))
    return ok, {"by_rank_bound": table, "w3g_binary_without_floors_r39": {k: w3g.get(k) for k in ("complete", "nodes", "names")}, "superset_r42": sup and {k: sup.get(k) for k in ("complete", "seeds", "nodes", "raw_found")},
                "live_r39": live, "rank_bounds_present": present}


def m7_inclass():
    runs = load_runs()
    table = {}
    for r in (32, 36, 40, 41, 42, 43, 44):
        d = runs.get(f"root_n6_r{r}_inclass")
        table[r] = None if d is None else {k: d.get(k) for k in ("complete", "seeds", "nodes", "raw_found", "classes_by_rank", "names", "heaviest")}
    sup = runs.get("superset_inclass_r44")
    w3g = runs.get("w3g_nofloor_root_n6_r38")
    live = None
    if not QUICK:
        ms = build("gd_ms_enum.cpp", "gd_ms_enum")
        s = seedfile("root", 6, 32)
        l = run_enum(ms, s, THREADS, ["--maxmult=1", "--norepeat=1", "--dbl=1"] + gbound_of(runs.get("root_n6_r32_inclass")), "m7_root_r32.log")
        live = {"nodes": summary_of(l)["nodes"], "found": summary_of(l)["found"], "equals_stored": summary_of(l)["nodes"] == table[32]["nodes"]}
    present = [r for r in table if table[r]]
    base_ok = all(table[r]["complete"] and table[r]["seeds"] == 210 for r in present) and table[32] and table[36] and table[32]["classes_by_rank"] == {"16": 1, "32": 34} == table[36]["classes_by_rank"]
    # the Wave 3g binary without floors from the root seeds at rank bound 38 (set mode, repeats allowed): the same
    # 226 raw configurations as at rank bound 32 (biplane, 34 K(d) including the two with repeats, two folded 4-cycles)
    w3g_ok = w3g is not None and w3g["complete"] and w3g["raw_found"] == 226 and w3g["classes_by_rank"] == {"16": 1, "32": 36} and not w3g.get("unknown_reps")
    ok = base_ok and (live is None or live["equals_stored"]) and (sup is None or sup["complete"]) and w3g_ok
    return ok, {"by_rank_bound": table, "superset_r44": sup and {k: sup.get(k) for k in ("complete", "seeds", "nodes", "raw_found", "classes_by_rank", "names")},
                "w3g_binary_without_floors_r38": w3g and {k: w3g.get(k) for k in ("complete", "nodes", "classes_by_rank", "names")}, "live_r32": live, "rank_bounds_present": present}


def m8_gates_and_homotopy():
    gates_all = HERE / "data" / "gd_w3h_gates_windows.json"
    gw = json.loads(gates_all.read_text()) if gates_all.exists() else None
    hom = json.loads((HERE / "data" / "gd_w3h_homotopy.json").read_text())
    hs = hom["summary"]
    # live: two objects at p = 61
    import gd_w3h_homotopy as HO
    live = []
    for name, dx, fy, kd, sp in HO.candidate_objects(quick=True)[:2]:
        live.append(HO.run_object(name, dx, fy, kd, sp, 61))
    live_ok = all(r.get("blind_by_theorem_23") for r in live)
    # the gates on the 81 object configurations: 59 gradable, 22 not gradable at the type level but gradable after
    # the slice with replayed certificates, none isolated; one of the 22 is recomputed live (sliced gate, a few seconds)
    go = json.loads((HERE / "data" / "gd_w3h_gates_homotopy_objects.json").read_text())
    gs = go["summary"]
    import gd_w3h_gates as GW
    sliced_items = [it for it in go["items"] if "sliced" in it]
    live_slice = None
    if sliced_items:
        it = sliced_items[0]
        v = GW.gate_one(*G.parse_cfg(it["rep"]))
        live_slice = {"stored": it["verdict"], "live": v["verdict"], "replay_valid": v.get("sliced", {}).get("replay_valid"), "n_forced_zero": v.get("sliced", {}).get("n_forced_zero")}
    gates_ok = (gs["n"] == 81 and gs["verdicts"] == {"gradable": 59, "gradable_after_slice": 22} and gs["isolated"] == []
                and all(it["sliced"]["replay_valid"] for it in sliced_items) and live_slice is not None and live_slice["live"] == "gradable_after_slice" and live_slice["replay_valid"])
    ok = (hs["all_solvable_and_exact"] and hs["control_biplane_psi0_not_null_homotopic"] and hs["fault_corrupted_entry_detected"] and set(hs["primes"]) == {61, 73}
          and hs["n_objects"] == 81 and hs["n_runs"] == 162 and live_ok and gw is not None and gw["summary"]["isolated"] == [] and gw["summary"]["n"] == 38 and gates_ok)
    return ok, {"homotopy_record": hs, "live_p61": [{k: r[k] for k in ("object", "rank_homogeneous", "rank_augmented", "exact_Qh_plus_hQ_eq_P_id", "blind_by_theorem_23")} for r in live],
                "window_gates": gw and gw["summary"], "object_configuration_gates": gs, "live_sliced_gate": live_slice}


# ----------------------------------------------------------------------------------------------------------
def main():
    plan = [("M1_set_mode_regression_and_floors", m1_regression), ("M2_small_symbol_sets_and_brute_force", m2_small), ("M3_six_symbols_doubled_biplane_only", m3_six_symbols),
            ("M4_planted_faults", m4_faults), ("M5_doubled_biplane_and_known_gates", m5_doubled_biplane_and_gates), ("M6_repeat_seeds_35_to_42", m6_repeat),
            ("M7_inclass_root_seeds_and_supersets", m7_inclass), ("M8_window_gates_and_homotopy", m8_gates_and_homotopy)]
    for name, fn in plan:
        if ONLY and name.split("_")[0] not in ONLY:
            continue
        t1 = time.time()
        try:
            ok, detail = fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            ok, detail = False, {"exception": repr(e), "trace": traceback.format_exc()[-1500:]}
        detail["s"] = round(time.time() - t1, 1)
        record(name, ok, detail)
    allp = all(v["passed"] for v in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allp, "mode": "quick" if QUICK else "full", "elapsed_s": round(time.time() - T0, 1),
           "platform": f"{platform.system()} {platform.machine()}, python {platform.python_version()}", "threads": THREADS}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_multiset_w3h.json").write_text(json.dumps(rec, indent=1, default=str))
    (HERE / "receipts" / f"verify_gd_multiset_w3h_{rec['mode']}.json").write_text(json.dumps(rec, indent=1, default=str))
    print(f"{'ALL PASSED' if allp else 'SOME CHECKS FAILED'}: {sum(1 for v in CHECKS.values() if v['passed'])}/{len(CHECKS)} checks, {rec['elapsed_s']} s ({rec['mode']})")
    return 0 if allp else 1


if __name__ == "__main__":
    sys.exit(main())
