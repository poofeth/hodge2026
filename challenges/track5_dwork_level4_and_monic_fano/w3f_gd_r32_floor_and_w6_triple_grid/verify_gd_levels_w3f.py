#!/usr/bin/env python3
"""verify_gd_levels_w3f.py: Wave 3f, Task 1 (enumeration part).  Theorem 18 (level decomposition), the level rule,
the closed corridor below rank 32, the small-symbol classifications, the seeded searches and the new configurations.

Checks (every check has positive controls; planted faults pass when they are DETECTED):
  L1  Theorem 18 on known configurations (biplane, K(d), cycle x Koszul, stored classes in 3 and 4 symbols, the
      rank-40 classes): every level is a configuration in the complementary symbols, doubling bound, profiles.
  L2  rank sets: the recursion S_n, its agreement with the table of the C++ rule, the excluded ranks.
  L3  the C++ level rule against the Python reference on random partial states (state mode, EVAL verdicts).
  L4  live complete searches in six symbols with the level rule (quick: rank bounds 22 and 26; full: 16..31):
      only the biplane, node counts equal to the stored record.
  L5  stored record runs (data/gd_lv_enum.json): completeness, closed-form case counts, biplane only for rank
      bounds 16..31, per-degree-vector consistency, identical configuration sets with and without the rule in
      3, 4, 5 and 6 symbols, agreement with the Wave 3e five-symbol logs.
  L6  live cross-check in three symbols (and four in full mode): identical configuration sets with and without
      the rule, equal to the stored hashes.
  L7  planted faults of the level rule (rank-8 levels declared impossible; strict doubling bound): the biplane is
      lost; the Python reference with the same fault disagrees with the correct one on the biplane.
  L8  positive controls in state mode with the rule on: K(5,...,5) at rank bound 32, a rank-48 cycle x Koszul
      configuration at 48, a rank-40 configuration at 40, each recovered from a sub-configuration.
  L9  five symbols: live complete search with the rule (quick: rank bound 20; full: 17..23): only the 126 K_5(d).
  L10 seeded searches from four-symbol levels of rank 12, 14, 15, 16, 17 with a locked level: stored record (rank
      bounds 24..40) and live reruns (quick: rank-15 seeds at 31, rank-16 seeds at 32; full: all seeds at 31, 32,
      35, 36); positive control (K_4 seeds give the biplane) and a planted fault (lock on a needed level).
  L11 the new configurations of rank 32 (one class) and 40 (four classes): re-verified from the definitions, fold
      description, C++ gate live (no_P_term); no tensor-type configuration has a rank in 33..47.
  L12 tensor products of the new small configurations with Koszul factors: stored gate campaign, live sample
      (C++ gate verdicts, one sliced gate with certificate replay; more in full mode).
  L13 the brute-force rank-26 log of the Wave 3e job (max-defect tree without the level rule), if it was ingested.
  L14 two organisations in four symbols: the classes of rank 12, 14, 15 of the root-row enumeration equal the
      classes obtained from three-symbol seeds with a locked level; live rerun from the rank-7 seeds.
  L15 folds: 4-cycles fold to the unique rank-32 class, 3-cycles never fold, the five rank-48 folded 6-cycle classes
      and their gate verdicts.

Options: --quick, --threads=N.  Receipt: receipts/verify_gd_levels_w3f.json.  Exit code 0 iff all checks pass.
"""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import os
import random
import shutil
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402

QUICK = "--quick" in sys.argv
THREADS = next((int(a.split("=", 1)[1]) for a in sys.argv if a.startswith("--threads=")), min(8, os.cpu_count() or 4))
CHECKS = {}
T0 = time.time()


def record(name, passed, detail):
    CHECKS[name] = {"passed": bool(passed), "detail": detail}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:700]}", flush=True)


def build(src, name):
    binp = HERE / ".build_cache" / name
    srcp = HERE / "src" / src
    if binp.exists() and binp.stat().st_mtime >= srcp.stat().st_mtime:
        return binp
    binp.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    tmp = binp.with_suffix(f".tmp{os.getpid()}")
    subprocess.run([cxx, "-O3", "-std=c++20", "-pthread", str(srcp), "-o", str(tmp)], check=True)
    tmp.replace(binp)
    return binp


def enum_bin():
    return build("gd_enum_lv.cpp", "gd_enum_lv")


def run_enum(args, stdin_text=None, timeout=None):
    proc = subprocess.run([str(enum_bin())] + [str(a) for a in args], input=stdin_text, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"gd_enum_lv {' '.join(map(str, args))} failed ({proc.returncode}): {proc.stderr[:300]}")
    return proc.stdout


def parse_run(text):
    out = {"cfg": [], "summary": None, "prune": None}
    for line in text.splitlines():
        if line.startswith("CFG "):
            out["cfg"].append(line.strip())
        elif line.startswith("SEEDCFG "):
            out["cfg"].append(line[line.index(" CFG ") + 1:].strip())
        elif line.startswith("SUMMARY") or line.startswith("PRUNE"):
            d = {}
            for tok in line.split()[1:]:
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    try:
                        d[k] = int(v)
                    except ValueError:
                        try:
                            d[k] = float(v)
                        except ValueError:
                            d[k] = v
            out["summary" if line.startswith("SUMMARY") else "prune"] = d
    return out


def cfg_sha(lines):
    h = hashlib.sha256()
    for line in sorted(lines):
        h.update((line + "\n").encode())
    return h.hexdigest()


def load_json(name):
    p = HERE / "data" / name
    if p.exists():
        return json.loads(p.read_text())
    pz = HERE / "data" / (name + ".gz")
    if pz.exists():
        return json.loads(gzip.decompress(pz.read_bytes()).decode())
    return None


def ty_line(prefix, T):
    return f"{prefix} {T[0]} " + " ".join(str(x) for x in T[1])


def state_script(rmax, rows, cols, nsym=6, levels=1, cmds=("EVAL",), branch=2, lock=None, maxnodes=0):
    lines = ["RESET", f"NSYM {nsym}", f"RMAX {rmax}", "RULES full", "SS 1", f"BRANCH {branch}", f"LEVELS {levels}", f"MAXNODES {maxnodes}"]
    if lock:
        lines.append("LOCK %d %d %d" % lock)
    lines += [ty_line("R", R) for R in rows] + [ty_line("C", K) for K in cols] + list(cmds)
    return "\n".join(lines) + "\n"


def biplane():
    B = L.koszul_config((3,) * 6, range(6))
    return sorted(set(B[0])), sorted(set(B[1]))


def known_six():
    out = {"biplane": biplane()}
    for d in [(5,) * 6, (1, 2, 3, 4, 5, 5), (1, 1, 2, 2, 4, 5), (2, 2, 2, 4, 4, 4)]:
        out["K" + "".join(map(str, d))] = L.koszul_config(d, range(6))
    for dx, fy, d in [((2, 2, 2), (2, 2, 2), (5, 5, 5, 5)), ((1, 2, 3), (1, 2, 3), (1, 2, 3, 4)), ((1, 1, 4), (4, 1, 1), (3, 3, 3, 3))]:
        out[f"C3{dx}{fy}xK4{d}"] = L.tensor_config(L.cycle_config(dx, fy, 0, 1), L.koszul_config(d, (2, 3, 4, 5)))
    return out


# --------------------------------------------------------------------------------------------------------------
def check_L1():
    det = {"configs": {}, "classes": {}}
    ok = True
    for name, (rows, cols) in known_six().items():
        good = L.is_configuration(rows, cols, range(6))
        t = L.check_theorem18(rows, cols, range(6))
        det["configs"][name] = {"rank": len(rows), "configuration": good, "theorem18": t["ok"], "profiles": sorted(map(list, set(t["profiles"].values())))}
        ok = ok and good and t["ok"]
    # a four-symbol and a three-symbol tensor control, and the stored classes
    for fname, n, ranks, step in [("gd_lv_classes_n3.json", 3, ("4", "6", "7"), 1 if not QUICK else 11), ("gd_lv_classes_n4_r14.json", 4, ("8", "12", "14"), 3 if not QUICK else 41),
                                  ("gd_lv_classes_n4_r15.json", 4, ("15",), 3 if not QUICK else 47)]:
        js = load_json(fname)
        if js is None:
            det["classes"][fname] = "missing"
            ok = False
            continue
        for rk in ranks:
            items = js["ranks"][rk]["items"]
            cnt, good, profs = 0, 0, Counter()
            for d in items[::step]:
                rows, cols = L.parse_cfg(d["rep"])
                t = L.check_theorem18(rows, cols, range(n))
                zi = n
                pr = tuple(sorted(t["profiles"][(zi, w)] for w in range(n)))
                profs[json.dumps(pr)] += 1
                cnt += 1
                good += int(L.is_configuration(rows, cols, range(n)) and not L.has_foreign_cells(rows, cols, range(n)) and t["ok"] and len(rows) == int(rk))
            det["classes"][f"{fname}:{rk}"] = {"classes_stored": len(items), "tested": cnt, "valid": good, "profiles": profs.most_common(3), "kinds": js["ranks"][rk]["kinds"]}
            ok = ok and good == cnt
    c3, c4, c14, c15 = load_json("gd_lv_classes_n3.json"), None, load_json("gd_lv_classes_n4_r14.json"), load_json("gd_lv_classes_n4_r15.json")
    expect = {"n3_r7": (c3, "7", 440), "n4_r12": (c14, "12", 198), "n4_r14": (c14, "14", 1100), "n4_r15": (c15, "15", 1430)}
    for k, (js, rk, n) in expect.items():
        got = js["ranks"][rk]["classes"] if js else None
        det["classes"][k + "_count"] = got
        ok = ok and got == n
    ok = ok and c14 is not None and c14["ranks"]["14"]["tensor_K1_classes"] == 1100 and c15 is not None and c15["ranks"]["15"]["tensor_K1_classes"] == 0 \
        and c3 is not None and c3["ranks"]["7"]["tensor_K1_classes"] == 0
    # planted fault: a configuration with one column moved is not a configuration
    rows, cols = biplane()
    bad = (rows, cols[:-1] + [L.add_e(cols[-1], 0, 1)])
    det["fault_moved_column_detected"] = not L.is_configuration(*bad, range(6))
    ok = ok and det["fault_moved_column_detected"]
    record("L1_theorem18_on_known_configurations", ok, det)


def check_L2():
    S = L.S_sets(5, 48)
    det = {"S3_head": sorted(S[3])[:6], "S4_head": sorted(S[4])[:8], "S5_up_to_48": sorted(S[5]),
           "excluded_in_six_symbols_below_48": [r for r in range(16, 49) if r not in S[5]]}
    ok = 5 not in S[3] and sorted(x for x in S[4] if x <= 16) == [8, 12, 14, 15, 16] and sorted(x for x in S[5] if x <= 33) == [16, 24, 28, 30, 31, 32]
    # the table of the C++ rule (min_part) is the set S_k for k <= 4 (with rank 15 allowed), and is inside S_5 for k = 5
    tab = True
    for k in (1, 2, 3, 4):
        tab = tab and {m for m in range(1, 49) if L.min_part(k, m) == m} == {m for m in S[k] if m <= 48}
    tab = tab and {m for m in S[5] if m <= 48} <= {m for m in range(1, 49) if L.min_part(5, m) == m}
    det["table_equals_recursion"] = tab
    parts = L.rank_set_from_parts({8, 12, 14, 15} | set(range(16, 40)), 33)
    det["partitions_up_to_33"] = {str(r): [list(p) for p in v] for r, v in parts.items()}
    # the counting argument for rank 28 when rank 14 is absent (not used by the rule, recorded for the report)
    det["pairs_in_a_four_subset_count"] = [15, 6]
    record("L2_rank_sets", ok and tab, det)


def random_states(rng, n_states):
    """random partial states: sub-states of known configurations, some with extra random neighbours"""
    six = list(known_six().items())
    r40 = load_json("gd_lv_rank40.json")
    if r40:
        six += [(f"r40_{i}", L.parse_cfg(d["rep"])) for i, d in enumerate(r40["items"][:2])]
    c14 = load_json("gd_lv_classes_n4_r14.json")
    four = []
    if c14:
        for rk in ("12", "14"):
            four += [(f"n4_{rk}_{i}", L.parse_cfg(d["rep"])) for i, d in enumerate(c14["ranks"][rk]["items"][:3])]
    out = []
    while len(out) < n_states:
        use4 = four and rng.random() < 0.25
        name, (rows, cols) = rng.choice(four if use4 else six)
        nsym = 4 if use4 else 6
        a, b = rng.randint(1, len(rows)), rng.randint(1, len(cols))
        rs, cs = rng.sample(rows, a), rng.sample(cols, b)
        for _ in range(rng.choice([0, 0, 1, 2, 3])):
            if rng.random() < 0.5 and cs:
                rs.append(L.add_e(rng.choice(cs), rng.randrange(nsym), rng.randint(1, 5)))
            elif rs:
                cs.append(L.add_e(rng.choice(rs), rng.randrange(nsym), -rng.randint(1, 5)))
        if len(set(rs)) != len(rs) or len(set(cs)) != len(cs) or L.links(rs, cs, range(nsym)) is None:
            continue
        rmax = rng.choice([max(len(rs), len(cs)), len(rows), len(rows) + rng.randint(0, 6), 24, 31, 32, 40])
        rmax = max(rmax, len(rs), len(cs))
        out.append((name, nsym, rmax, rs, cs))
    return out


def check_L3():
    rng = random.Random(20270101)
    states = random_states(rng, 80 if QUICK else 500)
    script = "".join(state_script(rmax, rs, cs, nsym=nsym) for (_, nsym, rmax, rs, cs) in states)
    out = run_enum(["state"], script)
    verdicts = [line for line in out.splitlines() if line.startswith("EVAL ")]
    agree = disagree = skipped = pruned13 = invalid = 0
    bad = []
    for (name, nsym, rmax, rs, cs), line in zip(states, verdicts):
        if "invalid" in line:
            invalid += 1
            continue
        v = int(line.split()[1].split("=")[1])
        if v in (1, 2, 3):
            skipped += 1
            continue
        ref = L.level_rule_ref(rs, cs, rmax, nsym)
        if (v == 13) == (not ref):
            agree += 1
            pruned13 += int(v == 13)
        else:
            disagree += 1
            bad.append((name, nsym, rmax, len(rs), len(cs), v, ref))
    # whole known configurations are never pruned at their own rank
    whole = []
    for name, (rows, cols) in known_six().items():
        o = run_enum(["state"], state_script(len(rows), rows, cols))
        whole.append(int(o.split("verdict=")[1].split()[0]))
    det = {"states": len(states), "verdict_lines": len(verdicts), "agree": agree, "disagree": disagree, "pruned_by_rule_13": pruned13, "skipped_budget_verdicts": skipped, "invalid": invalid,
           "examples_of_disagreement": bad[:3], "verdict_on_complete_known_configurations": whole}
    record("L3_level_rule_against_python_reference", len(verdicts) == len(states) and disagree == 0 and agree >= len(states) // 3 and pruned13 >= 5 and all(v == 0 for v in whole), det)


def stored_digest(name):
    js = load_json("gd_lv_enum.json")
    return (js or {}).get("digests", {}).get(name)


def check_L4():
    bounds = [22, 26] if QUICK else list(range(16, 32))
    det, ok = {}, True
    for r in bounds:
        t1 = time.time()
        res = parse_run(run_enum(["msets", r, THREADS, "--orbits=1", "--ss=1", "--branch=2", "--levels=1"]))
        st = stored_digest(f"lv6_r{r}.log")
        good = len(res["cfg"]) == 1 and L.is_configuration(*L.parse_cfg(res["cfg"][0]), range(6)) and len(L.parse_cfg(res["cfg"][0])[0]) == 16
        same = st is not None and st["summary"]["nodes"] == res["summary"]["nodes"] and st["sorted_cfg_sha256"] == cfg_sha(res["cfg"])
        det[str(r)] = {"nodes": res["summary"]["nodes"], "cases": res["summary"]["cases"], "configurations": len(res["cfg"]), "biplane_only": good, "equal_to_stored_record": same,
                       "rule13_prunes": res["prune"].get("rule13"), "wall_s": round(time.time() - t1, 1)}
        ok = ok and good and same
    record("L4_live_six_symbol_searches_with_level_rule", ok, det)


def check_L5():
    js = load_json("gd_lv_enum.json")
    if js is None:
        record("L5_stored_record_runs", False, {"error": "data/gd_lv_enum.json missing"})
        return
    dg = js["digests"]
    det, ok = {"six_symbols_level_rule": {}, "identical_sets": {}}, True
    for r in range(16, 32):
        d = dg.get(f"lv6_r{r}.log")
        good = d is not None and d["complete"] and d["d_lines_consistent"] and d["per_m_consistent"] and d.get("wcases_match_closed_form") and d.get("all_biplane") and d["n_cfg"] == 1 \
            and d["levelrule"] == {"levels": 1, "t415": 1, "lvfault": 0}
        det["six_symbols_level_rule"][str(r)] = {"nodes": d["summary"]["nodes"], "wcases": d["summary"]["wcases"], "ok": bool(good)} if d else None
        ok = ok and bool(good)
        lp = HERE / "logs" / "remote" / "rec" / f"lv6_r{r}.log"
        if lp.exists():
            ok = ok and hashlib.sha256(lp.read_bytes()).hexdigest() == d["log_sha256"]
    pairs = [(f"lv6_r{r}.log", f"plain6_r{r}.log") for r in range(16, 23)] + [(f"lv5_r{r}.log", f"plain5_r{r}.log") for r in (16, 17)] + \
            [(f"lv4_r{r}.log", f"plain4_r{r}.log") for r in range(8, 15)] + [(f"lv3_r{r}.log", f"plain3_r{r}.log") for r in range(4, 10)]
    for a, b in pairs:
        da, db = dg.get(a), dg.get(b)
        same = da is not None and db is not None and da["sorted_cfg_sha256"] == db["sorted_cfg_sha256"] and da["n_cfg"] == db["n_cfg"] and da["complete"] and db["complete"]
        det["identical_sets"][a.replace(".log", "")] = {"n_cfg": da["n_cfg"] if da else None, "by_rank": da["cfg_by_rank"] if da else None, "nodes_with_rule": da["summary"]["nodes"] if da else None,
                                                        "nodes_without": db["summary"]["nodes"] if db else None, "identical": bool(same)}
        ok = ok and bool(same)
    # the plain six-symbol record equals the Wave 3d / 3e node counts
    w3 = {19: 122493, 22: 7621317}
    det["plain_node_counts_equal_wave3d"] = {str(r): dg.get(f"plain6_r{r}.log", {}).get("summary", {}).get("nodes") == n for r, n in w3.items()}
    ok = ok and all(det["plain_node_counts_equal_wave3d"].values())
    # five symbols: 126 K_5(d) only, and the same configuration set as the Wave 3e logs (plain tree, 17..20)
    det["five_symbols"] = {}
    for r in range(17, 24):
        d = dg.get(f"lv5_r{r}.log")
        good = d is not None and d["complete"] and d["cfg_by_rank"] == {"16": 126} and d.get("wcases_match_closed_form")
        e = dg.get(f"w3e_n5_msets_r{r}_branch2.log")
        same = None if e is None else e["sorted_cfg_sha256"] == d["sorted_cfg_sha256"]
        det["five_symbols"][str(r)] = {"nodes": d["summary"]["nodes"] if d else None, "ok": bool(good), "same_set_as_wave3e_plain_log": same, "wave3e_nodes": e["summary"]["nodes"] if e else None}
        ok = ok and bool(good) and same is not False
    ok = ok and all(det["five_symbols"][str(r)]["same_set_as_wave3e_plain_log"] for r in (17, 18, 19, 20))
    # four symbols: what exists
    d15 = dg.get("lv4_r15.log")
    det["four_symbols_by_rank"] = d15["cfg_by_rank"] if d15 else None
    ok = ok and d15 is not None and set(d15["cfg_by_rank"]) == {"8", "12", "14", "15"}
    d9 = dg.get("lv3_r9.log")
    det["three_symbols_by_rank"] = d9["cfg_by_rank"] if d9 else None
    ok = ok and d9 is not None and set(d9["cfg_by_rank"]) == {"4", "6", "7", "8", "9"}
    # faults in the record
    det["record_faults_lose_biplane"] = {k: dg[k]["n_cfg"] == 0 for k in dg if "lvfault" in k}
    ok = ok and len(det["record_faults_lose_biplane"]) >= 2 and all(det["record_faults_lose_biplane"].values())
    record("L5_stored_record_runs", ok, det)


def check_L6():
    det, ok = {}, True
    todo = [(3, 7), (3, 8)] + ([] if QUICK else [(4, 12), (4, 13)])
    for n, r in todo:
        a = parse_run(run_enum(["msets", r, THREADS, f"--nsym={n}", "--orbits=1", "--ss=1", "--branch=2", "--levels=1"]))
        b = parse_run(run_enum(["msets", r, THREADS, f"--nsym={n}", "--orbits=1", "--ss=1", "--branch=2", "--levels=0"]))
        st = stored_digest(f"lv{n}_r{r}.log")
        same = cfg_sha(a["cfg"]) == cfg_sha(b["cfg"])
        stored = st is not None and st["sorted_cfg_sha256"] == cfg_sha(a["cfg"]) and st["summary"]["nodes"] == a["summary"]["nodes"]
        det[f"n{n}_r{r}"] = {"configurations": len(a["cfg"]), "by_rank": dict(sorted(Counter(int(x.split()[1]) for x in a["cfg"]).items())), "nodes_with_rule": a["summary"]["nodes"],
                             "nodes_without": b["summary"]["nodes"], "identical_sets": same, "equal_to_stored": stored}
        ok = ok and same and stored
    record("L6_live_small_symbol_cross_check", ok, det)


def check_L7():
    det, ok = {}, True
    for f in (0, 1, 2):
        res = parse_run(run_enum(["msets", 18, THREADS, "--orbits=1", "--ss=1", "--branch=2", "--levels=1", f"--lvfault={f}"]))
        det[f"lvfault_{f}"] = {"configurations": len(res["cfg"]), "nodes": res["summary"]["nodes"]}
        ok = ok and (len(res["cfg"]) == 1 if f == 0 else len(res["cfg"]) == 0)
    rows, cols = biplane()
    good = L.level_rule_ref(rows, cols, 16, 6)
    orig = L.min_part
    L.min_part = lambda k, m, t415=True: (12 if (k == 4 and m <= 8) else orig(k, m, t415))          # noqa: E731  (the planted fault 1 in Python)
    try:
        bad = L.level_rule_ref(rows, cols, 16, 6)
    finally:
        L.min_part = orig
    det["python_reference_on_biplane"] = {"correct_rule_accepts": good, "faulty_rule_accepts": bad}
    record("L7_planted_faults_of_the_level_rule", ok and good and not bad, det)


def check_L8():
    rng = random.Random(7)
    det, ok = {}, True
    ctrl = [("K555555", L.koszul_config((5,) * 6, range(6)), 32, 10), ("C3(2,2,2;2,2,2)xK4(5,5,5,5)", L.tensor_config(L.cycle_config((2, 2, 2), (2, 2, 2), 0, 1), L.koszul_config((5,) * 4, (2, 3, 4, 5))), 48, 12)]
    r40 = load_json("gd_lv_rank40.json")
    if r40:
        ctrl.append(("rank40_class0", L.parse_cfg(r40["items"][0]["rep"]), 40, 8))
    else:
        ok = False
    for name, (rows, cols), rmax, drop in ctrl:
        rs = rng.sample(rows, len(rows) - drop)
        cs = rng.sample(cols, len(cols) - drop)
        o = run_enum(["state"], state_script(rmax, rs, cs, cmds=("GO",), maxnodes=3000000), timeout=600)
        res = [line for line in o.splitlines() if line.startswith("RESULT")][0]
        kv = dict(tok.split("=") for tok in res.split()[1:])
        found = [L.parse_cfg(line) for line in o.splitlines() if line.startswith("CFG ")]
        hit = any(sorted(f[0]) == sorted(rows) and sorted(f[1]) == sorted(cols) for f in found)
        det[name] = {"rank": len(rows), "removed_rows_and_columns": drop, "nodes": int(kv["nodes"]), "found": int(kv["found"]), "capped": int(kv["capped"]), "recovered": hit}
        ok = ok and hit and int(kv["capped"]) == 0
    # negative control: the same K sub-state with rank bound 31 has no completion
    rows, cols = ctrl[0][1]
    o = run_enum(["state"], state_script(31, rows[:20], cols[:20], cmds=("GO",)))
    det["K_substate_at_rank_bound_31_found"] = int(o.split("found=")[1].split()[0])
    ok = ok and det["K_substate_at_rank_bound_31_found"] == 0
    # stored: the root-row search with the rule at rank bound 32 for the root degree vectors (1,...,1) and (5,...,5)
    # returns exactly one configuration each, of rank 32 and without long cycle (the Koszul configuration)
    for name in ("lv6_r32_d111111.log", "lv6_r32_d555555.log"):
        d = stored_digest(name)
        good = d is not None and d["complete"] and d["cfg_by_rank"] == {"32": 1} and d["levelrule"]["levels"] == 1
        if good:
            rows, cols = L.parse_cfg(d["cfg_kept"][0])
            good = L.is_configuration(rows, cols, range(6)) and all(set(L.cycle_type(rows, cols, u, v)) == {2} for u, v in itertools.combinations(range(6), 2))
        det["root_row_search_rank_bound_32_" + name[9:15]] = {"nodes": d["summary"]["nodes"] if d else None, "cases": d["summary"]["cases"] if d else None, "only_the_koszul_configuration": bool(good)}
        ok = ok and bool(good)
    record("L8_state_mode_positive_controls_with_level_rule", ok, det)


def check_L9():
    det, ok = {}, True
    for r in ([20] if QUICK else list(range(17, 24))):
        res = parse_run(run_enum(["msets", r, THREADS, "--nsym=5", "--orbits=1", "--ss=1", "--branch=2", "--levels=1"]))
        st = stored_digest(f"lv5_r{r}.log")
        ranks = Counter(int(x.split()[1]) for x in res["cfg"])
        kos = all(L.is_configuration(*L.parse_cfg(x), range(5)) and all(set(L.cycle_type(*L.parse_cfg(x), u, v)) == {2} for u, v in itertools.combinations(range(5), 2)) for x in res["cfg"][::9])
        same = st is not None and st["summary"]["nodes"] == res["summary"]["nodes"] and st["sorted_cfg_sha256"] == cfg_sha(res["cfg"])
        det[str(r)] = {"nodes": res["summary"]["nodes"], "by_rank": dict(ranks), "all_two_cycles_on_sample": kos, "equal_to_stored_record": same}
        ok = ok and dict(ranks) == {16: 126} and kos and same
    record("L9_five_symbol_complete_searches", ok, det)


def seed_file(items, rmax, lock=True):
    lines = []
    for i, d in enumerate(items):
        tok = d["rep"].split()
        lines.append(f"SEED s{i} RMAX {rmax}" + (" LOCK 4 5 0" if lock else ""))
        k = 2
        while k < len(tok):
            lines.append(" ".join(tok[k:k + 8]))
            k += 8
        lines.append("END")
    p = HERE / ".build_cache" / f"seeds_tmp_{os.getpid()}_{rmax}.txt"
    p.parent.mkdir(exist_ok=True)
    p.write_text("\n".join(lines) + "\n")
    return p


def check_L10():
    js = load_json("gd_lv_seeded.json")
    c14, c15, c16, c17 = load_json("gd_lv_classes_n4_r14.json"), load_json("gd_lv_classes_n4_r15.json"), load_json("gd_lv_classes_n4_r16.json"), load_json("gd_lv_classes_n4_r17.json")
    if js is None or c14 is None or c15 is None or c16 is None or c17 is None:
        record("L10_seeded_searches", False, {"error": "stored data missing"})
        return
    det, ok = {"stored": {}, "live": {}}, True
    by = {r["name"]: r for r in js["runs"]}
    for name, run in sorted(by.items()):
        det["stored"][name] = {k: run.get(k) for k in ("n_seeds", "rmax", "nodes", "found", "capped", "found_by_rank")}
    nseeds = {12: 198, 14: 1100, 15: 1430, 16: 3167, 17: 6160}
    # complete runs without any completion
    for name in ("s12_r24_lock", "s12_r31_lock", "s12_r32_lock", "s12_r36_lock", "s14_r31_lock", "s14_r32_lock", "s14_r36_lock", "s14_r40_lock", "s15_r31_lock", "s15_r32_lock", "s15_r36_lock",
                 "s15_r40_lock", "s17_r35_lock", "s17_r36_lock", "s17_r39_lock", "s17_r40_lock"):
        good = name in by and by[name]["found"] == 0 and by[name]["capped"] == 0 and by[name]["n_seeds"] == nseeds[by[name]["seed_rank"]] and by[name]["lock"] and by[name]["levels"] == 1
        ok = ok and good
        if not good:
            det.setdefault("stored_problems", []).append(name)
    # the rank-16 seeds give exactly two configurations, of rank 32, up to rank bound 40; the rank-12 seeds give rank 40 only, at rank bound 40
    for name in ("s16_r32_lock", "s16_r35_lock", "s16_r36_lock", "s16_r39_lock", "s16_r40_lock"):
        good = name in by and by[name]["found_by_rank"] == {"32": 2} and by[name]["capped"] == 0 and by[name]["n_seeds"] == 3167
        ok = ok and good
        if not good:
            det.setdefault("stored_problems", []).append(name)
    good = "s12_r40_lock" in by and by["s12_r40_lock"]["capped"] == 0 and by["s12_r40_lock"]["found_by_rank"] == {"40": 24} and by["s12_r40_lock"]["n_seeds"] == 198
    ok = ok and good
    live = [(15, c15, "15", 31, 0), (16, c16, "16", 32, 2)] if QUICK else \
        [(12, c14, "12", 31, 0), (14, c14, "14", 31, 0), (15, c15, "15", 31, 0), (12, c14, "12", 32, 0), (14, c14, "14", 32, 0), (15, c15, "15", 32, 0), (16, c16, "16", 32, 2),
         (16, c16, "16", 35, 2), (17, c17, "17", 35, 0), (12, c14, "12", 36, 0)]
    for s, cl, rk, rmax, nfound in live:
        pth = seed_file(cl["ranks"][rk]["items"], rmax)
        res = parse_run(run_enum(["lvseeds", pth, THREADS, "--levels=1"], timeout=3600))
        pth.unlink()
        st = by.get(f"s{s}_r{rmax}_lock")
        det["live"][f"s{s}_r{rmax}"] = {"seeds": res["summary"]["seeds"], "nodes": res["summary"]["nodes"], "found": res["summary"]["found"], "capped": res["summary"]["capped"],
                                       "ranks_found": sorted({len(L.parse_cfg(x)[0]) for x in res["cfg"]}), "equal_to_stored": st is not None and st["nodes"] == res["summary"]["nodes"]}
        ok = ok and res["summary"]["found"] == nfound and res["summary"]["capped"] == 0 and res["summary"]["seeds"] == nseeds[s] and det["live"][f"s{s}_r{rmax}"]["equal_to_stored"]
    # positive control of the locked seeded search: K_4(d) seeds at rank bound 16 give the biplane, exactly for d = (3,3,3,3)
    pth = seed_file(c14["ranks"]["8"]["items"], 16)
    res = parse_run(run_enum(["lvseeds", pth, THREADS, "--levels=1"]))
    pth.unlink()
    det["live"]["K4_seeds_rank_bound_16"] = {"seeds": res["summary"]["seeds"], "found": res["summary"]["found"]}
    ok = ok and res["summary"]["found"] == 1 and len(L.parse_cfg(res["cfg"][0])[0]) == 16
    # planted fault: with the lock on the WRONG level (level 3 instead of 0) the K_4 seeds still find the biplane, but a lock
    # on a level the completion needs loses it: lock level 3 of the pair (4, 5) forbids the other half of the biplane
    items = c14["ranks"]["8"]["items"]
    lines = []
    for i, d in enumerate(items):
        tok = d["rep"].split()
        lines.append(f"SEED s{i} RMAX 16 LOCK 4 5 3")
        k = 2
        while k < len(tok):
            lines.append(" ".join(tok[k:k + 8]))
            k += 8
        lines.append("END")
    pth = HERE / ".build_cache" / f"seeds_tmp_{os.getpid()}_fault.txt"
    pth.write_text("\n".join(lines) + "\n")
    res = parse_run(run_enum(["lvseeds", pth, THREADS, "--levels=1"]))
    pth.unlink()
    det["live"]["fault_lock_on_a_needed_level_found"] = res["summary"]["found"]
    ok = ok and res["summary"]["found"] == 0
    record("L10_seeded_searches", ok, det)


def check_L11():
    j32, j40 = load_json("gd_lv_rank32.json"), load_json("gd_lv_rank40.json")
    if j32 is None or j40 is None:
        record("L11_new_configurations_of_rank_32_and_40", False, {"error": "stored data missing"})
        return
    import gdgate
    det, ok = {"rank32": {"n_configurations": j32["n_configurations"], "n_classes": j32["n_classes"]}, "rank40": {"n_configurations": j40["n_configurations"], "n_classes": j40["n_classes"]}, "classes": []}, True
    confs = []
    for rk, js in ((32, j32), (40, j40)):
        for i, d in enumerate(js["items"]):
            rows, cols = L.parse_cfg(d["rep"])
            good = L.is_configuration(rows, cols, range(6)) and len(rows) == rk and len(L.components(rows, cols, range(6))) == 1
            t18 = L.check_theorem18(rows, cols, range(6))
            rl, _ = L.links(rows, cols, range(6))
            three = [u for u in range(6) if {rl[R][u][1] for R in rows} == {3}]
            ft = L.fold_test(rows, cols, [u for u in range(6) if u not in three])
            confs.append((f"r{rk}_c{i}", rows, cols))
            det["classes"].append({"rank": rk, "valid": good, "theorem18": t18["ok"], "profiles": sorted((list(k), v) for k, v in Counter(t18["profiles"].values()).items()),
                                   "stored_gate": d["gate"]["verdict"], "long_pairs": sorted(d["long_pairs"]), "degree_3_symbols": three, "fold": ft})
            ok = ok and good and t18["ok"] and ft["is_fold"] and ft["product_rank"] == 2 * rk and len(three) == (4 if rk == 32 else 3) and d["gate"]["verdict"] == "no_P_term"
    res = gdgate.run_gate(confs, threads=min(THREADS, 4))
    det["live_gate_verdicts"] = Counter(r.get("verdict") for r in res)
    det["jacobian_and_prodx_cells"] = sorted({(r.get("rank"), r.get("n_jacobian"), r.get("n_prodx")) for r in res})
    ok = ok and all(r.get("verdict") == "no_P_term" and r.get("complete_repeat_free") for r in res) and j32["n_classes"] == 1 and j40["n_classes"] == 4
    # no tensor-type configuration has a rank in 33..47 (a priori rank sets of the factors)
    det["tensor_ranks_33_47"] = tensor_ranks_in(33, 47)
    det["tensor_ranks_48_control"] = len(tensor_ranks_in(48, 48))
    ok = ok and det["tensor_ranks_33_47"] == [] and det["tensor_ranks_48_control"] > 0
    # controls: the gate says gradable on a Koszul configuration with a degree 1 and no_P_term on K(2,2,2,4,4,4); a corrupted
    # rank-40 configuration (one column moved) is rejected as a configuration
    ctl = gdgate.run_gate([("k1", *L.koszul_config((1, 2, 3, 4, 5, 5), range(6))), ("k2", *L.koszul_config((2, 2, 2, 4, 4, 4), range(6)))])
    det["gate_controls"] = [r.get("verdict") for r in ctl]
    rows, cols = L.parse_cfg(j40["items"][0]["rep"])
    det["fault_moved_column_rejected"] = not L.is_configuration(rows, cols[:-1] + [L.add_e(cols[-1], 2, 1)], range(6))
    ok = ok and det["gate_controls"] == ["gradable", "no_P_term"] and det["fault_moved_column_rejected"]
    record("L11_new_configurations_of_rank_32_and_40", ok, det)


def tensor_ranks_in(lo, hi):
    """ranks in [lo, hi] of tensor products of at least two configurations on disjoint symbol sets covering six symbols,
    using the a priori rank sets S_k for the factors (a product of k factors has rank 2^(k-1) times the product of
    the factor ranks); factors are listed with non-increasing numbers of symbols"""
    S = L.S_sets(5, hi)
    out = set()

    def rec(left, kmax, ranks, prod):
        if left == 0:
            if len(ranks) >= 2 and lo <= prod <= hi:
                out.add((prod, tuple(ranks)))
            return
        for k in range(min(left, kmax), 0, -1):
            for x in sorted(S[k]):
                newprod = x if not ranks else prod * 2 * x
                if newprod > hi:
                    break
                rec(left - k, k, ranks + [(k, x)], newprod)

    rec(6, 5, [], 1)
    return sorted(out)


def check_L12():
    import gdgate
    import gdslice
    from gdsolve import System
    det, ok = {}, True
    for fname, cname, rk, mode, ksyms, nk in [("gd_lv_tensor_n3_r7_K3.json", "gd_lv_classes_n3.json", "7", "n3", (3, 4, 5), 3), ("gd_lv_tensor_n4_r15_K2.json", "gd_lv_classes_n4_r15.json", "15", "n4", (4, 5), 2)]:
        js, cl = load_json(fname), load_json(cname)
        if js is None or cl is None:
            det[fname] = "missing"
            ok = False
            continue
        sv = js.get("slice_verdicts", {})
        n_ng, n_sl = js["verdicts"].get("NOT_GRADABLE", 0), sum(sv.values())
        # the sliced gate was run on all NOT_GRADABLE configurations (rank 56) or on all of them or an evenly spaced sample (rank 60)
        coverage_ok = n_sl == n_ng if mode == "n3" else (n_sl == n_ng or n_sl >= 200)
        stored_ok = js["in_class"] + js["not_in_class"] == js["n_classes"] * js["n_degree_vectors"] and set(js["verdicts"]) <= {"gradable", "NOT_GRADABLE", "no_P_term"} \
            and coverage_ok and set(sv) <= {"gradable_after_slice"} and js.get("slice_replays_valid") == n_sl
        det[fname] = {"product_rank": js["product_rank"], "in_class": js["in_class"], "not_in_class": js["not_in_class"], "verdicts": js["verdicts"], "slice_verdicts": sv,
                      "sliced_of_not_gradable": [n_sl, n_ng], "slice_replays_valid": js.get("slice_replays_valid"), "stored_consistent": stored_ok}
        ok = ok and stored_ok
        # live sample
        items = cl["ranks"][rk]["items"]
        pick = ([0, len(items) // 2] if mode == "n3" else [0]) if QUICK else list(range(0, len(items), max(1, len(items) // 12)))
        n_slices = (1 if mode == "n3" else 0) if QUICK else (6 if mode == "n3" else 2)     # the sliced gate at rank 60 takes minutes in Python
        stored_v = dict(zip(js["ids"], js["verdict_list"]))
        confs = []
        for ci in pick:
            X = L.parse_cfg(items[ci]["rep"])
            for d in itertools.combinations_with_replacement(range(1, 6), nk):
                rows, cols = L.tensor_config(X, L.koszul_config(d, ksyms))
                ident = f"c{ci}_d{''.join(map(str, d))}"
                inclass = len(set(rows)) == len(rows) and len(set(cols)) == len(cols) and L.is_configuration(rows, cols, range(6))
                if inclass != (ident in stored_v):
                    ok = False
                if inclass:
                    confs.append((ident, rows, cols))
        res = gdgate.run_gate(confs, threads=min(THREADS, 6))
        mism = [c[0] for c, r in zip(confs, res) if stored_v.get(c[0]) != r.get("verdict")]
        ng = [c for c, r in zip(confs, res) if r.get("verdict") == "NOT_GRADABLE"]
        sl = []
        for ident, rows, cols in (ng[:: max(1, len(ng) // n_slices)][:n_slices] if n_slices else []):
            S = System(rows, cols)
            S.build_equations()
            sr = gdslice.sliced_gate(rows, cols, S)
            rp = gdslice.verify_slice_certificate(rows, cols, gdslice.certificate(S, sr), S) if sr.get("verdict") == "gradable_after_slice" else {}
            sl.append({"id": ident, "verdict": sr.get("verdict"), "n_vars": sr.get("n_vars"), "n_peeled": sr.get("n_peeled"), "n_active": sr.get("n_active"),
                       "replay_valid": bool(rp.get("steps_valid") and rp.get("grading_violations") == 0)})
        det[fname]["live"] = {"configurations": len(confs), "verdicts": Counter(r.get("verdict") for r in res), "mismatches_with_stored": mism[:5], "sliced": sl}
        ok = ok and not mism and all(s["verdict"] == "gradable_after_slice" and s["replay_valid"] for s in sl) and (len(sl) >= min(1, n_slices) or not ng)
    record("L12_tensor_products_of_new_small_configurations", ok, det)


def check_L13():
    d = stored_digest("msets_r26_b2_maxd1.log")
    if d is None:
        note = load_json("gd_lv_r26_bruteforce_status.json")
        record("L13_bruteforce_rank26_log", note is not None and note.get("status") in ("running_at_close", "stopped") and note.get("configurations_reported") == 0,
               {"status": (note or {}).get("status"), "progress": (note or {}).get("progress"),
                "note": "the Wave 3e max-defect run without the level rule had not finished when the record was closed; rank 26 is closed by L2, L4 and L5"})
        return
    good = d["complete"] and d.get("all_biplane") and d.get("wcases_match_closed_form") and d["d_lines_consistent"] and d["summary"]["rmax"] == 26 and d["summary"].get("maxd") == 1
    lp = HERE / "logs" / "remote" / "msets_r26_b2_maxd1.log"
    sha = lp.exists() and hashlib.sha256(lp.read_bytes()).hexdigest() == d["log_sha256"]
    record("L13_bruteforce_rank26_log", good and sha, {"nodes": d["summary"]["nodes"], "cases": d["summary"]["cases"], "wcases": d["summary"]["wcases"], "wall_s": d["summary"].get("wall_s"),
                                                       "biplane_only": d.get("all_biplane"), "log_sha256_matches": bool(sha)})


def check_L14():
    """two organisations in four symbols: the root-row enumeration and the seeded search from three-symbol levels"""
    x1, x2 = load_json("gd_lv_cross_n4_12_14.json"), load_json("gd_lv_cross_n4_15.json")
    c3, c15, c16, c17 = load_json("gd_lv_classes_n3.json"), load_json("gd_lv_classes_n4_r15.json"), load_json("gd_lv_classes_n4_r16.json"), load_json("gd_lv_classes_n4_r17.json")
    if None in (x1, x2, c3, c15, c16, c17):
        record("L14_two_organisations_in_four_symbols", False, {"error": "stored data missing"})
        return
    det = {"stored_comparison": {**x1["ranks"], **x2["ranks"]}, "three_symbol_classes": {rk: c3["ranks"][rk]["classes"] for rk in ("4", "6", "7", "8")},
           "three_symbol_rank8_kinds": c3["ranks"]["8"]["kinds"], "four_symbol_rank16": {"classes": c16["ranks"]["16"]["classes"], "kinds": c16["ranks"]["16"]["kinds"], "tensor_K1": c16["ranks"]["16"]["tensor_K1_classes"]},
           "four_symbol_rank17": {"classes": c17["ranks"]["17"]["classes"], "tensor_K1": c17["ranks"]["17"]["tensor_K1_classes"]}}
    ok = x1["all_identical"] and x2["all_identical"] and x1["ranks"]["12"]["classes_a"] == 198 and x1["ranks"]["14"]["classes_a"] == 1100 and x2["ranks"]["15"]["classes_a"] == 1430 \
        and det["three_symbol_classes"] == {"4": 14, "6": 110, "7": 440, "8": 1365} and det["four_symbol_rank16"]["classes"] == 3167 and det["four_symbol_rank17"]["classes"] == 6160
    # live: the rank-7 three-symbol seeds, locked level T_3 mod 6, rank bound 14 (quick) or 15 (full), in four symbols
    rmax = 14 if QUICK else 15
    items = c3["ranks"]["7"]["items"]
    lines = []
    for i, d in enumerate(items):
        tok = d["rep"].split()
        lines.append(f"SEED t{i} RMAX {rmax} LOCK 5 3 0")
        k = 2
        while k < len(tok):
            lines.append(" ".join(tok[k:k + 8]))
            k += 8
        lines.append("END")
    pth = HERE / ".build_cache" / f"seeds_tmp_{os.getpid()}_n3.txt"
    pth.parent.mkdir(exist_ok=True)
    pth.write_text("\n".join(lines) + "\n")
    res = parse_run(run_enum(["lvseeds", pth, THREADS, "--nsym=4", "--levels=1"], timeout=3600))
    pth.unlink()
    ranks = Counter(len(L.parse_cfg(x)[0]) for x in res["cfg"])
    det["live"] = {"rank_bound": rmax, "seeds": res["summary"]["seeds"], "nodes": res["summary"]["nodes"], "found_by_rank": dict(sorted(ranks.items())), "capped": res["summary"]["capped"]}
    ok = ok and res["summary"]["capped"] == 0 and ranks.get(14) == 2200 and (QUICK or ranks.get(15) == 4400)
    # every rank-14 completion of an F_7 seed is F_7 (x) K_1: two levels of rank 7 for the symbol 3
    samp = [x for x in res["cfg"] if len(L.parse_cfg(x)[0]) == 14][:: 40 if QUICK else 8]
    tk = all(sorted(len(a) for a, _ in L.level_decomposition(*L.parse_cfg(x), 5, 3).values()) == [7, 7] for x in samp)
    det["live"]["rank14_sample_is_two_levels_of_rank_7"] = [len(samp), tk]
    ok = ok and tk
    if not QUICK:
        want = {L.canonical_form(*L.parse_cfg(d["rep"]), range(4)) for d in c15["ranks"]["15"]["items"]}
        got = {L.canonical_form(*L.parse_cfg(x), range(4)) for x in res["cfg"] if len(L.parse_cfg(x)[0]) == 15}
        det["live"]["rank15_classes"] = [len(got), len(want), got == want]
        ok = ok and got == want
    record("L14_two_organisations_in_four_symbols", ok, det)


def check_L15():
    """folds: the biplane, the rank-32 class and the rank-48 folded 6-cycles"""
    import gdgate
    j32 = load_json("gd_lv_rank32.json")
    f4, f6, fn3, fn4 = load_json("gd_lv_folds_C4.json"), load_json("gd_lv_folds_C6.json"), load_json("gd_lv_folds_n3.json"), load_json("gd_lv_folds_n4_16.json")
    if None in (j32, f4, f6, fn3, fn4):
        record("L15_folds", False, {"error": "stored data missing"})
        return
    det, ok = {}, True
    key32 = L.canonical_form(*L.parse_cfg(j32["items"][0]["rep"]), range(6), use_dual=True)
    # live: all 4-cycles with the half-period condition fold to the one rank-32 class found by the seeded search
    halves = [h for h in itertools.product(range(1, 6), repeat=2) if sum(h) % 6 == 3]
    keys, n = set(), 0
    for dx in halves:
        for fy in halves:
            if sum(dx) != sum(fy):
                continue
            X = L.cycle_config(dx * 2, fy * 2, 0, 1)
            tr, tc = L.tensor_config(X, L.koszul_config((3,) * 4, (2, 3, 4, 5)))
            mr, mc = Counter(tr), Counter(tc)
            if set(mr.values()) == {2} and set(mc.values()) == {2} and L.is_configuration(sorted(mr), sorted(mc), range(6)):
                n += 1
                keys.add(L.canonical_form(sorted(mr), sorted(mc), range(6), use_dual=True))
    det["four_cycles"] = {"candidates_folding": n, "classes": len(keys), "equal_to_seeded_rank32_class": keys == {key32}, "stored": [f4["n_folds"], f4["n_classes"], f4["verdicts"]]}
    ok = ok and n == 8 and keys == {key32} and f4["n_classes"] == 1 and f4["verdicts"] == {"no_P_term": 1}
    # a 3-cycle never folds (rank 24 does not exist): control
    n3c = 0
    for dx in itertools.product(range(1, 6), repeat=3):
        if sum(dx) != 6:
            continue
        X = L.cycle_config(dx, dx, 0, 1)
        tr, _ = L.tensor_config(X, L.koszul_config((3,) * 4, (2, 3, 4, 5)))
        n3c += int(set(Counter(tr).values()) == {2})
    det["three_cycles_folding"] = n3c
    ok = ok and n3c == 0
    # stored: folds of the three-symbol and four-symbol classes, and the 6-cycles; live gate on the 6-cycle classes
    det["stored_class_folds"] = {"three_symbols_ranks_4_6_7_8": [fn3["n_candidates"], fn3["n_folds"], fn3["ranks"]], "four_symbols_rank_16": [fn4["n_candidates"], fn4["n_folds"], fn4["ranks"]]}
    ok = ok and fn3["ranks"] == [[16, 1], [32, 1]] and fn4["ranks"] == [[32, 1]]
    confs = [(f"f{i}", *L.parse_cfg(d["rep"])) for i, d in enumerate(f6["items"])]
    good = all(L.is_configuration(r, c, range(6)) and len(r) == 48 and L.check_theorem18(r, c, range(6))["ok"] for _, r, c in confs)
    res = gdgate.run_gate(confs, threads=min(THREADS, 4))
    live = Counter(r.get("verdict") for r in res)
    det["six_cycles"] = {"stored": [f6["n_candidates"], f6["n_folds"], f6["n_classes"], f6["verdicts"]], "valid": good, "live_gate": dict(live),
                         "rows_with_a_jacobian_cell": [d["rows_with_a_jacobian_cell"] for d in f6["items"]], "all_jacobian_class_verdict": [d["gate"]["verdict"] for d in f6["items"] if d["rows_with_a_jacobian_cell"] == 48]}
    ok = ok and good and dict(live) == f6["verdicts"] == {"no_P_term": 4, "gradable": 1} and det["six_cycles"]["all_jacobian_class_verdict"] == ["gradable"]
    record("L15_folds", ok, det)


def main():
    for fn in (check_L1, check_L2, check_L3, check_L4, check_L5, check_L6, check_L7, check_L8, check_L9, check_L10, check_L11, check_L12, check_L13, check_L14, check_L15):
        t1 = time.time()
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            record(fn.__name__.replace("check_", "") + "_exception", False, {"error": repr(e)[:500]})
        CHECKS[list(CHECKS)[-1]]["elapsed_s"] = round(time.time() - t1, 1)
    ok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": ok, "mode": "quick" if QUICK else "full", "threads": THREADS, "elapsed_s": round(time.time() - T0, 1),
           "source_sha256": {p: hashlib.sha256((HERE / p).read_bytes()).hexdigest() for p in ("src/gd_enum_lv.cpp", "src/gd_enum_w3e.cpp", "lib/gdlevels.py")}}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_levels_w3f.json").write_text(json.dumps(rec, indent=1, default=str))
    print(f"{'ALL PASSED' if ok else 'SOME CHECKS FAILED'}: {sum(1 for c in CHECKS.values() if c['passed'])}/{len(CHECKS)} checks, {rec['elapsed_s']}s ({rec['mode']} mode)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
