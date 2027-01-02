#!/usr/bin/env python3
"""verify_gd_rep32_w3g.py: Task 1a of Wave 3g.  Rank 32 with repeated power symbols: the second equality case of
Theorem 7, classified by two independent searches, and the consequences for ranks 32..35.

  R1   axis condition (N1) and repeats on known configurations; the five K(x,3,3,3,3,3) are the only K(d) of rank
       32 with a repeat or a double type; a moved generator violates (N1) (planted fault)
  R2   Theorem 28 (level decomposition for repeat-allowing configurations): rank sets, the four level profiles of
       rank 32, the theorem on K(x,3^5), on random K(d), on 300 three-symbol configurations with repeats;
       a generator moved to another level violates it (planted fault)
  R3   ingredients of Theorem 29, exhaustive in Gamma (six symbols) and in three symbols: slot lemma, the
       companion row serves no slot, disjointness of the two server sets; the negative control of Wave 3c
  R4   structured search in six symbols (gd_rep32_search.py): stored record, live cases (all 60 in full mode,
       also with every shift, without the level rule), planted faults 1 and 3
  R5   three symbols, rank 8: the structured search and the generic enumerator give the same 14063 classes
       (stored hashes; a live slice in quick mode, both complete searches in full mode)
  R6   the generic enumerator src/gd_ra_enum.cpp against known classifications: two symbols (9 + 44 classes), four
       symbols (20 Koszul classes), three symbols (14 / 110 / 440 classes, equal as sets to the Wave 3f record; in
       full mode rank 8: 1640 repeat-free classes = Wave 3f enumerator without the single-sharer rule, 1365 with)
  R7   generic search in six symbols at rank bound 32 from the 1260 repeat seeds: stored record (complete, two
       classes, equal to the structured classes), live control seeds with identical node counts, the run without
       the nested rule, planted faults 1 and 4; the complete run in full mode
  R8   no repeat below the minimal rank: repeat seeds at rank bound 2^n - 1 in n = 2, 3 (4 in full mode) symbols
  R9   the classes: canonical forms equal to K(1,3^5) and K(2,3^5), Theorem 29 at every row with a repeat (and in
       the dual), two-level lemma, grading gates (integer certificate verified term by term, corrupted certificate
       rejected; 64 diagonal P equations without term); C++ gate as second implementation
  R10  consequences: every K(d) of rank 32 is gradable or has no P term (210 gates), the folded class has no P
       term; counting for ranks 33, 34, 35 (no reduced G_D-equivariant factorisation of these ranks)
  R11  the generic searches from the repeat seeds at the rank bounds 35 to 38 (stored records: only the two classes
       of rank 32, so no repeat configuration of rank 33..38), the superset seeds live, a positive control; the
       complete run at rank bound 35 in full mode
  R12  third organisation for the whole corridor: the generic enumerator from the 210 root seeds (no assumption on
       repeats): only the biplane up to rank bound 31 (live), and from 32 on the biplane, the 34 classes K(d) and
       the two folded 4-cycles (transposes of each other); superset seeds of all classes

Options: --quick, --threads=N.  Receipt: receipts/verify_gd_rep32_w3g.json (and a copy _quick / _full); exit 0 iff
all checks pass.  Only the standard library and the libraries of this directory are used.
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
sys.path.insert(0, str(HERE))
import gdrep as G  # noqa: E402
import gd_rep32_search as SS  # noqa: E402
import gd_rep32_classify as CL  # noqa: E402
from gd_ra_seeds import canonical_form_n, repeat_seeds, root_seeds  # noqa: E402

QUICK = "--quick" in sys.argv
THREADS = next((int(a.split("=", 1)[1]) for a in sys.argv if a.startswith("--threads=")), 4)
CHECKS = {}
T0 = time.time()


def record(name, passed, detail):
    CHECKS[name] = {"passed": bool(passed), "detail": detail}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:900]}", flush=True)


def build(src, name, opt="-O2", std="c++17"):
    binp = HERE / ".build_cache" / name
    srcp = HERE / "src" / src
    if binp.exists() and binp.stat().st_mtime >= srcp.stat().st_mtime:
        return binp
    binp.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    tmp = binp.with_suffix(f".tmp{os.getpid()}")
    subprocess.run([cxx, opt, f"-std={std}", "-pthread", str(srcp), "-o", str(tmp)], check=True)
    tmp.replace(binp)
    return binp


def run_ra(seed_text, threads=None, extra=()):
    binp = build("gd_ra_enum.cpp", "gd_ra_enum")
    tmp = HERE / ".build_cache" / f"ra_seeds_{os.getpid()}_{abs(hash(seed_text)) % 10**9}.txt"
    tmp.write_text(seed_text)
    try:
        proc = subprocess.run([str(binp), str(tmp), str(threads or THREADS)] + list(extra), capture_output=True, text=True)
    finally:
        tmp.unlink(missing_ok=True)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:300])
    res, cfgs, summary = {}, [], None
    for line in proc.stdout.splitlines():
        if line.startswith("RESULT"):
            kv = dict(x.split("=") for x in line.split()[1:])
            res[kv["id"]] = kv
        elif line.startswith("SEEDCFG"):
            cfgs.append((line.split()[1], G.parse_cfg(line)))
        elif line.startswith("SUMMARY"):
            summary = {k: int(v) for k, v in (x.split("=") for x in line.split()[1:])}
    return res, cfgs, summary


def seeds_text(blocks):
    return "\n".join(blocks) + "\n"


def keyhash(keys):
    return hashlib.sha256("\n".join(sorted(json.dumps(k) for k in keys)).encode()).hexdigest()


REC = json.loads((HERE / "data" / "gd_w3g_rep32.json").read_text())
CTL = json.loads((HERE / "data" / "gd_w3g_ra_controls.json").read_text())


# ---------------------------------------------------------------------------------------------------------
def check_R1():
    ok = True
    stat = Counter()
    special = []
    for d in itertools.combinations_with_replacement(range(1, 6), 6):
        rows, cols = G.koszul_config(d)
        tested = not QUICK or sum(d) % 3 == 0 or d.count(3) >= 5
        ra = G.is_ra_configuration(rows, cols) if tested else True
        stat["tested"] += tested
        mult = len(set(rows)) < 32
        rep = bool(G.repeats(rows, cols))
        ok &= ra
        stat["ra"] += ra
        if mult or rep:
            special.append(("".join(map(str, d)), "double types" if mult else "repeat"))
    want = [("133333", "repeat"), ("233333", "repeat"), ("333333", "double types"), ("333334", "repeat"), ("333335", "repeat")]
    ok &= sorted(special) == want and stat["ra"] == 210
    # stored in-class configurations of Wave 3f are RA-configurations without repeats
    others = 0
    for f in ("gd_lv_rank32.json", "gd_lv_rank40.json"):
        d = json.loads((HERE / "data" / f).read_text())
        for line in (json.dumps(d).split('"')):
            if line.startswith("CFG "):
                rows, cols = G.parse_cfg(line)
                ok &= G.is_ra_configuration(rows, cols) and G.is_repeat_free(rows, cols)
                others += 1
    # planted fault: a moved generator
    rows, cols = G.koszul_config((1, 3, 3, 3, 3, 3))
    bad_rows = [G.add_e(rows[0], 1, 1)] + rows[1:]
    fault = not G.is_ra_configuration(bad_rows, cols)
    bad_cols = cols[:-1] + [G.add_e(cols[-1], 0, 6)]
    fault &= not G.is_ra_configuration(rows, bad_cols)
    # duality keeps (N1)
    dr, dc = G.dual(rows, cols)
    ok &= G.is_ra_configuration(dr, dc) and len(G.repeats(dr, dc)) == len(G.repeats(rows, cols))
    record("R1_axis_condition_known_configurations", ok and fault and others >= 5,
           {"K(d)_scanned_for_repeats": 210, "K(d)_tested_for_N1": stat["tested"], "all_tested_satisfy_N1": stat["ra"] == 210, "K(d)_with_repeat_or_double_type": special, "stored_in_class_configurations_checked": others,
            "moved_generator_detected": fault})


def check_R2():
    S = G.S_sets(5, 40)
    prof32 = sorted(G.rank_set_profiles(S[4], 32))
    ok = sorted(S[5])[:8] == [16, 24, 28, 30, 31, 32, 34, 35] and 33 not in S[5] and prof32 == [(8, 8, 8, 8), (8, 8, 16), (8, 12, 12), (16, 16)]
    ok &= sorted(S[4])[:5] == [8, 12, 14, 15, 16] and sorted(S[3])[:4] == [4, 6, 7, 8]
    n = 0
    prof = Counter()
    for x in (1, 2, 4, 5):
        rows, cols = G.koszul_config((x, 3, 3, 3, 3, 3))
        t = G.check_level_theorem(rows, cols)
        ok &= t["ok"]
        prof.update(t["profiles"].values())
        n += 1
    rng = random.Random(7)
    for _ in range(8 if QUICK else 40):
        d = tuple(rng.randint(1, 5) for _ in range(6))
        rows, cols = G.koszul_config(d)
        if len(set(rows)) < 32:
            continue
        t = G.check_level_theorem(rows, cols)
        ok &= t["ok"] and all(p in [tuple(sorted(q)) for q in prof32] for p in t["profiles"].values())
        n += 1
    # three-symbol configurations with repeats (sample of the generic enumeration), z inactive and z active
    n3 = 0
    for line in CTL["three_symbols_rank8"]["sample_classes"][: (60 if QUICK else 300)]:
        rows, cols = G.parse_cfg(line)
        t = G.check_level_theorem(rows, cols, syms=(0, 1, 2), zs=(0, 1, 2, 3))
        ok &= t["ok"] and bool(G.repeats(rows, cols, range(3)))
        n3 += 1
    # planted fault: move one generator to another level of the pair (4, 5)
    rows, cols = G.koszul_config((1, 3, 3, 3, 3, 3))
    moved = [G.add_e(rows[0], 4, 1)] + rows[1:]
    fault = not G.check_level_theorem(moved, cols)["ok"]
    record("R2_theorem28_levels_for_repeat_allowing_configurations", ok and fault,
           {"S_4": sorted(S[4])[:6], "S_5": sorted(S[5])[:9], "profiles_of_rank_32": prof32, "six_symbol_configurations_checked": n,
            "profiles_on_K(x,3^5)": sorted((list(k), v) for k, v in prof.items()), "three_symbol_repeat_configurations_checked": n3, "moved_generator_detected": fault})


def ingredients(ns):
    """exhaustive checks of the three type-level facts behind Theorem 29 with ns active symbols"""
    syms = range(ns)
    Z = G.ZERO
    # I1: slot lemma
    pairs = coinc = bad = 0
    cols = [(u, d, G.add_e(Z, u, -d)) for u in syms for d in range(1, 6)]
    srv = {}
    for (u, d, K) in cols:
        srv[(u, d)] = [(v, f, G.add_e(K, v, f)) for v in syms if v != u for f in range(1, 6)]
        if len({x[2] for x in srv[(u, d)]}) != len(srv[(u, d)]):
            bad += 1
    for (u, d, K) in cols:
        for (u2, d2, K2) in cols:
            if (u, d) == (u2, d2):
                continue
            tab = {}
            for (v, f, X) in srv[(u, d)]:
                tab[X] = (v, f)
            for (v2, f2, X) in srv[(u2, d2)]:
                pairs += 1
                if X in tab:
                    coinc += 1
                    v, f = tab[X]
                    if not (u != u2 and v == u2 and v2 == u and f == 6 - d2 and f2 == 6 - d):
                        bad += 1
    # every server of K' is looked up among the 5 (ns - 1) servers of K: pairs * 5 (ns - 1) pairs of servers in all
    i1 = {"server_pairs": pairs * 5 * (ns - 1), "coincidences": coinc, "expected_coincidences": ns * (ns - 1) * 25, "violations": bad}
    # I2: the companion row R_1 = s e_a serves no slot (K, v), v != symbol of K, of R_0, for 0 < |s| <= 9
    servers_all = {X for key in srv for (_, _, X) in srv[key]}
    i2 = sum(1 for a in syms for s in range(-9, 10) if s and G.add_e(Z, a, s) in servers_all)
    # I3: servers of the slots (K_i, u), u != a, and (K_u, v), v not in {a, u}, of R_0 against the servers of the
    #     slots (K'_u, v), v not in {a, u}, of R_1 = s e_a;  negative control: the slots (K'_u, a)
    i3 = ctrl = cases = 0
    for a in (syms if ns <= 3 or not QUICK else [0]):
        oth = [u for u in syms if u != a]
        S0 = set()
        for di in range(1, 6):
            Ki = G.add_e(Z, a, -di)
            for u in oth:
                for f in range(1, 6):
                    S0.add(G.add_e(Ki, u, f))
        for u in oth:
            for du in range(1, 6):
                Ku = G.add_e(Z, u, -du)
                for v in oth:
                    if v != u:
                        for f in range(1, 6):
                            S0.add(G.add_e(Ku, v, f))
        for s in range(-4, 5):
            if not s:
                continue
            R1 = G.add_e(Z, a, s)
            for u in oth:
                for dp in range(1, 6):
                    Kp = G.add_e(R1, u, -dp)
                    for f in range(1, 6):
                        for v in oth:
                            if v != u:
                                cases += 1
                                if G.add_e(Kp, v, f) in S0:
                                    i3 += 1
                        if G.add_e(Kp, a, f) in S0:
                            ctrl += 1
    return {"slot_lemma": i1, "companion_serves_a_slot": i2, "server_sets_meet": i3, "server_cases": cases, "negative_control_coincidences": ctrl}


def check_R3():
    d6, d3 = ingredients(6), ingredients(3)
    ok = True
    for d in (d6, d3):
        ok &= d["slot_lemma"]["violations"] == 0 and d["slot_lemma"]["coincidences"] == d["slot_lemma"]["expected_coincidences"]
        ok &= d["companion_serves_a_slot"] == 0 and d["server_sets_meet"] == 0 and d["negative_control_coincidences"] > 0
    ok &= d6["slot_lemma"]["server_pairs"] == 543750 and d6["slot_lemma"]["coincidences"] == 750
    record("R3_theorem29_ingredients_exhaustive", ok, {"six_symbols": d6, "three_symbols": d3})


def run_struct(cases, ns=6, use_levels=True, use_dead=True, fault=0):
    out = []
    for c in cases:
        out.append(SS.run_one((tuple(c), use_levels, use_dead, fault, ns)))
    return out


def check_R4():
    st = REC["structured"]
    stored = {tuple(c["case"]): c for c in st["per_case"]}
    ok = st["n_found"] == 4 and st["n_cases"] == 60 and st["classes_S6_translation"] == 2 and st["fibre_types"] == {"E": 20}
    ok &= sorted(st["per_case_found"]) == ["[1, 3, 2]", "[2, 3, 1]", "[3, 4, -1]", "[3, 5, -2]"]
    ok &= all(v["same_configurations_as_default"] and v["n_found"] == 4 for v in REC["structured_variants"])
    all_cases = SS.cases()
    ok &= len(all_cases) == 60 and sorted(all_cases) == sorted(stored)
    live_cases = all_cases if not QUICK else [(1, 3, 2), (2, 3, 1), (3, 4, -1), (3, 5, -2), (1, 2, 1), (2, 4, 2), (1, 5, -4), (4, 5, 1)]
    live = run_struct(live_cases)
    same = all(r["stats"] == stored[tuple(r["case"])]["stats"] and len(r["found"]) == stored[tuple(r["case"])]["found"] for r in live)
    cfgs_live = sorted(G.cfg_line(*SS.cfg_of(f)) for r in live for f in r["found"])
    same &= cfgs_live == sorted(c["cfg"] for c in st["configs"])
    det = {"stored": {"cases": 60, "nodes": st["total"]["nodes"], "tried": st["total"]["tried"], "found": 4, "classes": 2, "fibre_types": st["fibre_types"]},
           "variants_stored": [{"options": v["options"], "found": v["n_found"], "same": v["same_configurations_as_default"]} for v in REC["structured_variants"]],
           "live_cases": len(live_cases), "live_equal_to_stored": same}
    # planted faults on the four cases with a solution
    sol_cases = [(1, 3, 2), (2, 3, 1), (3, 4, -1), (3, 5, -2)]
    f1 = sum(len(r["found"]) for r in run_struct(sol_cases, fault=1))
    f3 = sum(len(r["found"]) for r in run_struct(sol_cases, fault=3))
    det["fault_profile_missing_found"] = f1
    det["fault_future_rows_ignored_found"] = f3
    ok &= same and f1 == 0 and f3 == 0
    if not QUICK:
        nl = run_struct(all_cases, use_levels=False)
        alls = run_struct([(d1, d2, s) for d1 in range(1, 5) for d2 in range(d1 + 1, 6) for s in range(-4, 5) if s])
        c1 = sorted(G.cfg_line(*SS.cfg_of(f)) for r in nl for f in r["found"])
        c2 = sorted(G.cfg_line(*SS.cfg_of(f)) for r in alls for f in r["found"])
        det["live_without_level_rule_same"] = c1 == cfgs_live
        det["live_every_shift_cases"] = len(alls)
        det["live_every_shift_same"] = c2 == cfgs_live
        ok &= c1 == cfgs_live and c2 == cfgs_live
    record("R4_structured_search_six_symbols", ok, det)


def check_R5():
    t3 = CTL["three_symbols_rank8"]
    ok = t3["equal"] and t3["structured_classes"] == t3["generic_classes"] == 14063 and t3["structured_hash"] == t3["generic_hash"]
    ok &= set(t3["structured_fibre_types"]) == {"E", "D1", "D2"}
    det = {"stored": {"structured_raw": t3["structured_raw"], "structured_classes": t3["structured_classes"], "generic_classes": t3["generic_classes"],
                      "hash_equal": t3["structured_hash"] == t3["generic_hash"], "fibre_types": t3["structured_fibre_types"], "generic_nodes": t3["generic_summary"]["nodes"]}}
    SS.set_ns(3)
    try:
        if QUICK:
            cs = [(1, 2, 1), (1, 2, -1), (2, 4, 2)]
            live = run_struct(cs, ns=3)
            same = all(len(r["found"]) == t3["structured_per_case_found"][str(list(r["case"]))] and r["stats"] == t3["structured_per_case_stats"][str(list(r["case"]))] for r in live)
            for r in live:
                for f in r["found"][:50]:
                    rows, cols = SS.cfg_of(f)
                    same &= G.is_ra_configuration(rows, cols, range(3)) and len(rows) == 8 and any(x[0] == "row" for x in G.repeats(rows, cols, range(3)))
            det["live_slice"] = {"cases": cs, "found": [len(r["found"]) for r in live], "equal_to_stored": same}
            ok &= same
        else:
            live = run_struct(SS.cases(), ns=3)
            A = set()
            for r in live:
                for f in r["found"]:
                    rows, cols = SS.cfg_of(f)
                    A.add(canonical_form_n(rows, cols, 3))
            res, cfgs, summary = run_ra(seeds_text(repeat_seeds(3, 8)))
            B = {canonical_form_n(rows, cols, 3) for _, (rows, cols) in cfgs}
            det["live"] = {"structured_classes": len(A), "generic_classes": len(B), "equal": A == B, "generic_nodes": summary["nodes"],
                           "hash_equal_to_stored": keyhash(A) == t3["structured_hash"] == keyhash(B)}
            ok &= A == B and len(A) == 14063 and keyhash(A) == t3["structured_hash"]
    finally:
        SS.set_ns(6)
    record("R5_three_symbol_control_structured_equals_generic", ok, det)


def check_R6():
    det, ok = {}, True
    # two symbols, rank bound 3; four symbols, rank bound 8; three symbols, rank bound 7
    for ns, rmax, want in ((2, 3, {2: 9, 3: 44}), (4, 8, {8: 20}), (3, 7, {4: 14, 6: 110, 7: 440})):
        res, cfgs, summary = run_ra(seeds_text(root_seeds(ns, rmax)))
        stored = CTL["root_runs"][f"n{ns}_r{rmax}"]
        raw = Counter(len(r) for _, (r, _c) in cfgs)
        same = summary["nodes"] == stored["nodes"] and {str(k): v for k, v in raw.items()} == stored["raw_by_rank"]
        d = {"nodes": summary["nodes"], "raw_by_rank": dict(sorted(raw.items())), "equal_to_stored": same, "stored_classes_by_rank": stored["classes_by_rank"]}
        ok &= same and {int(k): v for k, v in stored["classes_by_rank"].items()} == want and not stored["classes_with_repeats_by_rank"]
        if ns != 3 or not QUICK:
            cls = {}
            for _, (rows, cols) in cfgs:
                cls.setdefault(len(rows), set()).add(canonical_form_n(rows, cols, ns))
            d["live_classes_by_rank"] = {r: len(v) for r, v in sorted(cls.items())}
            ok &= d["live_classes_by_rank"] == want
            if ns == 3:
                import gdlevels as L
                w3f = json.loads(gzip.open(HERE / "data" / "gd_lv_classes_n3.json.gz").read())
                eq = {}
                for rk in (4, 6, 7):
                    A = {L.canonical_form(*L.parse_cfg(it["rep"]), (0, 1, 2)) for it in w3f["ranks"][str(rk)]["items"]}
                    B = {L.canonical_form(rows, cols, (0, 1, 2)) for _, (rows, cols) in cfgs if len(rows) == rk}
                    eq[rk] = A == B
                d["equal_as_sets_to_wave3f_classes"] = eq
                ok &= all(eq.values())
        det[f"n{ns}_rmax{rmax}"] = d
    if not QUICK:
        import gdlevels as L
        res, cfgs, summary = run_ra(seeds_text(root_seeds(3, 8)))
        B = {L.canonical_form(rows, cols, (0, 1, 2)) for _, (rows, cols) in cfgs if len(rows) == 8 and G.is_repeat_free(rows, cols, range(3))}
        enum = build("gd_enum_lv.cpp", "gd_enum_lv", opt="-O3", std="c++20")
        cnt = {}
        for ss in (0, 1):
            out = subprocess.run([str(enum), "msets", "8", str(THREADS), "--nsym=3", "--orbits=1", f"--ss={ss}", "--branch=2", "--levels=1"], capture_output=True, text=True).stdout
            A = {L.canonical_form(*L.parse_cfg(ln), (0, 1, 2)) for ln in out.splitlines() if ln.startswith("CFG ") and int(ln.split()[1]) == 8}
            cnt[ss] = (len(A), A == B, A <= B)
        det["n3_rank8"] = {"generic_repeat_free_classes": len(B), "wave3f_enumerator_without_single_sharer_rule": cnt[0][0], "equal": cnt[0][1],
                           "with_single_sharer_rule": cnt[1][0], "subset": cnt[1][2], "generic_nodes": summary["nodes"]}
        ok &= len(B) == 1640 and cnt[0][1] and cnt[1][0] == 1365 and cnt[1][2]
    record("R6_generic_enumerator_against_known_classifications", ok, det)


CTRL_IDS = ["rep_13_33333", "rep_35_33333", "rep_12_12345", "rep_24_33333", "rep_15_11111"]


def check_R7():
    g = REC["generic"]
    ok = g["complete"] and g["n_seeds"] == 1260 and g["found"] == 4 and g["ranks"] == [32] and g["classes_S6_translation"] == 2 and g["equal_to_structured_classes"]
    ok &= sorted(g["found_by_seed"]) == ["rep_13_33333", "rep_23_33333", "rep_34_33333", "rep_35_33333"]
    blocks = {b.split()[1]: b for b in repeat_seeds(6, 32)}
    ok &= len(blocks) == 1260 and set(blocks) == set(g["nodes_by_seed"])
    det = {"stored": {"seeds": g["n_seeds"], "complete": g["complete"], "nodes": g["nodes"], "found": g["found"], "classes": g["classes_S6_translation"],
                      "equal_to_structured": g["equal_to_structured_classes"], "heaviest_seed": g["max_nodes_seed"]},
           "stored_run_without_nested_rule": CTL.get("rank32_generic_without_nested_rule_partial")}
    ids = CTRL_IDS[:1] + CTRL_IDS[2:] if QUICK else list(blocks)
    res, cfgs, summary = run_ra(seeds_text([blocks[i] for i in ids]))
    same = all(int(res[i]["nodes"]) == g["nodes_by_seed"][i] and res[i]["capped"] == "0" for i in ids)
    found_live = sorted(G.cfg_line(r, c) for _, (r, c) in cfgs)
    want = sorted(c for sid, c in g["cfgs"] if sid in ids)
    same &= found_live == want
    det["live"] = {"seeds": len(ids), "nodes": summary["nodes"], "found": len(cfgs), "node_counts_equal_to_stored": same}
    ok &= same
    # the same control seeds without the nested rule and with planted faults
    ctrl = seeds_text([blocks[i] for i in CTRL_IDS])
    _, c1, s1 = run_ra(ctrl, extra=["--fault=1"])
    _, c4, s4 = run_ra(ctrl, extra=["--fault=4"])
    det["fault_lowest_position_only_found"] = len(c1)
    det["fault_nested_rank_set_found"] = len(c4)
    ok &= len(c1) == 0 and len(c4) == 0
    if not QUICK:
        _, c0, s0 = run_ra(ctrl, extra=["--nested=0"])
        _, c2, s2 = run_ra(ctrl, extra=["--fault=2"])
        det["control_seeds_without_nested_rule"] = {"nodes": s0["nodes"], "found": len(c0)}
        det["fault_strict_doubling_found"] = len(c2)
        ok &= len(c0) == 2 and len(c2) == 0 and all(G.is_ra_configuration(r, c) for _, (r, c) in c0)
    record("R7_generic_search_six_symbols_rank32", ok, det)


def check_R8():
    det, ok = {}, True
    for ns in ((2, 3) if QUICK else (2, 3, 4)):
        rmax = 2 ** ns - 1
        res, cfgs, summary = run_ra(seeds_text(repeat_seeds(ns, rmax)))
        st = CTL["repeat_runs"].get(f"n{ns}_r{rmax}")
        det[f"n{ns}_rmax{rmax}"] = {"seeds": summary["seeds"], "nodes": summary["nodes"], "found": summary["found"], "stored_nodes": st and st.get("nodes")}
        ok &= summary["found"] == 0 and summary["capped"] == 0 and (st is None or st["nodes"] == summary["nodes"])
    for k in ("n4_r15", "n5_r31"):
        if k in CTL["repeat_runs"]:
            det[f"stored_{k}"] = CTL["repeat_runs"][k]
    # positive control: at the minimal rank something exists (two symbols, rank 4)
    res, cfgs, summary = run_ra(seeds_text(repeat_seeds(2, 4)))
    det["n2_rmax4_found"] = summary["found"]
    ok &= summary["found"] == 1900 and all(len(r) == 4 for _, (r, _c) in cfgs)
    record("R8_no_repeat_below_minimal_rank", ok, det)


def check_R9():
    ok = True
    det = {}
    raw = [c["cfg"] for c in REC["structured"]["configs"]] + [c for _, c in REC["generic"]["cfgs"]]
    kos = {x: G.canonical_form(*G.koszul_config((x, 3, 3, 3, 3, 3)), use_dual=False) for x in (1, 2, 4, 5)}
    ok &= kos[1] == kos[5] and kos[2] == kos[4] and kos[1] != kos[2]
    names = Counter()
    for line in (raw if not QUICK else raw[:4]):
        rows, cols = G.parse_cfg(line)
        ok &= len(rows) == 32 and len(set(rows)) == 32 and len(set(cols)) == 32 and G.is_ra_configuration(rows, cols)
        k = G.canonical_form(rows, cols, use_dual=False)
        nm = "K(1,3^5)" if k == kos[1] else ("K(2,3^5)" if k == kos[2] else "other")
        names[nm] += 1
    ok &= "other" not in names and set(names) == {"K(1,3^5)", "K(2,3^5)"}
    det["raw_configurations_identified"] = dict(names)
    for it in REC["classes"]:
        rows, cols = G.parse_cfg(it["rep"])
        rep = [x for x in G.repeats(rows, cols) if x[0] == "row"]
        sts = [CL.structure_at(rows, cols, x[1], x[2]) for x in rep]
        dr, dc = G.dual(rows, cols)
        dsts = [CL.structure_at(dr, dc, x[1], x[2]) for x in G.repeats(dr, dc) if x[0] == "row"]
        tl = CL.two_level_check(rows, cols)
        good = len(sts) == 32 and all(s["ok"] and set(s["fibre_kinds"]) == {"E"} and s["d"] == [3] * 5 and s["dp"] == [3] * 5 for s in sts)
        good &= len(dsts) == 32 and all(s["ok"] for s in dsts) and tl["ok"] and tl["two_level_pairs"] == 10
        d = {"rows_with_repeat": len(sts), "theorem29_structure_ok": good, "parameters": sorted({(s["d1"], s["d2"], s["s"]) for s in sts}), "two_level": tl}
        # gate
        from gdsolve import System, verify_grading
        S = System(rows, cols)
        S.build_equations()
        unsat = S.unsatisfiable_diagonal()
        nP = sum(1 for k in unsat if S.rhs_kind(k) == "psi")
        n6 = sum(1 for k in unsat if S.rhs_kind(k) == "one")
        gate = it["gate"]
        d["n_vars"], d["n_eqs"] = S.nvars, len(S.eqs)
        d["diag_P_without_term"], d["diag_sixth_without_term"] = nP, n6
        d["diag_sixth_with_two_terms"] = sum(1 for k, t in S.eqs.items() if S.rhs_kind(k) == "one" and len(t) == 2)
        good &= n6 == 0 and S.nvars == gate["n_vars"] and d["diag_sixth_with_two_terms"] == 64
        if it["name"].startswith("K(1"):
            nu = gate["nu"]
            bad = verify_grading(S, nu, gate["scale"])
            nu2 = list(nu)
            i = next(a for terms in S.eqs.values() if terms for (a, b) in terms[:1])
            nu2[i] += 1
            bad2 = verify_grading(S, nu2, gate["scale"])
            d.update({"verdict": "gradable", "scale": gate["scale"], "certificate_violations": bad, "weights": [min(nu), max(nu)], "corrupted_certificate_violations": bad2})
            good &= nP == 0 and bad == 0 and bad2 > 0 and gate["scale"] == 1 and gate["verdict"] == "gradable"
            if not QUICK:
                from gdsolve import psi_grading
                g2 = psi_grading(S)
                d["exact_gate_recomputed"] = bool(g2["solvable"] and g2["verify_violations"] == 0)
                good &= d["exact_gate_recomputed"]
        else:
            d["verdict"] = "no_P_term"
            good &= nP == 64 and gate["verdict"] == "no_P_term"
        det[it["name"]] = d
        ok &= good
    # C++ gate as a second implementation
    import gdgate
    cfgs = [(it["name"], *G.parse_cfg(it["rep"])) for it in REC["classes"]]
    cpp = {c[0]: r.get("verdict") for c, r in zip(cfgs, gdgate.run_gate(cfgs, threads=1))}
    det["cpp_gate"] = cpp
    ok &= cpp == {"K(1,3,3,3,3,3)": "gradable", "K(2,3,3,3,3,3)": "no_P_term"}
    record("R9_classes_structure_and_gates", ok, det)


def check_R10():
    import gdgate
    det, ok = {}, True
    cfgs = []
    for d in itertools.combinations_with_replacement(range(1, 6), 6):
        rows, cols = G.koszul_config(d)
        cfgs.append(("".join(map(str, d)), rows, cols))
    res = gdgate.run_gate(cfgs, threads=THREADS)
    verd = Counter(r.get("verdict") for r in res)
    nop = sorted(c[0] for c, r in zip(cfgs, res) if r.get("verdict") == "no_P_term")
    det["K(d)_gates"] = dict(verd)
    det["no_P_term_iff_no_degree_1_or_5"] = all(("1" in c[0] or "5" in c[0]) == (r.get("verdict") == "gradable") for c, r in zip(cfgs, res))
    ok &= verd == {"gradable": 182, "no_P_term": 28} and det["no_P_term_iff_no_degree_1_or_5"] and "233333" in nop and "333334" in nop
    # the folded class of rank 32 (Wave 3f, Theorem 21(b))
    d32 = json.loads((HERE / "data" / "gd_lv_rank32.json").read_text())
    reps = [s for s in json.dumps(d32).split('"') if s.startswith("CFG ")]
    r32 = gdgate.run_gate([(f"c{i}", *G.parse_cfg(s)) for i, s in enumerate(reps)], threads=1)
    det["rank32_fold_class_gate"] = sorted({r.get("verdict") for r in r32})
    ok &= det["rank32_fold_class_gate"] == ["no_P_term"] and len(reps) >= 1
    # counting for the ranks 33, 34, 35
    S = G.S_sets(5, 40)
    p4 = lambda r: G.rank_set_profiles(S[4], r)  # noqa: E731
    # a pair {z, w} not containing the repeat symbol (or any pair, for a double type): the level of R_0 has rank >= 16
    cnt = {r: [p for p in p4(r) if max(p) >= 16] for r in (33, 34, 35)}
    det["S_5_contains"] = {r: r in S[5] for r in (32, 33, 34, 35, 36)}
    det["profiles_with_a_level_of_rank_at_least_16"] = {r: [list(p) for p in v] for r, v in cnt.items()}
    det["profiles_36_with_a_level_of_rank_at_least_16"] = [list(p) for p in p4(36) if max(p) >= 16]
    ok &= 33 not in S[5] and cnt[34] == [(17, 17)] and cnt[35] == [] and cnt[33] == []
    # minimal rank with a repeat in n symbols is 2^n (induction on levels): checked for n = 2, 3 live in R8
    record("R10_rank32_blind_and_ranks_33_34_35_excluded", ok, det)


def check_R11():
    """the generic searches above rank 32: stored records of the rank bounds 35, 36 (37 if present), the superset
    seeds live, and in full mode the complete run at rank bound 35"""
    from gd_ra_seeds import superset_seeds
    B = json.loads((HERE / "data" / "gd_w3g_rep_bounds.json").read_text())
    det, ok = {}, True
    for r in sorted(B, key=int):
        m, s = B[r]["main"], B[r]["superset"]
        good = bool(m) and m["complete"] and m["capped"] == 0 and m["seeds"] == 1260 and len(m["found"]) == 4 and all(x[1] == 32 and x[2] != "OTHER" for x in m["found"])
        good &= bool(s) and s["complete"] and s["capped"] == 0 and s["found"] == []
        det[f"rank_bound_{r}"] = {"main_nodes": m and m["nodes"], "main_found": m and sorted({(x[1], x[2]) for x in m["found"]}), "superset_seeds": s and s["seeds"],
                                  "superset_found": s and len(s["found"]), "complete": good}
        ok &= good
    ok &= all(str(r) in B for r in (35, 36, 37, 38))
    seeds = []
    for x in (1, 2):
        rows, cols = G.koszul_config((x, 3, 3, 3, 3, 3))
        seeds += superset_seeds(rows, cols, 36, f"K{x}")
    res, cfgs, summary = run_ra(seeds_text(seeds))
    det["superset_live_rank_bound_36"] = {"seeds": summary["seeds"], "nodes": summary["nodes"], "found": summary["found"]}
    ok &= summary["seeds"] == B["36"]["superset"]["seeds"] == 2848 and summary["nodes"] == B["36"]["superset"]["nodes"] and summary["found"] == 0
    # positive control of the superset mechanism: a class minus one generator is completed to the class
    rows, cols = G.koszul_config((1, 3, 3, 3, 3, 3))
    blk = "\n".join(["SEED ctrl RMAX 36 NSYM 6"] + [f"R {T[0]} " + " ".join(map(str, T[1])) for T in rows[:-1]] + [f"C {T[0]} " + " ".join(map(str, T[1])) for T in cols] + ["END"])
    res, cfgs, summary = run_ra(blk + "\n")
    det["control_class_minus_one_row_recovered"] = summary["found"] == 1 and sorted(cfgs[0][1][0]) == sorted(rows)
    ok &= det["control_class_minus_one_row_recovered"]
    if not QUICK:
        res, cfgs, summary = run_ra(seeds_text(repeat_seeds(6, 35)))
        det["live_rank_bound_35"] = {"nodes": summary["nodes"], "found": summary["found"], "ranks": sorted({len(r) for _, (r, _c) in cfgs})}
        ok &= summary["nodes"] == B["35"]["main"]["nodes"] and summary["found"] == 4 and det["live_rank_bound_35"]["ranks"] == [32]
    record("R11_no_repeat_configuration_of_rank_33_to_38", ok, det)


def check_R12():
    """third organisation: the generic enumerator from the 210 ROOT seeds (one column per symbol, no assumption on
    repeats) and from the superset seeds of every class it finds"""
    from gd_ra_seeds import superset_seeds
    RT = json.loads((HERE / "data" / "gd_w3g_ra_roots.json").read_text())
    det, ok = {}, True
    bounds = sorted(int(k) for k in RT if k.isdigit())
    low = [r for r in bounds if r <= 31]
    ok &= 31 in bounds and 32 in bounds and all(RT[str(r)]["complete"] and RT[str(r)]["capped"] == 0 for r in bounds)
    ok &= all(RT[str(r)]["raw_found"] == 1 and RT[str(r)]["classes_by_kind"] == [[16, "biplane", 1]] for r in low)
    det["rank_bounds_up_to_31"] = {str(r): RT[str(r)]["nodes"] for r in low}
    hi = [r for r in bounds if r >= 32]
    want = [[16, "biplane", 1], [32, "K(d) with repeat", 2], [32, "K(d)", 32], [32, "fold of C_4 (x) K_4(3^4)", 2]]
    ok &= all(RT[str(r)]["classes_by_kind"] == want and RT[str(r)]["raw_found"] == 226 and not RT[str(r)]["unknown"] and RT[str(r)]["all_connected"] for r in hi)
    det["rank_bounds_from_32"] = {str(r): {"nodes": RT[str(r)]["nodes"], "raw": RT[str(r)]["raw_found"], "classes": RT[str(r)]["n_classes"],
                                           "classes_up_to_shift_and_transposition": RT[str(r)]["n_classes_full_symmetry"]} for r in hi}
    det["largest_complete_root_bound"] = max(bounds)
    sup = RT.get("supersets", {})
    det["supersets"] = {r: {"seeds": s["seeds"], "nodes": s["nodes"], "classes": [[c[0], c[1], c[2]] for c in s["classes"]]} for r, s in sup.items()}
    ok &= bool(sup) and all(s["complete"] and s["capped"] == 0 and not s["unknown"] and sorted(c[0] for c in s["classes"]) == ["K(1,3,3,3,3,3)", "K(2,3,3,3,3,3)"]
                            and all(c[1] == 32 and set(c[3]) == {"biplane"} for c in s["classes"]) for s in sup.values())
    # the two folded classes are transposes of each other; the K(x,3^5) are invariant under shift and transposition
    reps = {n: G.parse_cfg(c) for n, _r, c in RT["32"]["class_reps"]}
    folds = [v for n, v in reps.items() if n.startswith("fold")]
    ok &= len(folds) == 2
    f0, f1 = folds
    det["folded_classes_are_transposes"] = G.canonical_form(*G.negate(*f0), use_dual=False) == G.canonical_form(*f1, use_dual=False)
    ok &= det["folded_classes_are_transposes"] and G.canonical_form(*f0, use_dual=False) != G.canonical_form(*f1, use_dual=False)
    inv = {}
    for x in (1, 2):
        rows, cols = G.koszul_config((x, 3, 3, 3, 3, 3))
        k = G.canonical_form(rows, cols, use_dual=False)
        inv[f"K({x},3^5)"] = [G.canonical_form(*G.dual(rows, cols), use_dual=False) == k, G.canonical_form(*G.negate(rows, cols), use_dual=False) == k]
    det["K(x,3^5)_invariant_under_shift_and_transposition"] = inv
    ok &= all(all(v) for v in inv.values())
    # live: rank bound 31 from the 210 root seeds
    res, cfgs, summary = run_ra(seeds_text(root_seeds(6, 31)))
    bip = sorted(set(G.koszul_config((3,) * 6)[0]))
    live = summary["nodes"] == RT["31"]["nodes"] and summary["found"] == 1 and len(cfgs[0][1][0]) == 16 and G.canonical_form(*cfgs[0][1], use_dual=False) == G.canonical_form(bip, sorted(set(G.koszul_config((3,) * 6)[1])), use_dual=False)
    det["live_rank_bound_31"] = {"seeds": summary["seeds"], "nodes": summary["nodes"], "found": summary["found"], "equal_to_stored_and_biplane": live}
    ok &= live
    # planted fault: without the nested rule AND without the level rule the root 111111 is not pruned at its first node
    res0, _c, s0 = run_ra(seeds_text([b for b in root_seeds(6, 22) if b.split()[1] == "root_111111"]), extra=["--levels=0", "--maxnodes=2000"])
    det["control_root_111111_rank_bound_22_without_level_rules"] = {"nodes": s0["nodes"], "capped": s0["capped"]}
    ok &= s0["nodes"] > 1
    if not QUICK:
        res, cfgs, summary = run_ra(seeds_text(root_seeds(6, 32)))
        cls = {G.canonical_form(r, c, use_dual=False) for _, (r, c) in cfgs}
        det["live_rank_bound_32"] = {"nodes": summary["nodes"], "raw": summary["found"], "classes": len(cls)}
        ok &= summary["nodes"] == RT["32"]["nodes"] and summary["found"] == 226 and len(cls) == 37
        seeds = []
        for i, (name, rank, rep) in enumerate(RT["32"]["class_reps"]):
            seeds += superset_seeds(*G.parse_cfg(rep), 33, f"c{i}")
        res, cfgs, summary = run_ra(seeds_text(seeds))
        det["live_supersets_rank_bound_33"] = {"seeds": summary["seeds"], "nodes": summary["nodes"], "found": summary["found"], "ranks": sorted({len(r) for _, (r, _c) in cfgs})}
        ok &= det["live_supersets_rank_bound_33"]["ranks"] == [32] and summary["capped"] == 0
    record("R12_third_organisation_root_seeds_all_ra_configurations", ok, det)


def main():
    for f in (check_R1, check_R2, check_R3, check_R4, check_R5, check_R6, check_R7, check_R8, check_R9, check_R10, check_R11, check_R12):
        t1 = time.time()
        try:
            f()
            print(f"    ({f.__name__}: {time.time() - t1:.1f} s)", flush=True)
        except Exception as e:  # noqa: BLE001
            import traceback
            record(f.__name__.replace("check_", "") + "_exception", False, {"error": repr(e), "trace": traceback.format_exc()[-800:]})
    allok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allok, "mode": "quick" if QUICK else "full", "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    txt = json.dumps(rec, indent=1, default=str)
    (HERE / "receipts" / "verify_gd_rep32_w3g.json").write_text(txt)
    (HERE / "receipts" / f"verify_gd_rep32_w3g_{rec['mode']}.json").write_text(txt)
    print(f"\n{sum(c['passed'] for c in CHECKS.values())} / {len(CHECKS)} checks passed, mode {rec['mode']}, {rec['elapsed_s']} s")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
