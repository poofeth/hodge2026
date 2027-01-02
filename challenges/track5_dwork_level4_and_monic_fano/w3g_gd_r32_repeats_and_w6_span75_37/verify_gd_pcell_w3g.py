#!/usr/bin/env python3
"""verify_gd_pcell_w3g.py: Wave 3g Task 1b (items 4(ii), (iii), (iv) of REPORT_W3F.md).

  P1  Theorem 31 (two-level lemma): on every stored configuration, for every pair {z, w} with exactly two levels,
      every w-cell has degree lev(R) - lev(K), every z-cell degree lev(K) - lev(R), d_z + d_w = 6 and no repeat
      in z, w; control: a pair with three levels violates d_z + d_w = 6 on K(1,2,3,3,3,3); planted fault: a moved
      generator is detected.
  P2  Theorem 32 (degree 3 in m <= 4 symbols forces 2^m | rank): orbit structure of Lambda', constancy of d_u on
      orbits, even cycles of alpha, divisibility, on every stored configuration with a degree-3 symbol; the lattice
      facts (|Lambda'| = 2^(m-1), 16 types of degree 3, closing parities even for m <= 4, odd for m = 5); control:
      the biplane has six degree-3 symbols and rank 16, not a multiple of 32 (the hypothesis m <= 4 is needed).
  P3  the exhaustive level-profile counting behind the corollaries: ranks 36..39 have no profile after the seeded
      exclusions except 18 + 18 (36) and 19 + 19 (38), both two-level for every pair; rank 40: all-Koszul profiles
      and 20 + 20 only; the remaining profiles for 41..47 are listed (open).
  P4  the seeded searches of Theorem 21(d), (e) reproduced on the new node (node counts, completions) and a live
      seeded run with a planted fault.
  P5  the degree-3 enumerator (src/gd_deg3_enum.cpp): rebuilt, live runs compared with the stored logs, planted
      faults; the stored class records re-verified from the definitions; recognition of the classes.
  P6  Theorem 33: the rank-48 fold with a Jacobian cell in every generator carries no factorisation with psi != 0
      (forced zeros kill every diagonal P equation); the sliced gate on every degree-3 class with a P cell in
      every generator; control: K(1,2,3,3,3,3) is not killed.
  P7  G_15 (x) K_2(d): the complete sliced-gate record (12930 configurations), stored certificates replayed, live
      recomputations, a planted fault.
  P8  the linear homotopy gate of Theorem 23 on explicit rank-48 factorisations with a P cell in every generator
      at psi = 5/3 over F_61 (and F_73 in full mode); the lam != 0 control (biplane at psi = 0).

Options: --quick, --threads=N, --only=P1,P5.  Receipt: receipts/verify_gd_pcell_w3g.json (+ _quick / _full copy).
Exit code 0 iff every check passes.
"""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import os
import platform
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
import gdtwolevel as TW  # noqa: E402
import gdtypes as GT  # noqa: E402
import gdenum_ref as G  # noqa: E402

QUICK = "--quick" in sys.argv
THREADS = int(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--threads=")), "4"))
ONLY = next((a.split("=", 1)[1].split(",") for a in sys.argv if a.startswith("--only=")), None)
CHECKS = {}
T0 = time.time()


def record(name, passed, detail):
    CHECKS[name] = {"passed": bool(passed), "detail": detail}
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:900]}", flush=True)


def build(src, name, std="-std=c++20"):
    binp = HERE / ".build_cache" / name
    srcp = HERE / "src" / src
    if binp.exists() and binp.stat().st_mtime >= srcp.stat().st_mtime:
        return binp
    binp.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    tmp = binp.with_suffix(f".tmp{os.getpid()}")
    subprocess.run([cxx, "-O2", std, "-pthread", str(srcp), "-o", str(tmp)], check=True)
    tmp.replace(binp)
    return binp


def kv(line):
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
    return d


def load_json(rel):
    p = HERE / rel
    if p.suffix == ".gz":
        return json.loads(gzip.open(p).read())
    return json.loads(p.read_text())


# ----------------------------------------------------------------------------------------------------------
# stored configurations
# ----------------------------------------------------------------------------------------------------------
def stored_six_symbol():
    out = [("biplane", *G.biplane_config())]
    for d in itertools.combinations_with_replacement(range(1, 6), 6):
        rows, cols = G.koszul_config(d)
        if len(set(rows)) == 32 and len(set(cols)) == 32 and G.is_complete_repeatfree(rows, cols):
            out.append((f"K{''.join(map(str, d))}", rows, cols))
    for f in ("gd_lv_rank32", "gd_lv_rank40", "gd_lv_folds_C4", "gd_lv_folds_C6", "gd_lv_folds_n3"):
        for i, d in enumerate(load_json(f"data/{f}.json")["items"]):
            rows, cols = L.parse_cfg(d["rep"])
            out.append((f"{f}[{i}]", rows, cols))
    return out


def stored_nsym(limit=None):
    out = []
    files = (("gd_lv_classes_n3", 3), ("gd_lv_classes_n4_r14", 4), ("gd_lv_classes_n4_r15", 4)) if QUICK else \
        (("gd_lv_classes_n3", 3), ("gd_lv_classes_n3_r9", 3), ("gd_lv_classes_n4_r14", 4), ("gd_lv_classes_n4_r15", 4), ("gd_lv_classes_n4_r16", 4), ("gd_lv_classes_n4_r17", 4))
    for f, n in files:
        js = load_json(f"data/{f}.json.gz")
        for rk, v in js["ranks"].items():
            items = v["items"][:limit] if limit else v["items"]
            for i, d in enumerate(items):
                rows, cols = L.parse_cfg(d["rep"])
                out.append((f"{f}:{rk}:{i}", rows, cols, n))
    return out


def f1_in_class():
    import gdfamilies as F
    out = []
    for meta, (rows, cols) in F.f1_configs():
        if len(set(rows)) == len(rows) and len(set(cols)) == len(cols) and G.is_complete_repeatfree(rows, cols):
            out.append((meta["id"], rows, cols))
    return out


# ----------------------------------------------------------------------------------------------------------
# P1
# ----------------------------------------------------------------------------------------------------------
def p1_two_level():
    six = stored_six_symbol()
    nsym = stored_nsym(limit=25 if QUICK else None)
    extra = [] if QUICK else f1_in_class()
    tot = Counter()
    bad = []
    for name, rows, cols in six + extra:
        a = TW.check_theorem31(rows, cols)
        tot["six_symbol_configurations"] += 1
        tot["two_level_pairs"] += a["n_two_level"]
        if a["violations"]:
            bad.append((name, a["violations"][:2]))
    for name, rows, cols, n in nsym:
        a = TW.check_theorem31(rows, cols, range(n), inactive=5)
        tot["n_symbol_configurations"] += 1
        tot["two_level_pairs"] += a["n_two_level"]
        if a["violations"]:
            bad.append((name, a["violations"][:2]))
    # control: a pair with three or more levels on which d_z + d_w != 6 occurs
    rowsK, colsK = G.koszul_config((1, 2, 3, 3, 3, 3))
    three = TW.three_level_counterexample_control(rowsK, colsK)
    lv01 = len(TW.level_values(rowsK, colsK, 0, 1))
    # planted fault: move one column of the rank-32 fold by e_1
    rows32, cols32 = L.parse_cfg(load_json("data/gd_lv_rank32.json")["items"][0]["rep"])
    moved = list(cols32)
    moved[0] = L.add_e(moved[0], 1, 1)
    fault = TW.check_theorem31(rows32, moved)
    ok = not bad and three and lv01 >= 3 and fault["n_two_level"] > 0 and len(fault["violations"]) > 0 and tot["two_level_pairs"] > 0
    return ok, {"counts": dict(tot), "violations": bad[:5], "control_K123333_pair01_levels": lv01, "control_three_level_pair_breaks_degree_sum": three,
                "fault_moved_column_violations": len(fault["violations"]), "fault_two_level_pairs": fault["n_two_level"]}


# ----------------------------------------------------------------------------------------------------------
# P2
# ----------------------------------------------------------------------------------------------------------
def p2_degree3():
    six = stored_six_symbol()
    extra = [] if QUICK else f1_in_class()
    nsym = stored_nsym(limit=25 if QUICK else None)
    tot = Counter()
    bad = []
    for name, rows, cols in six + extra:
        b = TW.check_theorem32(rows, cols)
        if b["applies"]:
            tot[f"applies_m{b['m']}"] += 1
            tot["alpha_cycles_checked"] += sum(len(o["alpha_cycles"]) for o in b["orbits"])
            if not b["ok"]:
                bad.append((name, {k: v for k, v in b.items() if k != "orbits"}))
    for name, rows, cols, n in nsym:
        b = TW.check_theorem32(rows, cols, range(n))
        if b["applies"]:
            tot[f"nsym_applies_m{b['m']}"] += 1
            if not b["ok"]:
                bad.append((name, {k: v for k, v in b.items() if k != "orbits"}))
    facts = TW.lattice_facts()
    facts_ok = all(facts[f"order_Lambda_m{m}"] == 2 ** (m - 1) for m in range(1, 6)) and facts["types_all_degree3"] == 16 and \
        all(all(k % 2 == 0 for k in facts[f"closing_k_m{m}"]) and facts[f"closing_k_m{m}"] for m in range(1, 5)) and any(k % 2 == 1 for k in facts["closing_k_m5"])
    # control: the biplane has all six symbols of degree 3 and rank 16: 2^5 does not divide 16, so m <= 4 is needed
    rows16, cols16 = G.biplane_config()
    S16 = TW.degree3_symbols(rows16, cols16)
    control = len(S16) == 6 and len(rows16) % 32 != 0 and len(rows16) % 16 == 0
    ok = not bad and facts_ok and control and tot["applies_m4"] >= 20
    return ok, {"counts": dict(tot), "violations": bad[:5], "lattice_facts": facts, "lattice_facts_ok": facts_ok, "biplane_control_m6_rank16": control}


# ----------------------------------------------------------------------------------------------------------
# P3: counting of level profiles
# ----------------------------------------------------------------------------------------------------------
def profiles_for(r, excluded_whole):
    """levels of a six-symbol configuration of rank r for one pair: multisets of component ranks (8 = K_4, or a
    connected non-Koszul four-symbol configuration of rank 12, 14, 15, 16, 17, 18, ...), level rank <= r / 2, at
    most six levels, sum r; excluded_whole: connected non-Koszul ranks that cannot be a whole level at this rank."""
    comp_ranks = [8] + [s for s in (12, 14, 15) + tuple(range(16, 24)) if s <= r // 2]

    def levels():
        out = []

        def rec(start, chosen, total):
            if chosen:
                out.append(tuple(chosen))
            for i in range(start, len(comp_ranks)):
                c = comp_ranks[i]
                if total + c > r // 2:
                    break
                rec(i, chosen + [c], total + c)
        rec(0, [], 0)
        res = []
        for lv in out:
            if len(lv) == 1 and lv[0] != 8 and lv[0] in excluded_whole:
                continue
            res.append(lv)
        return sorted(set(res), key=lambda lv: (sum(lv), lv))
    lvs = levels()
    profs = []

    def rec(start, chosen, total):
        if total == r and len(chosen) >= 2:
            profs.append(tuple(chosen))
            return
        if len(chosen) == 6:
            return
        for i in range(start, len(lvs)):
            s = sum(lvs[i])
            if total + s > r:
                break
            rec(i, chosen + [lvs[i]], total + s)
    rec(0, [], 0)
    return profs


def p3_profiles():
    seeded = load_json("data/gd_lv_seeded.json")["runs"]
    by = {(x["seed_rank"], x["rmax"]): x for x in seeded}
    # whole-level exclusions certified by complete seeded searches (lock, no cap): a connected non-Koszul
    # four-symbol configuration of rank s is not a whole level of any configuration of rank r <= rmax, except for
    # the completions found (found_by_rank)
    def excluded_at(r):
        ex = set()
        for s in (12, 14, 15, 16, 17):
            runs = [x for (sr, rm), x in by.items() if sr == s and rm >= r and x["capped"] == 0 and x["lock"]]
            if runs and all(str(r) not in x["found_by_rank"] for x in runs):
                ex.add(s)
        return ex
    table = {}
    for r in range(33, 48):
        ex = excluded_at(r)
        profs = profiles_for(r, ex)
        kinds = Counter(TW.profile_kind(p) for p in profs)
        table[r] = {"excluded_whole_levels": sorted(ex), "n_profiles": len(profs), "kinds": dict(kinds), "profiles": profs if len(profs) <= 12 else profs[:12] + ["..."]}
    ok = True
    # 33..35: nothing at all (Theorem 21(c) again by counting plus exclusions)
    for r in (33, 34, 35):
        ok = ok and table[r]["n_profiles"] == 0
    # 36..39
    ok = ok and table[36]["profiles"] == [((18,), (18,))] and table[37]["n_profiles"] == 0 and table[38]["profiles"] == [((19,), (19,))] and table[39]["n_profiles"] == 0
    # 40: every non-Koszul profile is either two-level with two levels of rank 20, or contains a whole level that is a
    # connected non-Koszul configuration of rank 12 (the case closed by the rank-12 seeded search: the four classes)
    p40 = profiles_for(40, excluded_at(40))
    nonk = [p for p in p40 if TW.profile_kind(p) != "koszul"]
    two20 = [p for p in nonk if len(p) == 2 and sum(p[0]) == 20 and sum(p[1]) == 20]
    with12 = [p for p in nonk if (12,) in p]
    ok = ok and all(p in two20 or p in with12 for p in nonk) and len(two20) == 3 and len(with12) == 4 and 12 not in excluded_at(40)
    # the stored rank-40 classes realise only admissible profiles
    stored40 = set()
    for d in load_json("data/gd_lv_rank40.json")["items"]:
        for prof, _ in d["level_profiles"]:
            stored40.add(tuple(sorted(prof)))
    adm40 = {tuple(sorted(sum(lv) for lv in p)) for p in p40}
    ok = ok and stored40 <= adm40
    # the documented exception: rank-12 seeds at 40 found exactly the four classes (24 configurations)
    ok = ok and by[(12, 40)]["found"] == 24 and by[(12, 40)]["found_by_rank"] == {"40": 24}
    # degree-sum consequence: d_z + d_w = 6 for all 15 pairs forces all degrees 3 (exhaustive over degree vectors)
    allthree = all(all(d[u] + d[v] == 6 for u, v in itertools.combinations(range(6), 2)) <= (set(d) == {3}) for d in itertools.product(range(1, 6), repeat=6))
    allthree = allthree and sum(1 for d in itertools.product(range(1, 6), repeat=6) if all(d[u] + d[v] == 6 for u, v in itertools.combinations(range(6), 2))) == 1
    fourthree = sum(1 for d in itertools.product(range(1, 6), repeat=4) if all(d[u] + d[v] == 6 for u, v in itertools.combinations(range(4), 2))) == 1
    ok = ok and allthree and fourthree
    open_profiles = {r: table[r]["n_profiles"] for r in range(41, 48)}
    return ok, {"table": {str(r): {k: v for k, v in table[r].items()} for r in range(33, 48)}, "rank40_nonkoszul_profiles": nonk, "rank40_two_level_20_20": len(two20),
                "rank40_with_a_rank12_whole_level": len(with12), "stored_rank40_level_profiles": sorted(stored40), "stored_rank40_profiles_admissible": stored40 <= adm40,
                "degree_sum_6_all_pairs_forces_all_3": allthree, "degree_sum_6_four_symbols_forces_3": fourthree, "open_profile_counts_41_47": open_profiles}


# ----------------------------------------------------------------------------------------------------------
# P4: seeded searches reproduced
# ----------------------------------------------------------------------------------------------------------
def p4_seeded():
    stored = {(x["seed_rank"], x["rmax"]): x for x in load_json("data/gd_lv_seeded.json")["runs"]}
    repro = {}
    logs = sorted((HERE / "logs" / "remote_w3g" / "seeded").glob("s*_r*_lock.log"))
    for p in logs:
        s, r = int(p.stem.split("_")[0][1:]), int(p.stem.split("_")[1][1:])
        summ, cfg = None, []
        for line in p.read_text().splitlines():
            if line.startswith("SUMMARY"):
                summ = kv(line)
            elif line.startswith("SEEDCFG"):
                cfg.append(line[line.index(" CFG ") + 1:])
        if summ is None:
            continue
        st = stored.get((s, r))
        keys_new = sorted({L.canonical_form(*L.parse_cfg(c), range(6), use_dual=True) for c in cfg}) if cfg else []
        # stored completions: the classes of rank 32 and 40
        if cfg:
            exp = [L.canonical_form(*L.parse_cfg(d["rep"]), range(6), use_dual=True) for d in load_json("data/gd_lv_rank32.json" if s in (16,) else "data/gd_lv_rank40.json")["items"]]
            classes_match = set(keys_new) == set(exp)
        else:
            classes_match = True
        repro[f"s{s}_r{r}"] = {"nodes": summ["nodes"], "found": summ["found"], "capped": summ["capped"], "threads": summ["threads"], "wall_s": summ["wall_s"],
                               "stored_nodes": st["nodes"] if st else None, "stored_found": st["found"] if st else None,
                               "agree": bool(st and st["nodes"] == summ["nodes"] and st["found"] == summ["found"] and summ["capped"] == 0),
                               "n_classes_of_completions": len(keys_new), "completions_are_the_stored_classes": classes_match}
    needed = ["s16_r39", "s16_r40", "s17_r39", "s17_r40", "s15_r40", "s14_r40"]
    have = all(k in repro and repro[k]["agree"] and repro[k]["completions_are_the_stored_classes"] for k in needed)
    s12 = repro.get("s12_r40")
    # live: rank-17 seeds at rank bound 35 (6805 nodes) and rank-16 seeds at 39 (10417 nodes, 2 completions), with a planted fault
    live = {}
    try:
        enum = build("gd_enum_lv.cpp", "gd_enum_lv")
        tmpd = HERE / ".build_cache"
        js16 = load_json("data/gd_lv_classes_n4_r16.json.gz")["ranks"]["16"]["items"]
        seedf = tmpd / f"seeds_p4_{os.getpid()}.txt"
        lines = []
        for i, d in enumerate(js16):
            tok = d["rep"].split()
            lines.append(f"SEED r16_{i} RMAX 39 LOCK 4 5 0")
            k = 2
            while k < len(tok):
                lines.append(" ".join(tok[k:k + 8]))
                k += 8
            lines.append("END")
        seedf.write_text("\n".join(lines) + "\n")
        for fault in (0, 1):
            args = [str(enum), "lvseeds", str(seedf), str(THREADS), "--levels=1"] + ([f"--lvfault={fault}"] if fault else [])
            out = subprocess.run(args, capture_output=True, text=True, timeout=1800).stdout
            summ = next(kv(l) for l in out.splitlines() if l.startswith("SUMMARY"))
            live[f"s16_r39_fault{fault}"] = {"nodes": summ["nodes"], "found": summ["found"]}
        seedf.unlink()
    except Exception as e:  # noqa: BLE001
        live["error"] = repr(e)[:300]
    live_ok = live.get("s16_r39_fault0", {}).get("nodes") == 10417 and live.get("s16_r39_fault0", {}).get("found") == 2 and live.get("s16_r39_fault1", {}).get("found", 2) == 0
    ok = have and live_ok
    return ok, {"reproduced": repro, "all_needed_agree": have, "rank12_at_40": s12, "live": live, "live_ok": live_ok,
                "note": "the rank-12 seeds at rank bound 40 (219722252 nodes in the stored record) are reported when their log is present"}


# ----------------------------------------------------------------------------------------------------------
# P5: degree-3 enumeration
# ----------------------------------------------------------------------------------------------------------
def rr_lines_sha(text):
    h = hashlib.sha256()
    for line in sorted(l for l in text.splitlines() if l.startswith("RR ")):
        h.update((line + "\n").encode())
    return h.hexdigest()


def run_deg3(binp, S, nmax, threads, fault=0):
    args = [str(binp), S, str(nmax), str(threads)] + ([f"--fault={fault}"] if fault else [])
    out = subprocess.run(args, capture_output=True, text=True, timeout=3600).stdout
    summ = next(kv(l) for l in out.splitlines() if l.startswith("SUMMARY"))
    return summ, rr_lines_sha(out)


def p5_deg3():
    import gd_w3g_deg3_classes as D
    binp = build("gd_deg3_enum.cpp", "gd_deg3_enum", "-std=c++17")
    logs = HERE / "logs" / "remote_w3g" / "deg3"
    res = {"live": {}, "stored": {}}
    plan = [("2345", 8), ("345", 8)] if QUICK else [("2345", 8), ("345", 8), ("345", 10), ("345", 12), ("45", 12)]
    expected_found = {"S2345_N8": 127, "S345_N8": 137, "S345_N10": 297, "S345_N12": 2427, "S45_N12": 1}
    for S, n in plan:
        summ, sha = run_deg3(binp, S, n, THREADS)
        st = (logs / f"deg3_S{S}_N{n}.log")
        stored = None
        if st.exists():
            txt = st.read_text()
            stored = {"found": kv(next(l for l in txt.splitlines() if l.startswith("SUMMARY")))["found"], "sha": rr_lines_sha(txt)}
        res["live"][f"S{S}_N{n}"] = {"found": summ["found"], "nodes": summ["nodes"], "sha": sha[:16], "stored_found": stored and stored["found"], "stored_sha": stored and stored["sha"][:16],
                                      "expected_found": expected_found[f"S{S}_N{n}"],
                                      "agree": bool(summ["found"] == expected_found[f"S{S}_N{n}"] and (stored is None or (stored["found"] == summ["found"] and stored["sha"] == sha)))}
    f1, _ = run_deg3(binp, "2345", 8, THREADS, fault=1)
    f2, _ = run_deg3(binp, "2345", 8, THREADS, fault=2)
    res["faults"] = {"fault1_found": f1["found"], "fault2_found": f2["found"], "detected": bool(f1["found"] < 127 and f2["found"] != 127)}
    # stored records re-verified from the definitions; recognition of the classes against the stored families in
    # full mode (canonical forms of a few hundred configurations of rank 48 and 64)
    recog = {}
    koszul_keys, fold_keys, f1_keys, c4_keys = set(), {}, {}, {}
    if not QUICK:
        for d in itertools.combinations_with_replacement(range(1, 6), 6):
            rows, cols = G.koszul_config(d)
            if len(set(rows)) == 32 and len(set(cols)) == 32 and G.is_complete_repeatfree(rows, cols):
                koszul_keys.add(L.canonical_form(rows, cols, range(6), use_dual=True))
        for f in ("gd_lv_folds_C2", "gd_lv_folds_C4", "gd_lv_folds_C6", "gd_lv_rank40"):
            for i, d in enumerate(load_json(f"data/{f}.json")["items"]):
                fold_keys[L.canonical_form(*L.parse_cfg(d["rep"]), range(6), use_dual=True)] = f"{f}[{i}]"
        import gdfamilies as F
        for (dx, fy) in F.f1_cycles3(6):
            for kd in itertools.combinations_with_replacement(range(1, 6), 4):
                if kd.count(3) < 3:
                    continue
                rows, cols = F.f1_config(dx, fy, kd)
                if len(set(rows)) == len(rows) and len(set(cols)) == len(cols) and G.is_complete_repeatfree(rows, cols):
                    f1_keys.setdefault(L.canonical_form(rows, cols, range(6), use_dual=True), f"F1_c{''.join(map(str, dx))}_{''.join(map(str, fy))}_k{''.join(map(str, kd))}")
        for dx in itertools.product(range(1, 6), repeat=4):
            for fy in itertools.product(range(1, 6), repeat=4):
                if sum(dx) != sum(fy) or sum(dx) % 6:
                    continue
                X = L.cycle_config(dx, fy, 0, 1)
                if len(set(X[0])) != 4 or len(set(X[1])) != 4 or not L.is_configuration(X[0], X[1], (0, 1)) or L.cycle_type(X[0], X[1], 0, 1) != (4,):
                    continue
                rows, cols = L.tensor_config(X, L.koszul_config((3, 3, 3, 3), (2, 3, 4, 5)))
                if len(set(rows)) == 64 and len(set(cols)) == 64 and L.is_configuration(rows, cols, range(6)):
                    c4_keys.setdefault(L.canonical_form(rows, cols, range(6), use_dual=True), f"C4({dx};{fy})xK4(3333)")
    all_ok = True
    for f in ("gd_w3g_deg3_S2345_N8", "gd_w3g_deg3_S345_N12"):
        js = load_json(f"data/{f}.json")
        S = tuple(js["S"])
        lam = D.lambda_elements(S)
        n_ok, ident = 0, Counter()
        unrec = []
        for it in js["items"]:
            rows, cols = L.parse_cfg(it["rep"])
            good = L.is_configuration(rows, cols, range(6)) and set(TW.degree3_symbols(rows, cols)) >= set(S) and len(rows) == it["rank"]
            a = TW.check_theorem31(rows, cols)
            b = TW.check_theorem32(rows, cols)
            good = good and not a["violations"] and b.get("ok", False)
            n_ok += bool(good)
            if QUICK:
                ident["recognition skipped in quick mode"] += 1
                continue
            key = L.canonical_form(rows, cols, range(6), use_dual=True)
            if key in koszul_keys:
                ident["Koszul K(d)"] += 1
            elif key in fold_keys:
                ident["stored fold or rank-40 class"] += 1
            elif key in f1_keys:
                ident["F1 tensor (3-cycle x K_4)"] += 1
            elif key in c4_keys:
                ident["C_4 x K_4(3,3,3,3)"] += 1
            else:
                ident["new (not in the stored families)"] += 1
                unrec.append({"rank": it["rank"], "long_pairs": list(it["long_pairs"]), "jac": it["n_jacobian_cells"], "prodx": it["n_prodx_cells"], "P_cell_everywhere": it["every_generator_has_P_cell"], "gate": it.get("gate", {}).get("verdict")})
        recog[f] = {"n_classes": js["n_classes"], "classes_by_rank": js["classes_by_rank"], "all_reverified": n_ok == len(js["items"]), "recognition": dict(ident),
                    "n_invalid_sets": js["n_invalid"], "base_point_multiplicity_ok": js["base_point_multiplicity_ok"], "theorem31_violations": js["theorem31_violations"],
                    "theorem32_violations": js["theorem32_violations"], "verdicts_by_rank": js["verdicts_by_rank"], "P_cell_everywhere_by_rank": js["every_generator_has_P_cell_by_rank"],
                    "unrecognised": unrec[:40]}
        all_ok = all_ok and n_ok == len(js["items"]) and js["n_invalid"] == 0 and js["theorem31_violations"] == 0 and js["theorem32_violations"] == 0
    res["stored"] = recog
    s2345 = recog["gd_w3g_deg3_S2345_N8"]
    s345 = recog["gd_w3g_deg3_S345_N12"]
    expect = s2345["classes_by_rank"] == [[16, 1], [32, 4], [48, 9], [64, 3]] and s345["classes_by_rank"] == [[16, 1], [32, 8], [40, 4], [48, 31]]
    rank_div = all(r % 16 == 0 for r, _ in s2345["classes_by_rank"]) and all(r % 8 == 0 for r, _ in s345["classes_by_rank"])
    ok = all(v["agree"] for v in res["live"].values()) and res["faults"]["detected"] and all_ok and expect and rank_div and (QUICK or s2345["recognition"].get("new (not in the stored families)", 0) == 0)
    res["expected_class_counts"] = expect
    res["ranks_divisible_by_2^m"] = rank_div
    return ok, res


# ----------------------------------------------------------------------------------------------------------
# P6: Theorem 33 and the sliced gate on every degree-3 class with a P cell in every generator
# ----------------------------------------------------------------------------------------------------------
def slice_verdict(rows, cols):
    import gdslice
    from gdsolve import System
    S = System(rows, cols)
    S.build_equations()
    r = gdslice.sliced_gate(rows, cols, S)
    out = {k: r.get(k) for k in ("verdict", "n_vars", "n_generators", "n_peeled", "n_forced_zero", "n_active", "dead_P_equations", "scale", "nu_min", "nu_max")}
    if r.get("verdict") == "gradable_after_slice":
        rp = gdslice.verify_slice_certificate(rows, cols, gdslice.certificate(S, r), S)
        out["replay_valid"] = bool(rp.get("steps_valid") and rp.get("grading_entries_valid") and rp.get("grading_violations") == 0 and rp.get("dead_P_equations") == 0)
    return out, S


def fold_structure(rows, cols, S):
    """the structural facts of the written proof of Theorem 33 on the rank-48 fold: rows split into 24 with
    degree-1 cells in symbols 0, 1 and 24 with degree-5 cells; the B-side monomials of the one-sided cells between a
    degree-1 row and its six cycle columns are pure in x_0, x_1; every off-diagonal equation at x_0^2 x_2 x_3 x_4 x_5
    or x_1^2 x_2 x_3 x_4 x_5 has exactly one term and that term contains a P_u coefficient of a Jacobian cell."""
    rl, _ = L.links(rows, cols, range(6))
    kind1 = [R for R in rows if rl[R][0][1] == 1 and rl[R][1][1] == 1]
    kind2 = [R for R in rows if rl[R][0][1] == 5 and rl[R][1][1] == 5]
    pure = True
    for t, (side, a, b, m) in enumerate(S.vars):
        if side == "B":
            R, K = S.rows[b], S.cols[a]
            if R in kind1 and R[0] - K[0] == 1 and any(m[v] for v in range(2, 6)):
                # cells of A-degree 1 between a degree-1 row and its six cycle columns: the only B monomials with a
                # variable x_2..x_5 are P_0, P_1 on the two Jacobian cells
                if sorted(m) != [0, 1, 1, 1, 1, 1]:
                    pure = False
    single = 0
    total = 0
    contains_P = 0
    for key, terms in S.eqs.items():
        tag, p, q, M = key
        if p != q and tag == "AB" and (M == (2, 0, 1, 1, 1, 1) or M == (0, 2, 1, 1, 1, 1)):
            total += 1
            if len(terms) == 1:
                single += 1
                a, b = terms[0]
                if any(sorted(S.vars[t][3]) == [0, 1, 1, 1, 1, 1] for t in (a, b)):
                    contains_P += 1
    return {"rows_degree1_in_0_1": len(kind1), "rows_degree5_in_0_1": len(kind2), "one_sided_B_pure_in_x0_x1": pure,
            "offdiag_x_u^2_prodx_equations": total, "single_term": single, "single_term_with_P_coefficient": contains_P}


def p6_theorem33():
    c6 = load_json("data/gd_lv_folds_C6.json")["items"]
    grad = [d for d in c6 if d["gate"]["verdict"] == "gradable"]
    rows, cols = L.parse_cfg(grad[0]["rep"])
    v, S = slice_verdict(rows, cols)
    struct = fold_structure(rows, cols, S)
    thm33 = v["verdict"] == "sliced_no_P_term" and v["n_peeled"] == 0 and v["n_forced_zero"] == 96 and v["dead_P_equations"] == 96 and struct["single_term"] == struct["offdiag_x_u^2_prodx_equations"] == struct["single_term_with_P_coefficient"] > 0 and struct["one_sided_B_pure_in_x0_x1"] and struct["rows_degree1_in_0_1"] == 24 == struct["rows_degree5_in_0_1"]
    # the other four C6 folds: sliced_no_P_term as well (they have no P term already)
    others = []
    for d in c6:
        if d is grad[0]:
            continue
        vv, _ = slice_verdict(*L.parse_cfg(d["rep"]))
        others.append(vv["verdict"])
    # every degree-3 class with a P cell in every generator
    table = {}
    for f in ("gd_w3g_deg3_S2345_N8", "gd_w3g_deg3_S345_N12"):
        js = load_json(f"data/{f}.json")
        items = [it for it in js["items"] if it["every_generator_has_P_cell"]]
        if QUICK:
            items = [it for it in items if it["rank"] <= 48][:3] if f.endswith("N8") else items[:2]
        out = []
        for it in items:
            r2, c2 = L.parse_cfg(it["rep"])
            vv, _ = slice_verdict(r2, c2)
            out.append({"rank": it["rank"], "gate": it["gate"]["verdict"], "slice": vv["verdict"], "forced": vv["n_forced_zero"], "peeled": vv["n_peeled"], "replay": vv.get("replay_valid")})
        table[f] = {"n_tested": len(out), "verdicts": dict(Counter(o["slice"] for o in out)), "items": out}
    # control: K(1,2,3,3,3,3) carries explicit factorisations at psi = 5/3, so it must not be killed
    vk, _ = slice_verdict(*G.koszul_config((1, 2, 3, 3, 3, 3)))
    control = vk["verdict"] in ("gradable_after_slice",) and vk["dead_P_equations"] == 0
    resolved = all(o["slice"] in ("gradable_after_slice", "sliced_no_P_term") and (o["slice"] != "gradable_after_slice" or o["replay"]) for t in table.values() for o in t["items"])
    ok = thm33 and all(o == "sliced_no_P_term" for o in others) and control and resolved
    return ok, {"theorem33_fold_C6_111_111": v, "structure": struct, "other_C6_folds_slice": others, "degree3_classes_with_P_cell_everywhere": table, "control_K123333": vk}


# ----------------------------------------------------------------------------------------------------------
# P7: G_15 (x) K_2(d) complete
# ----------------------------------------------------------------------------------------------------------
def p7_g15k2():
    import gdslice
    from gdsolve import System
    p = HERE / "data" / "gd_w3g_g15k2_sliced.json.gz"
    if not p.exists():
        p = HERE / "data" / "gd_w3g_g15k2_sliced.json"
    if not p.exists():
        return False, {"error": "record data/gd_w3g_g15k2_sliced.json(.gz) not found"}
    rec = load_json(str(p.relative_to(HERE)))
    counts = {"n_not_gradable": rec["n_not_gradable"], "n_sliced": rec["n_sliced"], "missing": len(rec["missing"]), "slice_verdicts": rec["slice_verdicts"],
              "replays_valid": rec["replays_valid"], "in_class": rec["in_class"], "wave3c_gate": rec["wave3c_gate_verdicts"], "digest": rec["digest_sha256"][:16], "cpu_seconds": rec["cpu_seconds"]}
    complete = rec["n_not_gradable"] == 12930 and rec["n_sliced"] == 12930 and not rec["missing"] and rec["slice_verdicts"] == {"gradable_after_slice": 12930} and rec["replays_valid"] == 12930 \
        and rec["in_class"] == 15360 and rec["wave3c_gate_verdicts"] == {"NOT_GRADABLE": 12930, "no_P_term": 1126, "gradable": 1304}
    items = {it[0]: it for it in rec["items"]}
    digest = hashlib.sha256("\n".join(f"{it[0]} {it[1]} {it[9]}" for it in rec["items"]).encode()).hexdigest()
    digest_ok = digest == rec.get("digest_items_sha256")
    # the Wave 3f sample agrees
    old = load_json("data/gd_lv_tensor_n4_r15_K2.json.gz")
    sample_ok = all(o["id"] in items and items[o["id"]][1] == o["verdict"] and items[o["id"]][2] == o["n_vars"] for o in old["slice"])
    # stored certificates replayed
    certs = sorted((HERE / "logs" / "g15k2_certs").glob("*.json.gz"))
    if QUICK:
        certs = certs[:4]
    replays, fault_detected = [], None
    for cp in certs:
        c = json.loads(gzip.open(cp).read())
        rows = [tuple((t[0], tuple(t[1]))) for t in c["rows"]]
        cols = [tuple((t[0], tuple(t[1]))) for t in c["cols"]]
        S = System(rows, cols)
        S.build_equations()
        rp = gdslice.verify_slice_certificate(rows, cols, c["certificate"], S)
        good = bool(rp.get("steps_valid") and rp.get("grading_entries_valid") and rp.get("grading_violations") == 0 and rp.get("dead_P_equations") == 0)
        blob = json.dumps(c["certificate"], sort_keys=True, default=str).encode()
        sha16 = hashlib.sha256(blob).hexdigest()[:16]
        replays.append({"id": c["id"], "valid": good, "n_steps": len(c["certificate"]["steps"]), "sha_matches_record": sha16 == items[c["id"]][9]})
        if fault_detected is None and good:
            bad = json.loads(json.dumps(c["certificate"]))
            try:
                bad["nu"][0][-1] = bad["nu"][0][-1] + 1                      # one weight moved by one
                rb = gdslice.verify_slice_certificate(rows, cols, bad, S)
                fault_detected = not (rb.get("steps_valid") and rb.get("grading_entries_valid") and rb.get("grading_violations") == 0)
            except Exception as e:  # noqa: BLE001
                fault_detected = f"fault not applicable: {e!r}"[:200]
    # live recomputation
    live = []
    ids = [o[0] for o in sorted(rec["items"], key=lambda o: o[2])][:3 if QUICK else 30]
    items_cls = load_json("data/gd_lv_classes_n4_r15.json.gz")["ranks"]["15"]["items"]
    for ident in ids:
        ci = int(ident.split("_")[0][1:])
        dv = tuple(int(ch) for ch in ident.split("_d")[1])
        X = L.parse_cfg(items_cls[ci]["rep"])
        rows, cols = L.tensor_config(X, L.koszul_config(dv, (4, 5)))
        t1 = time.time()
        v, _ = slice_verdict(rows, cols)
        live.append({"id": ident, "verdict": v["verdict"], "n_vars": v["n_vars"], "stored_verdict": items[ident][1], "stored_n_vars": items[ident][2], "replay": v.get("replay_valid"), "s": round(time.time() - t1, 1)})
    live_ok = all(o["verdict"] == o["stored_verdict"] == "gradable_after_slice" and o["n_vars"] == o["stored_n_vars"] and o["replay"] for o in live)
    ok = complete and sample_ok and all(r["valid"] and r["sha_matches_record"] for r in replays) and len(replays) > 0 and fault_detected is True and live_ok and digest_ok
    return ok, {"counts": counts, "complete": complete, "wave3f_sample_240_agrees": sample_ok, "digest_of_items_recomputed": digest_ok, "certificate_replays": replays,
                "planted_fault_detected": fault_detected, "live": live, "live_ok": live_ok}


# ----------------------------------------------------------------------------------------------------------
# P8: homotopy gate on explicit objects with a P cell in every generator
# ----------------------------------------------------------------------------------------------------------
def p8_homotopy():
    import gdnullhom as N
    import gdtwolevel as TW2
    P6 = {(1, 1, 1, 1, 1, 1): 1}
    primes = (61,) if QUICK else (61, 73)
    objects = [("rank48_c222_222_k1333", (2, 2, 2), (2, 2, 2), (1, 3, 3, 3), {2: 1}), ("rank48_c123_123_k1333", (1, 2, 3), (1, 2, 3), (1, 3, 3, 3), {2: 1})]
    if not QUICK:
        objects.append(("rank48_c114_114_k1333", (1, 1, 4), (1, 1, 4), (1, 3, 3, 3), {2: 1, "cycle": 1}))
    out, ok = [], True
    for name, dx, fy, kd, split in objects:
        for p in primes:
            psi = N.psi_mod(5, 3, p)
            A, B, _, _ = N.rank48(p, dx, fy, kd, 5, 3, split)
            F = N.dwork_form(psi, p)
            rows, cols = N.reconstruct_types6(A, B)
            rd, cd = {R: 1 for R in rows}, {K: 1 for K in cols}
            everywhere = GT.has_prodx_everywhere(rd, cd)[0]
            deg3 = TW2.degree3_symbols(rows, cols)
            sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
            t1 = time.time()
            sol = N.solve_homotopy(A, B, P6, sup0, sup1, p)
            exact = bool(sol["solvable"] and N.check_homotopy(A, B, sol["h0"], sol["h1"], P6, p))
            rec = {"object": name, "p": p, "is_mf": N.check_mf(A, B, F, p), "rank": len(A), "P_cell_in_every_generator": everywhere, "degree3_symbols": list(deg3),
                   "solvable": sol["solvable"], "n_unknowns": sol["n_unknowns"], "n_equations": sol["n_equations"], "rank_homogeneous": sol["rank_homogeneous"],
                   "rank_augmented": sol["rank_augmented"], "tangent_dim": sol["tangent_dim"], "exact_Qh_plus_hQ_eq_P_id": exact, "s": round(time.time() - t1, 1)}
            good = rec["is_mf"] and everywhere and sol["solvable"] and exact and len(deg3) == 3
            rec["passed"] = bool(good)
            ok = ok and good
            out.append(rec)
    # control: the Kummer biplane at psi = 0 is NOT null-homotopic (rank 161 against 162)
    p = 61
    A, B = N.kummer_biplane(p)
    rows, cols = N.reconstruct_types6(A, B)
    sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
    sol = N.solve_homotopy(A, B, P6, sup0, sup1, p)
    control = {"solvable": sol["solvable"], "rank_homogeneous": sol["rank_homogeneous"], "rank_augmented": sol["rank_augmented"], "n_unknowns": sol["n_unknowns"]}
    ctrl_ok = (not sol["solvable"]) and sol["rank_augmented"] == sol["rank_homogeneous"] + 1
    # planted fault: a corrupted entry of A makes the stored solution fail the exact check
    A2, B2, _, _ = N.rank48(61, (2, 2, 2), (2, 2, 2), (1, 3, 3, 3), 5, 3, {2: 1})
    rows, cols = N.reconstruct_types6(A2, B2)
    sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
    sol = N.solve_homotopy(A2, B2, P6, sup0, sup1, 61)
    i0 = next(i for i in range(len(A2)) if A2[i][0])
    m0 = next(iter(A2[i0][0]))
    A2[i0][0][m0] = (A2[i0][0][m0] + 1) % 61
    fault = sol["solvable"] and not N.check_homotopy(A2, B2, sol["h0"], sol["h1"], P6, 61)
    return ok and ctrl_ok and fault, {"objects": out, "biplane_psi0_control": control, "control_not_null_homotopic": ctrl_ok, "fault_corrupted_entry_detected": bool(fault)}


# ----------------------------------------------------------------------------------------------------------
def main():
    plan = [("P1_two_level_lemma", p1_two_level), ("P2_degree3_divisibility", p2_degree3), ("P3_level_profile_counting", p3_profiles),
            ("P4_seeded_searches_reproduced", p4_seeded), ("P5_degree3_enumeration", p5_deg3), ("P6_theorem33_fold_and_sliced_gates", p6_theorem33),
            ("P7_G15xK2_complete", p7_g15k2), ("P8_homotopy_gate_explicit_objects", p8_homotopy)]
    for name, fn in plan:
        if ONLY and name.split("_")[0] not in ONLY:
            continue
        t1 = time.time()
        try:
            ok, detail = fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            ok, detail = False, {"exception": repr(e)[:400], "trace": traceback.format_exc()[-1200:]}
        record(name, ok, detail)
        CHECKS[name]["elapsed_s"] = round(time.time() - t1, 1)
    ok = all(c["passed"] for c in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": ok, "mode": "quick" if QUICK else "full", "threads": THREADS, "elapsed_s": round(time.time() - T0, 1),
           "machine": {"system": platform.system(), "machine": platform.machine(), "python": platform.python_version()}}
    (HERE / "receipts").mkdir(exist_ok=True)
    txt = json.dumps(rec, indent=1, default=str)
    (HERE / "receipts" / "verify_gd_pcell_w3g.json").write_text(txt)
    (HERE / "receipts" / f"verify_gd_pcell_w3g_{rec['mode']}.json").write_text(txt)
    print(f"{'ALL PASSED' if ok else 'SOME CHECKS FAILED'}: {sum(1 for c in CHECKS.values() if c['passed'])}/{len(CHECKS)} checks, {rec['elapsed_s']}s ({rec['mode']} mode)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
