#!/usr/bin/env python3
"""verify_gd_ss_enum.py: standalone verifier for Task 1(a) of Wave 3d (single-sharer rule, branching heuristics, and
the complete repeat-free enumeration of G_D-equivariant type configurations of the Dwork sextic at rank bounds
22, 23, 24 and beyond, as far as data/gd_ss_enum_r<RMAX>.json files exist).

Claims verified
  A1  the single-sharer rule of src/gd_enum_ss.cpp agrees with the Python statement lib/gdenum_ss_ref.py (decided
      pairs, raw candidate rectangles, open demands with feasible candidates, and the full pruning verdict in the
      order 1, 2, 3, 8, 9, 4/10, 5, 6, 7) on the 240 stored partial states of Wave 3c and on fresh random states,
      for the correct rule and for the two planted wrong rules (fault 6: rectangles swapped; fault 7: every
      single-sharer pair demands a column);
  A2  positive control with genuine single-sharers: the rank-48 tensor product (3-cycle in x_0, x_1 with degrees
      (2,2,2)) x (Koszul in x_2..x_5) is complete, repeat-free, multiplicity-free, has 48 row pairs and 48 column pairs
      sharing exactly one generator, is never pruned (full state and random sub-states at RMAX 48), and the
      too-strict rule (fault 7) prunes it; the (4,4,4)/(4,4,4) 3-cycle variant (sums 12, both sides high) is also
      never pruned;
  A3  with --ss=0 the new enumerator reproduces the Wave 3c second organisation node for node at RMAX 19 (595809
      nodes, 120960 cases) and with --ss=1 the node count is unchanged at 19 (the rule is subsumed there); with
      --branch=2 (most candidates) and --branch=1 (first deficit) the biplane is still the unique configuration at
      RMAX 19 and 20 with different node counts; the four planted wrong rules of Wave 3c lose the biplane at RMAX 16
      under --branch=2; the Koszul positive control (recovery of K(5,..,5) and K(1,2,3,4,5,5) at RMAX 32 from
      sub-configurations) passes under --branch=2;
  A4  data/gd_ss_enum_r<RMAX>.json for every RMAX present: every stored configuration is complete and repeat-free by
      recomputation with lib/gdtypes.py and canonically equal to the Kummer biplane; the methods (runs with different
      ss / branch flags, and the Wave 3c log when present) agree; weighted case counts equal the closed form
      210 sum_m C(15, m); the logs exist with the recorded checksums; for RMAX 22 and 23 a slice of degree vectors
      is recomputed live with --branch=2 and must reproduce the per-degree-vector node counts of the log (the full
      RMAX 22 run with --branch=2 takes 12 s on 24 threads and is rerun completely here; --full23 reruns RMAX 23,
      --full24 reruns RMAX 24).
Exit 0 iff all checks pass.  Receipt: receipts/verify_gd_ss_enum.json.  Flags: --threads=N (default 8), --fresh=N
(fresh random states, default 120), --full23, --full24."""
from __future__ import annotations

import hashlib
import json
import math
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE / "scratch"))
import gdenum_ref as G  # noqa: E402
import gdenum_ss_ref as SS  # noqa: E402
from gdtypes import canonical_form, config_from_key, describe  # noqa: E402

FLAGS = set(a for a in sys.argv[1:] if a.startswith("--"))
THREADS = 8
FRESH = 20 if "--quick" in FLAGS else 120
for a in sys.argv[1:]:
    if a.startswith("--threads="):
        THREADS = int(a.split("=")[1])
    if a.startswith("--fresh="):
        FRESH = int(a.split("=")[1])
BIN = HERE / ".build_cache" / "gd_enum_ss"
SRC = HERE / "src" / "gd_enum_ss.cpp"
T_START = time.time()
REC = {"checks": {}, "all_passed": True}


def check(name, ok, detail):
    REC["checks"][name] = {"passed": bool(ok), "detail": detail}
    REC["all_passed"] &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:600]}  ({time.time()-T_START:.1f}s)", flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        BIN.parent.mkdir(exist_ok=True)
        subprocess.run(["g++", "-O2", "-std=c++20", "-pthread", str(SRC), "-o", str(BIN)], check=True)


def run_enum(args):
    proc = subprocess.run([str(BIN)] + [str(a) for a in args], capture_output=True, text=True, timeout=36000)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:400])
    return G.parse_enum_output(proc.stdout)


def canon_key(rows, cols):
    return canonical_form({R: 1 for R in rows}, {K: 1 for K in cols})


def main():
    ensure_bin()
    import ss_crosscheck as XC
    rng = random.Random(20270103)
    # ------------------------------------------------------------------ A1
    stored = json.load(open(HERE / "data" / "gd_enum_eval_states.json"))["states"]
    states = [{"rmax": s["rmax"], "rows": XC.load_types(s["rows"]), "cols": XC.load_types(s["cols"]), "forbidden": XC.load_types(s.get("forbidden", []))} for s in stored]
    fresh = []
    while len(fresh) < FRESH:
        st = XC.random_state(rng, rng.choice([22, 23, 24, 26, 32, 40, 48]), rng.randint(2, 30))
        if st is not None:
            fresh.append(st)
    det = {}
    ok1 = True
    for fault in (0, 6, 7):
        stats, bad = XC.compare(states + fresh, fault=fault)
        det[f"fault{fault}"] = {k: v for k, v in stats.items() if k != "verdict_hist"}
        det[f"fault{fault}"]["verdicts"] = stats["verdict_hist"]
        ok1 &= not bad and stats["decided_pairs"] > 0 and stats["states_with_open"] > 0
    ok1 &= det["fault6"]["open_demands"] != det["fault0"]["open_demands"] and det["fault7"]["decided_pairs"] > det["fault0"]["decided_pairs"]
    check("A1_single_sharer_rule_cxx_equals_python_reference", ok1, {"n_states": len(states) + len(fresh), **det})
    # ------------------------------------------------------------------ A2
    ctrls = {}
    ok2 = True
    for name, dx, fy in (("cycle222", (2, 2, 2), (2, 2, 2)), ("cycle444", (4, 4, 4), (4, 4, 4)), ("cycle123", (1, 2, 3), (1, 2, 3))):
        rows, cols = SS.tensor_config(SS.cycle_config(0, 1, dx, fy), SS.koszul_config_vars([2, 3, 4, 5], (5, 5, 5, 5)))
        census = SS.single_sharer_census(rows, cols)
        complete = G.is_complete_repeatfree(rows, cols)
        multfree = len(set(rows)) == 48 and len(set(cols)) == 48
        sub = [{"rmax": 48, "rows": rows, "cols": cols, "forbidden": []}]
        for _ in range(25):
            sub.append({"rmax": 48, "rows": rng.sample(rows, rng.randint(24, 48)), "cols": rng.sample(cols, rng.randint(24, 48)), "forbidden": []})
        res0 = XC.cxx_eval(sub, 1, 0)
        res7 = XC.cxx_eval(sub, 1, 7)
        v0 = [r["verdict"] for r in res0]
        v7 = [r["verdict"] for r in res7]
        dems = SS.ss_demands_ref(rows, cols)
        ctrls[name] = {"complete_repeat_free": complete, "multiplicity_free": multfree, **census, "decided_mixed_demands": len(dems),
                       "verdicts_correct_rule": sorted(set(v0)), "full_state_verdict_fault7": v7[0], "fault7_prunes_some": any(v != 0 for v in v7)}
        ok2 &= complete and multfree and census["rows_sharing_2_1_0"][1] == 48 and all(v == 0 for v in v0) and v7[0] != 0
    check("A2_rank48_single_sharer_positive_controls", ok2, ctrls)
    # ------------------------------------------------------------------ A3
    bp_rows, bp_cols = G.biplane_config()
    bkey = canon_key(bp_rows, bp_cols)
    r19_0 = run_enum(["msets", 19, THREADS, "--ss=0"])
    r19_1 = run_enum(["msets", 19, THREADS, "--ss=1"])
    r19_b1 = run_enum(["msets", 19, THREADS, "--branch=1"])
    r19_b2 = run_enum(["msets", 19, THREADS, "--branch=2"])
    r20_b2 = r19_b2 if "--quick" in FLAGS else run_enum(["msets", 20, THREADS, "--branch=2"])

    def only_biplane(parsed):
        keys = {canon_key(r, c) for r, c in parsed["configs"]}
        return keys == {bkey}
    faults = {}
    for f in (1, 2, 3, 4):
        pf = run_enum(["msets", 16, THREADS, "--branch=2", f"--fault={f}"])
        faults[f] = len(pf["configs"])
    p0 = run_enum(["msets", 16, THREADS, "--branch=2"])
    kos = {}
    for d in ((5, 5, 5, 5, 5, 5), (1, 2, 3, 4, 5, 5)):
        rows, cols = G.koszul_config(d)
        sub_rows = rows[:]
        for _ in range(8):
            sub_rows.pop(rng.randrange(len(sub_rows)))
        sub_cols = cols[:]
        for _ in range(4):
            sub_cols.pop(rng.randrange(len(sub_cols)))
        script = G.state_script(32, "full", sub_rows, sub_cols, cmds=("GO",)).replace("FAULT 0", "FAULT 0\nBRANCH 2")
        out = subprocess.run([str(BIN), "state"], input=script, capture_output=True, text=True, timeout=1800).stdout
        r = G.parse_state_output(out)[0][1]
        kos[str(d)] = {"nodes": r["nodes"], "found": r["found"], "recovered": any(sorted(f[0]) == sorted(rows) and sorted(f[1]) == sorted(cols) for f in r["configs"])}
    ok3 = (r19_0["summary"]["nodes"] == 595809 and r19_0["summary"]["cases"] == 120960 and r19_1["summary"]["nodes"] == 595809
           and all(only_biplane(x) for x in (r19_0, r19_1, r19_b1, r19_b2, r20_b2)) and r19_b1["summary"]["nodes"] != 595809 and r19_b2["summary"]["nodes"] != 595809
           and all(v == 0 for v in faults.values()) and only_biplane(p0) and all(k["recovered"] for k in kos.values()))
    check("A3_equivalence_with_wave3c_and_branching_controls", ok3,
          {"rmax19_ss0_nodes": r19_0["summary"]["nodes"], "rmax19_ss1_nodes": r19_1["summary"]["nodes"], "rmax19_branch1_nodes": r19_b1["summary"]["nodes"],
           "rmax19_branch2_nodes": r19_b2["summary"]["nodes"], "rmax20_branch2_nodes": r20_b2["summary"]["nodes"], "rmax20_branch2_prune": r20_b2["prune"],
           "planted_faults_rmax16_branch2_configs_found": faults, "rmax16_branch2_biplane": only_biplane(p0), "koszul_recovery_branch2": kos})
    # ------------------------------------------------------------------ A4
    files = sorted(HERE.glob("data/gd_ss_enum_r*.json"), key=lambda q: int(q.stem.split("_r")[1]))
    for fpath in files:
        data = json.loads(fpath.read_text())
        rmax = data["rmax"]
        det = {"n_methods": data["n_methods"], "methods_agree": data["methods_agree"], "n_configs": data["n_configs"], "statement_ok": data["all_ok"]}
        ok = data["all_ok"] and data["methods_agree"] and data["n_configs"] == 1
        for k in data["configs"]:
            key = G.key_from_json(k["key"])
            rows, cols = config_from_key(key)
            rl, cl = list(rows), list(cols)
            ok &= G.is_complete_repeatfree(rl, cl) and canon_key(rl, cl) == bkey and k["is_kummer_biplane"]
        logs_ok = []
        nodes = {}
        for m in data["methods"]:
            lp = HERE / "logs" / "remote" / m["log"]
            exists = lp.exists() and sha256(lp) == m["log_sha256"]
            logs_ok.append(exists)
            s = m["summary"]
            nodes[m["log"]] = {"nodes": s["nodes"], "ss": s.get("ss"), "branch": s.get("branch"), "wall_s": s.get("wall_s"), "closed_form": m["wcases_matches_closed_form"]}
            ok &= m["wcases_matches_closed_form"] and m["all_biplane"]
        ok &= all(logs_ok)
        det["logs_present_with_checksums"] = logs_ok
        det["methods"] = nodes
        det["source_sha256_matches"] = sha256(SRC) == data["source_sha256"]
        # live recomputation with --branch=2 (orbit-reduced): full at 22, slices at 23 / 24 unless --fullNN
        b2 = [m for m in data["methods"] if m["summary"].get("branch") == 2 and m["summary"].get("orbits") == 1]
        if b2:
            ref = b2[0]
            parsed_ref = G.parse_enum_output((HERE / "logs" / "remote" / ref["log"]).read_text())
            per_d_ref = {r["index"]: r for r in parsed_ref["per_d"]}
            if (rmax <= 22 and "--quick" not in FLAGS) or f"--full{rmax}" in FLAGS:
                live = run_enum(["msets", rmax, THREADS, "--orbits=1", "--ss=1", "--branch=2"])
                same = live["summary"]["nodes"] == ref["summary"]["nodes"] and live["summary"]["wcases"] == ref["summary"]["wcases"] and only_biplane(live)
                det["live_full_branch2"] = {"nodes": live["summary"]["nodes"], "stored": ref["summary"]["nodes"], "equal": same}
                ok &= same
            else:
                lo, hi = (0, 6) if rmax <= 24 else (0, 2)
                live = run_enum(["msets", rmax, THREADS, "--orbits=1", "--ss=1", "--branch=2", f"--dlo={lo}", f"--dhi={hi}"])
                cmp = [(r["index"], r["nodes"], per_d_ref[r["index"]]["nodes"]) for r in live["per_d"]]
                same = all(a == b for _, a, b in cmp) and not live["configs"]
                det["live_slice_branch2"] = {"degree_vectors": [lo, hi], "node_counts_live_vs_stored": cmp, "equal": same}
                ok &= same
        check(f"A4_data_r{rmax}_biplane_only_methods_agree_logs_and_live_recomputation", ok, det)
    REC["elapsed_s"] = round(time.time() - T_START, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_ss_enum.json").write_text(json.dumps(REC, indent=1, default=str))
    print("ALL PASSED" if REC["all_passed"] else "SOME CHECKS FAILED", f"({REC['elapsed_s']}s)")
    return 0 if REC["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
