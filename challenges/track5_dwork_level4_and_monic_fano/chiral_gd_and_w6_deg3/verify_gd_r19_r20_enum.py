#!/usr/bin/env python3
"""verify_gd_r19_r20_enum.py: standalone verifier for Task 1(b) of Wave 3c Thread 2c: complete type enumeration of
reduced G_D-equivariant matrix factorisations of the Dwork sextic at rank bounds 19 and 20 (and, beyond the brief,
21 and 22).

Claim verified.  Every reduced G_D-equivariant matrix factorisation of F_psi of rank <= 20 has the type configuration
of the Kummer (16,6,2) biplane (rank 16, all power degrees 3, no Jacobian or prodx cell, hence psi = 0).  The data
files are read as they are: a file whose field mirror_cross_check is "complete" enters the two-organisation
statement, any other file (second organisation only) is checked for consistency and reported separately.  Final state
of this thread: data/gd_rowfirst_configs_r21.json is complete (both organisations, the mirror orbit-reduced), so the
two-organisation statement is rank <= 21, psi != 0 forces rank >= 22; data/gd_rowfirst_configs_r22.json holds the
second organisation only (no mirror run at that rank), which gives rank <= 22, psi != 0 forces rank >= 23, as a
one-organisation result.

Repeat-free hypothesis.  This verifier certifies it for rank <= 21 with gd_no_repeat_r21_lemma.py (a repeat forces
rank >= 22).  A STRONGER lemma exists in this directory, proved by the parent thread: gd_repeat_rank32_lemma.py
(receipt receipts/gd_repeat_rank32_lemma.json): a repeat forces rank >= 32 (the companion row of the a-class needs ten
more rows, disjoint from the twenty servers of R_0), so the repeat-free enumerator src/gd_enum_rf.cpp is complete
for every rank <= 31.  It is not re-derived or rerun here; the weaker lemma is all that ranks 19, 20, 21 need.

Checks
  E0  repeat lemma: gd_no_repeat_r21_lemma.py is rerun (a repeated power symbol forces rank >= 22, so ranks <= 21 are
      repeat-free; with the Wave 3b slot-count theorem they are multiplicity-free);
  E0b the stronger repeat lemma of the main thread: gd_repeat_rank32_lemma.py is rerun (a repeated power symbol forces
      rank >= 32, so the repeat-free enumerator is complete for every rank <= 31; needed for the rank 22 data);
  E1  Gamma arithmetic of the C++ enumerator against lib/gdtypes.py on 20000 random pairs of types;
  E2  gate (a): the C++ mirror of the Wave 3b row-first enumeration reproduces the Wave 3b receipts exactly
      (50610 seeds / 50696 nodes at RMAX 17, 5695410 / 5697173 at RMAX 18) and returns, at RMAX 16, 17, 18, exactly
      one configuration, canonically equal to the biplane of data/gd_rowfirst_configs_r18.json; the second
      organisation (open single-sharers, full rules) returns the same; orbit-reduced runs reproduce the weighted
      totals;
  E3  gate (b): the independent Python reference (lib/gdenum_ref.py) agrees with the C++ mirror seed by seed (node
      counts and completions) on random seeds at RMAX 17, 18, 19, 20 (--ref17: all 50610 seeds of RMAX 17);
  E4  the derived quantities of the full rules (links, missing symbols, definitely-absent partner counts, strangers of
      complete types, feasible candidates, pruning verdict) agree between C++ and a Python statement of the rules on
      stored and fresh random partial states;
  E5  soundness: no sub-state of a known complete repeat-free configuration (Kummer biplane, generalised Koszul
      configurations K(d) of rank 32) is pruned at RMAX = rank, and no partner is declared absent;
  E5b structural explanation (not used for pruning): a column X = P_uv - x e_w of a partner of the root is adjacent to
      at most three rows sharing a column with the root unless d_u = d_v = 3 = x (exhaustive, 63000 cases);
  E6  positive control (c): seeded with sub-configurations of rank-32 Koszul configurations and RMAX = 32 the
      completion DFS recovers them (both rule sets), so the search is not vacuous beyond the biplane;
  E7  planted faults (d): a corrupted biplane seed has no completion at RMAX 16; four deliberately wrong pruning
      rules lose the biplane; a fifth wrong rule (invisible in the final output) is caught by E4; a corrupted stored
      configuration is rejected by the completeness recomputation;
  E8, E9 (E10)  data/gd_rowfirst_configs_r19.json, _r20.json (_r21.json): seed counts equal the closed form
      210 sum_m C(15,m) 16^m, both organisations agree, every stored configuration is complete and repeat-free by
      recomputation with lib/gdtypes.py and canonically equal to the biplane, the logs exist with matching checksums
      and summaries, and live recomputations reproduce the stored seed, case and node counts exactly (RMAX 19: the
      orbit-reduced mirror and the second organisation, complete; RMAX 20: the second organisation orbit-reduced,
      complete, and the unreduced mirror on one degree vector; RMAX 21: slices of both organisations;
      --full19 / --full20 / --full21 rerun the heavy organisations completely on this machine);
  E11 data/gd_rowfirst_configs_r22.json (added by the main thread): the second organisation at RMAX 22, orbit-reduced,
      run on the validation node; only the biplane.  It is a ONE-organisation result (the mirror is not feasible at
      22) and is reported as such; a slice of the degree vectors is recomputed live.
Exit 0 iff all checks pass.  Writes receipts/verify_gd_r19_r20_enum.json.
"""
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
import gdenum_ref as G  # noqa: E402
from gdtypes import NV, canon  # noqa: E402

FLAGS = set(a for a in sys.argv[1:] if a.startswith("--"))
SLICE22 = (0, 6)          # degree vectors recomputed live at RMAX 22 (second organisation, orbit-reduced)
THREADS = 8
for a in sys.argv[1:]:
    if a.startswith("--threads="):
        THREADS = int(a.split("=")[1])

_CANON = {}


def canon_cached(rows, cols):
    k = (tuple(sorted(rows)), tuple(sorted(cols)))
    if k not in _CANON:
        _CANON[k] = G.canon_key(rows, cols)
    return _CANON[k]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_enum(mode, rmax, extra=()):
    return G.parse_enum_output(G.run_cxx([mode, rmax, THREADS] + list(extra)))


def seed_line(d, M, fs):
    return " ".join(map(str, d)) + f" {len(M)} " + " ".join(f"{u} {v}" for u, v in M) + " " + " ".join(map(str, fs))


def sample_seed(rmax, rng):
    d = rng.choice(G.DEGREE_VECTORS)
    m = rng.randrange(0, rmax - 16 + 1)
    M = tuple(sorted(rng.sample(G.PAIRS, m)))
    fs = []
    for (u, v) in M:
        fs.append(rng.choice([f for f in range(1, 6) if f != 6 - d[v]]))
        fs.append(rng.choice([f for f in range(1, 6) if f != 6 - d[u]]))
    return d, M, tuple(fs)


def cxx_seedlist(rmax, seeds, rules="w3b"):
    txt = G.run_cxx(["seedlist", rmax, rules], "\n".join(seed_line(*s) for s in seeds) + "\n")
    res, cfgs = {}, {}
    for line in txt.splitlines():
        tok = line.split()
        if tok[0] == "SEED":
            res[int(tok[1])] = (int(tok[2].split("=")[1]), int(tok[3].split("=")[1]))
        elif tok[0] == "SEEDCFG":
            cfgs.setdefault(int(tok[1]), []).append(G.parse_cfg(line))
    return res, cfgs


def eval_compare(states, fault=0):
    """C++ EVAL against the Python statement of the rules; returns (mismatches, verdict histogram, counters)"""
    script = "".join(G.state_script(rmax, "full", rows, cols, forb, cmds=("EVAL",), fault=fault) for rmax, rows, cols, forb in states)
    res = G.parse_state_output(G.run_cxx(["state"], script))
    bad = 0
    hist = {}
    nD = ns0 = 0
    for (rmax, rows, cols, forb), (_, ev) in zip(states, res):
        vref = G.full_verdict_ref(rows, cols, rmax, forb)
        hist[vref] = hist.get(vref, 0) + 1
        ok = (not ev.get("invalid")) and ev["verdict"] == vref
        if ok and vref != 1:
            ref = G.state_eval_ref(rows, cols, forb)
            for R in rows:
                a, b = ev["rows"][R], ref["rows"][R]
                nD += b["D"] > 0
                ns0 += b["s0"] > 0
                ok &= (a["miss"], a["D"], a["s0"]) == (b["miss"], b["D"], b["s0"])
            for K in cols:
                a, b = ev["cols"][K], ref["cols"][K]
                ok &= (a["miss"], a["D"], a["s0"]) == (b["miss"], b["D"], b["s0"])
        if ok and vref == 0:
            dref = G.feasible_candidates_ref(rows, cols, rmax, forb)
            ok &= len(dref) == len(ev["defs"])
            if ok:
                for dr, dc in zip(dref, ev["defs"]):
                    ok &= (dr[0], dr[1], dr[2]) == (dc["kind"], dc["idx"], dc["sym"]) and [c[0] for c in dr[3]] == dc["cands"]
        bad += not ok
    return bad, hist, {"rows_with_absent_partners": nD, "complete_rows_with_strangers": ns0}


def load_types(lst):
    return [(int(t[0]), tuple(int(x) for x in t[1])) for t in lst]


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}

    def check(name, ok, detail):
        rec["checks"][name] = {"passed": bool(ok), "detail": detail}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:460]}  ({time.time() - t0:.1f}s)", flush=True)

    G.cxx_bin()
    bp_rows, bp_cols = G.biplane_config()
    bp_key = canon_cached(bp_rows, bp_cols)
    w3b = {r: json.loads((HERE / "data" / f"gd_rowfirst_configs_r{r}.json").read_text()) for r in (17, 18)}

    # ---------------------------------------------------------------- E0
    proc = subprocess.run([sys.executable, str(HERE / "gd_no_repeat_r21_lemma.py")], capture_output=True, text=True)
    lem = json.loads((HERE / "receipts" / "gd_no_repeat_r21_lemma.json").read_text())
    cnt = lem["checks"]["iv_v_counting_min_servers_20_rows_and_columns"]["detail"]
    check("E0_repeat_lemma_rank_le_21_is_repeat_free", proc.returncode == 0 and lem["all_passed"]
          and cnt["row_with_repeat"]["min_servers_histogram"] == {"20": 62500} and cnt["column_with_repeat"]["min_servers_histogram"] == {"20": 62500},
          {"exit": proc.returncode, "steps": {k: v["passed"] for k, v in lem["checks"].items()},
           "row_repeat_min_servers": cnt["row_with_repeat"]["min_servers_histogram"], "rank_bound": cnt["row_with_repeat"]["rank_bound"]})

    # ---------------------------------------------------------------- E0b
    proc32 = subprocess.run([sys.executable, str(HERE / "gd_repeat_rank32_lemma.py")], capture_output=True, text=True)
    lem32 = json.loads((HERE / "receipts" / "gd_repeat_rank32_lemma.json").read_text())
    dis = lem32["checks"]["D_servers_of_R0_and_R1_are_disjoint"]["detail"]
    eq = lem32["checks"]["E_equality_at_rank_32_kummer_extension_U1"]["detail"]
    lemma32_ok = proc32.returncode == 0 and lem32["all_passed"] and dis["D1_coincidences"] == 0 and dis["D2_coincidences"] == 0 \
        and eq["S0"] == 20 and eq["S1"] == 10 and eq["rank"] == 32
    check("E0b_repeat_lemma_rank_le_31_is_repeat_free", lemma32_ok,
          {"exit": proc32.returncode, "steps": {k: v["passed"] for k, v in lem32["checks"].items()}, "D1_cases": dis["D1_cases"], "D2_cases": dis["D2_cases"],
           "equality_example": {"rank": eq["rank"], "S0": eq["S0"], "S1": eq["S1"]}})

    # ---------------------------------------------------------------- E1
    rng = random.Random(1)

    def rnd_type():
        return (rng.randrange(-40, 40), canon([rng.randrange(6) for _ in range(NV)]))
    pairs, lines = [], []
    for _ in range(20000):
        R = rnd_type()
        if rng.random() < 0.7:
            K = G.add_e(R, rng.randrange(NV), -rng.randrange(-2, 9))
            if rng.random() < 0.2:
                K = G.add_e(K, rng.randrange(NV), rng.choice([6, -6, 3, 1]))
        else:
            K = rnd_type()
        pairs.append((R, K))
        lines.append(f"{R[0]} {' '.join(map(str, R[1]))} {K[0]} {' '.join(map(str, K[1]))}")
    out = G.run_cxx(["symtest"], "\n".join(lines) + "\n").splitlines()
    fmt = lambda T: f"{T[0]} {' '.join(map(str, T[1]))}"  # noqa: E731
    bad = npow = 0
    for (R, K), line in zip(pairs, out):
        a, b, c = [x.strip() for x in line.split("|")]
        s = G.power_symbol(R, K)
        npow += s is not None
        if int(a) != (-1 if s is None else s) or b != fmt(G.add_e(R, 3, -2)) or c != fmt(G.add_e(K, 0, 4)):
            bad += 1
    check("E1_gamma_arithmetic_cxx_vs_gdtypes", bad == 0 and len(out) == 20000 and npow > 1000, {"pairs": len(out), "power_cells": npow, "mismatches": bad})

    # ---------------------------------------------------------------- E2 gate (a)
    d2 = {}
    ok2 = True
    for rmax in (16, 17, 18):
        s = run_enum("seeds", rmax)
        m = run_enum("msets", rmax)
        so = run_enum("seeds", rmax, ["--orbits=1"])
        mo = run_enum("msets", rmax, ["--orbits=1"])
        per_m, tot = {mm: 210 * math.comb(15, mm) * 16 ** mm for mm in range(rmax - 15)}, None
        tot = sum(per_m.values())
        keys = [{canon_cached(*c) for c in x["configs"]} for x in (s, m, so, mo)]
        okr = all(k == {bp_key} for k in keys) and s["summary"]["seeds"] == tot and so["summary"]["wseeds"] == tot \
            and mo["summary"]["wcases"] == m["summary"]["cases"] == sum(210 * math.comb(15, mm) for mm in range(rmax - 15))
        if rmax in w3b:
            okr &= s["summary"]["seeds"] == w3b[rmax]["n_seeds"] and s["summary"]["nodes"] == w3b[rmax]["n_nodes"]
        d2[rmax] = {"seeds": s["summary"]["seeds"], "nodes": s["summary"]["nodes"], "w3b_receipt": [w3b[rmax]["n_seeds"], w3b[rmax]["n_nodes"]] if rmax in w3b else None,
                    "msets_cases": m["summary"]["cases"], "msets_nodes": m["summary"]["nodes"], "orbit_seeds": so["summary"]["seeds"],
                    "orbit_weighted_seeds": so["summary"]["wseeds"], "configs_seeds_msets_orbits": [len(k) for k in keys], "only_the_biplane": all(k == {bp_key} for k in keys)}
        ok2 &= okr
    check("E2_gate_a_w3b_counts_and_biplane_only_r16_r17_r18", ok2, d2)

    # ---------------------------------------------------------------- E3 gate (b)
    rng = random.Random(7)
    d3 = {}
    ok3 = True
    for rmax, n in ((17, 40), (18, 40), (19, 40), (20, 40)):
        seeds = [sample_seed(rmax, rng) for _ in range(n)] + [((3,) * 6, (), ()), ((3, 3, 3, 3, 3, 4), (), ())]
        cx, cfgs = cxx_seedlist(rmax, seeds)
        bad = tot_nodes = nfound = 0
        for k, (d, M, fs) in enumerate(seeds):
            rows, cols = G.seed_from(d, M, fs)
            nodes, found = G.ref_run_seed(rmax, rows, cols)
            tot_nodes += nodes
            nfound += len(found)
            cf = sorted((tuple(sorted(r)), tuple(sorted(c))) for r, c in cfgs.get(k, []))
            bad += (nodes, len(found)) != cx[k] or sorted(found) != cf
        d3[rmax] = {"seeds": len(seeds), "reference_nodes": tot_nodes, "completions": nfound, "mismatches": bad}
        ok3 &= bad == 0 and nfound >= 1
    if "--ref17" in FLAGS:
        tot_nodes = nseeds = 0
        found_keys = set()
        for d in G.DEGREE_VECTORS:
            for M, fs, rows, cols in G.seeds_for_d(d, 17):
                nodes, found = G.ref_run_seed(17, rows, cols)
                nseeds += 1
                tot_nodes += nodes
                for r, c in found:
                    found_keys.add(canon_cached(list(r), list(c)))
        d3["full_reference_r17"] = {"seeds": nseeds, "nodes": tot_nodes, "configs": len(found_keys), "only_the_biplane": found_keys == {bp_key}}
        ok3 &= nseeds == 50610 and tot_nodes == 50696 and found_keys == {bp_key}
    elif (HERE / "logs" / "task1b_ref17_full.json").exists():
        d3["full_reference_r17_stored_run"] = json.loads((HERE / "logs" / "task1b_ref17_full.json").read_text())
    check("E3_gate_b_python_reference_equals_cxx_mirror_per_seed", ok3, d3)

    # ---------------------------------------------------------------- E4 state evaluation
    stored = json.loads((HERE / "data" / "gd_enum_eval_states.json").read_text())["states"]
    states = [(s["rmax"], load_types(s["rows"]), load_types(s["cols"]), load_types(s["forbidden"])) for s in stored]
    import gd_enum_r19_r20 as DRV
    rng = random.Random(int(time.time()) if "--fresh" in FLAGS else 99)
    fresh = []
    for _ in range(20):
        rows, cols, forb = DRV.random_state(rng, max_steps=8)
        fresh.append((rng.choice([16, 18, 19, 20, 21, 40]), rows, cols, forb))
    bad, hist, cnts = eval_compare(states + fresh)
    check("E4_state_evaluation_cxx_vs_python_rules", bad == 0 and len(hist) >= 6,
          {"stored_states": len(states), "fresh_states": len(fresh), "mismatches": bad, "verdict_histogram": dict(sorted(hist.items())), **cnts})

    # ---------------------------------------------------------------- E5 soundness on sub-states
    rng = random.Random(5)
    repeat_free_ds = []
    for d in G.DEGREE_VECTORS:
        r, c = G.koszul_config(d)
        if len(set(r)) == 32 and len(set(c)) == 32 and G.is_complete_repeatfree(r, c):
            repeat_free_ds.append(d)
    configs = [("biplane", bp_rows, bp_cols)]
    for d in [(5,) * 6, (1, 2, 3, 4, 5, 5), (1, 1, 1, 1, 1, 1)] + rng.sample(repeat_free_ds, 6):
        perm = list(range(NV))
        rng.shuffle(perm)
        dd = tuple(d[perm[i]] for i in range(NV))
        r, c = G.koszul_config(dd)
        configs.append((f"koszul{dd}", r, c))
    script = ""
    meta = []
    for name, rows, cols in configs:
        rank = len(rows)
        for _ in range(50):
            p, q = rng.choice([0.2, 0.5, 0.8, 0.95]), rng.choice([0.2, 0.5, 0.8, 0.95])
            sr = [R for R in rows if rng.random() < p]
            sc = [K for K in cols if rng.random() < q]
            for rmax in (rank, rank + 1, rank + 4):
                script += G.state_script(rmax, "full", sr, sc, cmds=("EVAL",))
                meta.append((name, rmax))
    res = G.parse_state_output(G.run_cxx(["state"], script))
    false_prunes = sum(1 for _, ev in res if ev.get("invalid") or ev["verdict"] != 0)
    nonzero_d = sum(sum(1 for x in ev["rows"].values() if x["D"]) + sum(1 for x in ev["cols"].values() if x["D"]) for _, ev in res if not ev.get("invalid"))
    tight = sum(sum(1 for x in ev["rows"].values() if x["s0"] == m[1] - 16) for m, (_, ev) in zip(meta, res) if not ev.get("invalid"))
    check("E5_no_false_prune_on_substates_of_complete_configurations", false_prunes == 0 and nonzero_d == 0 and len(res) == len(meta) and tight > 0 and len(repeat_free_ds) == 205,
          {"repeat_free_generalised_koszul_degree_vectors": len(repeat_free_ds), "configurations": len(configs), "substates": len(res), "false_prunes": false_prunes,
           "partners_wrongly_declared_absent": nonzero_d, "complete_rows_exactly_at_the_stranger_budget": tight})

    # ---------------------------------------------------------------- E5b triple-column lemma (explanatory, not a pruning rule)
    import gdenum_adjacency_check as ADJ
    okadj, dadj = ADJ.run()
    check("E5b_triple_column_lemma_at_most_three_root_sharers", okadj, dadj)

    # ---------------------------------------------------------------- E6 positive control (Koszul recovery)
    d6 = {}
    ok6 = True
    R0 = (0, G.ZERO)
    for d, drops in (((5,) * 6, (0, 8)), ((1, 2, 3, 4, 5, 5), (4,))):
        rows, cols = G.koszul_config(d)
        assert rows[0] == R0
        target = (tuple(sorted(rows)), tuple(sorted(cols)))
        rootcols = [K for K in cols if G.power_symbol(R0, K) is not None]
        for drop in drops:
            srows = rows[:len(rows) - drop]
            for rules in ("w3b", "full"):
                r = G.parse_state_output(G.run_cxx(["state"], G.state_script(32, rules, srows, rootcols)))[0][1]
                got = {(tuple(sorted(a)), tuple(sorted(b))) for a, b in r["configs"]}
                d6[f"K{d}_seed_{len(srows)}rows_6cols_{rules}"] = {"nodes": r["nodes"], "completions": len(got), "recovered": target in got}
                ok6 &= target in got and r["nodes"] > 20
    # the bare root seeds already recover the biplane (E2); record the rank-32 describe of the Koszul control
    rows, cols = G.koszul_config((5,) * 6)
    from gdtypes import describe
    dk = describe({R: 1 for R in rows}, {K: 1 for K in cols})
    d6["koszul_32"] = {"rank": dk["rank"], "power_degrees": dk["power_degrees"], "n_jacobian": dk["n_jacobian"], "prodx_everywhere": dk["prodx_everywhere"]}
    check("E6_positive_control_koszul_rank32_recovered", ok6 and dk["rank"] == 32 and dk["prodx_everywhere"], d6)

    # ---------------------------------------------------------------- E7 planted faults
    d7 = {}
    ok7 = True
    # (i) corrupted biplane seeds at RMAX 16
    half_rows = bp_rows[:9]
    root = half_rows[0]
    root_cols = [K for K in bp_cols if G.power_symbol(root, K) is not None]
    for rules in ("w3b", "full"):
        good = G.parse_state_output(G.run_cxx(["state"], G.state_script(16, rules, half_rows, root_cols)))[0][1]
        bad_cols = [G.add_e(root_cols[0], 1, 1)] + root_cols[1:]          # one column shifted by e_1
        bad1 = G.parse_state_output(G.run_cxx(["state"], G.state_script(16, rules, half_rows, bad_cols)))[0][1]
        bad_rows = half_rows[:8] + [G.add_e(half_rows[8], 2, 1)]          # one row shifted by e_2
        bad2 = G.parse_state_output(G.run_cxx(["state"], G.state_script(16, rules, bad_rows, root_cols)))[0][1]
        recovered = {canon_cached(*c) for c in good["configs"]} == {bp_key}
        d7[f"biplane_seed_{rules}"] = {"clean_seed_completions": good["unique"], "clean_recovers_biplane": recovered,
                                       "corrupted_column_completions": bad1["unique"], "corrupted_row_completions": bad2["unique"]}
        ok7 &= recovered and bad1["unique"] == 0 and bad2["unique"] == 0
    # (ii) deliberately wrong pruning rules
    for k, modes in ((1, ("seeds", "msets")), (2, ("seeds", "msets")), (3, ("msets",)), (4, ("msets",))):
        lost = {}
        for mode in modes:
            r = run_enum(mode, 16, [f"--fault={k}"])
            lost[mode] = r["summary"]["unique_raw"]
        d7[f"fault_{k}_configs_found_at_rmax16"] = lost
        ok7 &= all(v == 0 for v in lost.values())
    badf5, _, _ = eval_compare(states[:120], fault=5)
    d7["fault_5_state_evaluation_mismatches"] = badf5
    ok7 &= badf5 > 0
    # (iii) a corrupted stored configuration is rejected
    cr = list(bp_rows)
    cr[3] = G.add_e(cr[3], 4, 6 - 1)
    d7["corrupted_stored_configuration_complete"] = G.is_complete_repeatfree(cr, bp_cols)
    ok7 &= not d7["corrupted_stored_configuration_complete"] and G.is_complete_repeatfree(bp_rows, bp_cols)
    check("E7_planted_faults_detected", ok7, d7)

    # ---------------------------------------------------------------- E8, E9, E10 data files
    src_sha = sha256(HERE / "src" / "gd_enum_rf.cpp")
    statement = {}
    bonus = {}
    for rmax in (19, 20, 21, 22):
        path = HERE / "data" / f"gd_rowfirst_configs_r{rmax}.json"
        if not path.exists():
            if rmax in (21, 22):
                continue
            check(f"E{rmax - 11}_data_r{rmax}", False, {"error": f"{path.name} missing"})
            continue
        data = json.loads(path.read_text())
        partial = data.get("mirror_cross_check") != "complete"
        per_m = {m: 210 * math.comb(15, m) * 16 ** m for m in range(rmax - 15)}
        per_c = {m: 210 * math.comb(15, m) for m in range(rmax - 15)}
        det = {"mirror_cross_check": data.get("mirror_cross_check"), "n_seeds": data["n_seeds"], "n_nodes": data["n_nodes"], "n_configs": data["n_configs"],
               "host": data["host"], "threads": data["threads"], "elapsed_s": data["elapsed_s"], "in_progress": data.get("in_progress", [])}
        ok = data["rmax"] == rmax and data["all_available_logs_agree"] and data["n_non_biplane_configs"] == 0 and data["source_sha256"] == src_sha
        if partial:
            ok &= rmax in (21, 22) and "seeds_w3b" not in data["methods"] and "msets_full" in data["methods"] and data["n_seeds"] is None
            if rmax >= 22:
                ok &= lemma32_ok          # beyond rank 21 the repeat-free hypothesis rests on the stronger lemma (E0b)
        else:
            ok &= data["n_seeds"] == sum(per_m.values()) and data["both_methods_agree"] is True and {"seeds_w3b", "msets_full"} <= set(data["methods"])
        det["source_sha256_current"] = data["source_sha256"] == src_sha
        # stored configurations: recompute completeness, canonical form, biplane
        cfg_ok = True
        for c in data["configs"]:
            cf = G.key_from_json(c["key"])
            rows = [T for T, _ in cf[0]]
            cols = [T for T, _ in cf[1]]
            cfg_ok &= G.is_complete_repeatfree(rows, cols) and canon_cached(rows, cols) == cf and (cf == bp_key) == c["is_kummer_biplane"] \
                and c["describe"]["rank"] == len(rows) and c["analysis"]["psi_nonzero_necessary_condition"] is False
        ok &= cfg_ok and data["n_configs"] == len(data["configs"]) == 1 and data["configs"][0]["is_kummer_biplane"]
        det["stored_configs_complete_canonical_biplane"] = cfg_ok
        # methods: logs exist, checksums, summaries, closed forms, every log contains the biplane only
        meth = {}
        stored_logs = {}
        for mname, mrec in data["methods"].items():
            sm = mrec["summary"]
            lp = HERE / mrec["log"]
            okm = lp.exists() and sha256(lp) == mrec["log_sha256"]
            if okm:
                pl = G.parse_enum_output(lp.read_text())
                orbit = bool(sm.get("orbits"))
                okm &= pl["summary"] == sm and {canon_cached(*c) for c in pl["configs"]} == {bp_key}
                for m, cnt in pl["per_m"].items():
                    okm &= cnt.get("wcases" if orbit else "cases") == per_c[m]
                    if sm["mode"] == "seeds":
                        okm &= cnt.get("wseeds" if orbit else "seeds") == per_m[m]
                okm &= set(pl["per_m"]) == set(per_m) and sm["rmax"] == rmax and sm["fault"] == 0 and sm["unique_raw"] == 1 \
                    and sm.get("dlo", 0) == 0 and sm.get("dhi", 210) == 210 and len(pl["per_d"]) == 210
                stored_logs.setdefault((sm["mode"], orbit), []).append(pl)
            meth[mname] = {"log_ok_and_consistent": bool(okm), "mode": sm["mode"], "rules": sm["rules"], "orbits": sm.get("orbits", 0), "nodes": sm["nodes"],
                           "wall_s": sm["wall_s"], "threads": sm["threads"], "host": mrec.get("host"), "build": "final" if mrec.get("build") == "final source" else "first build"}
            ok &= okm
        det["methods"] = meth
        # live recomputation.  Seed, case and node counts are deterministic functions of the algorithm, so a rerun
        # (complete, or restricted to a slice of the 210 degree vectors) must reproduce the stored logs exactly.
        live = {}
        full = f"--full{rmax}" in FLAGS
        runs = []      # (mode, orbit-reduced?, slice of degree vector indices or None)
        if rmax == 19:
            runs += [("seeds", True, None), ("msets", False, None)] + ([("seeds", False, None)] if full else [])
        elif rmax == 20:
            runs += [("msets", True, None), ("seeds", False, (104, 105))] + ([("seeds", True, None), ("msets", False, None), ("seeds", False, None)] if full else [])
        elif rmax == 21:
            runs += [("msets", True, (0, 20))] + ([("seeds", True, (0, 2))] if not partial else []) \
                + ([("msets", True, None), ("msets", False, None)] + ([("seeds", True, None)] if not partial else []) if full else [])
        elif rmax == 22:
            runs += [("msets", True, SLICE22)] + ([("msets", True, None)] if full else [])
        for mode, orbit, sl in runs:
            extra = (["--orbits=1"] if orbit else []) + ([f"--dlo={sl[0]}", f"--dhi={sl[1]}"] if sl else [])
            r = run_enum(mode, rmax, extra)
            sm = r["summary"]
            key = ("seeds_w3b" if mode == "seeds" else "msets_full") + ("_orbits" if orbit else "") + (f"_slice_{sl[0]}_{sl[1]}" if sl else "")
            refs = stored_logs.get((mode, orbit), [])
            okl = bool(refs)
            if sl is None:
                okl &= {canon_cached(*c) for c in r["configs"]} == {bp_key} and sm["wcases"] == sum(per_c.values())
                if mode == "seeds":
                    okl &= sm["wseeds"] == sum(per_m.values())
                okl &= all(ref["summary"]["nodes"] == sm["nodes"] and ref["summary"]["seeds"] == sm["seeds"] for ref in refs)
            else:
                for ref in refs:
                    want = {x["index"]: (x["cases"], x["seeds"], x["nodes"], x["found"]) for x in ref["per_d"] if sl[0] <= x["index"] < sl[1]}
                    got = {x["index"]: (x["cases"], x["seeds"], x["nodes"], x["found"]) for x in r["per_d"]}
                    okl &= want == got and len(got) == sl[1] - sl[0]
            live[key] = {"cases": sm["cases"], "seeds": sm["seeds"], "nodes": sm["nodes"], "reproduces_stored_log": bool(okl), "wall_s": sm["wall_s"]}
            ok &= okl
        det["live_recomputation"] = live
        det["statement"] = data["statement"]
        if partial:
            bonus[rmax] = {"rank_bound": rmax, "status": "second organisation only" + (", mirror cross-check in progress" if rmax == 21 else " (no mirror run at this rank)"),
                           "only_the_biplane": bool(ok)}
            check({21: "E10_bonus_data_r21_second_organisation_only_mirror_in_progress", 22: "E11_bonus_data_r22_second_organisation_only"}[rmax], ok, det)
        else:
            statement[rmax] = ok
            label = {19: "E8_data_r19_complete_enumeration_biplane_only", 20: "E9_data_r20_complete_enumeration_biplane_only",
                     21: "E10_bonus_data_r21_complete_enumeration_biplane_only", 22: "E11_bonus_data_r22_complete_enumeration_biplane_only"}[rmax]
            check(label, ok, det)

    top = max([r for r, v in statement.items() if v and all(statement.get(q) for q in range(19, r + 1))] + [18])
    top1 = top
    while bonus.get(top1 + 1, {}).get("only_the_biplane"):
        top1 += 1
    rec["result"] = {"largest_rank_bound_verified_by_both_organisations": top,
                     "largest_rank_bound_verified_by_the_second_organisation": top1,
                     "statement_second_organisation": (f"rank <= {top1} forces the Kummer biplane; for psi != 0 the rank is >= {top1 + 1} "
                                                       "(one search organisation beyond the two-method bound)"),
                     "statement": f"rank <= {top} forces the Kummer biplane (psi = 0); for psi != 0 every reduced G_D-equivariant matrix factorisation has rank >= {top + 1}",
                     "bonus": bonus,
                     "remark": ("the repeat-free hypothesis is certified for rank <= 21 by E0 and for rank <= 31 by E0b (gd_repeat_rank32_lemma.py: "
                                "a repeat forces rank >= 32), so the enumerator is complete for every rank <= 31")}
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_r19_r20_enum.json").write_text(json.dumps(rec, indent=1, default=str))
    print(rec["result"]["statement"])
    if top1 > top:
        print(rec["result"]["statement_second_organisation"])
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
