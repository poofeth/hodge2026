#!/usr/bin/env python3
"""verify_gd_r25_w3e.py: verifier of the Wave 3e part of Task 1 that concerns the corridor below rank 32: the
ingestion of the completed rank-25 run of the Wave 3d enumerator, and the maximal-defect root rule
(src/gd_enum_md.cpp, rules 11 and 12) used as a second search tree at rank bounds 22..25.

Checks
  R1  rank 25, ingestion: the log is re-parsed; its only configuration is complete, repeat-free and canonically the
      Kummer (16, 6, 2) biplane; the weighted case count equals 210 * sum_{m <= 9} C(15, m) = 5843040; the per-M and
      per-d node totals equal the SUMMARY total; checksums; no host string in the log or in the data file.
  R2  the chain 21..25: every data/gd_ss_enum_r<RMAX>.json is consistent (biplane only), hence psi != 0 forces rank >= 26.
  R3  the max-D rule as a second tree: data/gd_maxd_enum_r22..r25.json (biplane only, complete range, closed-form
      counts); node counts strictly below the plain most-candidates tree; per-M comparison at rank bound 25.
  R4  live controls of the rule (quick): with --maxd=0 the new source is node for node the Wave 3d enumerator; with
      --maxd=1 the biplane is the unique configuration at rank bounds 16..19; the planted fault 8 (threshold |M| - 1)
      loses it; state mode: K(5,5,5,5,5,5) is recovered from a sub-configuration with MAXD 0 and the rank-48
      configuration C_3(2,2,2) x K_4(5,5,5,5) (every generator has defect 1) with MAXD 1 but not with MAXD 0.
  R5  (full mode) live slices: the complete rank-bound-22 run with the rule, and the degree vector (1,1,1,1,1,1) at rank
      bound 25 in both trees, must reproduce the stored node counts.
  R6  planted faults of the ingestion: a log with an injected address is refused; a corrupted configuration line is
      not accepted as the biplane.
Options: --quick (skips R5), --threads=N.  Receipt: receipts/verify_gd_r25_w3e.json; exit 0 iff all checks pass.
"""
from __future__ import annotations

import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
import gdenum_ref as G  # noqa: E402
import gdenum_ss_ref as SS  # noqa: E402
import gd_enum_ingest_w3e as ING  # noqa: E402

CACHE = HERE / ".build_cache"
CHECKS = {}
T0 = time.time()


def record(name, ok, detail):
    CHECKS[name] = {"passed": bool(ok), "detail": detail}
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:1100]}", flush=True)


def build(name):
    src, out = HERE / "src" / f"{name}.cpp", CACHE / name
    if not out.exists() or out.stat().st_mtime < src.stat().st_mtime:
        CACHE.mkdir(exist_ok=True)
        cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
        subprocess.run([cxx, "-O2", "-std=c++20", "-pthread", str(src), "-o", str(out)], check=True)
    return out


def run_enum(binp, args, timeout=3600):
    out = subprocess.run([str(binp)] + [str(a) for a in args], capture_output=True, text=True, timeout=timeout)
    assert out.returncode == 0, out.stderr[:300]
    return G.parse_enum_output(out.stdout)


def canon(rows, cols):
    return ING.canon_key(rows, cols)


def main(argv):
    quick = "--quick" in argv
    threads = next((int(a.split("=")[1]) for a in argv if a.startswith("--threads=")), max(2, min(8, (os.cpu_count() or 4) // 2)))
    bkey = canon(*G.biplane_config())
    # ------------------------------------------------------------------ R1
    d25 = json.loads((HERE / "data" / "gd_ss_enum_r25.json").read_text())
    m = d25["methods"][0]
    logp = HERE / "logs" / "remote" / m["log"]
    text = logp.read_text()
    parsed = G.parse_enum_output(text)
    s = parsed["summary"]
    cfg_ok = len(parsed["configs"]) == 1 and G.is_complete_repeatfree(*parsed["configs"][0]) and canon(*parsed["configs"][0]) == bkey
    closed = 210 * sum(math.comb(15, k) for k in range(0, 10))
    pm = sum(v["nodes"] for v in parsed["per_m"].values())
    pd = sum(r["nodes"] for r in parsed["per_d"])
    hosts = ING.host_strings(text) + ING.host_strings(json.dumps(d25))
    ok1 = (d25["all_ok"] and cfg_ok and s["rmax"] == 25 and s["wcases"] == closed == 5843040 and s["cases"] == 730175 and pm == pd == s["nodes"] == 5955146697
           and ING.sha256(logp) == m["log_sha256"] and not hosts and s["branch"] == 2 and s["ss"] == 1 and s["orbits"] == 1 and len(parsed["per_d"]) == 210)
    record("R1_rank25_run_ingested_biplane_only", ok1, {"nodes": s["nodes"], "cases": s["cases"], "weighted_cases": s["wcases"], "closed_form": closed, "wall_s": s["wall_s"],
                                                       "threads": s["threads"], "configurations": len(parsed["configs"]), "is_biplane": cfg_ok, "per_M_nodes": {k: v["nodes"] for k, v in sorted(parsed["per_m"].items())},
                                                       "host_strings": len(hosts), "log_sha256": m["log_sha256"][:16], "statement": d25["statement"]})
    # ------------------------------------------------------------------ R2
    chain = {}
    ok2 = True
    for r in (21, 22, 23, 24, 25):
        d = json.loads((HERE / "data" / f"gd_ss_enum_r{r}.json").read_text())
        good = d["all_ok"] and d["methods_agree"] and d["n_configs"] == 1 and d["configs"][0]["is_kummer_biplane"] and d["configs"][0]["describe"]["n_jacobian"] == 0 \
            and d["configs"][0]["describe"]["n_prodx"] == 0 and d["configs"][0]["describe"]["rank"] == 16
        chain[r] = {"n_methods": d["n_methods"], "nodes": [mm["summary"]["nodes"] for mm in d["methods"]], "ok": bool(good)}
        ok2 = ok2 and good
    record("R2_chain_21_to_25_biplane_only_psi_nonzero_needs_rank_26", ok2, {"chain": chain, "rank_floor_for_psi_nonzero": 26})
    # ------------------------------------------------------------------ R3
    cross, ok3 = {}, True
    for r in (22, 23, 24, 25):
        dm = json.loads((HERE / "data" / f"gd_maxd_enum_r{r}.json").read_text())
        mm = dm["methods"][0]
        sm = mm["summary"]
        plain = json.loads((HERE / "data" / f"gd_ss_enum_r{r}.json").read_text())
        pl = next(x["summary"]["nodes"] for x in plain["methods"] if x["summary"].get("branch") == 2 and x["summary"].get("ss") == 1)
        good = dm["all_ok"] and sm.get("maxd") == 1 and sm["nodes"] < pl and mm["prune"]["rule11"] > 0 and dm["configs"][0]["is_kummer_biplane"] \
            and dm["source"] == "src/gd_enum_md.cpp" and ING.sha256(HERE / "logs" / "remote" / mm["log"]) == mm["log_sha256"]
        cross[r] = {"nodes_with_rule": sm["nodes"], "nodes_plain_tree": pl, "ratio": round(sm["nodes"] / pl, 3), "rule11": mm["prune"]["rule11"], "rule12": mm["prune"]["rule12"],
                    "wall_s": sm["wall_s"], "ok": bool(good)}
        if r == 25:
            plain_pm = parsed["per_m"]
            cross[r]["per_M_nodes_with_rule"] = {k: v["nodes"] for k, v in sorted(mm["per_m"].items(), key=lambda kv: int(kv[0]))}
            cross[r]["per_M_ratio"] = {str(k): round(mm["per_m"][str(k)]["nodes"] / plain_pm[k]["nodes"], 3) for k in sorted(plain_pm)}
        ok3 = ok3 and good
    record("R3_max_defect_rule_second_tree_at_22_to_25", ok3, cross)
    # ------------------------------------------------------------------ R4
    md, ss = build("gd_enum_md"), build("gd_enum_ss")
    a = run_enum(ss, ["msets", 18, threads, "--orbits=1", "--ss=1", "--branch=2"])
    b = run_enum(md, ["msets", 18, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=0"])
    c = run_enum(md, ["msets", 18, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=1"])
    c19 = run_enum(md, ["msets", 19, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=1"])
    f8 = run_enum(md, ["msets", 17, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=1", "--fault=8"])
    from gdtypes import describe

    def only(pr):
        """exactly one configuration, of rank 16, complete and repeat-free with 96 power cells of degree 3: by the
        slot-count theorem (Wave 3b, rank 16 forces the biplane) this is the Kummer biplane; the canonical comparison
        itself is made once in R1"""
        if len(pr["configs"]) != 1:
            return False
        rows, cols = pr["configs"][0]
        ds = describe({R: 1 for R in rows}, {K: 1 for K in cols})
        return G.is_complete_repeatfree(rows, cols) and ds["rank"] == 16 and ds["n_power_cells"] == 96 and ds["power_degrees"] == [3]
    rng = random.Random(20270301)

    def state_go(rows, cols, rmax, maxd, drop_r, drop_c):
        sr, sc = rows[:], cols[:]
        for _ in range(drop_r):
            sr.pop(rng.randrange(len(sr)))
        for _ in range(drop_c):
            sc.pop(rng.randrange(len(sc)))
        script = G.state_script(rmax, "full", sr, sc, cmds=("GO",)).replace("FAULT 0", f"FAULT 0\nBRANCH 2\nMAXD {maxd}")
        out = subprocess.run([str(md), "state"], input=script, capture_output=True, text=True, timeout=1800).stdout
        r = G.parse_state_output(out)[0][1]
        return {"nodes": r["nodes"], "found": r["found"], "recovered": any(sorted(f[0]) == sorted(rows) and sorted(f[1]) == sorted(cols) for f in r["configs"])}
    krows, kcols = G.koszul_config((5, 5, 5, 5, 5, 5))
    kos = state_go(krows, kcols, 32, 0, 8, 4)
    crows, ccols = SS.control_rank48()
    c48_1 = state_go(crows, ccols, 48, 1, 3, 2)
    c48_0 = state_go(crows, ccols, 48, 0, 3, 2)
    ok4 = (a["summary"]["nodes"] == b["summary"]["nodes"] and a["prune"] == {k: v for k, v in b["prune"].items() if k in a["prune"]} and only(a) and only(b) and only(c) and only(c19)
           and c["summary"]["nodes"] <= b["summary"]["nodes"] and len(f8["configs"]) == 0 and kos["recovered"] and c48_1["recovered"] and not c48_0["recovered"] and c48_0["found"] == 0)
    record("R4_live_controls_of_the_max_defect_rule", ok4, {"rmax18_nodes_wave3d_source": a["summary"]["nodes"], "rmax18_nodes_maxd0": b["summary"]["nodes"], "rmax18_nodes_maxd1": c["summary"]["nodes"],
                                                            "rmax19_nodes_maxd1": c19["summary"]["nodes"], "rmax19_rule11_prunes": c19["prune"]["rule11"], "biplane_unique_16_to_19": only(c) and only(c19),
                                                            "fault8_rmax17_configurations": len(f8["configs"]), "koszul_rank32_recovery_MAXD0": kos,
                                                            "rank48_control_recovery_MAXD1": c48_1, "rank48_control_MAXD0": c48_0})
    # ------------------------------------------------------------------ R5
    if not quick:
        t1 = time.time()
        d22 = json.loads((HERE / "data" / "gd_maxd_enum_r22.json").read_text())["methods"][0]["summary"]
        live22 = run_enum(md, ["msets", 22, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=1"])
        pl25 = run_enum(ss, ["msets", 25, threads, "--orbits=1", "--ss=1", "--branch=2", "--dlo=0", "--dhi=1"])
        md25 = run_enum(md, ["msets", 25, threads, "--orbits=1", "--ss=1", "--branch=2", "--maxd=1", "--dlo=0", "--dhi=1"])
        st_pl = parsed["per_d"][0]["nodes"]
        st_md = G.parse_enum_output((HERE / "logs" / "remote" / "msets_r25_b2_maxd1.log").read_text())["per_d"][0]["nodes"]
        ok5 = (live22["summary"]["nodes"] == d22["nodes"] and only(live22) and pl25["per_d"][0]["nodes"] == st_pl and md25["per_d"][0]["nodes"] == st_md
               and not pl25["configs"] and not md25["configs"])
        record("R5_live_slices_reproduce_stored_node_counts", ok5, {"rmax22_with_rule_nodes_live": live22["summary"]["nodes"], "stored": d22["nodes"],
                                                                   "rmax25_d111111_plain_live": pl25["per_d"][0]["nodes"], "stored_plain": st_pl,
                                                                   "rmax25_d111111_with_rule_live": md25["per_d"][0]["nodes"], "stored_with_rule": st_md, "seconds": round(time.time() - t1, 1)})
    # ------------------------------------------------------------------ R6
    with tempfile.TemporaryDirectory() as td:
        bad1 = Path(td) / "with_address.log"
        fake = ".".join(str(x) for x in (10, 1, 2, 3))          # an address-like string, assembled here so that no literal address is in this file
        bad1.write_text(text + f"\n# run on {fake}\n")
        try:
            ING.ingest(25, [str(bad1)], out_name="_should_not_exist.json")
            refused = False
        except SystemExit:
            refused = True
        cfgline = next(ln for ln in text.splitlines() if ln.startswith("CFG "))
        tok = cfgline.split()
        i = tok.index("C") + 1
        tok[i] = str(int(tok[i]) + 1)                       # shift the degree of one column type
        rows, cols = G.parse_cfg(" ".join(tok))
        corrupted_ok = G.is_complete_repeatfree(rows, cols) and canon(rows, cols) == bkey
    junk = HERE / "data" / "_should_not_exist.json"
    ok6 = refused and not corrupted_ok and not junk.exists()
    record("R6_planted_faults_of_the_ingestion", ok6, {"log_with_an_address_refused": refused, "corrupted_configuration_accepted_as_biplane": corrupted_ok})
    allok = all(c_["passed"] for c_ in CHECKS.values())
    rec = {"checks": CHECKS, "all_passed": allok, "mode": "quick" if quick else "full", "threads": threads, "elapsed_s": round(time.time() - T0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_r25_w3e.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if allok else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
