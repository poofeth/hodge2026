#!/usr/bin/env python3
"""cross-check of the C++ single-sharer rule (bin/gd_enum_ss, state mode) against lib/gdenum_ss_ref.py on stored and
fresh random partial states and on the rank-48 positive control.  Usage: python3 scratch/ss_crosscheck.py [n_fresh]
Prints a summary and writes logs/ss_crosscheck.json."""
from __future__ import annotations

import itertools
import json
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
import gdenum_ss_ref as SS  # noqa: E402
from gdtypes import NV, ZERO, canon  # noqa: E402

BIN = HERE / ".build_cache" / "gd_enum_ss"
PAIRS = list(itertools.combinations(range(NV), 2))


def ty_from_tokens(tok):
    return (int(tok[0]), canon([int(x) for x in tok[1:7]]))


def parse_eval(text):
    """list of dicts per EVAL block: verdict, dems (open), ssrow, sscol, demfail"""
    out = []
    cur = None
    for line in text.splitlines():
        if line.startswith("EVAL invalid"):
            out.append({"invalid": True})
        elif line.startswith("EVAL "):
            cur = {"invalid": False, "dems": [], "ssrow": [], "sscol": [], "demfail": 0}
            for kv in line.split()[1:]:
                k, v = kv.split("=")
                cur[k] = int(v)
        elif line.startswith("DEM "):
            head, rest = line.split(" ||")
            htok = head.split(" | ")
            h = htok[0].split()
            raw = [ty_from_tokens(c.split()) for c in htok[1:]]
            feas = [ty_from_tokens(c.split()) for c in rest.split(" | ")[1:]] if rest.strip() else []
            cur["dems"].append({"kind": h[1], "pair": (int(h[2]), int(h[3])), "raw": raw, "feasible": feas})
        elif line.startswith("SSROW ") or line.startswith("SSCOL "):
            parts = line.split(" | ")
            h = parts[0].split()
            cur["ssrow" if h[0] == "SSROW" else "sscol"].append({"pair": (int(h[1]), int(h[2])), "raw": [ty_from_tokens(c.split()) for c in parts[1:]]})
        elif line.startswith("DEMFAIL"):
            cur["demfail"] = int(line.split("=")[1])
        elif line.startswith("ENDEVAL"):
            out.append(cur)
            cur = None
    return out


def cxx_eval(states, ss=1, fault=0):
    script = []
    for st in states:
        script.append(G.state_script(st["rmax"], "full", st["rows"], st["cols"], st.get("forbidden", ()), cmds=("EVAL",), fault=fault).replace("FAULT", f"SS {ss}\nFAULT"))
    proc = subprocess.run([str(BIN), "state"], input="".join(script), capture_output=True, text=True, timeout=3600)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:500])
    return parse_eval(proc.stdout)


def load_types(lst):
    return [(int(t[0]), tuple(int(x) for x in t[1])) for t in lst]


def random_state(rng, rmax, steps):
    """root R_0 = 0 with a random degree vector, its six columns, present partners of a random absent set M,
    forbidden absent partners; then random feasible additions"""
    d = [rng.randint(1, 5) for _ in range(NV)]
    R0 = (0, ZERO)
    K = [G.col_type(R0, u, d[u]) for u in range(NV)]
    nM = rng.randint(0, min(15, rmax - 16))
    M = set(rng.sample(PAIRS, nM))
    rows = [R0] + [G.row_type(K[u], v, 6 - d[v]) for (u, v) in PAIRS if (u, v) not in M]
    cols = list(K)
    forb = [G.row_type(K[u], v, 6 - d[v]) for (u, v) in M]
    if G.state_links(rows, cols) is None:
        return None
    for _ in range(steps):
        defs = G.feasible_candidates_ref(rows, cols, rmax, forb)
        defs = [x for x in defs if x[3]]
        if not defs:
            break
        kind, idx, sym, cands = rng.choice(defs)
        X, _ = rng.choice(cands)
        if kind == "col":
            rows = rows + [X]
        else:
            cols = cols + [X]
        if G.state_links(rows, cols) is None:
            return None
    return {"rmax": rmax, "rows": rows, "cols": cols, "forbidden": forb}


def compare(states, ss=1, fault=0):
    res = cxx_eval(states, ss, fault)
    assert len(res) == len(states)
    stats = {"n": len(states), "verdict_mismatch": 0, "ssraw_mismatch": 0, "open_mismatch": 0, "decided_pairs": 0, "open_demands": 0,
             "states_with_decided": 0, "states_with_open": 0, "verdict_hist": {}, "invalid": 0}
    bad = []
    for st, r in zip(states, res):
        if r.get("invalid"):
            stats["invalid"] += 1
            continue
        v_ref = SS.full_verdict_ss_ref(st["rows"], st["cols"], st["rmax"], st.get("forbidden", ()), fault=fault, ss=ss)
        stats["verdict_hist"][str(r["verdict"])] = stats["verdict_hist"].get(str(r["verdict"]), 0) + 1
        if v_ref != r["verdict"]:
            stats["verdict_mismatch"] += 1
            bad.append(("verdict", st, v_ref, r["verdict"]))
        if r["verdict"] in (1, 2, 3):
            continue
        dref = SS.ss_demands_ref(st["rows"], st["cols"], fault) if ss else []
        ref_raw = sorted(((D["kind"], D["pair"], tuple(sorted(D["raw"]))) for D in dref))
        cxx_raw = sorted([("col", x["pair"], tuple(sorted(x["raw"]))) for x in r["ssrow"]] + [("row", x["pair"], tuple(sorted(x["raw"]))) for x in r["sscol"]])
        if ss and ref_raw != cxx_raw:
            stats["ssraw_mismatch"] += 1
            bad.append(("ssraw", st, ref_raw, cxx_raw))
        stats["decided_pairs"] += len(ref_raw)
        stats["states_with_decided"] += bool(ref_raw)
        if ss:
            od, drule = SS.open_demands_ref(st["rows"], st["cols"], st["rmax"], st.get("forbidden", ()), fault)
            ref_open = sorted((D["kind"], D["pair"], tuple(sorted(D["raw"])), tuple(sorted(D["feasible"]))) for D in od) if not drule else None
            cxx_open = sorted((x["kind"], x["pair"], tuple(sorted(x["raw"])), tuple(sorted(x["feasible"]))) for x in r["dems"]) if not r["demfail"] else None
            if drule != r["demfail"] or ref_open != cxx_open:
                stats["open_mismatch"] += 1
                bad.append(("open", st, (drule, ref_open), (r["demfail"], cxx_open)))
            if od:
                stats["open_demands"] += len(od)
                stats["states_with_open"] += 1
    return stats, bad


def main():
    n_fresh = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    t0 = time.time()
    rec = {}
    stored = json.load(open(HERE / "data" / "gd_enum_eval_states.json"))["states"]
    states = [{"rmax": s["rmax"], "rows": load_types(s["rows"]), "cols": load_types(s["cols"]), "forbidden": load_types(s.get("forbidden", []))} for s in stored]
    stats, bad = compare(states)
    print("stored states:", stats, f"({time.time()-t0:.1f}s)", flush=True)
    rec["stored"] = stats
    # fresh random states at larger RMAX (more room for decided pairs)
    rng = random.Random(20270102)
    fresh = []
    while len(fresh) < n_fresh:
        rmax = rng.choice([22, 23, 24, 26, 32, 40, 48])
        st = random_state(rng, rmax, rng.randint(2, 30))
        if st is not None:
            fresh.append(st)
    for fault in (0, 6, 7):
        stats, bad2 = compare(fresh, fault=fault)
        bad += bad2
        print(f"fresh states fault={fault}:", stats, f"({time.time()-t0:.1f}s)", flush=True)
        rec[f"fresh_fault{fault}"] = stats
    # positive control: rank 48 tensor product, full state and random sub-states at RMAX 48
    rows, cols = SS.control_rank48()
    ctrl = [{"rmax": 48, "rows": rows, "cols": cols, "forbidden": []}]
    for k in range(40):
        nr = rng.randint(20, 48)
        nc = rng.randint(20, 48)
        sub = {"rmax": 48, "rows": rng.sample(rows, nr), "cols": rng.sample(cols, nc), "forbidden": []}
        ctrl.append(sub)
    for fault in (0, 7):
        stats, bad3 = compare(ctrl, fault=fault)
        res = cxx_eval(ctrl, 1, fault)
        verdicts = [r["verdict"] for r in res]
        print(f"rank-48 control fault={fault}: verdicts {sorted(set(verdicts))}, full-state verdict {verdicts[0]}, cross-check {stats}", flush=True)
        rec[f"control_fault{fault}"] = {"verdicts": verdicts, "stats": stats}
        bad += bad3
    rec["n_bad"] = len(bad)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "logs").mkdir(exist_ok=True)
    (HERE / "logs" / "ss_crosscheck.json").write_text(json.dumps(rec, default=str, indent=1))
    for b in bad[:5]:
        print("MISMATCH", json.dumps(b, default=str)[:800])
    print("total mismatches:", len(bad), f"({time.time()-t0:.1f}s)")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
