#!/usr/bin/env python3
"""Search the six square family u_i = sum_k C[i][k] L_k^2 for a Q-rational rank 426 configuration.

Entries of C in {-1, 0, 1} make every support two combination split over Q as soon as its two nonzero
entries have opposite signs, since minus their product is then 1. A row of support one with a negative
entry makes u_i + x_4^2 or u_i + x_5^2 a difference of two squares, which splits as well. The search
counts, for each candidate, how many of the fifteen pairings carry two independent rational splits, and
then calls the helper to report the Hilbert function of the four variable Jacobian quotient (smoothness)
and the rank of the Hankel form of a random weighted sum of the surface classes.
"""
import argparse
import json
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEN = os.path.join(ROOT, "tools", "q426_general.py")
EXE = os.path.join(ROOT, ".build_cache", "q426")
LDEF = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 1, 1, 1], [1, -1, 1, -1]]


def run(args):
    C, L, tag = args
    out = os.path.join(ROOT, "data", "tmp_over_%s.json" % tag)
    spec = repr({"L": L, "C": C})
    try:
        p = subprocess.run([sys.executable, "-I", GEN, "--over", spec, "--out", out, "--quiet"],
                           capture_output=True, text=True, timeout=900)
        if p.returncode:
            return {"C": C, "error": p.stderr[-300:]}
        js = json.load(open(out))
        st = js["stats"]
        res = {"C": C, "two": st["with_two_splits"], "one": st["with_one_split"],
               "alarm": st["plane_alarm"], "n112": js["counts"]["112"], "nsurf": js["nsurf"]}
        if js["counts"]["112"] == 0:
            os.remove(out)
            return res
        q = subprocess.run([EXE, "--mode", "probe", "--design", out], capture_output=True, text=True, timeout=1800)
        jq = json.loads(q.stdout[q.stdout.index("{"):q.stdout.rindex("}") + 1])
        res["hilbert_ok"] = jq.get("hilbert_matches_smooth_expectation")
        res["rank"] = jq.get("probe_best_rank")
        res["file"] = out if res["rank"] and res["rank"] >= 380 else None
        if not res["file"]:
            os.remove(out)
        return res
    except Exception as e:
        return {"C": C, "error": str(e)[:300]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--count", type=int, default=32)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--seed", type=int, default=20270102)
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    cands = []
    seen = set()
    while len(cands) < a.count:
        C = []
        # two rows of support one with a negative entry feed the x_4 and x_5 splits
        cols = rng.sample(range(6), 2)
        C.append([-1 if k == cols[0] else 0 for k in range(6)])
        C.append([-1 if k == cols[1] else 0 for k in range(6)])
        for _ in range(2):
            row = [rng.choice([-1, 0, 0, 1]) for _ in range(6)]
            C.append(row)
        key = repr(C)
        if key in seen:
            continue
        seen.add(key)
        cands.append(C)
    t0 = time.time()
    out = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for r in ex.map(run, [(C, LDEF, "%03d" % i) for i, C in enumerate(cands)]):
            out.append(r)
            print("%6.1fs two=%s one=%s alarm=%s n112=%s hilb=%s rank=%s C=%s"
                  % (time.time() - t0, r.get("two"), r.get("one"), r.get("alarm"), r.get("n112"),
                     r.get("hilbert_ok"), r.get("rank"), r["C"]), flush=True)
    out.sort(key=lambda r: -(r.get("rank") or 0))
    print("\nbest:")
    for r in out[:8]:
        print("  rank=%s hilb=%s two=%s n112=%s C=%s" % (r.get("rank"), r.get("hilbert_ok"), r.get("two"),
                                                         r.get("n112"), r["C"]))
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
