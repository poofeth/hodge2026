#!/usr/bin/env python3
"""Search integer matrices N for the Wave 2q family F = sum_i u_i^3, u = (N y, y_4, y_5), y_c = x_c^2.

For each candidate the helper q426 reports the Hilbert function of the four variable Jacobian quotient
(which certifies smoothness when it equals the complete intersection value), the number of pairing
branches in which all three quadrics have rank at most two (each such branch puts a plane on X, so any
candidate with a nonzero count is rejected), the size of the surface catalogue, and the rank of the
Hankel form of a random weighted sum of the classes. The target is 426.
"""
import argparse
import itertools
import json
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, ".build_cache", "q426")


def nstr(N):
    return ";".join(",".join(str(x) for x in row) for row in N)


def probe(args):
    N, seed, mode, extra = args
    cmd = [EXE, "--mode", mode, "--N", nstr(N), "--seed", str(seed)] + extra
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        js = json.loads(p.stdout[p.stdout.index("{"):p.stdout.rindex("}") + 1])
    except Exception as e:
        return {"N": N, "error": str(e)[:200]}
    return {"N": N, "hilbert_ok": js.get("hilbert_matches_smooth_expectation"),
            "planes": js.get("plane_alarm_branches"), "catalogue": js.get("catalogue_size"),
            "rank": js.get("probe_best_rank", js.get("rank_H_P")), "zeta": js.get("zeta3_mod_p")}


def det4(N):
    from fractions import Fraction
    A = [[Fraction(x) for x in row] for row in N]
    d = Fraction(1)
    for c in range(4):
        p = None
        for i in range(c, 4):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            return 0
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for i in range(c + 1, 4):
            f = A[i][c] / A[c][c]
            for j in range(c, 4):
                A[i][j] -= f * A[c][j]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--count", type=int, default=64)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--bound", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20270102)
    ap.add_argument("--mode", default="probe")
    ap.add_argument("--family", default="random", help="random|thin|dense|given")
    ap.add_argument("--given", default="")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    cands = []
    if a.family == "given":
        rows = [[int(x) for x in r.split(",")] for r in a.given.split(";")]
        cands = [rows]
    else:
        seen = set()
        while len(cands) < a.count:
            if a.family == "thin":
                # two rows with a single entry, two dense rows: maximises rational splits
                N = [[0] * 4 for _ in range(4)]
                N[0][0] = rng.choice([-1, 1, -4, 4])
                N[1][1] = rng.choice([-1, 1, -4, 4])
                for i in (2, 3):
                    for j in range(4):
                        N[i][j] = rng.randint(-a.bound, a.bound)
            elif a.family == "onethin":
                N = [[0] * 4 for _ in range(4)]
                N[0][0] = rng.choice([-1, 1])
                for i in (1, 2, 3):
                    for j in range(4):
                        N[i][j] = rng.randint(-a.bound, a.bound)
            else:
                N = [[rng.randint(-a.bound, a.bound) for _ in range(4)] for _ in range(4)]
            key = nstr(N)
            if key in seen or det4(N) == 0:
                continue
            seen.add(key)
            cands.append(N)
    t0 = time.time()
    out = []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for r in ex.map(probe, [(N, 1, a.mode, []) for N in cands]):
            out.append(r)
            if r.get("rank"):
                print("%5.1fs rank=%s planes=%s cat=%s hilb=%s N=%s"
                      % (time.time() - t0, r["rank"], r["planes"], r["catalogue"], r["hilbert_ok"], nstr(r["N"])),
                      flush=True)
    out.sort(key=lambda r: -(r.get("rank") or 0))
    best = [r for r in out if r.get("hilbert_ok") and not r.get("planes")]
    print("\nbest with smooth Hilbert function and no plane alarm:")
    for r in best[:10]:
        print("  rank=%s cat=%s N=%s" % (r["rank"], r["catalogue"], nstr(r["N"])))
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
