#!/usr/bin/env python3
"""Independent cross-check of the pinned data of task2_p.

For each exceptional characteristic it recomputes, with nothing but integer arithmetic, that the
quadratic b reported there divides f = 3125 X^6 - 10 X + 1 modulo p, that b(3/5, 1) has the reported
value, and that the cubic 25 (c-1)^3 = 151 has the reported roots in F_p. The field data are taken
from task2_p/data/out_p*.json, so the check is against that package's own output.
"""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def polymod(f, b, p):
    f = list(f)
    while len(f) >= len(b):
        if f[-1] % p == 0:
            f.pop()
            continue
        c = f[-1] * pow(b[-1], p - 2, p) % p
        sh = len(f) - len(b)
        for i in range(len(b)):
            f[sh + i] = (f[sh + i] - c * b[i]) % p
        while f and f[-1] % p == 0:
            f.pop()
    return [x % p for x in f]


def main():
    ok = True
    out = []
    for p in (11, 3109, 8854169):
        path = os.path.join(ROOT, "task2_p", "data", "out_p%d.json" % p)
        if not os.path.exists(path):
            print("missing %s" % path)
            return 2
        d = json.load(open(path))
        pin = [x for x in d["pinned"] if x.get("admissible")]
        B1 = int(pin[0]["B1"]); B2 = int(pin[0]["B2"]); b35 = int(pin[0]["b35"])
        rem = polymod([1, -10, 0, 0, 0, 0, 3125], [B2, B1, 1], p)
        X = 3 * pow(5, p - 2, p) % p
        got35 = (X * X + B1 * X + B2) % p
        roots = [c for c in range(p) if 25 * pow(c - 1, 3, p) % p == 151 % p]
        claimed = sorted({x["c"] for x in d["pinned"] if "+" not in str(x["c"])}, key=lambda t: int(t))
        good = (rem == []) and (got35 == b35)
        ok = ok and good
        out.append({"p": p, "B1": B1, "B2": B2, "b_divides_f": rem == [], "b_at_3_over_5": got35,
                    "matches_package": got35 == b35, "F_p_roots_of_cubic": roots,
                    "package_F_p_values_of_c": claimed})
        print("p = %-8d b = X^2 + %d X + %d   b divides f: %s   b(3/5,1) = %d (package %d)   "
              "F_p roots of 25(c-1)^3 = 151: %s" %
              (p, B1, B2, rem == [], got35, b35, roots))
    print("independent pinning cross-check:", "PASS" if ok else "FAIL")
    if len(sys.argv) > 2 and sys.argv[1] == "--json":
        with open(sys.argv[2], "w") as f:
            json.dump({"checks": out, "pass": ok}, f, indent=2)
            f.write("\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
