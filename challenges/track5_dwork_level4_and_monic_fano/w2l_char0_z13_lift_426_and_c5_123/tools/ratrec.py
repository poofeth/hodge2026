#!/usr/bin/env python3
"""Rational reconstruction of the 13-adic lift.

Reads the lift dumped at two precisions, reconstructs every coordinate from the shallower one by the
extended Euclidean algorithm, and tests the reconstruction against the deeper one. A coordinate whose
reconstruction survives eight further 13-adic digits is rational of small height; one that fails is
not rational of height below the stated bound. This is how the thread shows that the lift is not the
constant lift of the witness and not a rational point of small height, so the number field K of the
report is a proper extension of Q unless its generators have large height.

Usage: ratrec.py --shallow data/lift_13adic_k8.json --deep data/lift_13adic_k16.json [--json out.json]
"""

import argparse
import json
import sys


def ratrec(a, n, bound):
    """Return (p, q) with p = q a mod n, |p| <= bound, 0 < q <= bound, or None."""
    r0, r1 = n, a % n
    s0, s1 = 0, 1
    while r1 > bound:
        if r1 == 0:
            return None
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound:
        return None
    p, q = r1, s1
    if q < 0:
        p, q = -p, -q
    return (p, q)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shallow", required=True)
    ap.add_argument("--deep", required=True)
    ap.add_argument("--json", default=None)
    args = ap.parse_args()
    with open(args.shallow) as f:
        A = json.load(f)
    with open(args.deep) as f:
        B = json.load(f)
    nA, nB = A["modulus"], B["modulus"]
    if nB <= nA:
        print("the deep file must have the larger modulus")
        return 2
    bound = 1
    while 2 * (bound + 1) * (bound + 1) < nA:
        bound += 1

    def flat(d):
        out = []
        for i, surf in enumerate(d["surfaces_V"]):
            for r, row in enumerate(surf):
                for c, v in enumerate(row):
                    out.append(("V[%d][%d][%d]" % (i, r, c), v))
        for mi, v in enumerate(d["F_coeffs"]):
            out.append(("F[%d]" % mi, v))
        for j, pr in enumerate(d.get("line_params", [])):
            for s, v in enumerate(pr):
                out.append(("line[%d][%d]" % (j, s), v))
        return out

    fa, fb = flat(A), flat(B)
    assert [k for k, _ in fa] == [k for k, _ in fb], "the two dumps have different layouts"
    total = len(fa)
    rec_ok = 0
    rec_none = 0
    rec_bad = 0
    integral = 0
    examples = []
    for (name, va), (_n2, vb) in zip(fa, fb):
        rr = ratrec(va, nA, bound)
        if rr is None:
            rec_none += 1
            continue
        p, q = rr
        # test against the deeper modulus
        try:
            qinv = pow(q, -1, nB)
        except ValueError:
            rec_none += 1
            continue
        if (p * qinv - vb) % nB == 0:
            rec_ok += 1
            if q == 1:
                integral += 1
            if len(examples) < 6:
                examples.append({"name": name, "p": p, "q": q})
        else:
            rec_bad += 1
    kA = 0
    m = nA
    while m > 1:
        m //= 13
        kA += 1
    print("coordinates %d, reconstruction bound %d (modulus 13^%d)" % (total, bound, kA))
    print("reconstructed and confirmed at the deeper precision: %d (of which %d are integers)" % (rec_ok, integral))
    print("no reconstruction within the bound: %d" % rec_none)
    print("reconstructed but contradicted at the deeper precision: %d" % rec_bad)
    print("rational of small height: %s" % ("yes" if rec_ok == total else "no"))
    out = {"coordinates": total, "bound": bound, "confirmed": rec_ok, "integers": integral,
           "no_reconstruction": rec_none, "contradicted": rec_bad,
           "all_rational_small_height": rec_ok == total, "examples": examples}
    if args.json:
        with open(args.json, "w") as f:
            json.dump(out, f, indent=2)
            f.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
