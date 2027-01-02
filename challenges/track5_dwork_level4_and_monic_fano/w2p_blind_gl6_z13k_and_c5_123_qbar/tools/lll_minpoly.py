#!/usr/bin/env python3
"""Lattice test for a minimal polynomial of a 13-adically known cross ratio.

Input is the JSON written by lift64, whose cross ratios are stored as base 13^8 limbs. For a value
kappa known modulo N = 13^K and a degree bound d, the lattice spanned by the rows

    (e_0, N * kappa^0), (e_1, N * kappa^1), ..., (e_d, N * kappa^d), (0, N * N)

has the property that every vector whose last coordinate vanishes corresponds to an integer relation
sum_j c_j kappa^j = 0 modulo N. Scaling the last column by N makes any vector with a nonzero last
coordinate longer than the relations we are looking for, so the shortest reduced vector gives the
smallest such relation. Counting tuples shows that relations of height about N^{1/(d+1)} exist for
every value, genuine or not, so the test is meaningful only when the shortest relation found is far
below that threshold. The script reports the shortest relation, its height, the pigeonhole threshold,
and whether the relation is exact modulo N.

No third party libraries: the LLL below is the textbook version with exact rational Gram-Schmidt.
"""
import argparse
import json
import sys
from fractions import Fraction

LB = 13 ** 8


def from_limbs(limbs):
    v = 0
    for i, x in enumerate(limbs):
        v += int(x) * LB ** i
    return v


def lll(basis, delta=Fraction(3, 4)):
    """Exact integer LLL. basis is a list of integer vectors; returns the reduced basis."""
    b = [list(map(int, row)) for row in basis]
    n = len(b)

    def gso():
        bs, mu = [], [[Fraction(0)] * n for _ in range(n)]
        norms = []
        for i in range(n):
            v = [Fraction(x) for x in b[i]]
            for j in range(i):
                if norms[j] == 0:
                    mu[i][j] = Fraction(0)
                    continue
                num = sum(Fraction(b[i][k]) * bs[j][k] for k in range(len(v)))
                mu[i][j] = num / norms[j]
                v = [v[k] - mu[i][j] * bs[j][k] for k in range(len(v))]
            bs.append(v)
            norms.append(sum(x * x for x in v))
        return bs, mu, norms

    bs, mu, norms = gso()
    k = 1
    steps = 0
    while k < n:
        steps += 1
        if steps > 40000:
            break
        for j in range(k - 1, -1, -1):
            q = mu[k][j]
            r = int(q + Fraction(1, 2)) if q >= 0 else -int(-q + Fraction(1, 2))
            if r:
                b[k] = [b[k][t] - r * b[j][t] for t in range(len(b[k]))]
                bs, mu, norms = gso()
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            bs, mu, norms = gso()
            k = max(k - 1, 1)
    return b


def test_kappa(kappa, N, dmax):
    out = []
    for d in range(1, dmax + 1):
        rows = []
        for j in range(d + 1):
            row = [0] * (d + 1) + [N * pow(kappa, j, N)]
            row[j] = 1
            rows.append(row)
        rows.append([0] * (d + 1) + [N * N])
        red = lll(rows)
        best = None
        for v in red:
            if v[-1] != 0:
                continue
            c = v[:-1]
            if all(x == 0 for x in c):
                continue
            h = max(abs(x) for x in c)
            if best is None or h < best[1]:
                best = (c, h)
        thr = int(round(N ** (1.0 / (d + 1))))
        if best is None:
            out.append({"degree": d, "relation": None, "height": None, "threshold": thr, "exact": False})
            continue
        c, h = best
        val = sum(ci * pow(kappa, i, N) for i, ci in enumerate(c)) % N
        out.append({"degree": d, "relation": c, "height": h, "threshold": thr,
                    "exact": val == 0, "height_over_threshold": round(h / max(thr, 1), 4)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lift", required=True)
    ap.add_argument("--dmax", type=int, default=8)
    ap.add_argument("--count", type=int, default=3)
    ap.add_argument("--out", default="")
    ap.add_argument("--control", action="store_true", help="also run a planted rational and a planted quadratic")
    a = ap.parse_args()
    data = json.load(open(a.lift))
    K = int(data["K"])
    N = 13 ** K
    res = {"K": K, "modulus": "13^%d" % K, "dmax": a.dmax, "cases": []}
    seen = set()
    for c in data["cross_ratios"]:
        kappa = from_limbs(c["kappa"]) % N
        if kappa in seen:
            continue
        seen.add(kappa)
        if len(res["cases"]) >= a.count:
            break
        res["cases"].append({"surface": c["surface"], "factor": c["factor"], "kinds": c["kinds"],
                             "kappa_mod_13": kappa % 13, "tests": test_kappa(kappa, N, a.dmax)})
    if a.control:
        # positive controls: a rational and a quadratic irrationality known to the same precision
        rat = (7 * pow(11, -1, N)) % N
        res["control_rational_7_over_11"] = test_kappa(rat, N, min(a.dmax, 4))
        # a square root of 3 modulo 13^K, lifted by Newton from x = 4 modulo 13 (3 is a square mod 13)
        x = 4
        for _ in range(K + 2):
            f = (x * x - 3) % N
            fp = (2 * x) % N
            x = (x - f * pow(fp, -1, N)) % N
        assert (x * x - 3) % N == 0
        res["control_sqrt3"] = test_kappa(x, N, min(a.dmax, 4))
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt + "\n")
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
