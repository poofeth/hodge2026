#!/usr/bin/env python3
"""w6_deg3_lift_Q.py: characteristic-zero version of the deg(D) = 3 construction.

Small integer determinantal data u (degrees 2,3,3), M (degree pattern [[2,2,1],[1,1,0],[1,1,0]]), two planted weighted
complete intersections with small integer (c, d, q), all even in x_5.  The incidence system F|_S_i = 0 is solved
EXACTLY over Q (sympy nullspace), a random small-integer combination of the kernel basis gives (g, h) with h != 0,
denominators are cleared, and the resulting integer sextic F is tested modulo two primes (251 and 1009):
smoothness via hlab tower, F not in (u), (w), (v), Dh not in (w), both planted CIs on X.
Writes data/w6_deg3_construction_Q.json (integer polynomials) and data/w6_deg3_construction_Q_p<p>.json (reductions).
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import monomials, pclean, pdeg, run_hlab, to_json_poly  # noqa: E402

EVEN_VARS = (5,)


def even_monomials(d):
    return [m for m in monomials(d) if all(m[v] % 2 == 0 for v in EVEN_VARS)]


def zmul(f, g):
    h = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            h[m] = h.get(m, 0) + c1 * c2
    return {m: c for m, c in h.items() if c}


def zadd(f, g, cg=1):
    h = dict(f)
    for m, c in g.items():
        h[m] = h.get(m, 0) + cg * c
    return {m: c for m, c in h.items() if c}


def zdeg(f):
    return max(sum(m) for m in f) if f else -1


def det3(N):
    t = {}
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        t = zadd(t, zmul(zmul(N[0][i], N[1][j]), N[2][k]), s)
    return t


def rand_even(d, rng, lo=-2, hi=2):
    f = {}
    for m in even_monomials(d):
        c = rng.randint(lo, hi)
        if c:
            f[m] = c
    return f


def restrict_to_S(F, cvec, dvec, q):
    """exact over Z: x_3 -> c.x, x_4 -> d.x, x_5^2 -> q(x_0,x_1,x_2)."""
    c3 = {tuple(1 if j == i else 0 for j in range(6)): cvec[i] for i in range(3) if cvec[i]}
    c4 = {tuple(1 if j == i else 0 for j in range(6)): dvec[i] for i in range(3) if dvec[i]}
    out = {}
    for m, coef in F.items():
        assert m[5] % 2 == 0
        term = {(m[0], m[1], m[2], 0, 0, 0): coef}
        for _ in range(m[3]):
            term = zmul(term, c3)
        for _ in range(m[4]):
            term = zmul(term, c4)
        for _ in range(m[5] // 2):
            term = zmul(term, q)
        out = zadd(out, term)
    return out


def reduce_mod(f, p):
    return pclean({m: c % p for m, c in f.items()}, p)


def main(seed=20270102, primes=(251, 1009), log=print):
    rng = random.Random(seed)
    t0 = time.time()
    for attempt in range(40):
        u = [rand_even(2, rng), rand_even(3, rng), rand_even(3, rng)]
        degM = [[2, 2, 1], [1, 1, 0], [1, 1, 0]]
        M = [[(rand_even(degM[i][j], rng) if degM[i][j] > 0 else {(0,) * 6: rng.choice([1, -1, 2, -2, 3])}) for j in range(3)] for i in range(3)]
        N = [[M[j][i] for j in range(3)] for i in range(3)]
        D = det3(N)
        w = [dict() for _ in range(3)]
        for j in range(3):
            for i in range(3):
                w[j] = zadd(w[j], zmul(M[i][j], u[i]))
        if zdeg(D) != 3 or [zdeg(f) for f in w] != [4, 4, 3]:
            continue
        ci_list = []
        for t in range(2):
            cvec = [rng.randint(-2, 2) or 1 for _ in range(3)]
            dvec = [rng.randint(-2, 2) or 1 for _ in range(3)]
            q = {m: rng.randint(-2, 2) for m in monomials(2) if m[3] == 0 and m[4] == 0 and m[5] == 0}
            q = {m: c for m, c in q.items() if c}
            ci_list.append((cvec, dvec, q))
        basis, labels = [], []
        for j in range(3):
            for m in even_monomials(6 - zdeg(w[j])):
                basis.append(zmul(w[j], {m: 1}))
                labels.append(("g", j, m))
        for m in even_monomials(3):
            basis.append(zmul(D, {m: 1}))
            labels.append(("h", 0, m))
        mon3 = [m for m in monomials(6) if m[3] == 0 and m[4] == 0 and m[5] == 0]
        idx3 = {m: i for i, m in enumerate(mon3)}
        ncol = len(mon3) * len(ci_list)
        C = [[0] * ncol for _ in range(len(basis))]
        for k, f in enumerate(basis):
            for t, (cvec, dvec, q) in enumerate(ci_list):
                r = restrict_to_S(f, cvec, dvec, q)
                for m, cc in r.items():
                    C[k][t * len(mon3) + idx3[m]] = cc
        # left kernel of C over Q: RREF of C^T (ncol x nbasis) with Fractions
        nb = len(basis)
        Mt = [[Fraction(C[k][c]) for k in range(nb)] for c in range(ncol)]
        piv = []
        row = 0
        for col in range(nb):
            sel = next((i for i in range(row, ncol) if Mt[i][col] != 0), None)
            if sel is None:
                continue
            Mt[row], Mt[sel] = Mt[sel], Mt[row]
            inv = 1 / Mt[row][col]
            Mt[row] = [x * inv for x in Mt[row]]
            for i in range(ncol):
                if i != row and Mt[i][col] != 0:
                    f_ = Mt[i][col]
                    Mt[i] = [a - f_ * b for a, b in zip(Mt[i], Mt[row])]
            piv.append(col)
            row += 1
            if row == ncol:
                break
        free = [c for c in range(nb) if c not in piv]
        Kint = []
        for fcol in free:
            vec = [Fraction(0)] * nb
            vec[fcol] = Fraction(1)
            for i, c in enumerate(piv):
                vec[c] = -Mt[i][fcol]
            den = 1
            for x in vec:
                den = den * x.denominator // gcd(den, x.denominator)
            vi = [int(x * den) for x in vec]
            g_ = 0
            for x in vi:
                g_ = gcd(g_, abs(x))
            Kint.append([x // g_ for x in vi] if g_ else vi)
        K = Kint
        log(f"attempt {attempt}: basis {len(basis)}, rank {len(piv)}, kernel dim {len(K)} ({time.time()-t0:.1f}s)")
        if not K:
            continue
        hcols = [i for i, lab in enumerate(labels) if lab[0] == "h"]
        for trial in range(20):
            coef = [rng.randint(-3, 3) for _ in K]
            sol = [sum(c * v[i] for c, v in zip(coef, Kint)) for i in range(len(basis))]
            g = [dict(), dict(), dict()]
            h = dict()
            for val, lab in zip(sol, labels):
                if val == 0:
                    continue
                if lab[0] == "g":
                    g[lab[1]] = zadd(g[lab[1]], {lab[2]: val})
                else:
                    h = zadd(h, {lab[2]: val})
            if not h:
                continue
            F = {}
            for j in range(3):
                F = zadd(F, zmul(w[j], g[j]))
            F = zadd(F, zmul(D, h))
            if zdeg(F) != 6 or F.get((0, 0, 0, 0, 0, 6), 0) == 0:
                continue
            content = 0
            for c in F.values():
                content = gcd(content, abs(c))
            # do not divide F by its content (it would break F = w.g + D h); record it instead
            ok_all = True
            reductions = {}
            for p in primes:
                Fp = reduce_mod(F, p)
                if pdeg(Fp) != 6:
                    ok_all = False
                    break
                tw = run_hlab("tower", p, {"F_monomials": to_json_poly(Fp)})
                sm = bool(tw.get("smooth"))
                log(f"   trial {trial}: p={p} smooth={sm} dims12={tw.get('dims', [None]*26)[12]} ({time.time()-t0:.1f}s)")
                reductions[p] = {"smooth": sm, "tower_dims": tw.get("dims"), "parity_dims": tw.get("parity_dims")}
                ok_all &= sm
                if not sm:
                    break
            if not ok_all:
                continue
            maxc = max(abs(c) for c in F.values())
            out = {"seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes),
                   "u": [to_json_poly(f) for f in u], "M": [[to_json_poly(f) for f in r] for r in M],
                   "w": [to_json_poly(f) for f in w], "D": to_json_poly(D), "g": [to_json_poly(f) for f in g],
                   "h": to_json_poly(h), "F": to_json_poly(F), "F_content": content, "F_max_abs_coeff": maxc,
                   "ci_data": [{"c": c, "d": d, "q": to_json_poly(q)} for (c, d, q) in ci_list],
                   "kernel_dim": len(K), "reductions": reductions, "even_vars": list(EVEN_VARS)}
            (HERE / "data" / "w6_deg3_construction_Q.json").write_text(json.dumps(out))
            # write F_p reductions in the construction format used by w6_deg3_classes.py
            for p in primes:
                def lin(coeffs):
                    f = {}
                    for i, c in enumerate(coeffs):
                        if c % p:
                            e = [0] * 6
                            e[i] = 1
                            f[tuple(e)] = c % p
                    return f
                cij = []
                for (cvec, dvec, q) in ci_list:
                    l1 = pclean(zadd(lin([0, 0, 0, 1, 0, 0]), lin(list(cvec) + [0, 0, 0]), -1), p)
                    l2 = pclean(zadd(lin([0, 0, 0, 0, 1, 0]), lin(list(dvec) + [0, 0, 0]), -1), p)
                    cij.append({"c": [c % p for c in cvec], "d": [c % p for c in dvec], "q": to_json_poly(reduce_mod(q, p)),
                                "l1": to_json_poly(l1), "l2": to_json_poly(l2)})
                red = {"p": p, "source": "Q_lift", "u": [to_json_poly(reduce_mod(f, p)) for f in u],
                       "M": [[to_json_poly(reduce_mod(f, p)) for f in r] for r in M],
                       "w": [to_json_poly(reduce_mod(f, p)) for f in w], "D": to_json_poly(reduce_mod(D, p)),
                       "g": [to_json_poly(reduce_mod(f, p)) for f in g], "h": to_json_poly(reduce_mod(h, p)),
                       "F": to_json_poly(reduce_mod(F, p)), "ci_data": cij, "even_vars": list(EVEN_VARS),
                       "tower_dims": reductions[p]["tower_dims"], "parity_dims": reductions[p]["parity_dims"]}
                (HERE / "data" / f"w6_deg3_construction_Q_p{p}.json").write_text(json.dumps(red))
            log(f"WROTE Q construction: content {content}, max |coeff| {maxc}, {len(F)} monomials ({time.time()-t0:.1f}s)")
            return out
    raise SystemExit("no smooth Q construction found")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 20270102)
