#!/usr/bin/env python3
"""w6_multi_build.py: the x_5-even deg(D) = 3 determinantal family (u = (2,3,3), u' = (2,2,3), deg M = [[2,2,1],
[1,1,0],[1,1,0]], w = M^T u of degrees (4,4,3), D = det M of degree 3, F = w . g + D h with deg g = (2,2,3),
deg h = 3) with N_CI >= 3 planted weighted complete intersections S_t = V(l_1^t, l_2^t, x_5^2 - q^t).

Mode p (default): random data over F_p, N_CI * 28 incidence conditions on the 112 parameters (g, h); a random
kernel vector with h != 0 is accepted when X = V(F) is smooth (hlab Macaulay tower), F is in none of (u), (w),
(M g) and D h is not in (w).  Mode Q: small integer data, exact Fraction RREF, integer kernel combination,
reductions modulo 251 and 1009 checked for smoothness.  Output format identical to w6_deg3_build.py /
w6_deg3_lift_Q.py so that w6_deg3_classes.py can compute the Kapustin-Li classes and spans.
Usage: python3 w6_multi_build.py <n_ci> <p|Q> [seed]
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from hlib import left_kernel, monomials, padd, pclean, pdeg, pmul, rank_mod, run_hlab, to_json_poly  # noqa: E402
import w6_deg3_build as WB  # noqa: E402
import w6_deg3_lift_Q as WQ  # noqa: E402


def build_p(n_ci, p, seed, tries=80, log=print):
    rng = random.Random(seed)
    t0 = time.time()
    for attempt in range(tries):
        u, M, N, D, w = WB.build_data(rng, p)
        if pdeg(D) != 3 or [pdeg(f) for f in w] != [4, 4, 3]:
            continue
        ci_list, ci_json = [], []
        for t in range(n_ci):
            cvec = [rng.randrange(1, p) for _ in range(3)]
            dvec = [rng.randrange(1, p) for _ in range(3)]
            q = pclean({m: rng.randrange(p) for m in monomials(2) if m[3] == 0 and m[4] == 0 and m[5] == 0}, p)
            l1 = padd(WB.lin([0, 0, 0, 1, 0, 0], p), WB.lin(list(cvec) + [0, 0, 0], p), p, p - 1)
            l2 = padd(WB.lin([0, 0, 0, 0, 1, 0], p), WB.lin(list(dvec) + [0, 0, 0], p), p, p - 1)
            ci_list.append((cvec, dvec, q))
            ci_json.append({"c": cvec, "d": dvec, "q": to_json_poly(q), "l1": to_json_poly(l1), "l2": to_json_poly(l2)})
        basis, labels, C = WB.incidence_system(w, D, ci_list, p)
        K = left_kernel(C, p)
        rk = rank_mod(C, p)
        hcols = [i for i, lab in enumerate(labels) if lab[0] == "h"]
        h_rank = rank_mod(K[:, hcols], p) if K.shape[0] else 0
        log(f"attempt {attempt}: n_ci {n_ci}, basis {len(basis)}, conditions {C.shape[1]}, rank {rk}, kernel {K.shape[0]}, h-projection rank {h_rank} ({time.time()-t0:.1f}s)")
        if K.shape[0] == 0 or h_rank == 0:
            continue
        for trial in range(12):
            coef = np.array([rng.randrange(p) for _ in range(K.shape[0])], dtype=np.int64)
            g, h, F = WB.assemble((coef @ K) % p, labels, w, D, p)
            if pdeg(F) != 6 or not pclean(h, p) or F.get((0, 0, 0, 0, 0, 6), 0) % p == 0:
                continue
            in_u = WB.ideal_contains(F, u, p) is not None
            in_w = WB.ideal_contains(F, w, p) is not None
            Dh_in_w = WB.ideal_contains(pmul(D, h, p), w, p) is not None
            if in_u or in_w or Dh_in_w:
                log(f"   trial {trial}: F in (u)={in_u} F in (w)={in_w} Dh in (w)={Dh_in_w}; skip")
                continue
            tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
            sm = bool(tw.get("smooth"))
            log(f"   trial {trial}: h monomials {len(h)}, smooth={sm} dims12={tw.get('dims', [None]*26)[12]} ({time.time()-t0:.1f}s)")
            if not sm:
                continue
            out = {"p": p, "seed": seed, "attempt": attempt, "trial": trial, "n_ci": n_ci,
                   "degree_type": {"u": [2, 3, 3], "u_prime": [2, 2, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   "u": [to_json_poly(f) for f in u], "M": [[to_json_poly(f) for f in r] for r in M],
                   "w": [to_json_poly(f) for f in w], "D": to_json_poly(D), "g": [to_json_poly(f) for f in g], "h": to_json_poly(h),
                   "F": to_json_poly(F), "n_basis": len(basis), "incidence_rank": int(rk), "free_params": int(K.shape[0]),
                   "h_projection_rank": int(h_rank), "F_in_u": in_u, "F_in_w": in_w, "Dh_in_w": Dh_in_w,
                   "ci_data": ci_json, "even_vars": [5], "tower_dims": tw["dims"], "parity_dims": tw["parity_dims"],
                   "elapsed_s": round(time.time() - t0, 1)}
            path = HERE / "data" / f"w6_multi{n_ci}_construction_p{p}.json"
            path.write_text(json.dumps(out))
            log("WROTE", path.name, "elapsed", round(time.time() - t0, 1))
            return out
    raise SystemExit("no smooth construction found")


def build_Q(n_ci, seed, primes=(251, 1009), tries=40, log=print):
    rng = random.Random(seed)
    t0 = time.time()
    for attempt in range(tries):
        u = [WQ.rand_even(2, rng), WQ.rand_even(3, rng), WQ.rand_even(3, rng)]
        degM = [[2, 2, 1], [1, 1, 0], [1, 1, 0]]
        M = [[(WQ.rand_even(degM[i][j], rng) if degM[i][j] > 0 else {(0,) * 6: rng.choice([1, -1, 2, -2, 3])}) for j in range(3)] for i in range(3)]
        N = [[M[j][i] for j in range(3)] for i in range(3)]
        D = WQ.det3(N)
        w = [dict() for _ in range(3)]
        for j in range(3):
            for i in range(3):
                w[j] = WQ.zadd(w[j], WQ.zmul(M[i][j], u[i]))
        if WQ.zdeg(D) != 3 or [WQ.zdeg(f) for f in w] != [4, 4, 3]:
            continue
        ci_list = []
        for t in range(n_ci):
            cvec = [rng.randint(-2, 2) or 1 for _ in range(3)]
            dvec = [rng.randint(-2, 2) or 1 for _ in range(3)]
            q = {m: rng.randint(-2, 2) for m in monomials(2) if m[3] == 0 and m[4] == 0 and m[5] == 0}
            q = {m: c for m, c in q.items() if c}
            ci_list.append((cvec, dvec, q))
        basis, labels = [], []
        for j in range(3):
            for m in WQ.even_monomials(6 - WQ.zdeg(w[j])):
                basis.append(WQ.zmul(w[j], {m: 1}))
                labels.append(("g", j, m))
        for m in WQ.even_monomials(3):
            basis.append(WQ.zmul(D, {m: 1}))
            labels.append(("h", 0, m))
        mon3 = [m for m in monomials(6) if m[3] == 0 and m[4] == 0 and m[5] == 0]
        idx3 = {m: i for i, m in enumerate(mon3)}
        ncol = len(mon3) * len(ci_list)
        C = [[0] * ncol for _ in range(len(basis))]
        for k, f in enumerate(basis):
            for t, (cvec, dvec, q) in enumerate(ci_list):
                r = WQ.restrict_to_S(f, cvec, dvec, q)
                for m, cc in r.items():
                    C[k][t * len(mon3) + idx3[m]] = cc
        nb = len(basis)
        Mt = [[Fraction(C[k][c]) for k in range(nb)] for c in range(ncol)]
        piv, row = [], 0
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
        log(f"attempt {attempt}: n_ci {n_ci}, basis {nb}, conditions {ncol}, rank {len(piv)}, kernel dim {len(Kint)} ({time.time()-t0:.1f}s)")
        if not Kint:
            continue
        for trial in range(20):
            coef = [rng.randint(-3, 3) for _ in Kint]
            sol = [sum(c * v[i] for c, v in zip(coef, Kint)) for i in range(nb)]
            g = [dict(), dict(), dict()]
            h = dict()
            for val, lab in zip(sol, labels):
                if val == 0:
                    continue
                if lab[0] == "g":
                    g[lab[1]] = WQ.zadd(g[lab[1]], {lab[2]: val})
                else:
                    h = WQ.zadd(h, {lab[2]: val})
            if not h:
                continue
            F = {}
            for j in range(3):
                F = WQ.zadd(F, WQ.zmul(w[j], g[j]))
            F = WQ.zadd(F, WQ.zmul(D, h))
            if WQ.zdeg(F) != 6 or F.get((0, 0, 0, 0, 0, 6), 0) == 0:
                continue
            content = 0
            for c in F.values():
                content = gcd(content, abs(c))
            ok_all, reductions = True, {}
            for p in primes:
                Fp = WQ.reduce_mod(F, p)
                if pdeg(Fp) != 6:
                    ok_all = False
                    break
                up = [WQ.reduce_mod(f, p) for f in u]
                wp = [WQ.reduce_mod(f, p) for f in w]
                Dp, hp = WQ.reduce_mod(D, p), WQ.reduce_mod(h, p)
                if WB.ideal_contains(Fp, up, p) is not None or WB.ideal_contains(Fp, wp, p) is not None or WB.ideal_contains(pmul(Dp, hp, p), wp, p) is not None:
                    log(f"   trial {trial}: p={p} Koszul-type collapse; skip")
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
            out = {"seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes), "n_ci": n_ci,
                   "u": [to_json_poly(f) for f in u], "M": [[to_json_poly(f) for f in r] for r in M], "w": [to_json_poly(f) for f in w],
                   "D": to_json_poly(D), "g": [to_json_poly(f) for f in g], "h": to_json_poly(h), "F": to_json_poly(F),
                   "F_content": content, "F_max_abs_coeff": maxc, "ci_data": [{"c": c, "d": d, "q": to_json_poly(q)} for (c, d, q) in ci_list],
                   "kernel_dim": len(Kint), "incidence_rank": len(piv), "reductions": reductions, "even_vars": [5]}
            (HERE / "data" / f"w6_multi{n_ci}_construction_Q.json").write_text(json.dumps(out))
            for p in primes:
                cij = []
                for (cvec, dvec, q) in ci_list:
                    l1 = pclean(WQ.zadd(WB.lin([0, 0, 0, 1, 0, 0], p), WB.lin(list(cvec) + [0, 0, 0], p), -1), p)
                    l2 = pclean(WQ.zadd(WB.lin([0, 0, 0, 0, 1, 0], p), WB.lin(list(dvec) + [0, 0, 0], p), -1), p)
                    cij.append({"c": [c % p for c in cvec], "d": [c % p for c in dvec], "q": to_json_poly(WQ.reduce_mod(q, p)),
                                "l1": to_json_poly(l1), "l2": to_json_poly(l2)})
                red = {"p": p, "source": "Q_lift", "n_ci": n_ci, "u": [to_json_poly(WQ.reduce_mod(f, p)) for f in u],
                       "M": [[to_json_poly(WQ.reduce_mod(f, p)) for f in r] for r in M], "w": [to_json_poly(WQ.reduce_mod(f, p)) for f in w],
                       "D": to_json_poly(WQ.reduce_mod(D, p)), "g": [to_json_poly(WQ.reduce_mod(f, p)) for f in g], "h": to_json_poly(WQ.reduce_mod(h, p)),
                       "F": to_json_poly(WQ.reduce_mod(F, p)), "ci_data": cij, "even_vars": [5],
                       "tower_dims": reductions[p]["tower_dims"], "parity_dims": reductions[p]["parity_dims"]}
                (HERE / "data" / f"w6_multi{n_ci}_construction_Q_p{p}.json").write_text(json.dumps(red))
            log(f"WROTE Q construction n_ci={n_ci}: content {content}, max |coeff| {maxc}, {len(F)} monomials, kernel {len(Kint)} ({time.time()-t0:.1f}s)")
            return out
    raise SystemExit("no smooth Q construction found")


if __name__ == "__main__":
    n_ci = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    mode = sys.argv[2] if len(sys.argv) > 2 else "251"
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20270103
    if mode == "Q":
        build_Q(n_ci, seed)
    else:
        build_p(n_ci, int(mode), seed)
