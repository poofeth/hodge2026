#!/usr/bin/env python3
"""t2_dhexa_singular_locus.py: where is a member of the double-hexahedron family singular?  Builds a member (seed,
c) as in scratch/t2_double_hexa_explore.py and evaluates the gradient of F modulo p on every planted surface:
weighted planes V(L_1, L_2, Q) parametrised by P^2, and Sigma = V(lam_1, A_D, q) through the points of the quadric
V(lam_1, A_D) in P^3.  Singular points of X on a surface are the common zeros of dF/dx_0..dF/dx_4 there together
with x_5 dF/dx_5 = 0 (x_5 = 0 on the branch conic, or G = (dF/dx_5)/x_5 = 0).
Usage: python3 scratch/t2_dhexa_singular_locus.py [seed] [c] [p] [--tower]"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "scratch"))
import numpy as np  # noqa: E402

import w6hexa as H  # noqa: E402
import w6_hexa_build as WB  # noqa: E402
import w6classes as WC  # noqa: E402
import t2_double_hexa_explore as T  # noqa: E402
from hlib import nullspace_right, pdiff, run_hlab, to_json_poly  # noqa: E402

Z5 = (0, 0, 0, 0, 0, 2)


def split_x5(f):
    """f (even in x_5) = sum_k x_5^(2k) f_k(x_0..x_4); returns {k: f_k}"""
    out = {}
    for m, c in f.items():
        k = m[5] // 2
        mm = m[:5] + (0,)
        out.setdefault(k, {})
        out[k][mm] = (out[k].get(mm, 0) + c)
    return out


def subs_linear(f, pts, p):
    """x_i -> sum_j pts[j][i] y_j (j = 0..k-1), for a polynomial f in x_0..x_4 (no x_5); output in y_0..y_(k-1)
    stored in the first k slots of 6-tuples"""
    k = len(pts)
    subs = []
    for i in range(5):
        g = {}
        for j in range(k):
            if pts[j][i] % p:
                e = [0] * 6
                e[j] = 1
                g[tuple(e)] = pts[j][i] % p
        subs.append(g)
    pw = [[H.gpow(subs[i], e, p) for e in range(7)] for i in range(5)]
    out = {}
    for m, c in f.items():
        term = {(0,) * 6: c % p}
        for i in range(5):
            if m[i]:
                term = H.gmul(term, pw[i][m[i]], p)
        out = H.gadd(out, term, p)
    return H.gclean(out, p)


def restrict_even(f, pts, qrest, e, p):
    """restriction of an even form f to the weighted surface x = sum y_j pts_j, e x_5^2 = -qrest(x): returns the
    polynomial e^K f|_S in y (K = max k) as a dict"""
    parts = split_x5(f)
    K = max(parts) if parts else 0
    qr = subs_linear(qrest, pts, p)
    out = {}
    for k, fk in parts.items():
        g = subs_linear(fk, pts, p)
        # x_5^(2k) = (-qrest/e)^k -> multiply everything by e^K: e^(K-k) (-qrest)^k
        term = H.gscale(g, pow(e, K - k, p) * pow((-1) ** k, 1, p) % p, p)
        term = H.gmul(term, H.gpow(qr, k, p), p)
        out = H.gadd(out, term, p)
    return H.gclean(out, p), K


def eval_many(f, Y, p):
    """evaluate a polynomial in y_0..y_(k-1) at the columns of Y (k x N array) mod p"""
    N = Y.shape[1]
    vals = np.zeros(N, dtype=np.int64)
    k = Y.shape[0]
    pw = [[np.ones(N, dtype=np.int64)] for _ in range(k)]
    for j in range(k):
        for e in range(1, 13):
            pw[j].append(pw[j][-1] * Y[j] % p)
    for m, c in f.items():
        t = np.full(N, c % p, dtype=np.int64)
        for j in range(k):
            if m[j]:
                t = t * pw[j][m[j]] % p
        vals = (vals + t) % p
    return vals


def p2_points(p):
    pts = []
    a = np.arange(p)
    # (1, s, t)
    S, Tt = np.meshgrid(a, a, indexing="ij")
    pts.append(np.vstack([np.ones(p * p, dtype=np.int64), S.ravel(), Tt.ravel()]))
    pts.append(np.vstack([np.zeros(p, dtype=np.int64), np.ones(p, dtype=np.int64), a]))
    pts.append(np.array([[0], [0], [1]], dtype=np.int64))
    return np.hstack(pts)


def singular_on_plane(F, gens, p, name):
    """gens = [L1, L2, Q]; returns list of singular points (as x in F_p^6 with x_5^2 given) on the weighted plane"""
    L1, L2, Q = gens
    A = np.array([H.lin_coeffs(L1)[:5], H.lin_coeffs(L2)[:5]], dtype=np.int64) % p
    K = nullspace_right(A, p)                    # 3 x 5
    assert K.shape[0] == 3
    pts = [list(map(int, K[j])) for j in range(3)]
    e = Q.get(Z5, 0) % p
    assert e, "quadric without x_5^2"
    qrest = {m: c for m, c in Q.items() if m != Z5}
    assert all(m[5] == 0 for m in qrest)
    Y = p2_points(p)
    partial_vals = []
    for i in range(5):
        fi = pdiff(F, i, p)
        g, _ = restrict_even(fi, pts, qrest, e, p)
        partial_vals.append(eval_many(g, Y, p))
    # dF/dx_5 = x_5 G
    f5 = pdiff(F, 5, p)
    G = {}
    for m, c in f5.items():
        mm = list(m)
        assert mm[5] >= 1
        mm[5] -= 1
        G[tuple(mm)] = c
    gG, _ = restrict_even(G, pts, qrest, e, p)
    Gv = eval_many(gG, Y, p)
    qv = eval_many(subs_linear(qrest, pts, p), Y, p)
    zero = np.ones(Y.shape[1], dtype=bool)
    for v in partial_vals:
        zero &= (v == 0)
    x5cond = (qv == 0) | (Gv == 0)
    sing = zero & x5cond
    out = []
    for idx in np.nonzero(sing)[0]:
        y = Y[:, idx]
        x = [int(sum(int(y[j]) * pts[j][i] for j in range(3)) % p) for i in range(5)]
        x5sq = int((-qv[idx]) * pow(e, p - 2, p) % p)
        out.append({"surface": name, "x0..x4": x, "x5^2": x5sq, "on_branch_x5_0": bool(qv[idx] == 0)})
    return out, int(np.count_nonzero(zero))


def singular_on_sigma(F, lam1, AD, q, p):
    """Sigma = V(lam_1, A_D, q): points of the quadric V(lam_1, A_D) in P^3 = V(lam_1), x_5^2 = -(q - e' x_5^2)/e'"""
    lc = H.lin_coeffs(lam1)[:5]
    A = np.array([lc], dtype=np.int64) % p
    K = nullspace_right(A, p)                    # 4 x 5 basis of V(lam_1)
    pts = [list(map(int, K[j])) for j in range(4)]
    ADy = subs_linear(AD, pts, p)
    e = q.get(Z5, 0) % p
    qrest = {m: c for m, c in q.items() if m != Z5}
    # enumerate P^3(F_p) in chunks: (1, a, b, c), (0, 1, b, c), (0, 0, 1, c), (0, 0, 0, 1)
    a = np.arange(p)
    B, C = np.meshgrid(a, a, indexing="ij")
    quadric_pts = []
    for a0 in range(p):
        Y = np.vstack([np.ones(p * p, dtype=np.int64), np.full(p * p, a0, dtype=np.int64), B.ravel(), C.ravel()])
        v = eval_many(ADy, Y, p)
        quadric_pts.append(Y[:, v == 0])
    Y = np.vstack([np.zeros(p * p, dtype=np.int64), np.ones(p * p, dtype=np.int64), B.ravel(), C.ravel()])
    v = eval_many(ADy, Y, p)
    quadric_pts.append(Y[:, v == 0])
    Y = np.vstack([np.zeros(p, dtype=np.int64), np.zeros(p, dtype=np.int64), np.ones(p, dtype=np.int64), a])
    v = eval_many(ADy, Y, p)
    quadric_pts.append(Y[:, v == 0])
    Y = np.array([[0], [0], [0], [1]], dtype=np.int64)
    v = eval_many(ADy, Y, p)
    quadric_pts.append(Y[:, v == 0])
    Yq = np.hstack(quadric_pts)
    nq = Yq.shape[1]
    partial_vals = []
    for i in range(5):
        g, _ = restrict_even(pdiff(F, i, p), pts, qrest, e, p)
        partial_vals.append(eval_many(g, Yq, p))
    f5 = pdiff(F, 5, p)
    G = {}
    for m, c in f5.items():
        mm = list(m)
        mm[5] -= 1
        G[tuple(mm)] = c
    gG, _ = restrict_even(G, pts, qrest, e, p)
    Gv = eval_many(gG, Yq, p)
    qv = eval_many(subs_linear(qrest, pts, p), Yq, p)
    zero = np.ones(nq, dtype=bool)
    for v in partial_vals:
        zero &= (v == 0)
    sing = zero & ((qv == 0) | (Gv == 0))
    out = []
    for idx in np.nonzero(sing)[0]:
        y = Yq[:, idx]
        x = [int(sum(int(y[j]) * pts[j][i] for j in range(4)) % p) for i in range(5)]
        out.append({"surface": "sigma", "x0..x4": x, "x5^2": int((-qv[idx]) * pow(e, p - 2, p) % p), "on_branch_x5_0": bool(qv[idx] == 0)})
    return out, nq, int(np.count_nonzero(zero))


def build_member(seed, c, lift_range=2, trials=20):
    rng = random.Random(seed)
    con, u, M, w, D = WB.load_datum()
    fr = WB.adapted_frame(M, D)
    dec = T.conic_decomposition(Fraction(c), fr, rng)
    assert dec["status"] == "ok", dec
    for attempt in range(40):
        frame = T.build_frame(dec, fr, rng, lift_range)
        lams456 = [WB.rand_lin(rng) for _ in range(3)]
        lams = [fr["lam1"], frame["lam2"], frame["lam3"]] + lams456
        ok1, d1 = WB.hexa_genericity(fr["l"], lams, frame["Q0_int"], 251)
        ok2, d2 = WB.hexa_genericity(fr["lam1"], [fr["l"]] + lams456, frame["A1_int"], 251)
        if not (ok1 and ok2):
            continue
        I2, I3, units, dims = T.family_basis(frame, fr, lams456)
        for trial in range(trials):
            coef = [rng.randint(-2, 2) for _ in units]
            coef[-1] = rng.choice([1, -1, 2, -2])
            g, h, F, c0 = T.member(units, coef, w, D)
            if F and F.get((0, 0, 0, 0, 0, 6), 0) and T.content(F) == 1:
                return {"u": u, "M": M, "w": w, "D": D, "fr": fr, "dec": dec, "frame": frame, "lams": lams, "lams456": lams456, "g": g, "h": h, "F": F, "c0": c0,
                        "coef": coef, "I2": I2, "I3": I3, "attempt": attempt, "trial": trial}
    raise SystemExit("no member")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20270112
    c = sys.argv[2] if len(sys.argv) > 2 else "-1"
    p = int(sys.argv[3]) if len(sys.argv) > 3 else 251
    t0 = time.time()
    mem = build_member(seed, c)
    fr, frame = mem["fr"], mem["frame"]
    rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
    F = rp(mem["F"])
    print(f"member built: attempt {mem['attempt']} trial {mem['trial']}, F(P5) = {mem['F'].get((0,0,0,0,0,6))}, max|c| = {max(abs(x) for x in mem['F'].values())} ({time.time()-t0:.1f}s)", flush=True)
    l, lam1 = fr["l"], fr["lam1"]
    surfaces = [(f"face_{t + 1}", [rp(l), rp(lam), rp(frame["Q0_int"])]) for t, lam in enumerate(mem["lams"])]
    surfaces += [(f"face2_{4 + k}", [rp(lam1), rp(x), rp(frame["A1_int"])]) for k, x in enumerate(mem["lams456"])]
    report = {"seed": seed, "c": c, "p": p, "surfaces": {}}
    allsing = []
    for name, gens in surfaces:
        assert WC.ideal_rep(F, gens, p) is not None, f"{name} not on X"
        sing, nzero = singular_on_plane(F, gens, p, name)
        report["surfaces"][name] = {"n_singular_points": len(sing), "n_points_with_5_partials_zero": nzero, "points": sing[:20]}
        print(f"{name}: {len(sing)} singular points of X on it (5 partials vanish at {nzero} points of P^2(F_p)) {sing[:6]} ({time.time()-t0:.1f}s)", flush=True)
        allsing += sing
    assert WC.ideal_rep(F, [rp(lam1), rp(fr["AD"]), rp(frame["q_int"])], p) is not None, "sigma not on X"
    sing, nq, nzero = singular_on_sigma(F, rp(lam1), rp(fr["AD"]), rp(frame["q_int"]), p)
    report["surfaces"]["sigma"] = {"n_quadric_points": nq, "n_singular_points": len(sing), "n_points_with_5_partials_zero": nzero, "points": sing[:20]}
    print(f"sigma: {nq} points on the quadric V(lam1, A_D)(F_p); {len(sing)} singular points of X on Sigma (5 partials zero at {nzero}) {sing[:6]} ({time.time()-t0:.1f}s)", flush=True)
    allsing += sing
    # classify the singular points: which planted surfaces contain them, is x_5 = 0, is it a Sigma node (nu2 = nu3 = 0)
    uniq = {}
    for s in allsing:
        key = (tuple(s["x0..x4"]), s["x5^2"])
        uniq.setdefault(key, set()).add(s["surface"])
    nu2, nu3 = rp(frame["nu2"]), rp(frame["nu3"])
    from hlib import peval
    cls = []
    for (x, x5sq), names in uniq.items():
        xx = list(x) + [0]
        info = {"x0..x4": list(x), "x5^2": x5sq, "surfaces": sorted(names), "x5_zero": x5sq == 0,
                "nu2": peval(nu2, xx, p), "nu3": peval(nu3, xx, p), "l": peval(rp(l), xx, p), "lam1": peval(rp(lam1), xx, p),
                "lam": [peval(rp(x_), xx, p) for x_ in mem["lams"]], "AD": peval(rp(fr["AD"]), xx, p), "D": peval(rp(mem["D"]), xx, p),
                "w": [peval(rp(x_), xx, p) for x_ in mem["w"]]}
        cls.append(info)
        print("SING", info, flush=True)
    report["singular_points"] = cls
    if "--tower" in sys.argv:
        tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
        report["tower"] = {"smooth": tw.get("smooth"), "dims": tw.get("dims")}
        print("tower:", report["tower"])
    report["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "logs" / f"t2_dhexa_singular_locus_seed{seed}_c{c}.json").write_text(json.dumps(report, default=str, indent=1))


if __name__ == "__main__":
    main()
