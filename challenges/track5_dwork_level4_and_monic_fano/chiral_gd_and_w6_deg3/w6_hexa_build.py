#!/usr/bin/env python3
"""w6_hexa_build.py: six coplanar faces on one quadric (hexahedral planting) plus the non-Koszul determinantal
residual R on a smooth integer x_5-even sextic of the deg(D) = 3 type (Wave 3c, Task 2).

Determinantal datum (unchanged from data/w6_multi3_construction_Q.json, so R = V(w, D) is the same scheme as in
Wave 3b): u = (2,3,3), deg M = [[2,2,1],[1,1,0],[1,1,0]], w = M^T u, D = det M, F = w . g + D h.

Structure used (lib/w6hexa.py):  c1 D = L1 Q_D - L0 A_D with L0, L1 linear, so with
        l = L0 / gamma_0,   lam_1 = L1 / gamma_1,   Q_0 = Q_D + kappa lam_2 lam_3
one has D = dcoef lam_1 lam_2 lam_3 modulo (l, Q_0), dcoef = -gamma_1 kappa / c1.  The faces are
        S_t = V(l, lam_t, Q_0),  t = 1..6        (weighted complete intersections of type (1,1,2) in P(1^5, 2)),
and the sextics of the family containing all six faces are exactly
        F = w . g + D h,   g = l a + Q_0 a',   h = c0 lam_4 lam_5 lam_6 + l b + Q_0 b',  c0 != 0
(a, a' triples of even forms of degrees (1,1,2) and (0,0,1); b, b' even forms of degrees 2 and 1), for which
        F = l P_5 + Q_0 P_4 + c0 dcoef lam_1 lam_2 lam_3 lam_4 lam_5 lam_6.
A generic hexahedron (generic l, Q_0, lam_t) is impossible: the 60 points of R cap V(l, Q_0) must lie on the
faces, and the 84 conditions force the coefficient of prod lam to vanish (X would contain the threefold V(l, Q_0)).

Modes
  python3 w6_hexa_build.py explore [p] [seed]   F_p exploration: generic obstruction, adapted kernel, smoothness
  python3 w6_hexa_build.py Q [seed]             exact integer construction -> data/w6_hexa6_construction_Q*.json
  python3 w6_hexa_build.py classes <json>       Kapustin-Li classes, spans, residue pairing -> <stem>_classes.json
  python3 w6_hexa_build.py Q8 [seed]            bonus: same hexahedron plus two conic-sharing weighted CIs
                                                -> data/w6_hexa8_construction_Q*.json (span 5 + 2 + 1 = 8)
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import (check_mf, from_json_poly, koszul_4x4, left_kernel, minimize_mf, nullspace_right, pclean, pdeg, pmul,  # noqa: E402
                  padd, rank_mod, run_hlab, to_json_poly)
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402

DATUM = HERE / "data" / "w6_multi3_construction_Q.json"
OUT = HERE / "data" / "w6_hexa6_construction_Q.json"
PRIMES = (251, 1009)


# ---------------------------------------------------------------------------------------------------------
# datum and hexahedron
# ---------------------------------------------------------------------------------------------------------
def load_datum(path=DATUM):
    con = json.loads(Path(path).read_text())
    u = [H.from_json(f) for f in con["u"]]
    M = [[H.from_json(f) for f in r] for r in con["M"]]
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    D = H.det3(N)
    w = H.w_of(u, M)
    assert H.gclean(H.gadd(D, H.from_json(con["D"]), None, -1)) == {}, "stored D differs from det M"
    assert all(H.gclean(H.gadd(w[j], H.from_json(con["w"][j]), None, -1)) == {} for j in range(3)), "stored w differs from M^T u"
    return con, u, M, w, D


def content_sign(f, unit_first=True):
    """primitive part of an integer form with the sign making the first unit coefficient (or the first nonzero
    coefficient) positive; returns (gamma, primitive form) with f = gamma * primitive"""
    cs = [c for _, c in sorted(f.items(), reverse=True)]
    g = 0
    for c in cs:
        g = gcd(g, abs(c))
    prim = [c // g for c in cs]
    lead = next((c for c in prim if abs(c) == 1), prim[0])
    s = 1 if lead > 0 else -1
    return s * g, {m: c // (s * g) for m, c in f.items()}


def adapted_frame(M, D):
    """l, lam_1, Q_D, A_D and the constants of the splitting of D"""
    s = H.split_D(M)
    assert H.check_split(M, D), "splitting identity fails"
    g0, l = content_sign(s["L0"])
    g1, lam1 = content_sign(s["L1"])
    return {"c1": s["c1"], "c2": s["c2"], "gamma0": g0, "gamma1": g1, "l": l, "lam1": lam1, "QD": s["QD"], "AD": s["AD"]}


def rand_lin(rng, lo=-2, hi=2):
    while True:
        c = [rng.randint(lo, hi) for _ in range(5)] + [0]
        if sum(1 for x in c if x) >= 2:
            return H.lin(c)


def rand_even(d, rng, lo=-2, hi=2):
    return H.gclean({m: rng.randint(lo, hi) for m in H.even_monomials(d)})


def hexa_genericity(l, lams, Q0, p):
    """genericity of the hexahedron modulo p: any four face planes independent on V(l); every face conic smooth;
    every double conic smooth; no triple point on the branch locus.  Returns (ok, detail)."""
    t0 = H.T0(H.reduce_mod(l, p), H.reduce_mod(Q0, p), p)
    keep = t0.keep
    vecs = []
    for lam in lams:
        r = t0.restrict(H.reduce_mod(lam, p), 0)
        v = [0] * 4
        for m, c in r.items():
            v[keep.index(m.index(1))] = c % p
        vecs.append(v)
    V = np.array(vecs, dtype=np.int64)
    indep = all(rank_mod(V[list(S)], p) == 4 for S in itertools.combinations(range(len(lams)), 4))
    # quadratic form qr = e5 x_5^2 on T_0 as a symmetric matrix on the four kept variables (2 * Gram)
    G2 = np.zeros((4, 4), dtype=np.int64)
    for m, c in t0.qr.items():
        idx = [keep.index(i) for i in range(5) if m[i] for _ in range(m[i])]
        a, b = idx
        if a == b:
            G2[a, a] = (G2[a, a] + 2 * c) % p
        else:
            G2[a, b] = (G2[a, b] + c) % p
            G2[b, a] = (G2[b, a] + c) % p

    def restricted_det(rows):
        K = nullspace_right(V[rows], p)           # basis of the linear subspace cut by the chosen planes
        Gm = (K @ G2 @ K.T) % p
        from hlib import det_mod
        return det_mod(Gm, p), K.shape[0]
    faces = [restricted_det([t])[0] != 0 for t in range(len(lams))]
    doubles = [restricted_det([s, t])[0] != 0 for s, t in itertools.combinations(range(len(lams)), 2)]
    triples = [restricted_det([r, s, t])[0] != 0 for r, s, t in itertools.combinations(range(len(lams)), 3)]
    ok = indep and all(faces) and all(doubles) and all(triples)
    return ok, {"any_four_planes_independent": bool(indep), "smooth_face_conics": int(sum(faces)), "smooth_double_conics": int(sum(doubles)),
                "triple_points_off_branch": int(sum(triples))}


def explicit_member(w, D, fr, lams, kappa, params):
    """F = w . g + D h with g = l a + Q_0 a', h = c0 lam_4 lam_5 lam_6 + l b + Q_0 b' over Z, together with the
    explicit decomposition F = l P_5 + Q_0 P_4 + c0 dcoef prod lam."""
    l = fr["l"]
    Q0 = H.gadd(fr["QD"], H.gscale(H.gmul(lams[1], lams[2]), kappa))
    a, ap, b, bp, c0 = params["a"], params["ap"], params["b"], params["bp"], params["c0"]
    g = [H.gadd(H.gmul(l, a[j]), H.gmul(Q0, ap[j])) for j in range(3)]
    h = H.gadd(H.gadd(H.gscale(H.gprod(lams[3:6]), c0), H.gmul(l, b)), H.gmul(Q0, bp))
    F = {}
    for j in range(3):
        F = H.gadd(F, H.gmul(w[j], g[j]))
    F = H.gadd(F, H.gmul(D, h))
    # D = (gamma1 lam1 Q_D - gamma0 l A_D) / c1 = (gamma1 lam1 (Q_0 - kappa lam2 lam3) - gamma0 l A_D) / c1
    c1, g0, g1 = fr["c1"], fr["gamma0"], fr["gamma1"]
    assert (g1 * kappa) % c1 == 0 and all(c % c1 == 0 for c in H.gscale(fr["AD"], g0).values()) and g1 % c1 == 0, "non-integral splitting"
    dcoef = -(g1 * kappa) // c1
    Ap = {m: (g0 * c) // c1 for m, c in fr["AD"].items()}           # D = -l Ap + (g1/c1) lam1 Q_0 + dcoef lam1 lam2 lam3
    e1 = g1 // c1
    chk = H.gadd(H.gadd(H.gscale(H.gmul(l, Ap), -1), H.gscale(H.gmul(fr["lam1"], Q0), e1)), H.gscale(H.gprod(lams[:3]), dcoef))
    assert H.gclean(H.gadd(chk, D, None, -1)) == {}, "D decomposition fails"
    wa = {}
    wap = {}
    for j in range(3):
        wa = H.gadd(wa, H.gmul(w[j], a[j]))
        wap = H.gadd(wap, H.gmul(w[j], ap[j]))
    l456 = H.gprod(lams[3:6])
    P5 = H.gadd(H.gadd(wa, H.gmul(D, b)), H.gscale(H.gmul(l456, Ap), -c0))
    P4 = H.gadd(H.gadd(wap, H.gmul(D, bp)), H.gscale(H.gmul(fr["lam1"], l456), c0 * e1))
    cprod = c0 * dcoef
    chkF = H.gadd(H.gadd(H.gmul(l, P5), H.gmul(Q0, P4)), H.gscale(H.gprod(lams), cprod))
    assert H.gclean(H.gadd(chkF, F, None, -1)) == {}, "F decomposition fails"
    return {"g": g, "h": h, "F": H.gclean(F), "Q0": Q0, "P5": P5, "P4": P4, "cprod": cprod, "dcoef": dcoef}


def random_params(rng, lo=-2, hi=2):
    while True:
        a = [rand_lin(rng, lo, hi), rand_lin(rng, lo, hi), rand_even(2, rng, lo, hi)]
        ap = [{(0,) * 6: rng.choice([1, -1, 2, -2])}, {(0,) * 6: rng.choice([1, -1, 2, -2])}, rand_lin(rng, lo, hi)]
        b = rand_even(2, rng, lo, hi)
        bp = rand_lin(rng, lo, hi)
        c0 = rng.choice([1, -1, 2, -2, 3])
        if all(a) and b:
            return {"a": a, "ap": ap, "b": b, "bp": bp, "c0": c0}


# ---------------------------------------------------------------------------------------------------------
# checks modulo p
# ---------------------------------------------------------------------------------------------------------
def v_of(M, g, p):
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], g[j], p), p)
    return v


def reduction_checks(p, u, M, w, D, g, h, F, l, lams, Q0, log=print, tag=""):
    rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
    up, Mp, wp, Dp, gp, hp, Fp = [rp(f) for f in u], [[rp(f) for f in r] for r in M], [rp(f) for f in w], rp(D), [rp(f) for f in g], rp(h), rp(F)
    out = {"deg_F": pdeg(Fp) if Fp else -1, "h_nonzero": bool(hp), "F_at_P5": Fp.get((0, 0, 0, 0, 0, 6), 0)}
    if out["deg_F"] != 6 or not hp or out["F_at_P5"] == 0:
        out["ok"] = False
        return out
    okg, dg = hexa_genericity(l, lams, Q0, p)
    out["hexahedron"] = dg
    vp = v_of(Mp, gp, p)
    out["F_in_u"] = WC.ideal_rep(Fp, up, p) is not None
    out["F_in_w"] = WC.ideal_rep(Fp, wp, p) is not None
    out["F_in_v"] = WC.ideal_rep(Fp, vp, p) is not None
    out["Dh_in_w"] = WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None
    faces_on = [WC.ideal_rep(Fp, [rp(l), rp(lam), rp(Q0)], p) is not None for lam in lams]
    out["faces_on_X"] = int(sum(faces_on))
    if not okg or out["F_in_u"] or out["F_in_w"] or out["F_in_v"] or out["Dh_in_w"] or not all(faces_on):
        out["ok"] = False
        return out
    t1 = time.time()
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(Fp)})
    par = tw.get("parity_dims", {}).get("12", {})
    out.update({"smooth": bool(tw.get("smooth")), "tower_dims": tw.get("dims"), "parity_dims": tw.get("parity_dims"),
                "x5_odd_dim_R12": int(sum(v for k, v in par.items() if int(k) & 4))})
    log(f"   {tag} p={p}: smooth={out['smooth']} dims12={tw.get('dims', [None] * 13)[12]} x5-odd {out['x5_odd_dim_R12']} (tower {time.time()-t1:.1f}s)")
    out["ok"] = bool(out["smooth"]) and out["x5_odd_dim_R12"] == 730
    return out


# ---------------------------------------------------------------------------------------------------------
# exact certificate of the planting system over Q
# ---------------------------------------------------------------------------------------------------------
def exact_system(w, D, l, lams, Q0):
    t0 = H.T0(l, Q0, None)
    basis, labels, rows = H.hexa_system(w, D, t0, lams, None)
    return t0, basis, labels, rows


def exact_kernel_certificate(w, D, l, lams, Q0, log=print):
    t1 = time.time()
    t0, basis, labels, rows = exact_system(w, D, l, lams, Q0)
    rk_par, Kpar = H.left_kernel_Q(rows[:-1])
    rk_all, K = H.left_kernel_Q(rows)
    c_nonzero = sum(1 for v in K if v[-1] != 0)
    hidx = [i for i, lab in enumerate(labels) if lab[0] == "h"]
    x56 = [f.get((0, 0, 0, 0, 0, 6), 0) for f in basis] + [0]
    x56_nonzero = any(sum(a * b for a, b in zip(v, x56)) != 0 for v in K)
    log(f"exact system over Q: {len(rows)} unknowns, {len(rows[0])} conditions, rank(params) {rk_par}, rank(params + c) {rk_all}, "
        f"kernel {len(K)}, kernel vectors with c != 0: {c_nonzero}, x5^6 functional nonzero on kernel: {x56_nonzero} ({time.time()-t1:.1f}s)")
    return {"n_unknowns": len(rows), "n_conditions": len(rows[0]), "rank_params": rk_par, "rank_with_c": rk_all, "kernel_dim": len(K),
            "kernel_dim_params_only": len(Kpar), "c_free_in_kernel": bool(c_nonzero), "x5^6_functional_nonzero_on_kernel": bool(x56_nonzero),
            "max_abs_kernel_entry_digits": max(len(str(abs(x))) for v in K for x in v)}


def family_dimension(w, D, fr, lams, kappa, p):
    """effective dimension (as a space of sextics) of the explicit family, modulo p"""
    zero = {"a": [{}, {}, {}], "ap": [{}, {}, {}], "b": {}, "bp": {}, "c0": 0}
    gens = []
    e1 = lambda d: [{m: 1} for m in H.even_monomials(d)]  # noqa: E731

    def with_(key, j, f):
        prm = {"a": [dict(x) for x in zero["a"]], "ap": [dict(x) for x in zero["ap"]], "b": {}, "bp": {}, "c0": 0}
        if key in ("a", "ap"):
            prm[key][j] = f
        elif key == "c0":
            prm["c0"] = 1
        else:
            prm[key] = f
        return prm
    plist = []
    for j, d in enumerate((1, 1, 2)):
        plist += [with_("a", j, f) for f in e1(d)]
    for j, d in enumerate((0, 0, 1)):
        plist += [with_("ap", j, f) for f in e1(d)]
    plist += [with_("b", 0, f) for f in e1(2)] + [with_("bp", 0, f) for f in e1(1)] + [with_("c0", 0, None)]
    mon6 = H.even_monomials(6)
    idx = {m: i for i, m in enumerate(mon6)}
    rows = []
    for prm in plist:
        F = explicit_member(w, D, fr, lams, kappa, prm)["F"]
        v = [0] * len(mon6)
        for m, c in F.items():
            v[idx[m]] = c % p
        rows.append(v)
    return len(plist), int(rank_mod(np.array(rows, dtype=np.int64), p))


# ---------------------------------------------------------------------------------------------------------
# modes
# ---------------------------------------------------------------------------------------------------------
def explore(p=251, seed=1, log=print):
    t_start = time.time()
    con, u, M, w, D = load_datum()
    fr = adapted_frame(M, D)
    rng = random.Random(seed)
    wp, Dp = [H.reduce_mod(f, p) for f in w], H.reduce_mod(D, p)
    log(f"splitting: c1 = {fr['c1']}, l = {H.lin_coeffs(fr['l'])[:5]}, lam_1 = {H.lin_coeffs(fr['lam1'])[:5]}, gamma = ({fr['gamma0']}, {fr['gamma1']})")

    def stats(l, Q0, lams, tag):
        t0 = H.T0(H.reduce_mod(l, p), H.reduce_mod(Q0, p), p)
        basis, labels, rows = H.hexa_system(wp, Dp, t0, [H.reduce_mod(x, p) for x in lams], p)
        C = np.array(rows, dtype=np.int64) % p
        K = left_kernel(C, p)
        hcols = [i for i, lab in enumerate(labels) if lab[0] == "h"]
        x56 = np.array([f.get((0, 0, 0, 0, 0, 6), 0) % p for f in basis] + [0], dtype=np.int64)
        d = {"rank_params": int(rank_mod(C[:-1], p)), "rank_with_c": int(rank_mod(C, p)), "kernel": int(K.shape[0]),
             "c_projection_rank": int(rank_mod(K[:, -1:], p)), "h_projection_rank": int(rank_mod(K[:, hcols], p)),
             "x5^6_nonzero_on_kernel": bool(np.any((K @ x56) % p))}
        log(f"{tag}: {d}")
        return d, labels, K
    res = {"p": p, "seed": seed}
    # generic hexahedra: c = 0 forced
    gen = []
    for k in range(3):
        l = H.lin([1] + [rng.randint(-2, 2) for _ in range(4)] + [0])
        Q0 = H.gadd({(0, 0, 0, 0, 0, 2): 1}, H.gclean({m: rng.randint(-2, 2) for m in H.monomials_n(2, range(5))}), None, -1)
        lams = [rand_lin(rng) for _ in range(6)]
        gen.append(stats(l, Q0, lams, f"generic hexahedron {k}")[0])
    res["generic"] = gen
    # adapted hexahedra
    ada = []
    for k in range(2):
        lams = [fr["lam1"]] + [rand_lin(rng) for _ in range(5)]
        kappa = 1
        Q0 = H.gadd(fr["QD"], H.gscale(H.gmul(lams[1], lams[2]), kappa))
        d, labels, K = stats(fr["l"], Q0, lams, f"adapted hexahedron {k}")
        npar, fdim = family_dimension(w, D, fr, lams, kappa, p)
        d["explicit_family_params"] = npar
        d["explicit_family_effective_dim"] = fdim
        log(f"   explicit family: {npar} parameters, effective dimension {fdim} (kernel - 7 = {d['kernel'] - 7})")
        sm = []
        for trial in range(3):
            coef = np.array([rng.randrange(p) for _ in range(K.shape[0])], dtype=np.int64)
            sol = (coef @ K) % p
            g, h, F = H.assemble([int(x) for x in sol[:-1]], labels, wp, Dp, p)
            tw = run_hlab("tower", p, {"F_monomials": to_json_poly(F)})
            sm.append(bool(tw.get("smooth")))
            log(f"   random kernel member {trial}: c' = {int(sol[-1])}, F(P5) = {F.get((0,0,0,0,0,6), 0)}, smooth = {tw.get('smooth')} ({time.time()-t_start:.1f}s)")
        d["random_members_smooth"] = sm
        ada.append(d)
    res["adapted"] = ada
    res["elapsed_s"] = round(time.time() - t_start, 1)
    (HERE / "logs").mkdir(exist_ok=True)
    (HERE / "logs" / f"task2_explore_p{p}_seed{seed}.json").write_text(json.dumps(res, indent=1))
    return res


def build_Q(seed=20270107, primes=PRIMES, tries=30, log=print):
    t_start = time.time()
    con, u, M, w, D = load_datum()
    fr = adapted_frame(M, D)
    l = fr["l"]
    rng = random.Random(seed)
    for attempt in range(tries):
        lams = [fr["lam1"]] + [rand_lin(rng) for _ in range(5)]
        kappa = rng.choice([1, -1])
        Q0 = H.gadd(fr["QD"], H.gscale(H.gmul(lams[1], lams[2]), kappa))
        gen = [hexa_genericity(l, lams, Q0, p) for p in primes]
        log(f"attempt {attempt}: lam = {[H.lin_coeffs(x)[:5] for x in lams]}, kappa = {kappa}, generic mod primes: {[g[0] for g in gen]}")
        if not all(g[0] for g in gen):
            continue
        cert = exact_kernel_certificate(w, D, l, lams, Q0, log)
        if not cert["c_free_in_kernel"]:
            continue
        npar, fdim = family_dimension(w, D, fr, lams, kappa, primes[0])
        log(f"   explicit family: {npar} parameters, effective dimension {fdim} modulo {primes[0]} (exact kernel - 7 = {cert['kernel_dim'] - 7})")
        for trial in range(12):
            prm = random_params(rng)
            mem = explicit_member(w, D, fr, lams, kappa, prm)
            g, h, F = mem["g"], mem["h"], mem["F"]
            # the chosen (g, h, c') solves the exact system
            t0e, basis, labels, rows = exact_system(w, D, l, lams, Q0)
            resid = t0e.restrict(F, 3)
            target = H.gscale(t0e.restrict(H.gprod(lams), 0), mem["cprod"] * t0e.e5 ** 3)
            assert H.gclean(H.gadd(resid, target, None, -1)) == {}, "explicit member does not solve the planting system"
            content = 0
            for c in F.values():
                content = gcd(content, abs(c))
            if content != 1:
                log(f"   trial {trial}: content {content}; skip")
                continue
            reds, ok = {}, True
            for p in primes:
                r = reduction_checks(p, u, M, w, D, g, h, F, l, lams, Q0, log, tag=f"trial {trial}")
                reds[p] = r
                if not r.get("ok"):
                    log(f"   trial {trial}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
                    ok = False
                    break
            if not ok:
                continue
            maxc = max(abs(c) for c in F.values())
            J = H.to_json
            faces = [{"l": J(l), "lam": J(lam), "Q0": J(Q0)} for lam in lams]
            out = {"seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes), "n_ci": 6, "profile": "hexahedral: six coplanar faces V(l, lam_t, Q_0) on one quadric",
                   "datum_source": str(DATUM.name),
                   "degree_type": {"u": [2, 3, 3], "u_prime": [2, 2, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   "u": [J(f) for f in u], "M": [[J(f) for f in r] for r in M], "w": [J(f) for f in w], "D": J(D),
                   "g": [J(f) for f in g], "h": J(h), "F": J(F), "F_content": content, "F_max_abs_coeff": maxc, "F_monomials": len(F),
                   "ci_data": faces,
                   "hexa": {"l": J(l), "lam": [J(x) for x in lams], "Q0": J(Q0), "kappa": kappa, "c1": fr["c1"], "gamma0": fr["gamma0"], "gamma1": fr["gamma1"],
                            "QD": J(fr["QD"]), "AD": J(fr["AD"]), "D_on_T0_coefficient": mem["dcoef"], "c_prod": mem["cprod"],
                            "P5": J(mem["P5"]), "P4": J(mem["P4"]),
                            "params": {"a": [J(f) for f in prm["a"]], "ap": [J(f) for f in prm["ap"]], "b": J(prm["b"]), "bp": J(prm["bp"]), "c0": prm["c0"]}},
                   "kernel_dim": cert["kernel_dim"], "incidence_rank": cert["rank_with_c"], "exact_system": cert,
                   "explicit_family": {"n_params": npar, "effective_dim_mod_%d" % primes[0]: fdim},
                   "reductions": {str(p): {k: v for k, v in reds[p].items()} for p in primes}, "even_vars": [5],
                   "elapsed_s": round(time.time() - t_start, 1)}
            OUT.write_text(json.dumps(out))
            for p in primes:
                rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
                red = {"p": p, "source": "Q_lift", "n_ci": 6, "u": [to_json_poly(rp(f)) for f in u], "M": [[to_json_poly(rp(f)) for f in r] for r in M],
                       "w": [to_json_poly(rp(f)) for f in w], "D": to_json_poly(rp(D)), "g": [to_json_poly(rp(f)) for f in g], "h": to_json_poly(rp(h)),
                       "F": to_json_poly(rp(F)),
                       "ci_data": [{"l": to_json_poly(rp(l)), "lam": to_json_poly(rp(lam)), "Q0": to_json_poly(rp(Q0))} for lam in lams],
                       "hexa": {"l": to_json_poly(rp(l)), "lam": [to_json_poly(rp(x)) for x in lams], "Q0": to_json_poly(rp(Q0)), "c_prod": mem["cprod"] % p},
                       "even_vars": [5], "tower_dims": reds[p]["tower_dims"], "parity_dims": reds[p]["parity_dims"]}
                (HERE / "data" / f"w6_hexa6_construction_Q_p{p}.json").write_text(json.dumps(red))
            log(f"WROTE {OUT.name}: content {content}, max |coeff| {maxc}, {len(F)} monomials, c_prod {mem['cprod']} ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit("no smooth hexahedral construction found")


# ---------------------------------------------------------------------------------------------------------
# classes
# ---------------------------------------------------------------------------------------------------------
def load_reduction(path):
    con = json.loads(Path(path).read_text())
    p = con["p"]
    P = from_json_poly
    return (con, p, P(con["F"]), [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["w"]], P(con["D"]),
            [P(f) for f in con["g"]], P(con["h"]))


def face_gens(cd):
    return [from_json_poly(cd["l"]), from_json_poly(cd["lam"]), from_json_poly(cd["Q0"])]


def build_blocks(con, p, F, u, M, g, h, log=print):
    """rank-4 Koszul MFs of the faces and the reduced Eisenbud MF of R"""
    blocks, info = {}, {}
    for t, cd in enumerate(con["ci_data"]):
        gens = face_gens(cd)
        rep = WC.ideal_rep(F, gens, p)
        assert rep is not None, f"face {t} not on X"
        A, B = koszul_4x4(gens, rep, p)
        assert check_mf(A, B, F, p)
        blocks[cd.get("name", f"face_{t + 1}")] = (A, B)
    A7, B7, _, _, inf = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    assert inf["mf_ok"], inf
    Am, Bm, canc = minimize_mf(A7, B7, p)
    assert check_mf(Am, Bm, F, p), "minimised MF of R fails"
    blocks["R"] = (Am, Bm)
    info["R"] = {"eisenbud": inf, "units_cancelled": int(canc), "reduced_rank": len(Am),
                 "entry_degrees": sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})}
    return blocks, info


def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    con, p, F, u, M, w, D, g, h = load_reduction(path)
    blocks, info = build_blocks(con, p, F, u, M, g, h, log)
    log(f"blocks: {list(blocks)}; R: {info['R']} ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    log(f"KL supports: { {n: len(c) for n, c in classes.items()} } ({time.time()-t_start:.1f}s)")
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    faces = [n for n in names if n.startswith("face_")]
    supp = {n: {"nonzero": int(np.count_nonzero(vecs[n] % p)), "x5_odd": int(np.count_nonzero(vecs[n][odd_idx] % p)),
                "x5_even": int(np.count_nonzero(vecs[n][even_idx] % p))} for n in names}
    out = {"p": p, "source": str(Path(path).name), "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx),
           "support": supp, "R_info": info["R"],
           "rank_faces": WC.span_rank(vecs, faces, p), "rank_faces_R": WC.span_rank(vecs, faces + ["R"], p),
           "rank_first_five_faces": WC.span_rank(vecs, faces[:5], p), "rank_R": WC.span_rank(vecs, ["R"], p),
           "rank_all_CIs": WC.span_rank(vecs, [n for n in names if n != "R"], p), "rank_all": WC.span_rank(vecs, names, p),
           "sum_of_faces_is_zero": bool(not np.any(sum(vecs[n] for n in faces) % p))}
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; ranks: faces {out['rank_faces']}, faces + R {out['rank_faces_R']}; sum of faces zero: {out['sum_of_faces_is_zero']}")
    kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], "w6_hexa6_residual")
    out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
    log(f"kernel --eval (R): {out['kernel_eval_R']} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        G = WC.gram(vecs, names, odd_idx, Godd, p)
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": G.tolist(), "names": names}
        out["pairing"].update(pairing_analysis(G, names, p))
        log(f"pairing: {out['pairing']} ({time.time()-t_start:.1f}s)")
    out["classes"] = classes
    out["nf_vectors"] = {n: [int(x) for x in vecs[n]] for n in names}
    out["elapsed_s"] = round(time.time() - t_start, 1)
    stem = Path(path).stem
    (HERE / "data" / f"{stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{stem}_classes.json ({out['elapsed_s']}s)")
    return out


def pairing_analysis(G, names, p):
    """compare the Gram matrix with kappa0 * (predicted primitive intersection matrix).  Faces: 100/3 on the
    diagonal, -20/3 off the diagonal (S^2 = 34, S.S' = -6, S.h^2 = 2, h^4 = 6).  The scale kappa0 is read off
    from one off-diagonal face entry; the class vector of R is the class of the reduced Eisenbud factorisation,
    whose sign relative to [R] is fixed on the Wave 3b sextic (it is -[R])."""
    faces = [i for i, n in enumerate(names) if n.startswith("face_")]
    off = int(G[faces[0], faces[1]])
    if off % p == 0:
        return {"face_block_matches_40I_minus_20_3_J": False, "note": "zero off-diagonal entry"}
    inv = pow(off, p - 2, p)
    Gn = (G * inv) % p                                  # normalised so that off-diagonal face entries are 1
    face_ok = all(int(Gn[i, j]) == (1 if i != j else (-5) % p) for i in faces for j in faces)
    k0 = off * pow((-20 * pow(3, p - 2, p)) % p, p - 2, p) % p           # kappa0 = off / (-20/3)
    k0inv = pow(k0, p - 2, p)
    out = {"face_block_matches_40I_minus_20_3_J": bool(face_ok), "kappa0": int(k0), "normalised_gram": [[int(x) for x in row] for row in Gn]}
    if "R" in names:
        r = names.index("R")
        # intersection numbers with the sign convention vec(R) = -[R]_prim
        rs = [int((-int(G[r, i]) * k0inv) % p) for i in faces]              # <R', S_t'> = R.S_t - 10
        rr = int(int(G[r, r]) * k0inv % p)                                   # <R', R'> = R^2 - 150

        def small(x):
            return x if x <= p // 2 else x - p
        out["R_dot_S_minus_10"] = [small(x) for x in rs]
        out["R_dot_S"] = [small(x) + 10 for x in rs]
        out["R_sq_minus_150_mod_p"] = rr
        out["R_sq_if_132"] = 282 if rr == 132 % p else None
    others = [i for i, n in enumerate(names) if not n.startswith("face_") and n != "R"]
    for i in others:
        def small3(x):
            x = (3 * x) % p
            return x if x <= p // 2 else x - p
        d = {"three_times_pairing_with_faces": [small3(int(G[i, j]) * k0inv) for j in faces], "three_times_self_pairing": small3(int(G[i, i]) * k0inv)}
        if "R" in names:
            v = (-int(G[i, names.index("R")]) * k0inv) % p
            d["pairing_with_R"] = v if v <= p // 2 else v - p
        out[names[i]] = d
    return out


# ---------------------------------------------------------------------------------------------------------
# bonus: the same hexahedron plus conic-sharing weighted complete intersections (eight classes)
# ---------------------------------------------------------------------------------------------------------
OUT8 = HERE / "data" / "w6_hexa8_construction_Q.json"


def int_kernel(rows_):
    """primitive integer basis of {v : rows_ . v = 0} for an integer matrix given by rows"""
    cols = [list(c) for c in zip(*rows_)]
    return H.left_kernel_Q(cols)[1]


class ParamCI:
    """S = {x = s P_1 + t P_2 + r P_3 in P^4, e5 x_5^2 = -Q_rest(x)} for three integer points P_i spanning the base
    plane and Q = e5 x_5^2 + Q_rest(x_0..x_4).  restrict(f) = e5^3 f|_S as a sextic in (s, t, r), exactly."""

    def __init__(self, pts, Q):
        self.pts = [list(x) for x in pts]
        z5 = (0, 0, 0, 0, 0, 2)
        self.e5 = Q[z5]
        self.Q = Q
        self.sub = [H.lin([pts[0][i], pts[1][i], pts[2][i], 0, 0, 0]) for i in range(5)]
        self.pw = [[H.gpow(self.sub[i], k) for k in range(7)] for i in range(5)]
        self.qr = self.elim(H.gscale({m: c for m, c in Q.items() if m != z5}, -1))       # = e5 x_5^2 on S
        self.qp = [H.gpow(self.qr, k) for k in range(4)]
        self.mons = H.monomials_n(6, [0, 1, 2])
        self.index = {m: i for i, m in enumerate(self.mons)}
        ker = int_kernel(self.pts)                                                        # linear forms vanishing on the plane
        assert len(ker) == 2, "the three points do not span a plane"
        self.l1, self.l2 = H.lin(ker[0] + [0]), H.lin(ker[1] + [0])

    def elim(self, f):
        out = {}
        for m, c in f.items():
            term = {(0,) * 6: c}
            for i in range(5):
                if m[i]:
                    term = H.gmul(term, self.pw[i][m[i]])
            out = H.gadd(out, term)
        return out

    def restrict(self, f):
        out = {}
        for m, c in f.items():
            k = m[5] // 2
            term = {(0,) * 6: c * self.e5 ** (3 - k)}
            for i in range(5):
                if m[i]:
                    term = H.gmul(term, self.pw[i][m[i]])
            out = H.gadd(out, H.gmul(term, self.qp[k]))
        return out

    def vec(self, f):
        v = [0] * len(self.mons)
        for m, c in f.items():
            v[self.index[m]] = c
        return v

    def conic_disc(self):
        """2^3 * determinant of the Gram matrix of the ternary quadratic form qr (nonzero iff S is a smooth quadric)"""
        G2 = [[0] * 3 for _ in range(3)]
        for m, c in self.qr.items():
            a, b = [i for i in range(3) for _ in range(m[i])]
            if a == b:
                G2[a][a] += 2 * c
            else:
                G2[a][b] += c
                G2[b][a] += c
        return (G2[0][0] * (G2[1][1] * G2[2][2] - G2[1][2] * G2[2][1]) - G2[0][1] * (G2[1][0] * G2[2][2] - G2[1][2] * G2[2][0])
                + G2[0][2] * (G2[1][0] * G2[2][1] - G2[1][1] * G2[2][0]))


def conic_sharing_ci(l, lams, Q0, face, rng, primes):
    """a weighted CI whose base plane passes through a line of the face plane {l = lam_face = 0} and whose quadric
    agrees with Q_0 on that face plane: it shares a conic with the face S_face"""
    basis = int_kernel([H.lin_coeffs(l)[:5], H.lin_coeffs(lams[face])[:5]])          # three integer points spanning the face plane
    lc, fc = H.lin_coeffs(l)[:5], H.lin_coeffs(lams[face])[:5]
    while True:
        P = []
        for _ in range(2):
            co = [rng.randint(-2, 2) for _ in basis]
            P.append([sum(c * b[i] for c, b in zip(co, basis)) for i in range(5)])
        G = [rng.randint(-2, 2) for _ in range(5)]
        lG, fG = sum(a * b for a, b in zip(lc, G)), sum(a * b for a, b in zip(fc, G))
        if any(rank_mod(np.array(P + [G], dtype=np.int64) % p, p) != 3 or lG % p == 0 or fG % p == 0 for p in primes):
            continue
        m1, m2 = rand_lin(rng), rand_lin(rng)
        Q = H.gadd(H.gadd(Q0, H.gmul(lams[face], m1)), H.gmul(l, m2))
        S = ParamCI(P + [G], Q)
        if any(S.conic_disc() % p == 0 for p in primes):
            continue
        return S


def unit_params():
    """the 55 unit parameter vectors of the explicit family, in a fixed order"""
    def blank():
        return {"a": [{}, {}, {}], "ap": [{}, {}, {}], "b": {}, "bp": {}, "c0": 0}
    out = []
    for j, d in enumerate((1, 1, 2)):
        for m in H.even_monomials(d):
            q = blank()
            q["a"][j] = {m: 1}
            out.append(q)
    for j, d in enumerate((0, 0, 1)):
        for m in H.even_monomials(d):
            q = blank()
            q["ap"][j] = {m: 1}
            out.append(q)
    for m in H.even_monomials(2):
        q = blank()
        q["b"] = {m: 1}
        out.append(q)
    for m in H.even_monomials(1):
        q = blank()
        q["bp"] = {m: 1}
        out.append(q)
    q = blank()
    q["c0"] = 1
    out.append(q)
    return out


def combine_params(units, coef):
    prm = {"a": [{}, {}, {}], "ap": [{}, {}, {}], "b": {}, "bp": {}, "c0": 0}
    for cf, q in zip(coef, units):
        if cf == 0:
            continue
        for j in range(3):
            prm["a"][j] = H.gadd(prm["a"][j], H.gscale(q["a"][j], cf))
            prm["ap"][j] = H.gadd(prm["ap"][j], H.gscale(q["ap"][j], cf))
        prm["b"] = H.gadd(prm["b"], H.gscale(q["b"], cf))
        prm["bp"] = H.gadd(prm["bp"], H.gscale(q["bp"], cf))
        prm["c0"] += cf * q["c0"]
    return prm


def build_Q8(seed=20270110, primes=PRIMES, faces_used=(3, 4), tries=20, log=print):
    """same hexahedron as data/w6_hexa6_construction_Q.json plus one conic-sharing CI on each of the faces
    lam_4 and lam_5 (17 conditions each on the 55 explicit parameters)"""
    t_start = time.time()
    con, u, M, w, D = load_datum()
    fr = adapted_frame(M, D)
    l = fr["l"]
    base = json.loads(OUT.read_text())
    lams = [H.from_json(x) for x in base["hexa"]["lam"]]
    kappa = base["hexa"]["kappa"]
    Q0 = H.from_json(base["hexa"]["Q0"])
    units = unit_params()
    Funit = [explicit_member(w, D, fr, lams, kappa, q)["F"] for q in units]
    i_ap0 = next(i for i, q in enumerate(units) if q["ap"][0])
    rng = random.Random(seed)
    for attempt in range(tries):
        extra = [conic_sharing_ci(l, lams, Q0, f, rng, primes) for f in faces_used]
        rows = [sum((S.vec(S.restrict(f)) for S in extra), []) for f in Funit]
        rk, K = H.left_kernel_Q(rows)
        c0_free = any(v[-1] != 0 for v in K)
        ap0_free = any(v[i_ap0] != 0 for v in K)
        p0 = primes[0]
        mon6 = H.even_monomials(6)
        idx6 = {m: i for i, m in enumerate(mon6)}
        FU = np.zeros((len(Funit), len(mon6)), dtype=np.int64)
        for k, f in enumerate(Funit):
            for m, c in f.items():
                FU[k, idx6[m]] = c % p0
        eff = int(rank_mod((np.array([[x % p0 for x in v] for v in K], dtype=np.int64) @ FU) % p0, p0)) if K else 0
        log(f"attempt {attempt}: {28 * len(extra)} conditions of rank {rk} on 55 parameters, kernel {len(K)}, effective dimension {eff} modulo {p0}, "
            f"c0 free {c0_free}, a'_0 free {ap0_free}, max kernel entry digits {max(len(str(abs(x))) for v in K for x in v) if K else 0} ({time.time()-t_start:.1f}s)")
        if not (c0_free and ap0_free):
            continue
        for trial in range(16):
            coef_k = [rng.randint(-2, 2) for _ in K]
            coef = [sum(ck * v[i] for ck, v in zip(coef_k, K)) for i in range(len(units))]
            gg = 0
            for x in coef:
                gg = gcd(gg, abs(x))
            if gg == 0:
                continue
            coef = [x // gg for x in coef]
            prm = combine_params(units, coef)
            if prm["c0"] == 0 or not prm["ap"][0]:
                continue
            mem = explicit_member(w, D, fr, lams, kappa, prm)
            g, h, F = mem["g"], mem["h"], mem["F"]
            assert all(H.gclean(S.restrict(F)) == {} for S in extra), "an extra CI is not on X"
            content = 0
            for c in F.values():
                content = gcd(content, abs(c))
            if content != 1:
                log(f"   trial {trial}: content {content}; skip")
                continue
            reds, ok = {}, True
            for p in primes:
                r = reduction_checks(p, u, M, w, D, g, h, F, l, lams, Q0, log, tag=f"trial {trial}")
                if r.get("ok"):
                    r["extra_on_X"] = [WC.ideal_rep(H.reduce_mod(F, p), [H.reduce_mod(S.l1, p), H.reduce_mod(S.l2, p), H.reduce_mod(S.Q, p)], p) is not None for S in extra]
                    r["ok"] = all(r["extra_on_X"])
                reds[p] = r
                if not r.get("ok"):
                    log(f"   trial {trial}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
                    ok = False
                    break
            if not ok:
                continue
            maxc = max(abs(c) for c in F.values())
            J = H.to_json
            cis = [{"name": f"face_{t + 1}", "l": J(l), "lam": J(lam), "Q0": J(Q0)} for t, lam in enumerate(lams)]
            for k, (S, f) in enumerate(zip(extra, faces_used)):
                cis.append({"name": f"conic_{7 + k}", "l": J(S.l1), "lam": J(S.l2), "Q0": J(S.Q), "points": S.pts, "shares_conic_with_face": f + 1})
            out = {"seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes), "n_ci": 6 + len(extra),
                   "profile": "hexahedral (six coplanar faces on one quadric) plus conic-sharing weighted CIs",
                   "datum_source": str(DATUM.name), "hexahedron_source": str(OUT.name),
                   "u": [J(f) for f in u], "M": [[J(f) for f in r] for r in M], "w": [J(f) for f in w], "D": J(D),
                   "g": [J(f) for f in g], "h": J(h), "F": J(F), "F_content": content, "F_max_abs_coeff": maxc, "F_monomials": len(F),
                   "ci_data": cis,
                   "hexa": {"l": J(l), "lam": [J(x) for x in lams], "Q0": J(Q0), "kappa": kappa, "c_prod": mem["cprod"], "P5": J(mem["P5"]), "P4": J(mem["P4"]),
                            "params": {"a": [J(f) for f in prm["a"]], "ap": [J(f) for f in prm["ap"]], "b": J(prm["b"]), "bp": J(prm["bp"]), "c0": prm["c0"]}},
                   "extra_system": {"n_params": len(units), "n_conditions": 28 * len(extra), "rank": rk, "kernel_dim": len(K), "effective_dim_mod_%d" % p0: eff},
                   "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
            OUT8.write_text(json.dumps(out))
            for p in primes:
                rp = lambda f: H.reduce_mod(f, p)  # noqa: E731
                red = {"p": p, "source": "Q_lift", "n_ci": len(cis), "u": [to_json_poly(rp(f)) for f in u], "M": [[to_json_poly(rp(f)) for f in r] for r in M],
                       "w": [to_json_poly(rp(f)) for f in w], "D": to_json_poly(rp(D)), "g": [to_json_poly(rp(f)) for f in g], "h": to_json_poly(rp(h)),
                       "F": to_json_poly(rp(F)),
                       "ci_data": [{"name": cd["name"], "l": to_json_poly(rp(H.from_json(cd["l"]))), "lam": to_json_poly(rp(H.from_json(cd["lam"]))),
                                    "Q0": to_json_poly(rp(H.from_json(cd["Q0"])))} for cd in cis],
                       "even_vars": [5], "tower_dims": reds[p]["tower_dims"], "parity_dims": reds[p]["parity_dims"]}
                (HERE / "data" / f"w6_hexa8_construction_Q_p{p}.json").write_text(json.dumps(red))
            log(f"WROTE {OUT8.name}: max |coeff| {maxc} ({len(str(maxc))} digits), {len(F)} monomials ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit("no smooth eight-surface construction found")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "explore"
    if mode == "explore":
        explore(int(sys.argv[2]) if len(sys.argv) > 2 else 251, int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    elif mode == "Q":
        build_Q(int(sys.argv[2]) if len(sys.argv) > 2 else 20270107)
    elif mode == "Q8":
        build_Q8(int(sys.argv[2]) if len(sys.argv) > 2 else 20270110)
    elif mode == "classes":
        classes_main(sys.argv[2])
    else:
        raise SystemExit(__doc__)
