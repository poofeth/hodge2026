#!/usr/bin/env python3
"""w6_tri_build.py: three-quadric grid plantings on smooth integer x_5-even sextics (Wave 3f, Task 2).

Constructions (statements and exact identities in lib/w6tri.py):
  tri108    the triple grid F = c_a prod a_i + c_b prod b_j + c_q Q_1 Q_2 Q_3: 108 weighted complete intersections
            S_k(a_i, b_j) = V(a_i, b_j, Q_k); expected span in R(F)_12^{tau = +1}: 5 * 5 * 2 = 50.
  grid16t   grid16 member of the deg(D) = 3 determinantal family with M_02 = 0, M_01 = alpha l_1 l_2: two complete rows on
            three quadrics, one complete column on Q, and the determinantal residual R; 40 surfaces, expected 23 + 1.
  grid16tt  grid16 member with M_02 = 0, M_01 = alpha l_1 l_2, lam = 0 and g_0 = kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell:
            two complete rows AND the complete column l_4 on three quadrics, and R; 48 surfaces, expected 26 + 1.
  grid21t   grid21 member with M_02 = 0, A_D = alpha l_1 l_2, lam = 0: two rows on three quadrics, one row and one complete
            column on Q, and R; 45 surfaces, predicted rank 27, but EVERY member is singular at the points of V(Q) over
            V(L_0, L_1, m_k, m_3), k = 1, 2 (there Q and g_0 vanish together and grad K_4 = 0); no smooth member exists.

  quad132   the ruled grid: a triple grid whose quadrics are Q_1 = E - b_1 b_2, Q_2 = E - b_3 b_4 + kappa pi_B pi_C,
            Q_3 = E - b_5 b_6 - kappa pi_B pi_C; modulo E the sextic is a second grid with columns b_1, b_2, pi_A..pi_D:
            132 surfaces, expected span 65.

Modes
  python3 w6_tri_build.py Q108 [seed]            integer triple grid -> data/w6_tri108_construction_Q.json (+ _p<prime>.json)
  python3 w6_tri_build.py Q132 [seed]            integer ruled grid -> data/w6_tri132_construction_Q.json (+ _p<prime>.json)
  python3 w6_tri_build.py Q16TT [seed] [tag]     integer grid16tt construction -> data/w6_tri_R<tag>_construction_Q.json (+ reductions)
  python3 w6_tri_build.py Q16T [seed] [tag]      integer grid16t construction -> data/w6_tri_R16<tag>_construction_Q.json (+ reductions)
  python3 w6_tri_build.py Q21T [seed] [tag]      grid21t members (every member has forced singular points; kept as the witness)
  python3 w6_tri_build.py classes <reduction json> [--no-pairing]
                                                 Kapustin-Li classes, spans, line sums, residue pairing -> <stem>_classes.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import (check_mf, from_json_poly, koszul_4x4, minimize_mf, padd, pclean, pdeg, pmul, rank_mod, run_hlab, to_json_poly)  # noqa: E402
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402

PRIMES = (251, 1009)
DATA = HERE / "data"
J = H.to_json
P5 = (0, 0, 0, 0, 0, 6)


def rp(f, p):
    return H.reduce_mod(f, p)


def tower(Fp, p):
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(Fp)})
    par = tw.get("parity_dims", {}).get("12", {})
    return {"smooth": bool(tw.get("smooth")), "tower_dims": tw.get("dims"), "parity_dims": tw.get("parity_dims"),
            "x5_odd_dim_R12": int(sum(v for k, v in par.items() if int(k) & 4))}


def forms_general_mod_p(forms, quadruples, p):
    """every listed quadruple of linear forms is independent modulo p"""
    for T in quadruples:
        V = np.array([[c % p for c in H.lin_coeffs(forms[k])[:5]] for k in T], dtype=np.int64)
        if rank_mod(V, p) != len(T):
            return False
    return True


# ---------------------------------------------------------------------------------------------------------
# tri108 over Z
# ---------------------------------------------------------------------------------------------------------
def build_Q108(seed=20270301, primes=PRIMES, tries=20000, log=print, verbose=False):
    t_start = time.time()
    rng = random.Random(seed)
    quads4 = list(itertools.combinations(WT.AKEYS + WT.BKEYS, 4))
    stats = {"dependent_quadruples": 0, "two_quadrics_vanish_over_a_node_exactly": 0, "two_quadrics_vanish_over_a_node_modulo_a_prime": 0, "tower_not_smooth": 0}
    for attempt in range(tries):
        tri = WT.make_tri(rng.randrange(10 ** 9))
        F = tri["F"]
        forms = {**tri["A"], **tri["B"]}
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        dep = WT.dependent_quadruples(forms)
        if dep:
            stats["dependent_quadruples"] += 1
            if verbose:
                log(f"   attempt {attempt}: {len(dep)} dependent quadruples of forms; skip")
            continue
        bad = WT.tri_bad_nodes(tri)
        if bad:
            stats["two_quadrics_vanish_over_a_node_exactly"] += 1
            if verbose:
                log(f"   attempt {attempt}: two quadrics vanish over {len(bad)} nodes of the grid threefold (singular points), e.g. {bad[0]}; skip")
            continue
        badp = {p: len(WT.tri_bad_nodes_mod(tri, p)) for p in primes}
        if any(badp.values()):
            stats["two_quadrics_vanish_over_a_node_modulo_a_prime"] += 1
            if verbose:
                log(f"   attempt {attempt}: singular points over nodes modulo p (count by prime): {badp}; skip")
            continue
        log(f"   attempt {attempt}: passes the exact and modular node tests (rejected so far: {stats})")
        reds, ok = {}, True
        for p in primes:
            Fp = rp(F, p)
            r = {"deg_F": pdeg(Fp), "F_at_P5": Fp.get(P5, 0), "forms_general": bool(forms_general_mod_p(forms, quads4, p))}
            if r["deg_F"] == 6 and r["F_at_P5"] and r["forms_general"]:
                t1 = time.time()
                r.update(tower(Fp, p))
                r["tower_s"] = round(time.time() - t1, 1)
                r["ok"] = bool(r["smooth"]) and r["x5_odd_dim_R12"] == 730
            else:
                r["ok"] = False
            log(f"   attempt {attempt} p={p}: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
            reds[p] = r
            if not r["ok"]:
                ok = False
                stats["tower_not_smooth"] += 1
                break
        if not ok:
            continue
        surfaces = []
        for (name, a, b, k) in WT.tri_surfaces():
            WT.tri_cofactors(tri, a, b, k)                       # asserts the identity over Z
            surfaces.append({"name": name, "a": a, "b": b, "q": f"Q{k+1}"})
        out = {"kind": "tri108", "seed": seed, "attempt": attempt, "design_seed": tri["seed"], "primes": list(primes),
               "profile": "triple grid F = c_a prod a_i + c_b prod b_j + c_q Q_1 Q_2 Q_3: 108 weighted CIs V(a_i, b_j, Q_k)",
               "forms": {k: J(v) for k, v in forms.items()}, "quads": {f"Q{k+1}": J(tri["Qs"][k]) for k in range(3)},
               "ca": tri["ca"], "cb": tri["cb"], "cq": tri["cq"],
               "F": J(F), "F_content": 1, "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
               "surfaces": surfaces, "n_surfaces": len(surfaces), "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5],
               "search_rejections": dict(stats), "elapsed_s": round(time.time() - t_start, 1)}
        (DATA / "w6_tri108_construction_Q.json").write_text(json.dumps(out))
        for p in primes:
            write_reduction(out, p, reds[p], "w6_tri108_construction_Q")
        log(f"WROTE w6_tri108_construction_Q.json: max |coeff| {out['F_max_abs_coeff']}, {len(F)} monomials, F(P5) = {out['F_at_P5']} ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit("no smooth tri108 construction found")


def write_reduction(con, p, red, stem):
    R = lambda lst: to_json_poly(rp(H.from_json(lst), p))  # noqa: E731
    out = {"p": p, "kind": con["kind"], "source": "Q_lift", "forms": {k: R(v) for k, v in con["forms"].items()},
           "quads": {k: R(v) for k, v in con["quads"].items()}, "F": R(con["F"]), "even_vars": [5],
           "surfaces": [dict({"name": s["name"], "a": s["a"], "b": s["b"], "q": s["q"]}, **({"cof": [R(c) for c in s["cof"]]} if "cof" in s else {})) for s in con["surfaces"]]}
    for key in ("ca", "cb", "cq"):
        if key in con:
            out[key] = con[key] % p
    if "W" in con:
        out["W"] = R(con["W"])
    if "u" in con:
        out.update({"u": [R(f) for f in con["u"]], "M": [[R(f) for f in r] for r in con["M"]], "w": [R(f) for f in con["w"]], "D": R(con["D"]),
                    "g": [R(f) for f in con["g"]], "h": R(con["h"])})
    if red:
        out["tower_dims"], out["parity_dims"] = red.get("tower_dims"), red.get("parity_dims")
    (DATA / f"{stem}_p{p}.json").write_text(json.dumps(out))


# ---------------------------------------------------------------------------------------------------------
# the ruled grid (fourth quadric) over Z
# ---------------------------------------------------------------------------------------------------------
def eval_mod(G, X, Y, p):
    """values modulo p of an x_5-even form G at the points (X[n], x_5^2 = Y[n]); X: (N, 5) integers, Y: (N,)"""
    N = X.shape[0]
    pw = np.ones((5, 7, N), dtype=np.int64)
    for i in range(5):
        for e in range(1, 7):
            pw[i, e] = (pw[i, e - 1] * X[:, i]) % p
    yp = np.ones((4, N), dtype=np.int64)
    for e in range(1, 4):
        yp[e] = (yp[e - 1] * Y) % p
    tot = np.zeros(N, dtype=np.int64)
    for mm, c in G.items():
        t = np.full(N, c % p, dtype=np.int64)
        for i in range(5):
            if mm[i]:
                t = (t * pw[i, mm[i]]) % p
        if mm[5]:
            t = (t * yp[mm[5] // 2]) % p
        tot = (tot + t) % p
    return tot


def singular_count_mod(F, pts, quads, p):
    """number of (point, quadric) pairs such that X is singular modulo p at the points of V(Q) over the point"""
    X = np.array(pts, dtype=np.int64) % p
    parts = WT.gradient_parts(F)
    n = 0
    for Q in quads:
        e, q = WT.quad_parts(Q)
        Y = (-eval_mod(q, X, np.zeros(X.shape[0], dtype=np.int64), p) * pow(e, p - 2, p)) % p
        ok = eval_mod(F, X, Y, p) == 0
        for j in range(5):
            ok &= eval_mod(parts[j], X, Y, p) == 0
        ok &= (Y == 0) | (eval_mod(parts[5], X, Y, p) == 0)
        n += int(ok.sum())
    return n


def build_Q132(seed=20270305, primes=PRIMES, tries=40000, log=print):
    t_start = time.time()
    rng = random.Random(seed)
    stats = {"general_position": 0, "singular_over_special_points_modulo_a_prime": 0, "tower_not_smooth": 0}
    cols = WT.BKEYS + WT.PKEYS
    for attempt in range(tries):
        if attempt and attempt % 500 == 0:
            log(f"   {attempt} attempts, rejected: {stats} ({time.time()-t_start:.0f}s)")
        quad = WT.make_quad(rng.randrange(10 ** 9))
        F = quad["F"]
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        forms = {**quad["A"], **quad["B"], **quad["P"]}
        vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
        pts = [WT.det4([vec[a], vec[a2], vec[c], vec[c2]]) for (a, a2) in itertools.combinations(WT.AKEYS, 2) for (c, c2) in itertools.combinations(cols, 2)]
        if any(pt is None for pt in pts):
            stats["general_position"] += 1
            continue
        quadrics = quad["Qs"] + [quad["E"]]
        if any(singular_count_mod(F, pts, quadrics, p) for p in primes):
            stats["singular_over_special_points_modulo_a_prime"] += 1
            continue
        if WT.quad_general(quad) or WT.tri_bad_nodes(quad):
            stats["general_position"] += 1
            continue
        log(f"   attempt {attempt}: passes the general position and modular special point tests (rejected so far: {stats}); max |coeff| {max(abs(c) for c in F.values())}")
        reds, ok = {}, True
        for p in primes:
            Fp = rp(F, p)
            r = {"deg_F": pdeg(Fp), "F_at_P5": Fp.get(P5, 0)}
            if r["deg_F"] == 6 and r["F_at_P5"]:
                t1 = time.time()
                r.update(tower(Fp, p))
                r["tower_s"] = round(time.time() - t1, 1)
                r["ok"] = bool(r["smooth"]) and r["x5_odd_dim_R12"] == 730
            else:
                r["ok"] = False
            log(f"   attempt {attempt} p={p}: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
            reds[p] = r
            if not r["ok"]:
                ok = False
                stats["tower_not_smooth"] += 1
                break
        if not ok:
            continue
        surfaces = []
        for (name, a, c, qk) in WT.quad_surfaces():
            WT.quad_cofactors(quad, a, c, qk)                    # asserts the identity over Z
            surfaces.append({"name": name, "a": a, "b": c, "q": qk})
        quads = {f"Q{k+1}": J(quad["Qs"][k]) for k in range(3)}
        quads["E"] = J(quad["E"])
        out = {"kind": "quad132", "seed": seed, "attempt": attempt, "design_seed": quad["seed"], "primes": list(primes),
               "profile": "ruled grid: triple grid on Q_1, Q_2, Q_3 and a second grid with the same rows on a fourth quadric E: 132 weighted CIs",
               "forms": {k: J(v) for k, v in forms.items()}, "quads": quads, "ca": quad["ca"], "cb": 1, "cq": 1, "v": quad["v"], "w": quad["w"], "kappa": quad["kappa"],
               "W": J(quad["W"]),
               "F": J(F), "F_content": 1, "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
               "surfaces": surfaces, "n_surfaces": len(surfaces), "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5],
               "search_rejections": dict(stats), "elapsed_s": round(time.time() - t_start, 1)}
        (DATA / "w6_tri132_construction_Q.json").write_text(json.dumps(out))
        for p in primes:
            write_reduction(out, p, reds[p], "w6_tri132_construction_Q")
        log(f"WROTE w6_tri132_construction_Q.json: max |coeff| {out['F_max_abs_coeff']}, {len(F)} monomials, F(P5) = {out['F_at_P5']} ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit("no smooth quad132 construction found")


# ---------------------------------------------------------------------------------------------------------
# determinantal three-quadric members over Z
# ---------------------------------------------------------------------------------------------------------
def reduction_checks_det(p, d, mem, log=print, tag=""):
    Fp = rp(mem["F"], p)
    out = {"deg_F": pdeg(Fp) if Fp else -1, "h_nonzero": bool(rp(mem["h"], p)), "F_at_P5": Fp.get(P5, 0)}
    if out["deg_F"] != 6 or not out["h_nonzero"] or out["F_at_P5"] == 0:
        out["ok"] = False
        return out
    forms = {**mem["A"], **mem["B"]}
    planes = sorted({(a, b) for (_, a, b, _) in mem["surfaces"]})
    quadruples = [tuple(sorted({a, b, a2, b2})) for (a, b), (a2, b2) in itertools.combinations(planes, 2)]
    out["forms_general"] = bool(forms_general_mod_p(forms, quadruples, p))
    up, wp, Dp = [rp(f, p) for f in d["u"]], [rp(f, p) for f in d["w"]], rp(d["D"], p)
    Mp = [[rp(f, p) for f in r] for r in d["M"]]
    gp, hp = [rp(f, p) for f in mem["g"]], rp(mem["h"], p)
    vp = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            vp[i] = padd(vp[i], pmul(Mp[i][j], gp[j], p), p)
    out["F_in_u"] = WC.ideal_rep(Fp, up, p) is not None
    out["F_in_w"] = WC.ideal_rep(Fp, wp, p) is not None
    out["F_in_v"] = WC.ideal_rep(Fp, vp, p) is not None
    out["Dh_in_w"] = WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None
    on = [WC.ideal_rep(Fp, [rp(forms[a], p), rp(forms[b], p), rp(mem["quads"][qk], p)], p) is not None for (_, a, b, qk) in mem["surfaces"]]
    out["surfaces_on_X"] = int(sum(on))
    if not out["forms_general"] or out["F_in_u"] or out["F_in_w"] or out["F_in_v"] or out["Dh_in_w"] or not all(on):
        out["ok"] = False
        return out
    t1 = time.time()
    out.update(tower(Fp, p))
    log(f"   {tag} p={p}: smooth={out['smooth']} dims12={out['tower_dims'][12] if out['tower_dims'] else None} x5-odd {out['x5_odd_dim_R12']} (tower {time.time()-t1:.1f}s)")
    out["ok"] = bool(out["smooth"]) and out["x5_odd_dim_R12"] == 730
    return out


def theta_json(th):
    return {k: (J(v) if isinstance(v, dict) else v) for k, v in th.items()}


def build_det(kind, seed, tag="", primes=PRIMES, tries=80, trials=4, log=print, first_prime_only=False):
    """kind: 'grid16t', 'grid16tt' or 'grid21t'"""
    t_start = time.time()
    rng = random.Random(seed)
    stem = {"grid16t": "w6_tri_R16", "grid16tt": "w6_tri_R", "grid21t": "w6_tri_R21"}[kind] + tag + "_construction_Q"
    cof_fn = {"grid16t": WT.cofactors16t, "grid16tt": WT.cofactors16tt, "grid21t": WT.cofactors21t}[kind]
    for attempt in range(tries):
        dseed = rng.randrange(10 ** 9)
        if kind == "grid16tt":
            d = None
        else:
            d = WT.make_design16t(dseed) if kind == "grid16t" else WT.make_design21t(dseed)
        for trial in range(1 if kind == "grid16tt" else trials):
            if kind == "grid16tt":
                d, mem = WT.make_16tt(dseed)
                th = mem["theta"]
            else:
                th = WT.rand_theta16t(rng) if kind == "grid16t" else WT.rand_theta21t(rng, d)
                mem = WT.member16t(d, th) if kind == "grid16t" else WT.member21t(d, th)
            F = mem["F"]
            cont = WG.content(F)
            if cont != 1 or F.get(P5, 0) == 0:
                continue
            forms = {**mem["A"], **mem["B"]}
            hidden = WT.hidden_pairs(forms, mem["surfaces"])
            if hidden:
                log(f"   attempt {attempt} trial {trial}: {len(hidden)} hidden dependences; skip")
                break
            badpts = WT.three_quadric_points_bad(d, mem)
            if badpts:
                log(f"   attempt {attempt} trial {trial}: two quadrics vanish over {len(badpts)} special points, e.g. {badpts[0]}; skip")
                continue
            pts = WT.grid_points(forms, WT.AKEYS, WT.BKEYS)
            sing = {str(p): len(WT.singular_over_points(F, pts, mem["quads"], p)) for p in (None,) + tuple(primes)}
            if any(sing.values()):
                log(f"   attempt {attempt} trial {trial}: singular points over grid points (exact / modulo the primes): {sing}; skip")
                continue
            reds, ok = {}, True
            for p in (primes[:1] if first_prime_only else primes):
                r = reduction_checks_det(p, d, mem, log, tag=f"attempt {attempt} trial {trial}")
                reds[p] = r
                if not r.get("ok"):
                    log(f"   attempt {attempt} trial {trial}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
                    ok = False
                    break
            if not ok:
                continue
            if first_prime_only:
                log(f"smooth member found at p={primes[0]} (attempt {attempt}, trial {trial}) ({time.time()-t_start:.1f}s)")
                return d, mem
            surfaces = []
            for (name, a, bb, qk) in mem["surfaces"]:
                Pa, Pb, PQ = cof_fn(d, mem, a, bb, qk)
                surfaces.append({"name": name, "a": a, "b": bb, "q": qk, "cof": [J(Pa), J(Pb), J(PQ)]})
            maxc = max(abs(c) for c in F.values())
            out = {"kind": kind, "seed": seed, "attempt": attempt, "trial": trial, "design_seed": dseed, "primes": list(primes),
                   "profile": {"grid16t": "two complete rows on three quadrics and one complete column on Q",
                               "grid16tt": "two complete rows and one complete column, all on three quadrics",
                               "grid21t": "two complete rows on three quadrics, one complete row and one complete column on Q"}[kind]
                              + " inside the deg(D) = 3 determinantal family, plus the determinantal residual R",
                   "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   "forms": {k: J(v) for k, v in forms.items()}, "quads": {k: J(v) for k, v in mem["quads"].items()},
                   "Q": J(d["Q"]), "L0": J(d["L0"]), "L1": J(d["L1"]), "beta": d["beta"], "c2": d["c2"], "alpha": d["alpha"],
                   "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]], "M10": J(d["M"][1][0]), "M11": J(d["M"][1][1]), "M00": J(d["M"][0][0]),
                   "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
                   "theta": theta_json(th), "cb": mem["cb"], "cq": mem["cq"],
                   "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
                   "F_content": cont, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
                   "surfaces": surfaces, "n_surfaces": len(surfaces),
                   "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
            if kind == "grid16tt":
                out.update({"par": mem["par"], "free_quad": J(mem["free_quad"]), "ell": J(mem["ell"]), "coupling": mem["coupling"], "ca": mem["ca"],
                            "K4p": J(mem["K4p"]), "Bp": J(mem["Bp"])})
            else:
                out["K4"] = J(mem["K4"])
            if kind == "grid21t":
                out.update({"betap3": d["betap3"], "x1": d["x1"], "cp": d["cp"], "b": d["b"], "zeta1": J(d["zeta1"]), "eta": J(d["eta"]),
                            "QD": J(d["QD"]), "WD": J(d["WD"]), "AD": J(d["AD"]), "C3": J(mem["C3"]), "G4": J(mem["G4"])})
            (DATA / f"{stem}.json").write_text(json.dumps(out))
            for p in primes:
                write_reduction(out, p, reds[p], stem)
            log(f"WROTE {stem}.json: content {cont}, max |coeff| {maxc}, {len(F)} monomials, F(P5) = {F.get(P5)} ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit(f"no smooth {kind} construction found")


# ---------------------------------------------------------------------------------------------------------
# classes, spans, pairing (one prime)
# ---------------------------------------------------------------------------------------------------------
def surface_cofactors(con, s, p):
    """cofactors (P_a, P_b, P_Q) modulo p: stored ones, or (tri108) the products of the other factors"""
    P = from_json_poly
    if "cof" in s:
        return [P(c) for c in s["cof"]]
    assert con["kind"] in ("tri108", "quad132")
    def prod(keys, src, c):
        out = {(0,) * 6: c % p}
        for k in keys:
            out = pmul(out, P(src[k]), p)
        return out
    Pa = prod([k for k in WT.AKEYS if k != s["a"]], con["forms"], con["ca"])
    if s["q"] == "E":
        Pc = prod(["b1", "b2"] + [k for k in WT.PKEYS if k != s["b"]], con["forms"], 1)
        return [Pa, Pc, P(con["W"])]
    Pb = prod([k for k in WT.BKEYS if k != s["b"]], con["forms"], con["cb"])
    PQ = prod([k for k in ("Q1", "Q2", "Q3") if k != s["q"]], con["quads"], con["cq"])
    return [Pa, Pb, PQ]


def build_blocks(con, p, with_R=True):
    P = from_json_poly
    F = P(con["F"])
    blocks = {}
    for s in con["surfaces"]:
        gens = [P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), P(con["quads"][s["q"]])]
        cof = surface_cofactors(con, s, p)
        A, B = koszul_4x4(gens, cof, p)
        assert check_mf(A, B, F, p), f"Koszul block of {s['name']} fails"
        blocks[s["name"]] = (A, B)
    info = {}
    if with_R and "u" in con:
        u, M, g, h = [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["g"]], P(con["h"])
        A7, B7, _, _, inf = build_rank7_mf(u, None, M, F, p, g=g, h=h)
        assert inf["mf_ok"], inf
        Am, Bm, canc = minimize_mf(A7, B7, p)
        assert check_mf(Am, Bm, F, p), "minimised MF of R fails"
        blocks["R"] = (Am, Bm)
        info["R"] = {"eisenbud": inf, "units_cancelled": int(canc), "reduced_rank": len(Am),
                     "entry_degrees": sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})}
    return F, blocks, info


def small(x, p):
    x %= p
    return x if x <= p // 2 else x - p


def gram_int64(vecs, names, idx, Gmon, p):
    V = np.array([[int(vecs[n][i]) % p for i in idx] for n in names], dtype=np.int64)
    W = (V @ (Gmon.astype(np.int64) % p)) % p
    return (W @ V.T) % p


def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    con = json.loads(Path(path).read_text())
    p = con["p"]
    F, blocks, info = build_blocks(con, p)
    log(f"blocks: {len(blocks)} ({'with R: ' + str(info['R']['reduced_rank']) if 'R' in info else 'no R'}) ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    log(f"KL classes done ({time.time()-t_start:.1f}s)")
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    surf = [n for n in names if n != "R"]
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    out = {"p": p, "kind": con.get("kind"), "source": str(Path(path).name), "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx),
           "names": names, "x5_even_components_zero": bool(all(not np.any(vecs[n][even_idx] % p) for n in names)),
           "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p), "R_info": info.get("R")}
    if "R" in names:
        out["rank_R"] = WC.span_rank(vecs, ["R"], p)
    rel = {}
    for label, memb in WT.line_groups(con["surfaces"]).items():
        rel[label] = bool(not np.any(sum(vecs[n] for n in memb) % p))
    out["line_sums_zero"] = rel
    out["n_lines"] = len(rel)
    # sub-statements: ranks on each quadric and on each pair of quadrics
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    out["rank_by_quadric"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
    out["rank_by_quadric_pair"] = {f"{q}+{q2}": WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] in (q, q2)], p) for q, q2 in itertools.combinations(qkeys, 2)}
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; rank(surfaces) = {out['rank_surfaces']}, rank(all) = {out['rank_all']}; "
        f"lines summing to zero: {sum(rel.values())}/{len(rel)}; by quadric {out['rank_by_quadric']}, by pair {out['rank_by_quadric_pair']} ({time.time()-t_start:.1f}s)")
    if "R" in names:
        kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], "w6_tri_residual")
        out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
        log(f"kernel --eval (R): {out['kernel_eval_R']} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        G = gram_int64(vecs, names, odd_idx, Godd, p)
        pred = WT.predicted_gram_quad(triples) if con.get("kind") == "quad132" else WT.predicted_gram3(triples)
        ns = len(surf)
        k = int(G[0, 1]) * pow(pred[0][1] % p, p - 2, p) % p
        match = all((int(G[i, j]) - k * pred[i][j]) % p == 0 for i in range(ns) for j in range(ns))
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": G.tolist(),
                          "scale_k": int(k), "surface_block_matches_prediction": bool(match and k != 0), "rank_predicted_gram_over_Q": WT.rank_int(pred)}
        if "R" in names and k:
            r = names.index("R")
            kinv = pow(k, p - 2, p)
            out["pairing"]["three_times_R_dot_surfaces_over_k"] = [small(int(G[r, i]) * kinv, p) for i in range(ns)]
            out["pairing"]["three_times_R_dot_R_over_k_mod_p"] = int(int(G[r, r]) * kinv % p)
        out["pairing"]["rank_gram_all"] = int(rank_mod(G, p))
        log(f"pairing: scale {k}, surface block matches the predicted intersection matrix: {out['pairing']['surface_block_matches_prediction']}, "
            f"rank of the predicted matrix over Q {out['pairing']['rank_predicted_gram_over_Q']}, rank of the full Gram matrix {out['pairing']['rank_gram_all']} ({time.time()-t_start:.1f}s)")
    out["nf_odd"] = {n: [int(vecs[n][i]) for i in odd_idx] for n in names}
    out["odd_idx"] = [int(i) for i in odd_idx]
    out["elapsed_s"] = round(time.time() - t_start, 1)
    stem = Path(path).stem
    (DATA / f"{stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{stem}_classes.json ({out['elapsed_s']}s)")
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "Q108":
        build_Q108(int(sys.argv[2]) if len(sys.argv) > 2 else 20270301)
    elif mode == "Q132":
        build_Q132(int(sys.argv[2]) if len(sys.argv) > 2 else 20270305)
    elif mode in ("Q16T", "Q16TT", "Q21T", "try16T", "try16TT", "try21T"):
        kind = "grid16tt" if "16TT" in mode else ("grid16t" if "16" in mode else "grid21t")
        build_det(kind, int(sys.argv[2]) if len(sys.argv) > 2 else 20270302, tag=(sys.argv[3] if len(sys.argv) > 3 else ""), first_prime_only=mode.startswith("try"))
    elif mode == "classes":
        classes_main(sys.argv[2], with_pairing="--no-pairing" not in sys.argv)
    else:
        raise SystemExit(__doc__)
