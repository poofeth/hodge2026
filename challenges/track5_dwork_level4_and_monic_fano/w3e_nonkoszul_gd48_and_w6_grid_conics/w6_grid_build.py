#!/usr/bin/env python3
"""w6_grid_build.py: grid plantings on smooth integer x_5-even sextics (Wave 3e, Task 2).

Two constructions (lib/w6grid.py has the statements and the exact identities):
  grid16   the GRID DATUM inside the deg(D) = 3 determinantal family F = w . g + D h: u = (Q, l_1 l_2 l_3, l_4 l_5 l_6),
           sixteen weighted complete intersections S(a, b) = V(a, b, Q) (two complete rows of six, one complete
           column of six, sharing two surfaces) and the non-Koszul determinantal residual R = V(w, D).
           Expected span in R(F)_12^{tau = +1}: 16 - 3 (one relation per complete row or column) + 1 = 14.
  grid66   the complete 6 x 6 grid F = c_a prod a_i + c_b prod b_j + Q G_4 in the full family of x_5-even sextics
           (no determinantal datum): thirty-six surfaces, expected span 36 - 11 = 25.

Modes
  python3 w6_grid_build.py explore [p] [seed]      one random design and member modulo p: smoothness, ranks
  python3 w6_grid_build.py Q [seed]                integer grid16 construction -> data/w6_grid16_construction_Q.json (+ _p<prime>.json)
  python3 w6_grid_build.py Q21 [seed]              integer grid21 construction (three rows and one column, with R) -> data/w6_grid21_construction_Q.json
  python3 w6_grid_build.py Q36 [seed]              integer grid36 construction (complete 6 x 6 grid inside the determinantal family, with R)
                                                   -> data/w6_grid36_construction_Q.json (+ _p<prime>.json)
  python3 w6_grid_build.py Q66 [seed]              integer grid66 construction -> data/w6_grid66_construction_Q.json (+ _p<prime>.json)
  python3 w6_grid_build.py classes <reduction json> [--no-pairing]
                                                   Kapustin-Li classes, spans, residue pairing -> <stem>_classes.json
"""
from __future__ import annotations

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

PRIMES = (251, 1009)
OUT16 = HERE / "data" / "w6_grid16_construction_Q.json"
OUT66 = HERE / "data" / "w6_grid66_construction_Q.json"
J = H.to_json
P5 = (0, 0, 0, 0, 0, 6)


def rp(f, p):
    return H.reduce_mod(f, p)


# ---------------------------------------------------------------------------------------------------------
# checks modulo p
# ---------------------------------------------------------------------------------------------------------
def tower(Fp, p):
    tw = run_hlab("tower", p, {"F_monomials": to_json_poly(Fp)})
    par = tw.get("parity_dims", {}).get("12", {})
    return {"smooth": bool(tw.get("smooth")), "tower_dims": tw.get("dims"), "parity_dims": tw.get("parity_dims"),
            "x5_odd_dim_R12": int(sum(v for k, v in par.items() if int(k) & 4))}


def planes_general(forms, pairs, p):
    """genericity of a grid modulo p.  forms: dict key -> linear form; pairs: the planted (a, b).
    (i) two planted planes without a common form meet in exactly one point (their four forms are independent);
    (ii) in every line of the grid (all surfaces with one common form) any three of the other forms are independent
    together with the common form (no four faces of a hexahedron through a point)."""
    import itertools

    def rk(keys):
        V = np.array([[c % p for c in H.lin_coeffs(forms[k])[:5]] for k in keys], dtype=np.int64)
        return rank_mod(V, p)
    ok = True
    for (a, b), (a2, b2) in itertools.combinations(pairs, 2):
        if a != a2 and b != b2 and rk([a, b, a2, b2]) != 4:
            ok = False
    for key in sorted({k for pr in pairs for k in pr}):
        others = [b if a == key else a for (a, b) in pairs if key in (a, b)]
        for T in itertools.combinations(others, 3):
            if rk([key] + list(T)) != 4:
                ok = False
    return ok


def reduction_checks16(p, d, mem, log=print, tag=""):
    Fp = rp(mem["F"], p)
    out = {"deg_F": pdeg(Fp) if Fp else -1, "h_nonzero": bool(rp(mem["h"], p)), "F_at_P5": Fp.get(P5, 0)}
    if out["deg_F"] != 6 or not out["h_nonzero"] or out["F_at_P5"] == 0:
        out["ok"] = False
        return out
    up, wp, Dp = [rp(f, p) for f in d["u"]], [rp(f, p) for f in d["w"]], rp(d["D"], p)
    Mp = [[rp(f, p) for f in r] for r in d["M"]]
    gp, hp = [rp(f, p) for f in mem["g"]], rp(mem["h"], p)
    vp = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            vp[i] = padd(vp[i], pmul(Mp[i][j], gp[j], p), p)
    out["planes_general"] = bool(planes_general({**d["A"], **d["B"]}, [(a, b) for (_, a, b) in WG.surface_index(d)], p))
    out["F_in_u"] = WC.ideal_rep(Fp, up, p) is not None
    out["F_in_w"] = WC.ideal_rep(Fp, wp, p) is not None
    out["F_in_v"] = WC.ideal_rep(Fp, vp, p) is not None
    out["Dh_in_w"] = WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None
    on = [WC.ideal_rep(Fp, [rp(d["A"][a], p), rp(d["B"][b], p), rp(d["Q"], p)], p) is not None for (_, a, b) in WG.surface_index(d)]
    out["surfaces_on_X"] = int(sum(on))
    # the two grid planes of row a3 that are NOT planted must not lie on X (F is not in (u))
    out["S(a3,b2)_on_X"] = WC.ideal_rep(Fp, [rp(d["A"]["a3"], p), rp(d["B"]["b2"], p), rp(d["Q"], p)], p) is not None
    if not out["planes_general"] or out["F_in_u"] or out["F_in_w"] or out["F_in_v"] or out["Dh_in_w"] or not all(on) or out["S(a3,b2)_on_X"]:
        out["ok"] = False
        return out
    t1 = time.time()
    out.update(tower(Fp, p))
    log(f"   {tag} p={p}: smooth={out['smooth']} dims12={out['tower_dims'][12] if out['tower_dims'] else None} x5-odd {out['x5_odd_dim_R12']} (tower {time.time()-t1:.1f}s)")
    out["ok"] = bool(out["smooth"]) and out["x5_odd_dim_R12"] == 730
    return out


# ---------------------------------------------------------------------------------------------------------
# serialisation
# ---------------------------------------------------------------------------------------------------------
def theta_json(th):
    return {k: (J(v) if isinstance(v, dict) else v) for k, v in th.items()}


def theta_from_json(tj):
    return {k: (H.from_json(v) if isinstance(v, list) else v) for k, v in tj.items()}


def design_json(d):
    return {"Q": J(d["Q"]), "forms": {k: J(v) for k, v in {**d["A"], **d["B"]}.items()}, "L0": J(d["L0"]), "L1": J(d["L1"]), "beta": d["beta"], "c2": d["c2"],
            "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]],
            "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"])}


def design_from_json(con):
    M = [[H.from_json(f) for f in r] for r in con["M"]]
    return WG.design_from_parts(H.from_json(con["Q"]), [H.from_json(f) for f in con["l"]], [H.from_json(f) for f in con["m"]], H.from_json(con["L1"]),
                                con["beta"], con["c2"], M[0][0], M[0][1], M[0][2], M[1][0], M[1][1], seed=con.get("seed"))


# ---------------------------------------------------------------------------------------------------------
# grid16 over Z
# ---------------------------------------------------------------------------------------------------------
def build_Q16(seed=20270201, primes=PRIMES, tries=40, log=print):
    t_start = time.time()
    rng = random.Random(seed)
    for attempt in range(tries):
        d = WG.make_design(rng.randrange(10 ** 9))
        for trial in range(6):
            th = WG.rand_theta(rng)
            mem = WG.member(d, th)
            F = mem["F"]
            cont = WG.content(F)
            if cont != 1 or F.get(P5, 0) == 0:
                continue
            reds, ok = {}, True
            for p in primes:
                r = reduction_checks16(p, d, mem, log, tag=f"attempt {attempt} trial {trial}")
                reds[p] = r
                if not r.get("ok"):
                    log(f"   attempt {attempt} trial {trial}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
                    ok = False
                    break
            if not ok:
                continue
            surfaces = []
            for (name, a, b) in WG.surface_index(d):
                Pa, Pb, PQ = WG.cofactors(d, mem, a, b)
                surfaces.append({"name": name, "a": a, "b": b, "cof": [J(Pa), J(Pb), J(PQ)]})
            Phi = WG.phi_Q(F, d["Q"])
            planes_ok = all(WG.plane_on_threefold(Phi, d["A"][s["a"]], d["B"][s["b"]]) for s in surfaces)
            assert planes_ok, "plane lemma check failed"
            maxc = max(abs(c) for c in F.values())
            out = {"kind": "grid16", "seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes),
                   "profile": "grid datum: two complete rows and one complete column of weighted CIs V(a, b, Q) inside the Koszul surface V(u), plus the determinantal residual R",
                   "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   **design_json(d), "theta": theta_json(th),
                   "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
                   "F_content": cont, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
                   "surfaces": surfaces, "n_surfaces": len(surfaces), "Phi_Q_monomials": len(Phi),
                   "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
            OUT16.write_text(json.dumps(out))
            for p in primes:
                write_reduction16(out, p, reds[p])
            log(f"WROTE {OUT16.name}: content {cont}, max |coeff| {maxc}, {len(F)} monomials, F(P5) = {F.get(P5)} ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit("no smooth grid16 construction found")


def write_reduction16(con, p, red=None):
    R = lambda lst: to_json_poly(rp(H.from_json(lst), p))  # noqa: E731
    out = {"p": p, "kind": con["kind"], "source": "Q_lift", "Q": R(con["Q"]), "forms": {k: R(v) for k, v in con["forms"].items()},
           "u": [R(f) for f in con["u"]], "M": [[R(f) for f in r] for r in con["M"]], "w": [R(f) for f in con["w"]], "D": R(con["D"]),
           "g": [R(f) for f in con["g"]], "h": R(con["h"]), "F": R(con["F"]),
           "surfaces": [{"name": s["name"], "a": s["a"], "b": s["b"], "cof": [R(c) for c in s["cof"]]} for s in con["surfaces"]],
           "even_vars": [5]}
    if red:
        out["tower_dims"], out["parity_dims"] = red.get("tower_dims"), red.get("parity_dims")
    (HERE / "data" / f"w6_grid16_construction_Q_p{p}.json").write_text(json.dumps(out))



def reduction_checks_det(p, d, mem, forms, pairs, not_planted, log=print, tag=""):
    """checks modulo p for a member of a determinantal grid family: forms (key -> linear form), pairs (planted),
    not_planted: a grid pair that must NOT lie on X (F is not in (u))."""
    Fp = rp(mem["F"], p)
    out = {"deg_F": pdeg(Fp) if Fp else -1, "h_nonzero": bool(rp(mem["h"], p)), "F_at_P5": Fp.get(P5, 0)}
    if out["deg_F"] != 6 or not out["h_nonzero"] or out["F_at_P5"] == 0:
        out["ok"] = False
        return out
    up, wp, Dp = [rp(f, p) for f in d["u"]], [rp(f, p) for f in d["w"]], rp(d["D"], p)
    Mp = [[rp(f, p) for f in r] for r in d["M"]]
    gp, hp = [rp(f, p) for f in mem["g"]], rp(mem["h"], p)
    vp = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            vp[i] = padd(vp[i], pmul(Mp[i][j], gp[j], p), p)
    out["planes_general"] = bool(planes_general(forms, pairs, p))
    out["F_in_u"] = WC.ideal_rep(Fp, up, p) is not None
    out["F_in_w"] = WC.ideal_rep(Fp, wp, p) is not None
    out["F_in_v"] = WC.ideal_rep(Fp, vp, p) is not None
    out["Dh_in_w"] = WC.ideal_rep(pmul(Dp, hp, p), wp, p) is not None
    Qp = rp(d["Q"], p)
    on = [WC.ideal_rep(Fp, [rp(forms[a], p), rp(forms[b], p), Qp], p) is not None for (a, b) in pairs]
    out["surfaces_on_X"] = int(sum(on))
    out["unplanted_component_of_V(u)_on_X"] = WC.ideal_rep(Fp, [rp(not_planted[0], p), rp(not_planted[1], p), Qp], p) is not None
    if not out["planes_general"] or out["F_in_u"] or out["F_in_w"] or out["F_in_v"] or out["Dh_in_w"] or not all(on) or out["unplanted_component_of_V(u)_on_X"]:
        out["ok"] = False
        return out
    t1 = time.time()
    out.update(tower(Fp, p))
    log(f"   {tag} p={p}: smooth={out['smooth']} dims12={out['tower_dims'][12] if out['tower_dims'] else None} x5-odd {out['x5_odd_dim_R12']} (tower {time.time()-t1:.1f}s)")
    out["ok"] = bool(out["smooth"]) and out["x5_odd_dim_R12"] == 730
    return out


OUT36 = HERE / "data" / "w6_grid36_construction_Q.json"


def build_Q36(seed=20270203, primes=PRIMES, tries=60, log=print, first_prime_only=False):
    """the complete 6 x 6 grid inside the determinantal family, with the residual R"""
    t_start = time.time()
    rng = random.Random(seed)
    for attempt in range(tries):
        d = WG.make_design36(rng.randrange(10 ** 9))
        for trial in range(4):
            th = WG.rand_theta36(rng)
            mem = WG.member36(d, th)
            F = mem["F"]
            cont = WG.content(F)
            if cont != 1 or F.get(P5, 0) == 0:
                continue
            forms = {**mem["A"], **mem["B"]}
            pairs = [(a, b) for a in mem["A"] for b in mem["B"]]
            pred, hidden = WG.predicted_gram_forms(forms, pairs)
            if hidden:
                log(f"   attempt {attempt} trial {trial}: {len(hidden)} hidden conic-sharing pairs (would be triple conics); skip")
                continue
            badnodes = WG.grid_nodes_with_G4_zero(mem)
            if badnodes:
                log(f"   attempt {attempt} trial {trial}: G_4 vanishes over {len(badnodes)} nodes of the grid threefold (singular points of X), e.g. {badnodes[0]}; skip")
                continue
            reds, ok = {}, True
            for p in (primes[:1] if first_prime_only else primes):
                r = reduction_checks_det(p, d, mem, forms, pairs, (d["l"][2], d["l"][4]), log, tag=f"attempt {attempt} trial {trial}")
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
            for (a, b) in pairs:
                Pa, Pb, PQ = WG.grid_cofactors(mem, a, b)
                surfaces.append({"name": f"S({a},{b})", "a": a, "b": b, "cof": [J(Pa), J(Pb), J(PQ)]})
            Phi = WG.phi_Q(F, d["Q"])
            assert all(WG.plane_on_threefold(Phi, forms[a], forms[b]) for (a, b) in pairs), "plane lemma check failed"
            maxc = max(abs(c) for c in F.values())
            out = {"kind": "grid36", "seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes),
                   "profile": "complete 6 x 6 grid of weighted CIs V(a, b, Q) inside the deg(D) = 3 determinantal family, plus the determinantal residual R",
                   "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   "Q": J(d["Q"]), "forms": {k: J(v) for k, v in forms.items()}, "L0": J(d["L0"]), "L1": J(d["L1"]), "lD": J(d["lD"]),
                   "beta": d["beta"], "betap": d["betap"], "c2": d["c2"], "alpha": d["alpha"], "alphap": d["alphap"],
                   "zeta": J(d["zeta"]), "xi": J(d["xi"]), "M02": J(d["M02"]), "M10": J(d["M10"]), "M11": J(d["M11"]), "QD": J(d["QD"]), "AD": J(d["AD"]),
                   "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]], "n": [J(f) for f in d["n"]],
                   "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
                   "theta": theta_json(th), "ca": mem["ca"], "cb": mem["cb"], "G4": J(mem["G4"]),
                   "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
                   "F_content": cont, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
                   "surfaces": surfaces, "n_surfaces": len(surfaces), "Phi_Q_monomials": len(Phi),
                   "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
            OUT36.write_text(json.dumps(out))
            for p in primes:
                write_reduction_det(out, p, reds[p], "w6_grid36_construction_Q")
            log(f"WROTE {OUT36.name}: content {cont}, max |coeff| {maxc}, {len(F)} monomials, F(P5) = {F.get(P5)} ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit("no smooth grid36 construction found")


def write_reduction_det(con, p, red, stem):
    R = lambda lst: to_json_poly(rp(H.from_json(lst), p))  # noqa: E731
    out = {"p": p, "kind": con["kind"], "source": "Q_lift", "Q": R(con["Q"]), "forms": {k: R(v) for k, v in con["forms"].items()},
           "u": [R(f) for f in con["u"]], "M": [[R(f) for f in r] for r in con["M"]], "w": [R(f) for f in con["w"]], "D": R(con["D"]),
           "g": [R(f) for f in con["g"]], "h": R(con["h"]), "F": R(con["F"]),
           "surfaces": [{"name": s["name"], "a": s["a"], "b": s["b"], "cof": [R(c) for c in s["cof"]]} for s in con["surfaces"]],
           "even_vars": [5]}
    if red:
        out["tower_dims"], out["parity_dims"] = red.get("tower_dims"), red.get("parity_dims")
    (HERE / "data" / f"{stem}_p{p}.json").write_text(json.dumps(out))



OUT21 = HERE / "data" / "w6_grid21_construction_Q.json"


def build_Q21(seed=20270204, primes=PRIMES, tries=60, log=print, first_prime_only=False):
    """three complete rows and one complete column inside the determinantal family, with the residual R"""
    t_start = time.time()
    rng = random.Random(seed)
    pairs = list(WG.GRID21_PAIRS)
    for attempt in range(tries):
        d = WG.make_design21(rng.randrange(10 ** 9))
        for trial in range(4):
            th = WG.rand_theta21(rng)
            mem = WG.member21(d, th)
            F = mem["F"]
            cont = WG.content(F)
            if cont != 1 or F.get(P5, 0) == 0:
                continue
            forms = {**mem["A"], **mem["B"]}
            pred, hidden = WG.predicted_gram_forms(forms, pairs)
            if hidden:
                log(f"   attempt {attempt} trial {trial}: {len(hidden)} hidden conic-sharing pairs (would be triple conics); skip")
                continue
            reds, ok = {}, True
            for p in (primes[:1] if first_prime_only else primes):
                r = reduction_checks_det(p, d, mem, forms, pairs, (d["l"][2], d["l"][3]), log, tag=f"attempt {attempt} trial {trial}")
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
            for (a, bb) in pairs:
                Pa, Pb, PQ = WG.grid21_cofactors(mem, a, bb)
                surfaces.append({"name": f"S({a},{bb})", "a": a, "b": bb, "cof": [J(Pa), J(Pb), J(PQ)]})
            Phi = WG.phi_Q(F, d["Q"])
            assert all(WG.plane_on_threefold(Phi, forms[a], forms[bb]) for (a, bb) in pairs), "plane lemma check failed"
            maxc = max(abs(c) for c in F.values())
            out = {"kind": "grid21", "seed": seed, "attempt": attempt, "trial": trial, "primes": list(primes),
                   "profile": "three complete rows and one complete column of weighted CIs V(a, b, Q) inside the deg(D) = 3 determinantal family, plus the determinantal residual R",
                   "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
                   "Q": J(d["Q"]), "forms": {k: J(v) for k, v in forms.items()}, "L0": J(d["L0"]), "L1": J(d["L1"]),
                   "beta": d["beta"], "betap3": d["betap3"], "x1": d["x1"], "c2": d["c2"], "cp": d["cp"], "b": d["b"],
                   "zeta1": J(d["zeta1"]), "eta": J(d["eta"]),
                   "M02": J(d["M02"]), "M10": J(d["M10"]), "M11": J(d["M11"]), "QD": J(d["QD"]), "WD": J(d["WD"]), "AD": J(d["AD"]),
                   "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]],
                   "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
                   "theta": theta_json(th), "cb": mem["cb"], "G4": J(mem["G4"]), "C3": J(mem["C3"]), "qpp": J(mem["qpp"]),
                   "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
                   "F_content": cont, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
                   "surfaces": surfaces, "n_surfaces": len(surfaces), "Phi_Q_monomials": len(Phi),
                   "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
            OUT21.write_text(json.dumps(out))
            for p in primes:
                write_reduction_det(out, p, reds[p], "w6_grid21_construction_Q")
            log(f"WROTE {OUT21.name}: content {cont}, max |coeff| {maxc}, {len(F)} monomials, F(P5) = {F.get(P5)} ({time.time()-t_start:.1f}s)")
            return out
    raise SystemExit("no smooth grid21 construction found")


# ---------------------------------------------------------------------------------------------------------
# grid66 over Z
# ---------------------------------------------------------------------------------------------------------
def build_Q66(seed=20270202, primes=PRIMES, tries=40, log=print):
    t_start = time.time()
    rng = random.Random(seed)
    for attempt in range(tries):
        g66 = WG.make_grid66(rng.randrange(10 ** 9))
        F = g66["F"]
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        reds, ok = {}, True
        for p in primes:
            Fp = rp(F, p)
            r = {"deg_F": pdeg(Fp), "F_at_P5": Fp.get(P5, 0), "planes_general": bool(planes_general({**g66["A"], **g66["B"]}, [(a, b) for a in g66["A"] for b in g66["B"]], p))}
            if r["deg_F"] == 6 and r["F_at_P5"] and r["planes_general"]:
                r.update(tower(Fp, p))
                r["ok"] = bool(r["smooth"]) and r["x5_odd_dim_R12"] == 730
            else:
                r["ok"] = False
            log(f"   attempt {attempt} p={p}: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
            reds[p] = r
            if not r["ok"]:
                ok = False
                break
        if not ok:
            continue
        surfaces = []
        for a in g66["A"]:
            for b in g66["B"]:
                Pa, Pb, PQ = WG.grid66_cofactors(g66, a, b)
                surfaces.append({"name": f"S({a},{b})", "a": a, "b": b, "cof": [J(Pa), J(Pb), J(PQ)]})
        Phi = WG.phi_Q(F, g66["Q"])
        assert all(WG.plane_on_threefold(Phi, g66["A"][s["a"]], g66["B"][s["b"]]) for s in surfaces)
        out = {"kind": "grid66", "seed": seed, "attempt": attempt, "primes": list(primes),
               "profile": "complete 6 x 6 grid F = c_a prod a_i + c_b prod b_j + Q G_4 in the full family of x_5-even sextics",
               "Q": J(g66["Q"]), "forms": {k: J(v) for k, v in {**g66["A"], **g66["B"]}.items()}, "ca": g66["ca"], "cb": g66["cb"], "G4": J(g66["G4"]),
               "F": J(F), "F_content": 1, "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
               "surfaces": surfaces, "n_surfaces": len(surfaces), "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5],
               "elapsed_s": round(time.time() - t_start, 1)}
        OUT66.write_text(json.dumps(out))
        for p in primes:
            R = lambda lst: to_json_poly(rp(H.from_json(lst), p))  # noqa: E731
            red = {"p": p, "kind": "grid66", "source": "Q_lift", "Q": R(out["Q"]), "forms": {k: R(v) for k, v in out["forms"].items()}, "F": R(out["F"]),
                   "surfaces": [{"name": s["name"], "a": s["a"], "b": s["b"], "cof": [R(c) for c in s["cof"]]} for s in surfaces],
                   "even_vars": [5], "tower_dims": reds[p]["tower_dims"], "parity_dims": reds[p]["parity_dims"]}
            (HERE / "data" / f"w6_grid66_construction_Q_p{p}.json").write_text(json.dumps(red))
        log(f"WROTE {OUT66.name}: max |coeff| {out['F_max_abs_coeff']}, {len(F)} monomials ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit("no smooth grid66 construction found")


# ---------------------------------------------------------------------------------------------------------
# classes, spans, pairing (one prime)
# ---------------------------------------------------------------------------------------------------------
def build_blocks(con, p, with_R=True):
    P = from_json_poly
    F = P(con["F"])
    Q = P(con["Q"])
    blocks = {}
    for s in con["surfaces"]:
        gens = [P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), Q]
        cof = [P(c) for c in s["cof"]]
        A, B = koszul_4x4(gens, cof, p)
        assert check_mf(A, B, F, p), f"Koszul block of {s['name']} fails"
        blocks[s["name"]] = (A, B)
    info = {}
    if with_R and con.get("kind") in ("grid16", "grid36", "grid21"):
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


def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    con = json.loads(Path(path).read_text())
    p = con["p"]
    F, blocks, info = build_blocks(con, p)
    log(f"blocks: {len(blocks)} ({'with R: ' + str(info['R']['reduced_rank']) if 'R' in info else 'no R'}) ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    surf = [n for n in names if n != "R"]
    pairs = [(s["a"], s["b"]) for s in con["surfaces"]]
    out = {"p": p, "kind": con.get("kind"), "source": str(Path(path).name), "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx),
           "names": names, "x5_even_components_zero": bool(all(not np.any(vecs[n][even_idx] % p) for n in names)),
           "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p), "R_info": info.get("R")}
    if "R" in names:
        out["rank_R"] = WC.span_rank(vecs, ["R"], p)
    # rows and columns: the relations sum over a complete row (column) = 2 h^2, i.e. the primitive classes sum to zero
    rel = {}
    for key in sorted({a for a, _ in pairs} | {b for _, b in pairs}):
        mem = [s["name"] for s in con["surfaces"] if key in (s["a"], s["b"])]
        if len(mem) == 6:
            rel[key] = bool(not np.any(sum(vecs[n] for n in mem) % p))
    out["complete_line_sums_zero"] = rel
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; rank(surfaces) = {out['rank_surfaces']}, rank(all) = {out['rank_all']}; complete lines sum to zero: {rel} ({time.time()-t_start:.1f}s)")
    if "R" in names:
        kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], "w6_grid16_residual")
        out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
        log(f"kernel --eval (R): {out['kernel_eval_R']} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        G = WC.gram(vecs, names, odd_idx, Godd, p)
        pred = WG.predicted_gram(pairs)
        ns = len(surf)
        # G restricted to the surfaces must be k * pred for one scalar k (kappa_0 / 3)
        k = int(G[0, 1]) * pow(pred[0][1] % p, p - 2, p) % p
        match = all((int(G[i, j]) - k * pred[i][j]) % p == 0 for i in range(ns) for j in range(ns))
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": G.tolist(),
                          "scale_k": int(k), "surface_block_matches_prediction": bool(match and k != 0),
                          "predicted_3x_primitive_gram": pred, "rank_predicted_gram_over_Q": WG.rank_Q(pred)}
        if "R" in names and k:
            r = names.index("R")
            kinv = pow(k, p - 2, p)
            out["pairing"]["three_times_R_dot_surfaces_over_k"] = [small(int(G[r, i]) * kinv, p) for i in range(ns)]
            out["pairing"]["three_times_R_dot_R_over_k_mod_p"] = int(int(G[r, r]) * kinv % p)
        out["pairing"]["rank_gram_all"] = int(rank_mod(G, p))
        log(f"pairing: scale {k}, surface block matches the predicted intersection matrix: {out['pairing']['surface_block_matches_prediction']}, "
            f"rank of the predicted matrix over Q {out['pairing']['rank_predicted_gram_over_Q']}, rank of the full Gram matrix {out['pairing']['rank_gram_all']} ({time.time()-t_start:.1f}s)")
    out["nf_vectors"] = {n: [int(x) for x in vecs[n]] for n in names}
    out["odd_idx"] = [int(i) for i in odd_idx]
    out["elapsed_s"] = round(time.time() - t_start, 1)
    stem = Path(path).stem
    (HERE / "data" / f"{stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{stem}_classes.json ({out['elapsed_s']}s)")
    return out


def explore(p=251, seed=1, log=print):
    d = WG.make_design(seed)
    rng = random.Random(seed + 7)
    th = WG.rand_theta(rng)
    mem = WG.member(d, th)
    r = reduction_checks16(p, d, mem, log, tag="explore")
    log({k: v for k, v in r.items() if k not in ("tower_dims", "parity_dims")})
    return r


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "explore"
    if mode == "explore":
        explore(int(sys.argv[2]) if len(sys.argv) > 2 else 251, int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    elif mode == "Q":
        build_Q16(int(sys.argv[2]) if len(sys.argv) > 2 else 20270201)
    elif mode == "Q21":
        build_Q21(int(sys.argv[2]) if len(sys.argv) > 2 else 20270204)
    elif mode == "try21":
        build_Q21(int(sys.argv[2]) if len(sys.argv) > 2 else 20270204, first_prime_only=True)
    elif mode == "Q36":
        build_Q36(int(sys.argv[2]) if len(sys.argv) > 2 else 20270203)
    elif mode == "try36":
        build_Q36(int(sys.argv[2]) if len(sys.argv) > 2 else 20270203, first_prime_only=True)
    elif mode == "Q66":
        build_Q66(int(sys.argv[2]) if len(sys.argv) > 2 else 20270202)
    elif mode == "classes":
        classes_main(sys.argv[2], with_pairing="--no-pairing" not in sys.argv)
    else:
        raise SystemExit(__doc__)
