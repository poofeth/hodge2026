#!/usr/bin/env python3
"""w6_quad_det.py: the determinantal member grid16r (Wave 3g, Task 2 B): grid16tt of Wave 3f whose two complete rows carry
the second grid of the twelve-plane configuration on a fourth even quadric E, next to the non-Koszul residual R.
Statements and exact identities: lib/w6quad.py (second half).

  python3 w6_quad_build.py R16R [seed] [tag]     (calls build_R16R below)
  python3 w6_quad_det.py list                    the coupling data sets (integral, in general position), smallest first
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
sys.path.insert(0, str(HERE))
from hlib import pdeg  # noqa: E402
import w6hexa as H  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
import w6_tri_build as TB  # noqa: E402

PRIMES = (251, 1009)
DATA = HERE / "data"
J = H.to_json
P5 = (0, 0, 0, 0, 0, 6)


def good_couplings():
    out = []
    for ci, c in enumerate(WQ.coupling_candidates()):
        for which in (0, 1):
            for alpha in (1, -1):
                for sigma1 in (1, -1):
                    cd = WQ.coupling_data(c, which, alpha, sigma1)
                    if cd is not None:
                        cd["ci"] = ci
                        out.append(cd)
    out.sort(key=lambda cd: (max(abs(x) for x in cd["l3"] + cd["ell"] + cd["L1"]), cd["ci"], cd["which"], -cd["alpha"], -cd["sigma1"]))
    return out


def special_points_16r(mem):
    """points of P^4 over which singular points are tested modulo the primes: V(l_1, l_2, x, x') for two of the twelve column
    forms, and V(a, a', l_4, x) for two rows of the column l_4 and a further column form"""
    forms = {**mem["A"], **mem["B"]}
    vec = {k: H.lin_coeffs(forms[k])[:5] for k in forms}
    cols = [k for k in forms if k[0] in "bc"]
    pts = {}
    for (c, c2) in itertools.combinations(cols, 2):
        pt = WT.det4([vec["a1"], vec["a2"], vec[c], vec[c2]])
        if pt is not None:
            pts[f"a1,a2,{c},{c2}"] = pt
    for (a, a2) in itertools.combinations(WQ.AKEYS, 2):
        for c in cols:
            if c == "b1":
                continue
            pt = WT.det4([vec[a], vec[a2], vec["b1"], vec[c]])
            if pt is not None:
                pts[f"{a},{a2},b1,{c}"] = pt
    return pts


def build_R16R(seed=20270411, tag="", primes=PRIMES, tries=400, log=print, start=0, stride=1):
    from w6_quad_build import singular_over_points_all_y
    t_start = time.time()
    rng = random.Random(seed)
    cds = good_couplings()
    log(f"{len(cds)} coupling data sets ({time.time()-t_start:.1f}s)")
    stem = f"w6_ruledR{tag}_construction_Q"
    stats = {"exact_checks": 0, "singular_over_special_points_modulo_a_prime": 0, "reduction_rejected": 0}
    for attempt in range(tries):
        cd = cds[(start + attempt * stride) % len(cds)]
        WQ.set_kappa(cd["kappa_eff"])
        Z = WQ.special_points_y()
        rows = []
        draws = 0
        while len(rows) < 2 and draws < 5000:
            f = WG.rand_lin(rng, -3, 3)
            v = H.lin_coeffs(f)[:5]
            draws += 1
            if v[0] != 0 and sum(1 for x in v if x) >= 3 and all(WQ.rows_compatible(v, H.lin_coeffs(g)[:5], Z) for g in rows):
                rows.append(f)
        if len(rows) < 2:
            continue
        Q = H.gadd({WG.X5SQ: 1}, WG.rand_quad5(rng, -2, 2))
        M10, M11 = WG.rand_lin(rng, -2, 2), WG.rand_lin(rng, -2, 2)
        try:
            d, mem = WQ.build_16r(cd, rows[0], rows[1], Q, M10, M11, sig0=rng.choice([0, 1, -1]), mu0=rng.randint(-2, 2), b=rng.choice([1, -1]), seed=seed)
        except AssertionError as e:                                            # noqa: PERF203
            log(f"   attempt {attempt} (coupling {cd['ci']}/{cd['which']}): identity failed: {e}")
            stats["exact_checks"] += 1
            continue
        F = mem["F"]
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        forms = {**mem["A"], **mem["B"]}
        hidden = WT.hidden_pairs(forms, mem["surfaces"])
        old = dict(mem, quads={k: v for k, v in mem["quads"].items() if k != "E"})
        badpts = WT.three_quadric_points_bad(d, old)
        if hidden or badpts:
            stats["exact_checks"] += 1
            continue
        pts = special_points_16r(mem)
        sing = {p: singular_over_points_all_y(F, list(pts.values()), p) for p in primes}
        if any(sing.values()):
            stats["singular_over_special_points_modulo_a_prime"] += 1
            if stats["singular_over_special_points_modulo_a_prime"] <= 12:
                log(f"   attempt {attempt} (coupling {cd['ci']}/{cd['which']} alpha {cd['alpha']} sigma1 {cd['sigma1']}): singular over special points modulo the primes: {sing}")
            continue
        log(f"   attempt {attempt} (coupling {cd['ci']}/{cd['which']} alpha {cd['alpha']} sigma1 {cd['sigma1']}): passes the exact and modular tests (rejected so far: {stats}); max |coeff| {max(abs(c) for c in F.values())}")
        reds, ok = {}, True
        for p in primes:
            r = TB.reduction_checks_det(p, d, mem, log, tag=f"attempt {attempt}")
            reds[p] = r
            if not r.get("ok"):
                log(f"   attempt {attempt}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
                ok = False
                stats["reduction_rejected"] += 1
                break
        if not ok:
            continue
        surfaces = []
        for (name, a, bb, qk) in mem["surfaces"]:
            if qk == "E":
                Pa, Pb, PQ = mem["newcof"][name]
            else:
                Pa, Pb, PQ = WT.cofactors16tt(d, old, a, bb, qk)
            chk = WG.add(WG.mul(forms[a], Pa), WG.mul(forms[bb], Pb), WG.mul(mem["quads"][qk], PQ))
            assert WG.is_zero(WG.sub(chk, F)), f"cofactor identity fails for {name}"
            surfaces.append({"name": name, "a": a, "b": bb, "q": qk, "cof": [J(Pa), J(Pb), J(PQ)]})
        maxc = max(abs(c) for c in F.values())
        cdj = {k: v for k, v in cd.items()}
        out = {"kind": "grid16r", "seed": seed, "attempt": attempt, "primes": list(primes),
               "profile": "grid16tt (two complete rows and one complete column on three quadrics inside the deg(D) = 3 determinantal family) whose two rows "
                          "carry the six new columns c_1..c_6 of the twelve-plane configuration on a fourth quadric E, plus the determinantal residual R",
               "degree_type": {"u": [2, 3, 3], "M": [[2, 2, 1], [1, 1, 0], [1, 1, 0]], "w": [4, 4, 3], "D": 3, "g": [2, 2, 3], "h": 3},
               "forms": {k: J(v) for k, v in forms.items()}, "quads": {k: J(v) for k, v in mem["quads"].items()},
               "coupling": cdj, "match": mem["match"], "t": [J(x) for x in mem["t"]], "WE": J(mem["WE"]),
               "Q": J(d["Q"]), "L0": J(d["L0"]), "L1": J(d["L1"]), "beta": d["beta"], "c2": d["c2"], "alpha": d["alpha"],
               "l": [J(f) for f in d["l"]], "m": [J(f) for f in d["m"]], "M10": J(d["M"][1][0]), "M11": J(d["M"][1][1]), "M00": J(d["M"][0][0]),
               "u": [J(f) for f in d["u"]], "M": [[J(f) for f in r] for r in d["M"]], "w": [J(f) for f in d["w"]], "D": J(d["D"]),
               "par": mem["par"], "mu1": mem["mu1"], "ell": J(mem["ell"]), "ca": mem["ca"], "cb": mem["cb"], "cq": mem["cq"],
               "K4p": J(mem["K4p"]), "Bp": J(mem["Bp"]), "K4r": J(mem["K4r"]),
               "g": [J(f) for f in mem["g"]], "h": J(mem["h"]), "v": [J(f) for f in mem["v"]], "F": J(F),
               "F_content": 1, "F_max_abs_coeff": maxc, "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
               "surfaces": surfaces, "n_surfaces": len(surfaces), "search_rejections": dict(stats),
               "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5], "elapsed_s": round(time.time() - t_start, 1)}
        (DATA / f"{stem}.json").write_text(json.dumps(out))
        for p in primes:
            TB.write_reduction(out, p, reds[p], stem)
            red = json.loads((DATA / f"{stem}_p{p}.json").read_text())
            red["match"] = mem["match"]
            (DATA / f"{stem}_p{p}.json").write_text(json.dumps(red))
        log(f"WROTE {stem}.json: max |coeff| {maxc}, {len(F)} monomials, F(P5) = {F.get(P5)} ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit(f"no smooth grid16r construction found; rejections {stats}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "list":
        for cd in good_couplings()[:40]:
            print({k: v for k, v in cd.items() if k != "n"})
    else:
        build_R16R(int(sys.argv[1]) if len(sys.argv) > 1 else 20270411, tag=(sys.argv[2] if len(sys.argv) > 2 else ""),
                   start=int(sys.argv[3]) if len(sys.argv) > 3 else 0, stride=int(sys.argv[4]) if len(sys.argv) > 4 else 1)
