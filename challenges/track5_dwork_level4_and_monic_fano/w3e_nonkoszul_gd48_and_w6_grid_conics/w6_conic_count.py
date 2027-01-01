#!/usr/bin/env python3
"""w6_conic_count.py: the count of weighted conics (O(1)-degree 2 rational curves) through a point of an index-1
hypersurface W_{n+1} in P(1^n, 2), for the rungs n = 3, 4 (complete) and n = 5 (W_6: everything that is feasible),
over F_p (Wave 3e, Task 2(B)).  Library: lib/w6conics.py; engine: src/w6_conic_macaulay.cpp.

Statement checked (notes: logs/notes_task2b_conics.md).  The eliminated system E_5..E_{2n+2} lives in P(1^(n-1), 2^n)
and has weighted Bezout number a_2 = prod_{k=5}^{2n+2} k / 2^n.  Its solutions are the conics through P and ONE
degenerate point, the constant map (a = 0, beta = 0), an orbifold point with stabiliser mu_2 whose local algebra
has graded ring B (x) B, B = the Artinian algebra of the weighted lines through P, dim B = a_1 = (n+1)!/2.  Hence
        a_2 = N + a_1^2 / 2,        N = number of conics through P (with multiplicity),
N = 138, 7650, 558900 for n = 3, 4, 5.

What is computed per rung (all exact over F_p):
  jacobian   the Jacobian ideal of G is Artinian of length n^n (n-1)/2                     (W quasi-smooth)
  builder    numeric re-evaluation of the equations; the (sigma, tau) chart; initial forms = line forms
  line       Hilbert function of B (certifies that no weighted line passes through P)
  a0         the locus a = 0: length a_1, supported at the single point b = P
  artin      R / (E, L) against the complete-intersection series (n = 3, 4: complete, certifies finiteness and the
             total a_2; n = 5: up to a degree bound)
  local      R / (E + (a, beta)^T) in the stable range against the prediction from B (x) B (n = 3, 4: up to the
             full local algebra, which gives the multiplicity a_1^2 of the degenerate point; n = 5: T <= Tmax)
  full       (n = 3) R / E to the stable range, the rank of the multiplication by a generic linear form in a
             (the genuine count N directly) and the characteristic polynomial test (N distinct reduced conics)
  pchain     (n = 3, 4; only with --parts=pchain) R / E to the stable range and the ranks of the powers of
             (generic linear form in a)^2 / L on one stable piece: the genuine count N directly (n = 4: 9480 dimensions)

Usage:  python3 w6_conic_count.py RUNG [--p=251] [--seed=1] [--source=random|span8] [--threads=4] [--level=quick|full]
                                       [--tmax=K] [--artdeg=D] [--fulldeg=D] [--locdeg=D] [--tag=TEXT] [--parts=a,b,..] [--tlist=T1,T2,..]
writes data/w6_conic_rung_n<RUNG>_p<p>[_<source>][_<tag>].json
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import w6conics as C  # noqa: E402

SPAN8 = HERE / "data" / "w6_hexa8_construction_Q_p251.json"


def opt(argv, name, default):
    pre = f"--{name}="
    for a in argv:
        if a.startswith(pre):
            return a[len(pre):]
    return default


def sys_hash(sysd, p):
    h = hashlib.sha256()
    h.update(f"{p}|{sysd['nv']}|{sysd['weights']}".encode())
    for g in sysd["gens"]:
        for k in sorted(g):
            h.update(f"{k}:{g[k]};".encode())
        h.update(b"|")
    return h.hexdigest()


def artin_top(n):
    """top degree of the Artinian complete intersection R / (E_5..E_{2n+2}, L)"""
    return sum(C.conic_degs(n)) + 2 - ((n - 1) + 2 * n)


def load_G(n, p, seed, source):
    """returns (G, avoid predicate or None, description)"""
    rng = random.Random(1000 * n + seed)
    if source == "span8":
        assert n == 5 and p == 251, "the span-8 sextic is stored modulo 251"
        con = json.loads(SPAN8.read_text())
        F = {tuple(t[:6]): t[6] % p for t in con["F"]}
        faces = []
        for cd in con["ci_data"]:
            faces.append(({tuple(t[:6]): t[6] % p for t in cd["l"]}, {tuple(t[:6]): t[6] % p for t in cd["lam"]}))

        def lin_eval(f, x):
            return sum(c * x[m.index(1)] for m, c in f.items()) % p

        def on_face(x, y):
            return any(lin_eval(l, x) == 0 and lin_eval(lam, x) == 0 for l, lam in faces)
        return C.G_from_sextic(F), on_face, "span-8 integer sextic of Wave 3c reduced modulo 251 (data/w6_hexa8_construction_Q_p251.json)"
    return C.random_G(n, p, rng), None, f"random dense G of weighted degree {n + 1} in P(1^{n}, 2), seed {1000 * n + seed}"


_BUILD_CACHE = {}


def build(n, p, seed, source):
    """(G, description, ConicSystem) of the rung; deterministic in (n, p, seed, source) and memoised"""
    key = (n, p, seed, source)
    if key not in _BUILD_CACHE:
        G, avoid, desc = load_G(n, p, seed, source)
        rng = random.Random(7000 * n + seed)
        P, Py = C.random_point(G, n, p, rng, avoid=avoid)
        _BUILD_CACHE[key] = (G, desc, C.ConicSystem(n, p, G, P, Py, seed=seed))
    return _BUILD_CACHE[key]


def stable_pair(h, lo):
    """(even value, odd value, first degree from which the Hilbert function is 2-periodic up to the end)"""
    D = len(h) - 1
    ev = h[D] if D % 2 == 0 else h[D - 1]
    od = h[D] if D % 2 == 1 else h[D - 1]
    first = D
    for d in range(D, -1, -1):
        if h[d] == (ev if d % 2 == 0 else od):
            first = d
        else:
            break
    return ev, od, first


def run_rung(n, p=251, seed=1, source="random", threads=4, level="full", tmax=None, artdeg=None, fulldeg=None, locdeg=None, log=print,
             parts=("jacobian", "builder", "line", "a0", "artin", "local", "full"), tlist=None):
    t_start = time.time()
    G, desc, cs = build(n, p, seed, source)
    degs = C.conic_degs(n)
    a1, a2 = C.a_coeff(n, 1), C.a_coeff(n, 2)
    assert a2 == C.bezout(n)
    out = {"n": n, "p": p, "seed": seed, "source": source, "source_description": desc, "level": level,
           "G": [list(m) + [c] for m, c in sorted(G.items())], "P": cs.P, "Py": cs.Py, "lam": cs.lam, "G_y_at_P": cs.Gy,
           "a1": a1, "a2": a2, "N_formula": a2 - a1 * a1 // 2, "degenerate_multiplicity_formula": a1 * a1 // 2,
           "system": {"variables": cs.names, "weights": cs.weights, "n_terms": {str(j): len(f) for j, f in cs.E.items()},
                      "sha256": sys_hash(cs.system_full(), p)}}
    log(f"rung n={n} p={p} source={source}: point {cs.P}, y={cs.Py}; a_1={a1}, a_2={a2}, N(formula)={out['N_formula']}; terms {out['system']['n_terms']}")
    if "jacobian" in parts:
        top = n * n - 3
        r = C.run_engine(C.jacobian_system(G, n, p), p, top + 3, tag=f"jac{n}")
        h = r["hf_list"]
        out["jacobian"] = {"hf": h, "sum": sum(h), "expected_length": n ** n * (n - 1) // 2, "top_degree": top,
                           "artinian": h[top + 1] == 0 and h[top + 2] == 0 and h[top + 3] == 0,
                           "ok": sum(h) == n ** n * (n - 1) // 2 and h[top + 1] == 0 and h[top + 2] == 0}
        log(f"  jacobian: length {sum(h)} (expected {out['jacobian']['expected_length']}), Artinian {out['jacobian']['artinian']}")
    if "builder" in parts:
        rng = random.Random(99 + seed)
        t0 = time.time()
        mism = C.check_builder(cs, rng, trials=3 if n < 5 else 2)
        sq = C.sqh_numeric_identity(cs, rng, trials=2 if n < 5 else 1)
        sc = C.sqh_check(cs.T, n, p)
        out["builder"] = {"numeric_mismatches": mism, "sigma_tau_chart_mismatches": sq, "initial_forms_are_line_forms": sc["ok"],
                          "per_equation": sc["per_equation"], "ok": mism == 0 and sq == 0 and sc["ok"]}
        log(f"  builder: mismatches {mism}, chart mismatches {sq}, initial forms are the two line systems: {sc['ok']} ({time.time()-t0:.1f}s)")
    if "line" in parts:
        want = C.line_hf(n)
        r = C.run_engine(cs.system_line(), p, len(want) + 2, tag=f"line{n}")
        h = r["hf_list"]
        out["line"] = {"hf": h, "expected_hf": want, "sum": sum(h), "a1": a1,
                       "ok": h[:len(want)] == want and all(x == 0 for x in h[len(want):]) and sum(h) == a1}
        log(f"  line system: Hilbert function {h[:len(want)]}, length {sum(h)} (a_1 = {a1}), Artinian {out['line']['ok']}")
    if "a0" in parts:
        D = len(C.line_hf(n)) + 5
        r1 = C.run_engine(cs.system_a0(), p, D, tag=f"a0_{n}")
        Tb = len(C.line_hf(n))
        r2 = C.run_engine(cs.system_a0(Tbeta=Tb), p, D, tag=f"a0t_{n}")
        h1, h2 = r1["hf_list"], r2["hf_list"]
        ci = C.series_ci(list(range(3, n + 2)), [1] * n, D)
        out["a0"] = {"hf": h1, "ci_series": ci, "hf_with_beta_power": h2, "beta_power": Tb, "stable": h1[-1],
                     "ok": h1 == ci and h1[-1] == a1 and h2[-1] == a1 and h2[-2] == a1}
        log(f"  a = 0 locus: length {h1[-1]}; with (beta)^{Tb}: {h2[-1]} (a single point of multiplicity a_1: {out['a0']['ok']})")
    top = artin_top(n)
    if "artin" in parts:
        D = artdeg if artdeg is not None else (top + 3 if n < 5 else 12)
        t0 = time.time()
        r = C.run_engine(cs.system_artin(), p, D, tag=f"art{n}", threads=threads)
        h = r["hf_list"]
        ci = C.series_ci(degs, cs.weights[:-1], D)
        complete = D >= top + 2 and h[top + 1] == 0 and h[top + 2] == 0
        out["artin"] = {"maxdeg": D, "top_degree": top, "hf": h, "equals_ci_series": h == ci, "sum": sum(h), "expected_total": 2 * a2,
                        "complete": bool(complete), "first_mismatch_degree": next((d for d in range(D + 1) if h[d] != ci[d]), None),
                        "newlead": r["result"]["newlead"], "engine_s": r["result"]["wall_s"],
                        "ok": h == ci and (sum(h) == 2 * a2 if complete else True)}
        log(f"  Artinian reduction to degree {D}: equals the complete-intersection series {h == ci}, complete {complete}, "
            f"sum {sum(h)} (2 a_2 = {2 * a2}) ({time.time()-t0:.1f}s)")
    if "local" in parts:
        soc = 2 * (len(C.line_hf(n)) - 1)                        # top degree of B (x) B
        Tfull = soc + 1
        if tmax is None:
            tmax = (Tfull + 1) if n < 5 else 5
            if level == "quick":
                tmax = min(tmax, {3: Tfull + 1, 4: 6, 5: 3}[n])
        loc = {}
        for T in (tlist if tlist else range(1, tmax + 1)):
            D = locdeg if locdeg is not None else ((top + 2 * T + 1) if n < 5 else max(2 * T + 16, 24))
            t0 = time.time()
            r = C.run_engine(cs.system_local(T), p, D, tag=f"loc{n}_{T}", threads=threads)
            h = r["hf_list"]
            ev, od, first = stable_pair(h, 0)
            pe, po = C.local_prediction(n, T)
            loc[str(T)] = {"maxdeg": D, "even": ev, "odd": od, "predicted_even": pe, "predicted_odd": po, "two_periodic_from_degree": first,
                           "rigorous_stable_degree": (top + 2 * T) if n < 5 else None, "max_hf": max(h), "hf_tail": h[-8:],
                           "engine_s": r["result"]["wall_s"], "ok": (ev, od) == (pe, po)}
            log(f"  local T={T}: stable (even, odd) = ({ev}, {od}), predicted ({pe}, {po}), 2-periodic from degree {first} of {D} ({time.time()-t0:.1f}s)")
        out["local"] = {"T_full": Tfull, "tmax": tmax, "per_T": loc, "ok": all(v["ok"] for v in loc.values())}
        if str(Tfull) in loc and str(Tfull + 1) in loc:
            a, b = loc[str(Tfull)], loc[str(Tfull + 1)]
            mult = a["even"] + a["odd"]
            out["local"]["complete"] = {"multiplicity": mult, "even": a["even"], "odd": a["odd"],
                                        "nilpotent_at_T_full": (a["even"], a["odd"]) == (b["even"], b["odd"]),
                                        "equals_a1_squared": mult == a1 * a1,
                                        "ok": mult == a1 * a1 and (a["even"], a["odd"]) == (b["even"], b["odd"])}
            log(f"  local algebra of the degenerate point: dimension {mult} (a_1^2 = {a1 * a1}), even {a['even']}, odd {a['odd']}")
    if "full" in parts:
        D = fulldeg if fulldeg is not None else {3: 46, 4: 14, 5: 11}[n]
        if level == "quick" and fulldeg is None:
            D = {3: 46, 4: 12, 5: 9}[n]
        extra = []
        D0 = 20
        if n == 3:
            extra = [f"--chain={D0}:14", f"--charpoly={D0}"]
        t0 = time.time()
        r = C.run_engine(cs.system_full(), p, D, tag=f"full{n}", threads=threads, extra=extra)
        h = r["hf_list"]
        ci = C.series_ci(degs, cs.weights, D)
        out["full"] = {"maxdeg": D, "hf": h, "equals_ci_series": h == ci, "first_mismatch_degree": next((d for d in range(D + 1) if h[d] != ci[d]), None),
                       "engine_s": r["result"]["wall_s"], "ok": h == ci}
        log(f"  full quotient to degree {D}: equals the complete-intersection series {h == ci} ({time.time()-t0:.1f}s)")
        if n == 3:
            ev, od, first = stable_pair(h, 0)
            ch, cp = r["chain"], r["charpoly"]
            out["full"].update({"stable_even": ev, "stable_odd": od, "two_periodic_from_degree": first})
            out["chain"] = {**ch, "N_direct": ch["ranks"][-1], "stabilised": ch["ranks"][-1] == ch["ranks"][-3],
                            "ok": ch["ranks"][-1] == out["N_formula"] and ch["ranks"][-1] == ch["ranks"][-3]}
            out["charpoly"] = {**cp, "ok": bool(cp.get("invertible")) and cp.get("cofactor_degree") == out["N_formula"] and bool(cp.get("cofactor_squarefree"))
                               and cp.get("x_valuation") == a1 * (a1 + 1) // 2}
            log(f"  chain of multiplications by a generic linear form in a: ranks {ch['ranks']} (N = {ch['ranks'][-1]}); characteristic polynomial: "
                f"x^{cp.get('x_valuation')} times a squarefree factor of degree {cp.get('cofactor_degree')}: {cp.get('cofactor_squarefree')}")
        # plain Macaulay matrices in low degrees: an independent method
        Dp = min(D, {3: 12, 4: 10, 5: 11}[n] if level != "quick" else {3: 12, 4: 9, 5: 9}[n])
        t0 = time.time()
        rp = C.run_engine(cs.system_full(), p, Dp, mode="plain", tag=f"plain{n}")
        hp = rp["result"]["hf"]
        out["plain_crosscheck"] = {"maxdeg": Dp, "hf": hp, "ok": hp == h[:len(hp)] and len(hp) == Dp + 1}
        log(f"  plain Macaulay matrices to degree {Dp}: same Hilbert function {out['plain_crosscheck']['ok']} ({time.time()-t0:.1f}s)")
    if "pchain" in parts and n < 5:
        # the genuine count directly on the stable quotient (n = 4: 9480 / 9420 dimensional; parallel linear algebra)
        D0 = top if top % 2 == 0 else top + 1
        expo = 16 if n == 3 else 32
        t0 = time.time()
        r = C.run_engine(cs.system_full(), p, D0 + 2, tag=f"pch{n}", threads=threads, extra=[f"--pchain={D0}:{expo}"])
        h = r["hf_list"]
        ci = C.series_ci(degs, cs.weights, D0 + 2)
        pc = r["pchain"]
        out["pchain"] = {**pc, "maxdeg": D0 + 2, "hf": h, "equals_ci_series": h == ci, "N_direct": pc["ranks"][-1],
                         "stabilised": pc["ranks"][-1] == pc["ranks"][-2], "engine_s": r["result"]["wall_s"],
                         "ok": h == ci and pc["ranks"][-1] == out["N_formula"] and pc["ranks"][-1] == pc["ranks"][-2]}
        log(f"  stable quotient to degree {D0 + 2}: equals the series {h == ci}; ranks of Op^(2^i) on the {pc['dim']}-dimensional piece of degree {D0}: "
            f"{pc['ranks']} (N = {pc['ranks'][-1]}) ({time.time()-t0:.1f}s)")
    # conclusions
    concl = {"bezout_total": a2}
    if out.get("artin", {}).get("complete") and out["artin"]["ok"]:
        concl["complete_intersection_certified"] = True
        concl["orbifold_degree"] = out["artin"]["sum"] // 2
    if out.get("local", {}).get("complete", {}).get("ok"):
        concl["degenerate_local_multiplicity"] = out["local"]["complete"]["multiplicity"]
        if concl.get("complete_intersection_certified"):
            concl["N_by_subtraction"] = concl["orbifold_degree"] - concl["degenerate_local_multiplicity"] // 2
    if "chain" in out:
        concl["N_direct"] = out["chain"]["N_direct"]
    if "pchain" in out:
        concl["N_direct_periodic_chain"] = out["pchain"]["N_direct"]
    out["conclusions"] = concl
    out["all_ok"] = all(v.get("ok", True) for k, v in out.items() if isinstance(v, dict))
    out["elapsed_s"] = round(time.time() - t_start, 1)
    log(f"  conclusions: {concl}; all_ok = {out['all_ok']} ({out['elapsed_s']}s)")
    return out


def main(argv):
    n = int(argv[1])
    p = int(opt(argv, "p", "251"))
    seed = int(opt(argv, "seed", "1"))
    source = opt(argv, "source", "random")
    threads = int(opt(argv, "threads", "4"))
    level = opt(argv, "level", "full")
    tmax = opt(argv, "tmax", None)
    artdeg = opt(argv, "artdeg", None)
    fulldeg = opt(argv, "fulldeg", None)
    locdeg = opt(argv, "locdeg", None)
    tag = opt(argv, "tag", "")
    parts = opt(argv, "parts", None)
    kw = {"parts": tuple(parts.split(","))} if parts else {}
    tl = opt(argv, "tlist", None)
    if tl:
        kw["tlist"] = [int(x) for x in tl.split(",")]
    out = run_rung(n, p, seed, source, threads, level, int(tmax) if tmax else None, int(artdeg) if artdeg else None, int(fulldeg) if fulldeg else None,
                   int(locdeg) if locdeg else None, **kw)
    name = f"w6_conic_rung_n{n}_p{p}" + (f"_{source}" if n == 5 else "") + (f"_{tag}" if tag else "") + ".json"
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / name).write_text(json.dumps(out, indent=1))
    print("wrote data/" + name)
    return 0 if out["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
