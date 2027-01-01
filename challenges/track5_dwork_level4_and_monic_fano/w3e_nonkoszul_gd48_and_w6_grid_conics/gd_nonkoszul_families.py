#!/usr/bin/env python3
"""gd_nonkoszul_families.py: multiplicity-free, repeat-free, non-Koszul G_D type configurations of rank 32..48 of
the Dwork sextic and their psi-gradability (Wave 3e, Task 1, constructive part).

Sections (run all, or --sections=nsym,f1,f3,f4,controls; results are written per section and merged;
--sections=nsym5 only re-reads the stored 5-symbol logs into data/gd_w3e_nsym.json):
  nsym      complete enumeration of the complete repeat-free configurations in n = 2, 3, 4 symbols of rank <= 3, 6,
            12 (src/gd_enum_w3e.cpp --nsym) with canonical classification (Koszul / 3-cycle tensor Koszul / other),
            and ingestion of the stored logs of the 5-symbol runs (logs/remote/n5_msets_r*_branch2.log)
            -> data/gd_w3e_nsym.json
  f1        family F1: C_3(dx; fy) in (x_0, x_1) tensor K_4(d) in (x_2..x_5), rank 48: census, the full gate
            (src/gd_gate.cpp, exact verification of every grading), exact confirmation of the non-gradable verdicts
            on class representatives (lib/gdsolve.py), torsion certificates, and the gate modulo unipotent gauge
            (lib/gdslice.py) on every configuration that fails the full gate
            -> data/gd_w3e_f1.json, data/gd_w3e_slice_certificates.json.gz, data/gd_w3e_gate_certificates_sample.json,
               data/gd_w3e_torsion_certificates.json
  f3        block configurations containing the Kummer biplane: two translates (rank 32, must reproduce the prodx
            Kummer extensions of Wave 3c), three translates (rank 48), biplane plus a translate of K(d) (rank 48)
            -> data/gd_w3e_f3.json
  f4        targeted searches of src/gd_enum_w3e.cpp in six symbols at rank bounds 32..48 from seeds (capped)
            -> data/gd_w3e_f4.json
  controls  coefficient level: explicit rank-48 factorisations at psi = 5/3 over F_61, F_73 (lib/gdtensor.py) on
            representatives of every verdict class: A B = B A = F, first-order deformation, tangent space against
            gauge orbit, Kapustin-Li class, lam_{5/3}
            -> data/gd_w3e_controls.json
The summary data/gd_w3e_families.json is rebuilt from the section files at the end of every run.
Options: --threads=N (default 6), --quick-f3 (skip the triple-biplane search), --f4-maxnodes=N (node cap of
every F4 search, default 2000000).
"""
from __future__ import annotations

import collections
import gzip
import hashlib
import itertools
import json
import multiprocessing as mp
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
import gdfamilies as F  # noqa: E402
import gdgate as GG  # noqa: E402
import gdslice as SL  # noqa: E402
from gdsolve import System  # noqa: E402

DATA = HERE / "data"
LOGS = HERE / "logs"
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


def sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def tj(T):
    return [T[0], list(T[1])]


def cfg_json(rows, cols):
    return {"rows": [tj(T) for T in rows], "cols": [tj(T) for T in cols]}


def cfg_from_json(js):
    return [(int(t[0]), tuple(int(x) for x in t[1])) for t in js["rows"]], [(int(t[0]), tuple(int(x) for x in t[1])) for t in js["cols"]]


# ----------------------------------------------------------------------------------------------------------
# workers (top level for multiprocessing)
# ----------------------------------------------------------------------------------------------------------
def _sliced_worker(job):
    ident, rows, cols, want_cert = job
    t0 = time.time()
    S = System(rows, cols)
    S.build_equations()
    res = SL.sliced_gate(rows, cols, S)
    out = {"id": ident, "verdict": res["verdict"], "elapsed_s": round(time.time() - t0, 2)}
    for k in ("n_vars", "n_generators", "n_peeled", "n_discarded", "n_unpeeled", "n_forced_zero", "n_active", "dead_P_equations", "scale", "nu_min", "nu_max"):
        if k in res:
            out[k] = res[k]
    cert = None
    if res["verdict"] == "gradable_after_slice":
        cert = SL.certificate(S, res)
        out["certificate_sha256"] = sha(cert)
        chk = SL.verify_slice_certificate(rows, cols, cert, S)
        out["certificate_valid"] = bool(chk["valid"])
    return out, (cert if want_cert else None)


def _exact_worker(job):
    ident, rows, cols = job
    t0 = time.time()
    py = GG.python_gate(rows, cols)
    return {"id": ident, "verdict": py["verdict"], "n_vars": py["n_vars"], "n_constraints": py.get("n_constraints"), "elapsed_s": round(time.time() - t0, 2)}


def _torsion_worker(job):
    ident, rows, cols = job
    S = System(rows, cols)
    S.build_equations()
    cert = GG.torsion_certificate(rows, cols, S)
    if cert is None:
        return ident, None
    desc = GG.describe_torsion_certificate(S, cert)
    ok, m = GG.verify_torsion_certificate(rows, cols, desc, S)
    desc["verified"] = bool(ok)
    return ident, desc


def sliced_many(jobs, threads):
    out, certs = {}, {}
    if not jobs:
        return out, certs
    with mp.Pool(threads) as pool:
        for k, (res, cert) in enumerate(pool.imap_unordered(_sliced_worker, jobs, chunksize=2)):
            out[res["id"]] = res
            if cert is not None:
                certs[res["id"]] = cert
            if (k + 1) % 100 == 0:
                log(f"   sliced gate {k + 1}/{len(jobs)}")
    return out, certs


# ----------------------------------------------------------------------------------------------------------
# section nsym
# ----------------------------------------------------------------------------------------------------------
def section_nsym(threads, enumerate_small=True):
    path = DATA / "gd_w3e_nsym.json"
    if enumerate_small or not path.exists():
        out = {"statement": "complete repeat-free configurations in n symbols: r = 1 + n (n - 1) / 2 + D + s_0 (slot count in the n-symbol sublattice of Gamma)", "n": {}}
    else:
        out = json.loads(path.read_text())
    for nsym, rmax in (((2, 3), (3, 6), (4, 12)) if enumerate_small else ()):
        summ, cfgs = F.enum_nsym(nsym, rmax, threads=threads)
        cls = F.canonical_classes(cfgs, nsym, use_dual=False)
        clsd = F.canonical_classes(cfgs, nsym, use_dual=True)
        kz, c3 = F.koszul_keys(nsym), F.cycle3_tensor_keys(nsym)
        byrank = collections.Counter()
        for key in cls:
            kind = "koszul" if key in kz else ("cycle3_tensor_koszul" if key in c3 else "other")
            byrank[f"rank{len(key[0])}_{kind}"] += 1
        missing = sum(1 for k in c3 if k not in cls)
        out["n"][str(nsym)] = {"rmax": rmax, "base_rank": F.base_rank(nsym), "summary": summ, "raw_configurations": len(cfgs), "classes": len(cls),
                               "classes_up_to_duality": len(clsd), "by_rank_and_kind": dict(sorted(byrank.items())),
                               "koszul_classes_expected": len(kz), "cycle3_tensor_classes_expected": len(c3), "cycle3_tensor_classes_missing": missing,
                               "other": sum(v for k, v in byrank.items() if k.endswith("_other")),
                               "complete": summ.get("capped_cases", 0) == 0}
        log(f"nsym={nsym} rmax={rmax}: nodes={summ['nodes']} classes={len(cls)} {dict(sorted(byrank.items()))}")
    # five symbols: stored logs of the runs on the shared node
    five = {}
    kz5 = 126
    for lg in sorted((LOGS / "remote").glob("n5_msets_r*_branch2.log")):
        text = lg.read_text()
        parsed = G.parse_enum_output(text)
        s = parsed["summary"]
        if s is None:
            continue
        ranks = collections.Counter(len(r) for r, c in parsed["configs"])
        allk = all(F.is_koszul_n(r, c, 5) for r, c in parsed["configs"])
        five[str(s["rmax"])] = {"log": lg.name, "log_sha256": hashlib.sha256(lg.read_bytes()).hexdigest(), "summary": s,
                                "configurations_by_rank": {str(k): v for k, v in sorted(ranks.items())}, "all_koszul": bool(allk),
                                "complete": s.get("capped_cases", 0) == 0 and s.get("dlo") == 0 and s.get("dhi") == 126,
                                "wcases_closed_form": s.get("wcases") == 126 * sum(__import__("math").comb(10, m) for m in range(0, min(10, s["rmax"] - 11) + 1))}
        log(f"nsym=5 rmax={s['rmax']}: nodes={s['nodes']} configs={dict(ranks)} all_koszul={allk}")
    out["n"]["5"] = {"base_rank": 11, "runs": five, "koszul_classes_expected": kz5}
    (DATA / "gd_w3e_nsym.json").write_text(json.dumps(out, indent=1))
    return out


# ----------------------------------------------------------------------------------------------------------
# section f1
# ----------------------------------------------------------------------------------------------------------
def section_f1(threads):
    items = list(F.f1_configs())
    log(f"F1: {len(items)} configurations (34 rotation classes of 3-cycles x 70 sorted Koszul degree vectors)")
    res = GG.run_gate([(m["id"], r, c) for m, (r, c) in items], threads=threads)
    log("F1: full gate done")
    recs = []
    for (meta, (rows, cols)), r in zip(items, res):
        p = meta["params"]
        cls = F.f1_class(p["dx"], p["fy"], p["kd"])
        rec = {"id": meta["id"], "params": p, "class": "c" + "".join(map(str, cls[0][0])) + "_" + "".join(map(str, cls[0][1])) + "_k" + "".join(map(str, cls[1])),
               "rank": r["rank"], "in_class": bool(r["complete_repeat_free"] and r["duplicate_types"] == 0),
               "complete_repeat_free": r["complete_repeat_free"], "duplicate_types": r["duplicate_types"],
               "n_vars": r["n_vars"], "n_eqs": r["n_eqs"], "n_terms": r["n_terms"], "n_constraints": r["n_constraints"],
               "n_jacobian": r["n_jacobian"], "n_prodx": r["n_prodx"], "unsat_psi": r["unsat_psi"], "verdict_full_gate": r["verdict"]}
        for k in ("scale", "nu_min", "nu_max", "nu_fnv", "verify_violations", "exact", "method"):
            if k in r:
                rec[k] = r[k]
        recs.append(rec)
    by_id = {rec["id"]: rec for rec in recs}
    cfg_of = {m["id"]: rc for m, rc in items}
    classes = collections.defaultdict(list)
    for rec in recs:
        classes[rec["class"]].append(rec["id"])
    reps = {c: min(ids) for c, ids in classes.items()}
    # consistency inside the symmetry classes
    inconsistent = []
    for c, ids in classes.items():
        sig = {(by_id[i]["verdict_full_gate"], by_id[i]["n_vars"], by_id[i]["n_constraints"], by_id[i]["n_jacobian"], by_id[i]["n_prodx"], by_id[i]["in_class"]) for i in ids}
        if len(sig) != 1:
            inconsistent.append(c)
    # non-gradable verdicts: exact confirmation on the class representatives, sliced gate on all
    ng = [rec["id"] for rec in recs if rec["verdict_full_gate"] == "NOT_GRADABLE"]
    ng_reps = sorted({reps[by_id[i]["class"]] for i in ng})
    log(f"F1: {len(ng)} configurations fail the full gate ({len(ng_reps)} classes); exact confirmation on the representatives")
    with mp.Pool(threads) as pool:
        exact = {r["id"]: r for r in pool.imap_unordered(_exact_worker, [(i, *cfg_of[i]) for i in ng_reps])}
    log("F1: sliced gate on every configuration that fails the full gate")
    sliced, certs = sliced_many([(i, *cfg_of[i], i in set(ng_reps) and by_id[i]["in_class"]) for i in ng], threads)
    for i in ng:
        by_id[i]["sliced"] = {k: v for k, v in sliced[i].items() if k != "id"}
        if i in exact:
            by_id[i]["exact_python_gate"] = exact[i]["verdict"]
    # torsion certificates for three representatives (smallest systems)
    tor_ids = sorted([i for i in ng_reps if by_id[i]["in_class"]], key=lambda i: by_id[i]["n_vars"])[:3]
    with mp.Pool(min(threads, 3)) as pool:
        tors = dict(pool.imap_unordered(_torsion_worker, [(i, *cfg_of[i]) for i in tor_ids]))
    (DATA / "gd_w3e_torsion_certificates.json").write_text(json.dumps({i: {"config": cfg_json(*cfg_of[i]), "certificate": tors[i]} for i in tor_ids}))
    with gzip.open(DATA / "gd_w3e_slice_certificates.json.gz", "wt") as fh:
        json.dump({i: {"config": cfg_json(*cfg_of[i]), "certificate": certs[i]} for i in sorted(certs)}, fh)
    # sample of full-gate certificates, re-verified with lib/gdsolve.py
    grad = sorted([rec for rec in recs if rec["verdict_full_gate"] == "gradable" and rec["in_class"]], key=lambda r: r["n_vars"])
    sample_ids = [g["id"] for g in (grad[:3] + grad[len(grad) // 2: len(grad) // 2 + 2] + grad[-3:])]
    dump = GG.run_gate([(i, *cfg_of[i]) for i in sample_ids], threads=threads, dump=True)
    sample = {}
    for i, r in zip(sample_ids, dump):
        viol = GG.verify_certificate(*cfg_of[i], r["nu"], r["scale"])
        sample[i] = {"config": cfg_json(*cfg_of[i]), "scale": r["scale"], "nu": r["nu"], "python_violations": viol, "nu_fnv": r["nu_fnv"]}
    (DATA / "gd_w3e_gate_certificates_sample.json").write_text(json.dumps(sample))
    # tables
    def final_verdict(rec):
        v = rec["verdict_full_gate"]
        if v == "NOT_GRADABLE":
            return rec["sliced"]["verdict"]
        return v
    tab_cfg = collections.Counter((("in_class" if rec["in_class"] else "outside_class"), final_verdict(rec)) for rec in recs)
    tab_cls = collections.Counter((("in_class" if by_id[reps[c]]["in_class"] else "outside_class"), final_verdict(by_id[reps[c]])) for c in classes)
    out = {"family": "F1", "description": "C_3(dx; fy) in (x_0, x_1), degree sums 6, tensor K_4(d) in (x_2..x_5); rank 48",
           "n_configurations": len(recs), "n_classes": len(classes), "classes_consistent": not inconsistent, "inconsistent_classes": inconsistent,
           "n_in_class": sum(1 for r in recs if r["in_class"]), "n_fail_full_gate": len(ng), "n_fail_full_gate_in_class": sum(1 for i in ng if by_id[i]["in_class"]),
           "exact_confirmation": {"n_representatives": len(ng_reps), "all_NOT_GRADABLE": all(e["verdict"] == "NOT_GRADABLE" for e in exact.values())},
           "torsion_certificates": {i: {"order_multiple": tors[i]["order_multiple"], "n_rows": len(tors[i]["rows"]), "verified": tors[i]["verified"]} for i in tor_ids},
           "verdicts_configurations": {f"{a}:{b}": n for (a, b), n in sorted(tab_cfg.items())},
           "verdicts_classes": {f"{a}:{b}": n for (a, b), n in sorted(tab_cls.items())},
           "slice_certificates_stored": len(certs), "all_slice_certificates_valid": all(s.get("certificate_valid", False) for s in sliced.values() if s["verdict"] == "gradable_after_slice"),
           "gate_certificate_sample": {i: {"python_violations": v["python_violations"]} for i, v in sample.items()},
           "configurations": recs}
    (DATA / "gd_w3e_f1.json").write_text(json.dumps(out))
    log(f"F1: verdicts {out['verdicts_configurations']}; classes {out['verdicts_classes']}")
    return out


# ----------------------------------------------------------------------------------------------------------
# section f3
# ----------------------------------------------------------------------------------------------------------
def _f3c_worker(d):
    B = G.biplane_config()
    stab = F.translation_stabiliser(B)
    K = G.koszul_config(d)
    if not (len(set(K[0])) == 32 and len(set(K[1])) == 32 and G.is_complete_repeatfree(*K)):
        return d, None
    taus = F.pair_extensions(B, K)
    return d, sorted({min(F.tadd(t, s) for s in stab) for t in taus})


def gate_block_family(name, cfgs, threads):
    """cfgs: list of (id, params, rows, cols).  Full gate, then sliced gate where needed; grouped by cheap invariant"""
    res = GG.run_gate([(i, r, c) for (i, _, r, c) in cfgs], threads=threads)
    recs = []
    for (i, params, rows, cols), r in zip(cfgs, res):
        cen = F.census(rows, cols)
        rec = {"id": i, "params": params, "rank": len(rows), "in_class": cen["repeat_free_multiplicity_free"], "n_jacobian": cen["n_jacobian"], "n_prodx": cen["n_prodx"],
               "prodx_sizes": cen["prodx_sizes"], "P_cell_everywhere": cen["P_cell_everywhere"], "row_profiles_D_s0": cen.get("row_profiles_D_s0"),
               "n_vars": r["n_vars"], "n_constraints": r["n_constraints"], "verdict_full_gate": r["verdict"], "invariant_sha": sha(F.cheap_invariant(rows, cols))[:16]}
        for k in ("scale", "nu_fnv", "exact", "method"):
            if k in r:
                rec[k] = r[k]
        recs.append(rec)
    ng = [(rec["id"], rows, cols, False) for rec, (_, _, rows, cols) in zip(recs, cfgs) if rec["verdict_full_gate"] == "NOT_GRADABLE"]
    sliced, _ = sliced_many(ng, threads)
    for rec in recs:
        if rec["id"] in sliced:
            rec["sliced"] = {k: v for k, v in sliced[rec["id"]].items() if k != "id"}
    tab = collections.Counter(rec["sliced"]["verdict"] if "sliced" in rec else rec["verdict_full_gate"] for rec in recs)
    log(f"{name}: {len(recs)} configurations, {len({r['invariant_sha'] for r in recs})} invariant classes, verdicts {dict(tab)}")
    return {"n_configurations": len(recs), "n_invariant_classes": len({r["invariant_sha"] for r in recs}), "verdicts": dict(tab), "configurations": recs}


def section_f3(threads, quick=False):
    import kummer32 as K32
    B = G.biplane_config()
    out = {"family": "F3", "description": "unions of translates of complete configurations containing the Kummer biplane, no cross power cell, every generator with a Jacobian or prodx cell"}
    # (a) two translates of the biplane: must be the prodx Kummer extensions of Wave 3c
    taus = F.pair_extensions(B, B)
    keys = collections.defaultdict(set)
    for k in range(1, 6):
        for U in itertools.combinations(range(6), k):
            rows, cols = K32.constant_config(U)
            base = min(rows)
            keys[(tuple(sorted(F.tsub(R, base) for R in rows)), tuple(sorted(F.tsub(K, base) for K in cols)))].add(len(U))
    hit, stray = set(), 0
    for tau in taus:
        rows, cols = F.union(B, F.shift(B, tau))
        found = False
        for base in rows:
            key = (tuple(sorted(F.tsub(R, base) for R in rows)), tuple(sorted(F.tsub(K, base) for K in cols)))
            if key in keys:
                hit.add(key)
                found = True
                break
        stray += 0 if found else 1
    sizes = collections.Counter(min(keys[k]) for k in hit)
    out["a_two_biplanes"] = {"n_shifts": len(taus), "n_shifts_modulo_stabiliser": len(taus) // len(F.translation_stabiliser(B)), "translation_classes_of_wave3c_extensions": len(keys),
                             "classes_reached": len(hit), "shifts_not_a_wave3c_extension": stray, "reached_by_min_size_of_U": {str(k): v for k, v in sorted(sizes.items())},
                             "expected": "the 15 + 20 translation classes of the extensions with |U| in {2, 4} and |U| = 3 (the extensions with |U| in {1, 5} have repeats)"}
    log(f"F3a: {out['a_two_biplanes']}")
    # (c) biplane + translate of K(d)
    ds = list(itertools.combinations_with_replacement(range(1, 6), 6))
    with mp.Pool(threads) as pool:
        shifts = dict(pool.imap_unordered(_f3c_worker, ds))
    cfgs = []
    for d in ds:
        if not shifts[d]:
            continue
        K = G.koszul_config(d)
        for n, tau in enumerate(shifts[d]):
            rows, cols = F.union(B, F.shift(K, tau))
            cfgs.append((f"F3c_d{''.join(map(str, d))}_{n}", {"d": list(d), "tau": tj(tau)}, rows, cols))
    out["c_biplane_plus_koszul"] = {"n_koszul_repeat_free": sum(1 for d in ds if shifts[d] is not None), "degree_vectors_with_unions": {"".join(map(str, d)): len(shifts[d]) for d in ds if shifts[d]},
                                    **gate_block_family("F3c", cfgs, threads)}
    # (b) three translates of the biplane
    if not quick:
        tr = F.biplane_triples(B, log=log)
        cfgs = [(f"F3b_{n}", {"tau1": tj(t1), "tau2": tj(t2)}, rows, cols) for n, (t1, t2, rows, cols) in enumerate(tr)]
        out["b_three_biplanes"] = gate_block_family("F3b", cfgs, threads)
    (DATA / "gd_w3e_f3.json").write_text(json.dumps(out))
    return out


# ----------------------------------------------------------------------------------------------------------
# section f4: targeted six-symbol searches
# ----------------------------------------------------------------------------------------------------------
def state_go(rmax, rows, cols, maxnodes, branch=2, forbidden=()):
    lines = ["RESET", f"RMAX {rmax}", "RULES full", "FAULT 0", f"BRANCH {branch}", f"MAXNODES {maxnodes}"]
    lines += [G.ty_line("R", R) for R in rows] + [G.ty_line("C", K) for K in cols] + [G.ty_line("F", P) for P in forbidden] + ["GO"]
    text = F.run_enum(["state"], "\n".join(lines) + "\n")
    res = None
    cfgs = []
    for line in text.splitlines():
        if line.startswith("RESULT"):
            res = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in line.split()[1:]}
        elif line.startswith("CFG "):
            cfgs.append(G.parse_cfg(line))
    return res, cfgs


def _f4_worker(job):
    name, kind, rmax, rows, cols, maxnodes, expect = job
    res, cfgs = state_go(rmax, rows, cols, maxnodes)
    found = []
    for r, c in cfgs:
        cen = F.census(r, c)
        found.append({"rank": len(r), "is_koszul": F.is_koszul_type(r, c), "n_jacobian": cen["n_jacobian"], "n_prodx": cen["n_prodx"], "P_cell_everywhere": cen["P_cell_everywhere"],
                      "invariant_sha": sha(F.cheap_invariant(r, c))[:16], "config": cfg_json(r, c)})
    return {"name": name, "kind": kind, "rmax": rmax, "seed_rows": len(rows), "seed_cols": len(cols), "maxnodes": maxnodes, "nodes": res["nodes"], "capped": bool(res.get("capped", 0)),
            "valid_seed": bool(res["valid"]), "n_found": len(cfgs), "expect": expect, "found": found}


def section_f4(threads, maxnodes=20_000_000):
    import random
    rng = random.Random(20270101)
    jobs = []
    # (i) positive controls: a member of F1 with generators removed must be recovered at RMAX = 48
    for (dx, fy, kd, drop) in (((1, 1, 4), (4, 1, 1), (2, 2, 2, 2), 6), ((1, 2, 3), (1, 2, 3), (1, 2, 3, 4), 6), ((2, 2, 2), (2, 2, 2), (1, 1, 2, 2), 10), ((1, 1, 4), (2, 1, 3), (1, 2, 4, 4), 16)):
        rows, cols = F.f1_config(dx, fy, kd)
        rr, cc = list(rows), list(cols)
        rng.shuffle(rr)
        rng.shuffle(cc)
        jobs.append((f"recover_F1_c{''.join(map(str, dx))}_{''.join(map(str, fy))}_k{''.join(map(str, kd))}_minus{drop}", "positive_control", 48, rr[drop // 2:], cc[drop - drop // 2:], maxnodes,
                     sha(F.cheap_invariant(rows, cols))[:16]))
    # (ii) hexagon seeds: one 3-cycle in (x_0, x_1) with a degree-1 cell, completed freely at rank bounds 32..48
    for (dx, fy) in (((1, 1, 4), (4, 1, 1)), ((1, 2, 3), (1, 2, 3)), ((1, 1, 4), (2, 1, 3))):
        hr, hc = F.cycle(0, 1, dx, fy)
        for rmax in (32, 40, 48):
            jobs.append((f"hexagon_c{''.join(map(str, dx))}_{''.join(map(str, fy))}_rmax{rmax}", "hexagon_seed", rmax, hr, hc, maxnodes, None))
    # (iii) root row with Jacobian cells and one non-partner single-sharer (the two slots of an absent pair)
    for (d, u, v, f) in (((1, 1, 2, 3, 4, 5), 0, 1, 2), ((1, 2, 3, 3, 4, 5), 0, 2, 1), ((1, 5, 2, 2, 4, 4), 0, 1, 3)):
        R0 = (0, F.ZERO)
        cols = [G.col_type(R0, w, d[w]) for w in range(6)]
        ss = G.row_type(cols[u], v, f)
        assert f != 6 - d[v]
        for rmax in (32, 36):
            jobs.append((f"single_sharer_d{''.join(map(str, d))}_{u}{v}f{f}_rmax{rmax}", "single_sharer_seed", rmax, [R0, ss], cols, maxnodes, None))
    # (iv) the Kummer biplane plus one prodx partner column with |T| = 2, 3: rank bounds 32 (must give the constant
    #      extension) and 34, 36, 40 (non-constant extensions would show up here)
    B = G.biplane_config()
    for T in ((0, 1), (0, 1, 2)):
        newcol = F.tsub(B[0][0], (len(T), F.e_set(T)))
        for rmax in (32, 34, 36, 40):
            jobs.append((f"biplane_plus_partner_T{''.join(map(str, T))}_rmax{rmax}", "biplane_seed", rmax, list(B[0]), list(B[1]) + [newcol],
                         maxnodes * (10 if rmax <= 34 else 1), None))
    with mp.Pool(threads) as pool:
        res = list(pool.imap(_f4_worker, jobs))
    for r in res:
        log(f"F4 {r['name']}: nodes={r['nodes']} capped={r['capped']} found={r['n_found']} ranks={sorted({f['rank'] for f in r['found']})}")
    # gate the non-Koszul configurations found
    uniq = {}
    for r in res:
        for f in r["found"]:
            if not f["is_koszul"]:
                uniq.setdefault(f["invariant_sha"], f)
    gated = gate_block_family("F4_found", [(k, {"invariant_sha": k}, *cfg_from_json(f["config"])) for k, f in sorted(uniq.items())], threads) if uniq else {"n_configurations": 0}
    for r in res:
        for f in r["found"]:
            f.pop("config")
    out = {"family": "F4", "description": "state-mode searches of src/gd_enum_w3e.cpp (six symbols, most-candidates branching); a capped search is not exhaustive",
           "maxnodes": maxnodes, "searches": res, "non_koszul_found": gated}
    (DATA / "gd_w3e_f4.json").write_text(json.dumps(out))
    return out


# ----------------------------------------------------------------------------------------------------------
# section controls (needs numpy and the C++ kernel: run locally)
# ----------------------------------------------------------------------------------------------------------
def section_controls(threads):
    import gdtensor as T
    psi = Fraction(5, 3)
    f1 = json.loads((DATA / "gd_w3e_f1.json").read_text())
    by = collections.defaultdict(list)
    for rec in f1["configurations"]:
        if not rec["in_class"]:
            continue
        v = rec["sliced"]["verdict"] if rec["verdict_full_gate"] == "NOT_GRADABLE" else rec["verdict_full_gate"]
        by[v].append(rec)
    picks = []
    for v in ("gradable", "gradable_after_slice"):
        lst = sorted(by[v], key=lambda r: (r["n_vars"], r["id"]))
        seen = set()
        for rec in lst:
            c = tuple(rec["params"]["dx"]) + tuple(rec["params"]["fy"])
            if c in seen:
                continue
            seen.add(c)
            picks.append((v, rec))
            if len(seen) >= (4 if v == "gradable" else 8):
                break
    # explicit controls: the deforming 3-cycle of the brief (prodx cell of type {2,3,4,5}, no Koszul Jacobian factor), a
    # configuration that fails the full gate with the cycle as only source, and the first non-gradable one found
    byid = {rec["id"]: rec for rec in f1["configurations"]}
    for i in ("F1_c114_411_k3333", "F1_c114_213_k2222", "F1_c123_123_k1234"):
        rec = byid[i]
        v = rec["sliced"]["verdict"] if rec["verdict_full_gate"] == "NOT_GRADABLE" else rec["verdict_full_gate"]
        if all(rec["id"] != r["id"] for _, r in picks):
            picks.append((v, rec))
    out = {"psi": "5/3", "primes": [61, 73], "objects": []}
    for v, rec in picks:
        p_ = rec["params"]
        dx, fy, kd = tuple(p_["dx"]), tuple(p_["fy"]), tuple(p_["kd"])
        sources = [w for w in range(2, 6) if kd[w - 2] in (1, 5)] + (["cycle"] if T.cycle3_deformable(dx, fy) else [])
        splits = [{s: 1} for s in sources[:2]]
        if len(sources) >= 2:
            splits.append({sources[0]: 1, sources[1]: 2})
        for split in splits:
            entry = {"id": rec["id"], "type_verdict": v, "split": {str(k): w for k, w in split.items()}, "primes": {}}
            for p in (61, 73):
                A, B, rows, cols, used = T.tensor_solution(p, dx, fy, kd, 5, 3, split)
                assert set(rows) == set(F.f1_config(dx, fy, kd)[0]) and set(cols) == set(F.f1_config(dx, fy, kd)[1])
                entry["primes"][str(p)] = T.analyse(p, A, B, rows, cols, psi)
            ok = all(e["AB_eq_BA_eq_F"] and e["types_match"] and e["first_order_psi_deformable"] and e["lam"] == 0 for e in entry["primes"].values())
            entry["blind"] = bool(ok)
            out["objects"].append(entry)
            log(f"control {rec['id']} split {entry['split']}: {entry['primes']['61']}")
    out["all_blind"] = all(o["blind"] for o in out["objects"])
    out["n_objects"] = len(out["objects"])
    (DATA / "gd_w3e_controls.json").write_text(json.dumps(out, indent=1))
    return out


# ----------------------------------------------------------------------------------------------------------
# summary
# ----------------------------------------------------------------------------------------------------------
def build_summary():
    summ = {"generated_at": time.strftime("%Y-%m-%d %H:%M:%S"), "sections": {}}
    for name in ("nsym", "f1", "f3", "f4", "controls"):
        path = DATA / f"gd_w3e_{name}.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        if name == "f1":
            d = {k: v for k, v in d.items() if k != "configurations"}
        if name == "f3":
            d = {k: ({kk: vv for kk, vv in v.items() if kk != "configurations"} if isinstance(v, dict) else v) for k, v in d.items()}
        if name == "f4":
            d = {k: v for k, v in d.items() if k != "non_koszul_found"} | {"non_koszul_found": {kk: vv for kk, vv in d.get("non_koszul_found", {}).items() if kk != "configurations"}}
        if name == "controls":
            d = {k: v for k, v in d.items() if k != "objects"}
        summ["sections"][name] = d
        summ["sections"][name]["file"] = path.name
        summ["sections"][name]["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    (DATA / "gd_w3e_families.json").write_text(json.dumps(summ, indent=1))
    return summ


def main():
    threads = 6
    sections = ["nsym", "f1", "f3", "f4", "controls"]
    quick_f3 = False
    f4_maxnodes = 2_000_000
    for a in sys.argv[1:]:
        if a.startswith("--threads="):
            threads = int(a.split("=")[1])
        elif a.startswith("--sections="):
            sections = a.split("=")[1].split(",")
        elif a == "--quick-f3":
            quick_f3 = True
        elif a.startswith("--f4-maxnodes="):
            f4_maxnodes = int(a.split("=")[1])
        else:
            raise SystemExit(__doc__)
    DATA.mkdir(exist_ok=True)
    if "nsym" in sections:
        section_nsym(threads)
    elif "nsym5" in sections:
        section_nsym(threads, enumerate_small=False)
    if "f1" in sections:
        section_f1(threads)
    if "f3" in sections:
        section_f3(threads, quick_f3)
    if "f4" in sections:
        section_f4(threads, f4_maxnodes)
    if "controls" in sections:
        section_controls(threads)
    build_summary()
    log("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
