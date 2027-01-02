#!/usr/bin/env python3
"""w6_rsmall_build.py: small-coefficient smooth integer determinantal members next to the non-Koszul residual R, and the
class algebra of the residual scheme (Wave 3h, Task 2 item 2; statements and exact identities in lib/w6rsmall.py).

Modes
  python3 w6_rsmall_build.py screen                      exact screening of the 1168 grid16r coupling data sets for forced
                                                         double roots over the column nodes -> data/w6_rsmall_admissible.json
  python3 w6_rsmall_build.py build16e SEED TAG [N] [S]    grid16e (uncoupled design): draw N candidates passing the exact and
                                                         modular filters, then certify the smallest by the towers at both primes
                                                         until S smooth members are stored -> data/w6_rsmall<TAG>_construction_Q.json
                                                         (+ _p251.json, _p1009.json); several members get suffixes _1, _2, ..
  python3 w6_rsmall_build.py build16r SEED TAG [N] [S]    the same for grid16r with the admissible couplings and the smallest
                                                         parameter ranges -> data/w6_rsmall_r16<TAG>_construction_Q.json
  python3 w6_rsmall_build.py classes <reduction json>   Kapustin-Li classes of the surfaces and of R, normal forms, spans, line
                                                         sums, residue pairing against the prediction, the planted components of
                                                         V(w, D) with their Jacobian ranks, the class of the non-Koszul part R_nk
                                                         and the intersection dimensions -> <stem>_classes.json
  python3 w6_rsmall_build.py analyse                     digest of all stored members and of the Wave 3g reference member
                                                         -> data/w6_rsmall_analysis.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
from hlib import check_mf, from_json_poly, koszul_4x4, minimize_mf, pclean, pdeg, rank_mod, to_json_poly  # noqa: E402
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
import w6rsmall as RS  # noqa: E402
import w6_tri_build as TB  # noqa: E402
import w6_quad_build as QB  # noqa: E402

PRIMES = (251, 1009)
DATA = HERE / "data"
LOGS = HERE / "logs"
J = H.to_json
P5 = (0, 0, 0, 0, 0, 6)


def log_to(path):
    fh = open(path, "a")

    def log(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        fh.write(s + "\n")
        fh.flush()
    return log


# ---------------------------------------------------------------------------------------------------------
# screening
# ---------------------------------------------------------------------------------------------------------
def screen_main(log=print):
    cds = RS.load_couplings()
    good, stats = RS.screen(cds, log=log)
    out = {"stats": stats, "admissible": good,
           "note": "a coupling is admissible iff no column node V(l_i, a', l_4, x) (a' in {l_3, n_1, n_2, n_3}; x a b-plane, or a c-plane through "
                   "which a second b-plane passes) carries two equal values of the three scaled quadrics r_1 = tau_1 beta_ka, r_2 = tau_2 beta_kb, "
                   "r_3 = eps_3 tau_3 beta_kc (lib/w6rsmall.forced_double_roots); every member of an inadmissible coupling is singular there",
           "smallest_admissible_size": min(RS.coupling_size(cd) for cd in good) if good else None}
    (DATA / "w6_rsmall_admissible.json").write_text(json.dumps(out))
    log(json.dumps(stats))
    log(f"admissible: {len(good)}, smallest size {out['smallest_admissible_size']}; wrote data/w6_rsmall_admissible.json")
    return out


# ---------------------------------------------------------------------------------------------------------
# builders
# ---------------------------------------------------------------------------------------------------------
def certify_and_store(kind, d, mem, cd_or_none, stem, seed, attempt, stats, t_start, log, primes=PRIMES):
    """towers and non-Koszul tests at both primes; stores the construction and its reductions; returns the record or None"""
    reds, ok = {}, True
    for p in primes:
        r = TB.reduction_checks_det(p, d, mem, log, tag=f"{stem} attempt {attempt}")
        reds[p] = r
        if not r.get("ok"):
            log(f"   {stem}: p={p} rejected: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
            ok = False
            stats["reduction_rejected"] = stats.get("reduction_rejected", 0) + 1
            break
    if not ok:
        return None
    try:
        if kind == "grid16e":
            out = RS.member_record_16e(d, mem, reds, primes, seed, attempt, stats, t_start)
        else:
            out = RS.member_record(cd_or_none, d, mem, reds, primes, seed, attempt, stats, t_start)
    except Exception as e:  # noqa: BLE001
        import traceback
        log(f"   {stem}: record failed: {e}\n{traceback.format_exc()}")
        return None
    (DATA / f"{stem}.json").write_text(json.dumps(out))
    for p in primes:
        TB.write_reduction(out, p, reds[p], stem)
        red = json.loads((DATA / f"{stem}_p{p}.json").read_text())
        for key in ("match", "roles", "kappa_eff", "variant", "coefficient_profile"):
            if key in out:
                red[key] = out[key]
        (DATA / f"{stem}_p{p}.json").write_text(json.dumps(red))
    log(f"WROTE {stem}.json: max |coeff| {out['F_max_abs_coeff']}, {len(out['F'])} monomials, F(P5) = {out['F_at_P5']}, {out['n_surfaces']} surfaces ({time.time()-t_start:.1f}s)")
    return out


def build_main(kind, seed, tag, n_candidates, n_store, log, primes=PRIMES, ranges=None):
    t_start = time.time()
    rng = random.Random(seed)
    stats = {}
    cands = []
    cds = None
    if kind == "grid16r":
        adm = json.loads((DATA / "w6_rsmall_admissible.json").read_text())["admissible"]
        for cd in adm:
            cd["cand"]["lines"] = [tuple(l) for l in cd["cand"]["lines"]]
        cds = adm
        log(f"{len(cds)} admissible couplings (sizes {sorted(set(RS.coupling_size(cd) for cd in cds))})")
    attempt = 0
    t_draw = time.time()
    while len(cands) < n_candidates and attempt < 200 * n_candidates + 200:
        attempt += 1
        if kind == "grid16e":
            d, mem, rec = RS.try_member_16e(rng, ranges=ranges, primes=primes, tag=f"{tag}:{attempt}")
            cd = None
        else:
            cd = rng.choice(cds)
            d, mem, rec = RS.try_member(cd, rng, row_range=(ranges or {}).get("rows", (-1, 1)), quad_range=(ranges or {}).get("quad", (-1, 1)),
                                        m_range=(ranges or {}).get("m", (-1, 1)), primes=primes, tag=f"{tag}:{attempt}")
        reason = rec.get("reason", "candidate")
        key = reason.split(":")[0]
        stats[key] = stats.get(key, 0) + 1
        if attempt % 100 == 0:
            log(f"   {attempt} attempts, {len(cands)} candidates, rejections {json.dumps(stats)} ({time.time()-t_draw:.1f}s)")
        if mem is not None:
            cands.append((rec["max_abs_coeff"], attempt, d, mem, cd, rec))
            log(f"   candidate {len(cands)} at attempt {attempt}: max |coeff| {rec['max_abs_coeff']}, {rec['monomials']} monomials, nodes {rec.get('n_nodes')} ({time.time()-t_draw:.1f}s)")
    log(f"{len(cands)} candidates from {attempt} attempts in {time.time()-t_draw:.1f}s; rejections {json.dumps(stats)}")
    cands.sort(key=lambda x: (x[0], x[1]))
    stats["candidates_max_abs_coeff"] = [c[0] for c in cands]
    if kind == "grid16e":
        (DATA / f"w6_rsmall_candidates_{kind}{tag}_seed{seed}.json").write_text(json.dumps([{"attempt": c[1], "max_abs_coeff": c[0], "recipe": c[5]["recipe"]} for c in cands]))
    stored = []
    for (maxc, att, d, mem, cd, rec) in cands:
        if len(stored) >= n_store:
            break
        suffix = "" if not stored else f"_{len(stored)}"
        stem = f"w6_rsmall{tag}{suffix}_construction_Q" if kind == "grid16e" else f"w6_rsmall_r16{tag}{suffix}_construction_Q"
        log(f"certifying candidate of attempt {att} (max |coeff| {maxc}) as {stem}")
        out = certify_and_store(kind, d, mem, cd, stem, seed, att, stats, t_start, log, primes)
        if out is not None:
            stored.append({"stem": stem, "max_abs_coeff": out["F_max_abs_coeff"], "attempt": att})
    log(f"stored {len(stored)} members: {stored} ({time.time()-t_start:.1f}s)")
    rec = {"kind": kind, "seed": seed, "tag": tag, "n_candidates_requested": n_candidates, "attempts": attempt, "stats": stats, "stored": stored,
           "ranges": ranges, "elapsed_s": round(time.time() - t_start, 1)}
    (DATA / f"w6_rsmall_build_{kind}{tag}_seed{seed}.json").write_text(json.dumps(rec))
    return rec


# ---------------------------------------------------------------------------------------------------------
# classes, spans, pairing, components
# ---------------------------------------------------------------------------------------------------------
def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    con = json.loads(Path(path).read_text())
    p = con["p"]
    F, blocks, info = QB.build_blocks(con, p)
    log(f"blocks: {len(blocks)} (R reduced rank {info['R']['reduced_rank']}) ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    log(f"KL classes done ({time.time()-t_start:.1f}s)")
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    surf = [n for n in names if n != "R"]
    out = {"p": p, "kind": con.get("kind"), "source": str(Path(path).name), "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx),
           "names": names, "x5_even_components_zero": bool(all(not np.any(vecs[n][even_idx] % p) for n in names)),
           "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p), "rank_R": WC.span_rank(vecs, ["R"], p), "R_info": info.get("R")}
    rel = {}
    for label, memb in WQ.lines_16r(con["surfaces"]).items():
        rel[label] = bool(not np.any(sum(vecs[n] for n in memb) % p))
    out["line_sums_zero"] = rel
    out["n_lines"] = len(rel)
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    out["rank_by_quadric"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
    out["rank_by_quadric_pair"] = {f"{q}+{q2}": WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] in (q, q2)], p) for q, q2 in itertools.combinations(qkeys, 2)}
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; rank(surfaces) = {out['rank_surfaces']}, rank(all) = {out['rank_all']}; lines summing to zero: "
        f"{sum(rel.values())}/{len(rel)}; by quadric {out['rank_by_quadric']} ({time.time()-t_start:.1f}s)")
    kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], "w6_rsmall_residual")
    out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
    log(f"kernel --eval (R): {out['kernel_eval_R']} ({time.time()-t_start:.1f}s)")
    # the components of the residual scheme and the non-Koszul part
    comps = RS.residual_components(con, p)
    out["residual_components"] = comps
    out["jacobian_ranks_on_components"] = {}
    for name in comps:
        s = next(x for x in con["surfaces"] if x["name"] == name)
        jr = RS.jacobian_ranks_on_component(con, s, p, n_points=8, seed=p)
        out["jacobian_ranks_on_components"][name] = {"ranks": [x["rank"] for x in jr], "reduced": RS.component_reduced(jr), "points": jr}
    con2 = dict(con, residual_components={str(p): comps})
    out["nf_odd"] = {n: [int(vecs[n][i]) for i in odd_idx] for n in names}
    out["odd_idx"] = [int(i) for i in odd_idx]
    out["span_analysis"] = RS.span_analysis(out, con2, p)
    log(f"residual components {comps}; Jacobian ranks {out['jacobian_ranks_on_components']}; span analysis {json.dumps(out['span_analysis'])} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        names_ext = names + ["R_nk"]
        vecs_ext = dict(vecs)
        Rnk = vecs["R"].copy()
        for c in comps:
            Rnk = (Rnk - vecs[c]) % p
        vecs_ext["R_nk"] = Rnk
        G = TB.gram_int64(vecs_ext, names_ext, odd_idx, Godd, p)
        pred = QB.predicted_for(con)
        ns = len(surf)
        k = int(G[0, 1]) * pow(pred[0][1] % p, p - 2, p) % p
        mism = [(i, j) for i in range(ns) for j in range(ns) if (int(G[i, j]) - k * pred[i][j]) % p]
        r, rn = names_ext.index("R"), names_ext.index("R_nk")
        kinv = pow(k, p - 2, p) if k else 0
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": G.tolist(), "names": names_ext,
                          "scale_k": int(k), "surface_block_matches_prediction": bool(not mism and k != 0), "n_mismatches": len(mism),
                          "first_mismatches": [[names[i], names[j], TB.small(int(G[i, j]) * kinv, p) if k else None, pred[i][j]] for i, j in mism[:12]],
                          "rank_predicted_gram_over_Q": WT.rank_int(pred),
                          "three_times_R_dot_surfaces_over_k": [TB.small(int(G[r, i]) * kinv, p) for i in range(ns)],
                          "three_times_R_dot_R_over_k_mod_p": int(int(G[r, r]) * kinv % p),
                          "three_times_Rnk_dot_surfaces_over_k": [TB.small(int(G[rn, i]) * kinv, p) for i in range(ns)],
                          "three_times_Rnk_dot_Rnk_over_k_mod_p": int(int(G[rn, rn]) * kinv % p),
                          "rank_gram_all": int(rank_mod(G, p))}
        log(f"pairing: scale {k}, surface block matches the prediction: {out['pairing']['surface_block_matches_prediction']} ({len(mism)} mismatches), "
            f"predicted rank {out['pairing']['rank_predicted_gram_over_Q']}, rank of the full Gram matrix {out['pairing']['rank_gram_all']}, "
            f"3 R.R / k = {out['pairing']['three_times_R_dot_R_over_k_mod_p']}, 3 Rnk.Rnk / k = {out['pairing']['three_times_Rnk_dot_Rnk_over_k_mod_p']} ({time.time()-t_start:.1f}s)")
    out["elapsed_s"] = round(time.time() - t_start, 1)
    stem = Path(path).stem
    (DATA / f"{stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{stem}_classes.json ({out['elapsed_s']}s)")
    return out


def certify_main(cands_path, tag, n_store, log, skip_attempts=(), primes=PRIMES):
    """rebuild the stored grid16e candidates (recipes, smallest largest coefficient first) and certify them by the towers
    at both primes until n_store members are stored (data/w6_rsmall<TAG>[_i]_construction_Q.json)"""
    t_start = time.time()
    cands = json.loads(Path(cands_path).read_text())
    cands.sort(key=lambda c: (c["max_abs_coeff"], c["attempt"]))
    seed = int(Path(cands_path).stem.split("seed")[-1]) if "seed" in Path(cands_path).stem else 0
    stored, stats = [], {"singular_at_a_prime": 0}
    for c in cands:
        if len(stored) >= n_store:
            break
        if c["attempt"] in skip_attempts:
            continue
        d, mem = RS.build_from_recipe(c["recipe"])
        assert max(abs(x) for x in mem["F"].values()) == c["max_abs_coeff"]
        suffix = "" if not stored else f"_{len(stored)}"
        stem = f"w6_rsmall{tag}{suffix}_construction_Q"
        log(f"certifying candidate of attempt {c['attempt']} (max |coeff| {c['max_abs_coeff']}) as {stem}")
        out = certify_and_store("grid16e", d, mem, None, stem, seed, c["attempt"], stats, t_start, log, primes)
        if out is None:
            stats["singular_at_a_prime"] += 1
            continue
        stored.append({"stem": stem, "max_abs_coeff": out["F_max_abs_coeff"], "attempt": c["attempt"]})
    log(f"stored {len(stored)} members: {stored}; rejected {stats} ({time.time()-t_start:.1f}s)")
    (DATA / f"w6_rsmall_certify{tag}_seed{seed}.json").write_text(json.dumps({"stored": stored, "stats": stats, "candidates": len(cands), "elapsed_s": round(time.time() - t_start, 1)}))
    return stored


def analyse_main(log=print):
    """digest: every stored small member with class files, plus the Wave 3g reference member (data/w6_rsmall_ref_*)"""
    out = {"members": {}}
    stems = sorted({p.name[:-len("_construction_Q.json")] for p in DATA.glob("w6_rsmall*_construction_Q.json")})
    for stem in stems:
        con = json.loads((DATA / f"{stem}.json" if (DATA / f"{stem}.json").exists() else DATA / f"{stem}_construction_Q.json").read_text())
        rec = {"kind": con["kind"], "max_abs_coeff": con["F_max_abs_coeff"], "monomials": con["F_monomials"], "n_surfaces": con["n_surfaces"], "primes": {}}
        for p in con["primes"]:
            cpath = DATA / f"{stem}_construction_Q_p{p}_classes.json"
            if cpath.exists():
                cls = json.loads(cpath.read_text())
                rec["primes"][str(p)] = {k: cls.get(k) for k in ("rank_surfaces", "rank_all", "rank_R", "residual_components", "jacobian_ranks_on_components", "span_analysis")}
                if "pairing" in cls:
                    rec["primes"][str(p)]["pairing"] = {k: cls["pairing"].get(k) for k in ("scale_k", "surface_block_matches_prediction", "rank_predicted_gram_over_Q",
                                                                                              "three_times_R_dot_R_over_k_mod_p", "three_times_Rnk_dot_Rnk_over_k_mod_p", "rank_gram_all")}
        out["members"][stem] = rec
    ref = {}
    for p in PRIMES:
        rp_ = DATA / f"w6_rsmall_ref_ruledR_p{p}.json"
        cp_ = DATA / f"w6_rsmall_ref_ruledR_p{p}_classes.json"
        if rp_.exists() and cp_.exists():
            red = json.loads(rp_.read_text())
            cls = json.loads(cp_.read_text())
            comps = RS.residual_components(red, p)
            red["residual_components"] = {str(p): comps}
            ref[str(p)] = {"residual_components": comps, "span_analysis": RS.span_analysis(cls, red, p),
                           "jacobian_ranks": {c: RS.jacobian_ranks_on_component(red, next(s for s in red["surfaces"] if s["name"] == c), p, 6, p) for c in comps}}
    out["reference_wave3g_grid16r"] = ref
    (DATA / "w6_rsmall_analysis.json").write_text(json.dumps(out, indent=1))
    log(json.dumps(out, indent=1)[:6000])
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    LOGS.mkdir(exist_ok=True)
    if mode == "screen":
        screen_main(log=log_to(LOGS / "w6_rsmall_screen.log"))
    elif mode in ("build16e", "build16r"):
        seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20270501
        tag = sys.argv[3] if len(sys.argv) > 3 else ""
        n_c = int(sys.argv[4]) if len(sys.argv) > 4 else 20
        n_s = int(sys.argv[5]) if len(sys.argv) > 5 else 1
        kind = "grid16e" if mode == "build16e" else "grid16r"
        build_main(kind, seed, tag, n_c, n_s, log=log_to(LOGS / f"w6_rsmall_build_{kind}{tag}_seed{seed}.log"))
    elif mode == "certify":
        cands_path, tag, n_s = sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else ""), int(sys.argv[4]) if len(sys.argv) > 4 else 2
        skip = tuple(int(x) for x in sys.argv[5].split(",")) if len(sys.argv) > 5 else ()
        certify_main(cands_path, tag, n_s, log=log_to(LOGS / f"w6_rsmall_certify{tag}.log"), skip_attempts=skip)
    elif mode == "classes":
        classes_main(sys.argv[2], log=log_to(LOGS / f"w6_rsmall_classes_{Path(sys.argv[2]).stem}.log"), with_pairing="--no-pairing" not in sys.argv)
    elif mode == "analyse":
        analyse_main()
    else:
        raise SystemExit(__doc__)
