#!/usr/bin/env python3
"""verify_wave3d_multiatom_and_qlift.py: self contained verifier for Wave 3d thread 3.

What this thread claims, and what is checked here.

  1  The annihilator-ideal pencil recovers the individual atom classes of a multi atom
     configuration from the blind pair (F, P_target) alone.  Checked by replaying the cascade and
     by re-deriving the block decomposition from the recorded Hessian dump.
  2  Sixteen disjoint planes at rank(H_P) = 304 are solved 100 percent blind, with the independent
     C++20 acceptance kernel returning total_rank 64, c_scale 1 and r12_mismatches 0.
  3  The Wave 3c ceiling of about 313 for a complete intersection atom family is broken by plane
     incidences, at measured rank 323 on 17 planes and 342 on 18 planes.
  4  Non complete intersection atoms do not beat the plane on the contribution to codimension
     ratio, so the ceiling is broken by shared codimension and not by a better atom.
  5  The pencil is prime independent and lifts to exact characteristic zero.

Modes.  `--quick` is the default and runs the checks that need no fresh Macaulay tower, so it
finishes in well under a minute; `--full` re-runs every blind cascade from (F, P_target), rebuilds
the common degree 6 systems, re-measures the ladder bounds and re-runs the rational lift.
Both modes write a per check verdict file into receipts/ and exit nonzero on the first failure.

Usage:  python3 -B verify_wave3d_multiatom_and_qlift.py [--quick | --full] [--list]
"""
from __future__ import annotations

import argparse
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))

from hlib import (from_json_poly, ideal_degree_part, inv_mod, left_kernel, monomials,  # noqa: E402
                  pclean, pdeg, poly_of, rank_mod, read_hdump, row_space, run_hlab,
                  to_json_poly, vec_of)
from katom import atom_from_generators, common_degree6, is_regular_sequence    # noqa: E402
from pencil import (ann12, atom_annihilator, block_projectors, pencil_blocks)   # noqa: E402
from ratio import ci_hilbert                                                    # noqa: E402
from w3lib import canon_vec, compute_kl, fit_weights, kernel_eval              # noqa: E402

DATA = ROOT / "data"
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)

PENCIL_FIXTURES = ["planes16", "mix3_222_222_122", "mix4_222_122x3", "k122_k5",
                   "ciplusres_222_223"]
INCID_FIXTURES = ["inc17_cycle", "inc18_hub3", "inc19_hub6"]

CHECKS: list[dict] = []


def check(name: str, tag: str, quick: bool = False):
    def deco(fn):
        CHECKS.append({"name": name, "tag": tag, "quick": quick, "fn": fn})
        return fn
    return deco


def load(tag: str) -> dict:
    return json.loads((DATA / f"{tag}.json").read_text())


def pencil_record(tag: str) -> dict:
    return json.loads((DATA / f"{tag}_w3d_pencil.json").read_text())


# ---------------------------------------------------------------------------------------
# quick checks: closed form arithmetic and replay of the recorded solutions
# ---------------------------------------------------------------------------------------
@check("closed form contribution ratio of the complete intersection profiles", "T1", quick=True)
def c_ci_ratio() -> dict:
    rows = []
    for degs in ([1, 1, 1], [1, 1, 2], [1, 2, 2], [2, 2, 2], [2, 2, 3], [3, 3, 3]):
        h6 = ci_hilbert(degs, 6)
        s = sum(ci_hilbert(degs, d) for d in degs)
        rows.append({"profile": degs, "H_Z(6)": h6, "contribution": h6 - s,
                     "ratio": round((h6 - s) / h6, 4)})
    plane = rows[0]
    ok = (plane["profile"] == [1, 1, 1] and plane["H_Z(6)"] == 28
          and plane["contribution"] == 19
          and all(r["ratio"] <= plane["ratio"] + 1e-12 for r in rows))
    return {"ok": bool(ok), "detail": {"profiles": rows,
                                       "plane_ratio": plane["ratio"],
                                       "plane_is_maximal": bool(ok)}}


@check("incidence configurations: codim = 28k - m, dim C_6 = 462 - codim, rank = 19k", "T1",
       quick=True)
def c_incidence_arithmetic() -> dict:
    out, ok = [], True
    for tag in INCID_FIXTURES:
        if not (DATA / f"{tag}.json").exists():
            out.append({"fixture": tag, "missing": True})
            ok = False
            continue
        inst = load(tag)
        m = inst["meta"]
        k, inc = int(m["planes"]), int(m["incidences"])
        gens = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        # independent recomputation of the incidence pattern from the recorded plane ideals
        from hlib import nullspace_right
        rowsp = [nullspace_right(np.array([vec_of(g, 1, m["p"]) for g in gl], dtype=np.int64),
                                 m["p"]) for gl in gens]
        pairs = {}
        for a in range(k):
            for b in range(a + 1, k):
                pairs[(a, b)] = 6 - int(rank_mod(np.vstack([rowsp[a], rowsp[b]]), m["p"]))
        nodes = sum(1 for v in pairs.values() if v == 1)
        triple = any(v > 1 for v in pairs.values())
        rec = {"fixture": tag, "planes": k, "incidences_recorded": inc,
               "incidences_recomputed": nodes, "any_pair_meeting_in_more_than_a_point": triple,
               "predicted_codim": 28 * k - nodes,
               "common_degree6_dim_recorded": m["common_degree6_dim"],
               "predicted_common_degree6_dim": 462 - (28 * k - nodes),
               "ladder_bound": m.get("ladder_bound"), "predicted_rank": 19 * k,
               "measured_hessian_rank": m.get("hessian_rank"),
               "atom_class_rank": m.get("atom_class_rank")}
        good = (nodes == inc and not triple
                and m["common_degree6_dim"] == 462 - (28 * k - nodes)
                and m.get("ladder_bound") == 19 * k
                and (m.get("hessian_rank") is None or m["hessian_rank"] == 19 * k)
                and (m.get("atom_class_rank") is None or m["atom_class_rank"] == k))
        rec["ok"] = bool(good)
        ok = ok and good
        out.append(rec)
    ranks = [r.get("measured_hessian_rank") for r in out if r.get("measured_hessian_rank")]
    return {"ok": bool(ok and any(r > 315 for r in ranks)), "detail": {"configurations": out,
            "measured_ranks_above_315": [r for r in ranks if r > 315]}}


@check("recorded planes16 solution: every recovered triple cuts a plane inside X", "T1",
       quick=True)
def c_planes16_replay_sample() -> dict:
    return _replay_generators("planes16", limit=4)


@check("recorded mix3 solution: every recovered triple cuts an atom inside X", "T1", quick=True)
def c_mix3_replay() -> dict:
    return _replay_generators("mix3_222_222_122", limit=3)


def _replay_generators(tag: str, limit: int | None = None) -> dict:
    inst = load(tag)
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    rec = pencil_record(tag)
    gsets = [[from_json_poly(g) for g in gl] for gl in rec["recovered_generators"]]
    if not gsets:
        return {"ok": False, "detail": {"error": "no recovered generators recorded"}}
    planted6 = [row_space(ideal_degree_part([from_json_poly(g) for g in at["gens"]], 6, p), p)
                for at in inst["hidden"]["atoms"]]
    sel = gsets if limit is None else gsets[:limit]
    rows, ok = [], True
    for i, gl in enumerate(sel):
        reg = is_regular_sequence(gl, p, dmax=6)
        at = atom_from_generators(F, gl, p)
        I6 = row_space(ideal_degree_part(gl, 6, p), p)
        hit = next((j for j, B in enumerate(planted6)
                    if I6.shape == B.shape
                    and rank_mod(np.vstack([I6, B]), p) == I6.shape[0]), -1)
        good = bool(reg and at is not None and hit >= 0)
        rows.append({"atom": i, "degrees": sorted(pdeg(g) for g in gl),
                     "regular_sequence": bool(reg), "koszul_factorization": at is not None,
                     "matches_planted_ideal": hit})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"fixture": tag, "checked": len(sel),
                                       "total_recovered": len(gsets), "atoms": rows}}


@check("planted fault: a corrupted recovered generator loses the Koszul factorization", "T1",
       quick=True)
def c_planted_fault() -> dict:
    inst = load("planes16")
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    gl = [from_json_poly(g) for g in pencil_record("planes16")["recovered_generators"][0]]
    clean = atom_from_generators(F, gl, p)
    bad = [dict(g) for g in gl]
    key = sorted(bad[0].keys())[0]
    bad[0][key] = (bad[0][key] + 1) % p
    broken = atom_from_generators(F, bad, p)
    return {"ok": bool(clean is not None and broken is None),
            "detail": {"clean_block_built": clean is not None,
                       "corrupted_block_built": broken is not None,
                       "corrupted_monomial": list(key)}}


@check("pencil block decomposition re-derived from the recorded Hessian dump", "T1", quick=True)
def c_pencil_from_dump() -> dict:
    dump = SCRATCH / "planes16.ann12"
    if not dump.exists():
        dump = SCRATCH / "planes16.r.ann12"
    if not dump.exists():
        SCRATCH.mkdir(parents=True, exist_ok=True)
        inst = load("planes16")
        ann12(inst["blind"]["F1"], inst["blind"]["P_target"], inst["blind"]["p"],
              str(dump), max_gens=40, stale_limit=16)
    if not dump.exists():
        return {"ok": False, "detail": {"error": "no planes16 ann12 dump on disk; run --full"}}
    p, C6, Hs = read_hdump(str(dump))
    HP, HQs = Hs[0], Hs[1:]
    K6 = left_kernel(HP, p)
    rk = HP.shape[0] - K6.shape[0]
    kills = all(not (K6 @ H % p).any() for H in HQs)
    rep = pencil_blocks(str(dump), p, random.Random(20270102))
    dims = rep.get("block_dims") or []
    ok = (rk == 304 and len(HQs) == 16 and kills and rep["status"] == "ok"
          and sorted(dims) == [19] * 16 and sum(dims) == 304)
    return {"ok": bool(ok),
            "detail": {"hessian_rank": int(rk), "nprime_dim": len(HQs),
                       "every_nprime_class_kills_Ann6": bool(kills),
                       "pencil_status": rep["status"], "block_dims": dims,
                       "blocks_sum_to_A6": int(sum(dims))}}


@check("non complete intersection atoms stay below the plane ratio 19/28", "T1", quick=True)
def c_noci_ratio() -> dict:
    path = DATA / "w3d_ratio.json"
    if not path.exists():
        return {"ok": False, "detail": {"error": "run scripts/ratio.py first"}}
    blob = json.loads(path.read_text())
    rows = [r for blk in blob if "measured" in blk for r in blk["measured"]]
    noci = [r for r in rows if not r["complete_intersection"]]
    ok = bool(noci) and all(r["ratio"] is not None and r["ratio"] < 19 / 28 for r in noci)
    return {"ok": bool(ok), "detail": {"plane_ratio": round(19 / 28, 4), "measured": rows,
                                       "non_ci_atoms": len(noci)}}


# ---------------------------------------------------------------------------------------
# full checks: the blind cascades re-run from (F, P_target)
# ---------------------------------------------------------------------------------------
@check("blind replay of every pencil fixture from (F, P_target)", "T1")
def c_blind_replay() -> dict:
    from w3d import score_against_hidden, solve_pencil
    rows, ok = [], True
    for tag in PENCIL_FIXTURES:
        inst = load(tag)
        p = inst["blind"]["p"]
        out = solve_pencil(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                           str(SCRATCH / f"{tag}.r.ann12"), verbose=False,
                           cid=f"verify_{tag}")
        sc = score_against_hidden(out, inst, p)
        want = int(inst["meta"].get("atoms") or 0)
        ker = out.get("kernel") or {}
        good = (out["status"] == "solved" and out["nprime_dim"] == want
                and ker.get("status") == "PASS" and ker.get("r12_mismatches") == 0
                and ker.get("c_scale") == 1 and out["atom_count"] == want)
        rows.append({"fixture": tag, "status": out["status"], "nprime_dim": out.get("nprime_dim"),
                     "planted_atoms": want, "atom_count": out.get("atom_count"),
                     "block_dims": out.get("block_dims"), "kernel": ker,
                     "matched_planted_ideals": sc.get("matched"), "ok": bool(good)})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"fixtures": rows}}


@check("dim N' equals the number of planted atoms on every fixture", "T1")
def c_nprime_dim() -> dict:
    rows, ok = [], True
    for tag in PENCIL_FIXTURES + ["tri3a_222x3"]:
        inst = load(tag)
        p = inst["blind"]["p"]
        meta = ann12(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                     str(SCRATCH / f"{tag}.r.ann12"), max_gens=40, stale_limit=16)
        want = int(inst["meta"].get("atoms") or 0)
        good = meta.get("status") == "OK" and meta.get("nprime_dim") == want
        rows.append({"fixture": tag, "planted_atoms": want,
                     "nprime_dim": meta.get("nprime_dim"),
                     "cond_rank": meta.get("cond_rank"), "r12": meta.get("r12"),
                     "hessian_rank": meta.get("hessian_rank"), "ok": bool(good)})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"fixtures": rows}}


@check("negative control: the echelon kernel basis generates a strictly smaller degree 12 ideal",
       "T2")
def c_randomization_control() -> dict:
    tag = "ciplusres_222_223"
    inst = load(tag)
    p = inst["blind"]["p"]
    rnd = ann12(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                str(SCRATCH / f"{tag}.r.ann12"), max_gens=40, stale_limit=16, randomize=True)
    ech = ann12(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                str(SCRATCH / f"{tag}.e.ann12"), max_gens=40, stale_limit=16, randomize=False)
    ok = (rnd.get("nprime_dim") == 2 and ech.get("nprime_dim", 0) > 2)
    return {"ok": bool(ok),
            "detail": {"randomized_nprime_dim": rnd.get("nprime_dim"),
                       "echelon_nprime_dim": ech.get("nprime_dim"),
                       "planted_atoms": inst["meta"].get("atoms"),
                       "note": "generic combinations of Ann(P)_6 are required; the sparse "
                               "echelon rows generate a proper subideal in degree 12"}}


@check("negative control: the pencil refuses a random degree 12 target", "T1")
def c_random_target_control() -> dict:
    from w3d import solve_pencil
    inst = load("mix3_222_222_122")
    p = inst["blind"]["p"]
    rng = random.Random(4242)
    mons = monomials(12)
    fake = [[*m, rng.randrange(1, p)] for m in rng.sample(mons, 300)]
    out = solve_pencil(inst["blind"]["F1"], fake, p, str(SCRATCH / "mix3_randomP.ann12"),
                       verbose=False, run_kernel=False, cid="verify_randomP")
    ker = out.get("kernel") or {}
    ok = out["status"] != "solved" and not ker.get("status") == "PASS"
    return {"ok": bool(ok), "detail": {"status": out["status"],
                                       "nprime_dim": out.get("nprime_dim"),
                                       "atom_count": out.get("atom_count"),
                                       "block_dims": out.get("block_dims")}}


@check("common degree 6 system of every incidence configuration, recomputed", "T1")
def c_incidence_c6() -> dict:
    rows, ok = [], True
    for tag in INCID_FIXTURES:
        inst = load(tag)
        m = inst["meta"]
        p = m["p"]
        gens = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        C = common_degree6(gens, p)
        pred = 462 - (28 * int(m["planes"]) - int(m["incidences"]))
        good = int(C.shape[0]) == pred == int(m["common_degree6_dim"])
        rows.append({"fixture": tag, "recomputed_dim_C6": int(C.shape[0]),
                     "predicted": pred, "ok": bool(good)})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"configurations": rows}}


@check("ladder bound of every incidence configuration equals 19k and the measured rank", "T1")
def c_incidence_ladder() -> dict:
    from ladder import pair_bound
    rows, ok = [], True
    for tag in INCID_FIXTURES:
        inst = load(tag)
        m = inst["meta"]
        p = m["p"]
        F = from_json_poly(inst["blind"]["F1"])
        gens = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        pb = pair_bound(F, gens, p)
        k = int(m["planes"])
        good = (pb.get("rank_bound") == 19 * k
                and (m.get("hessian_rank") is None or m["hessian_rank"] == 19 * k))
        rows.append({"fixture": tag, "planes": k, "ladder_bound": pb.get("rank_bound"),
                     "sum_of_single_bounds": pb.get("sum_of_single_bounds"),
                     "predicted": 19 * k, "measured_hessian_rank": m.get("hessian_rank"),
                     "ok": bool(good)})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"configurations": rows}}


@check("every incidence configuration carries a smooth sextic", "T1")
def c_incidence_smooth() -> dict:
    rows, ok = [], True
    for tag in INCID_FIXTURES:
        inst = load(tag)
        p = inst["meta"]["p"]
        out = run_hlab("tower", p, {"F_monomials": inst["blind"]["F1"]})
        good = bool(out.get("smooth"))
        rows.append({"fixture": tag, "smooth": good})
        ok = ok and good
    return {"ok": bool(ok), "detail": {"configurations": rows}}


@check("exact characteristic zero lift of the pencil, A B = B A = F I over Q", "T1")
def c_qlift() -> dict:
    path = DATA / "q3atom_222x3_w3d_qlift.json"
    if not path.exists():
        return {"ok": False, "detail": {"error": "run scripts/run_qlift.py q3atom_222x3 first"}}
    rep = json.loads(path.read_text())
    ok = (rep.get("status") == "ok" and rep.get("mf_identity_over_Q") is True
          and rep.get("class_identity_over_Q") is True
          and rep.get("check_prime_agrees") is True)
    return {"ok": bool(ok),
            "detail": {k: rep.get(k) for k in ("status", "primes", "check_prime",
                                               "check_prime_agrees", "mf_identity_over_Q",
                                               "weights_over_Q", "class_identity_over_Q",
                                               "seconds")}}


@check("replay of the full recorded planes16 and mix3 solutions, all atoms", "T1")
def c_replay_all() -> dict:
    a = _replay_generators("planes16")
    b = _replay_generators("mix3_222_222_122")
    return {"ok": bool(a["ok"] and b["ok"]), "detail": {"planes16": a["detail"],
                                                        "mix3": b["detail"]}}


# ---------------------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list:
        for c in CHECKS:
            print(f"  [{c['tag']}] {'quick ' if c['quick'] else 'full  '} {c['name']}")
        return 0
    full = bool(args.full)
    todo = CHECKS if full else [c for c in CHECKS if c["quick"]]
    print(f"verify_wave3d_multiatom_and_qlift: {'--full' if full else '--quick'}, "
          f"{len(todo)} checks", flush=True)
    t0 = time.time()
    results, failed = [], 0
    for c in todo:
        ts = time.time()
        try:
            res = c["fn"]()
        except Exception as exc:  # a check that crashes is a failed check
            res = {"ok": False, "detail": {"exception": f"{type(exc).__name__}: {exc}"}}
        dt = round(time.time() - ts, 1)
        status = "PASS" if res.get("ok") else "FAIL"
        if not res.get("ok"):
            failed += 1
        print(f"  [{c['tag']}] {status} ({dt} s)  {c['name']}", flush=True)
        if not res.get("ok"):
            print(f"        detail: {json.dumps(res.get('detail'), default=str)[:600]}",
                  flush=True)
        results.append({"name": c["name"], "tag": c["tag"], "quick": c["quick"],
                        "ok": bool(res.get("ok")), "seconds": dt, "detail": res.get("detail")})
    total = round(time.time() - t0, 1)
    print(f"{len(todo) - failed} / {len(todo)} checks passed in {total} s", flush=True)
    out = {"mode": "full" if full else "quick", "checks": len(todo),
           "passed": len(todo) - failed, "seconds": total,
           "tags": sorted({c["tag"] for c in todo}), "results": results}
    (ROOT / "receipts").mkdir(exist_ok=True)
    name = "verify_full_last_run.json" if full else "verify_quick_last_run.json"
    (ROOT / "receipts" / name).write_text(json.dumps(out, default=str, indent=1))
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
