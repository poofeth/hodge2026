#!/usr/bin/env python3
"""verify_wave3e_multiatom_and_qlift.py: self contained verifier for Wave 3e thread 3.

What this thread claims, and what is checked here.

  1  The Wave 3d annihilator-ideal pencil, with a common refinement over three random classes,
     recovers every plane of the pairwise incident configurations at rank(H_P) = 323, 342, 361,
     380 and 399 from (F, P_target) alone, accepted by the independent C++20 kernel.
  2  A plane configuration built one plane at a time, each plane meeting at most nine earlier
     ones, has at most 9 k - 45 incidences, so k = 22 (which needs 155) cannot be built that way;
     alpha planes of a quadric give the missing incidences but carry a measured dependency, rank
     of the node conditions 6 s - 20, so the k = 22 fixtures sit at rank 398 and 404.
  3  The degree 1 annihilator tensor recovers all 22 planes of both k = 22 fixtures blind, where
     the pencil split does not exist because the atom blocks meet the rank deficiency.
  4  The phase transition law: dim(K_j R_6) = 426 j - C(j, 2) exactly for j <= 4 and 1751 - k for
     j = 5 on every kernel measured, so dim N' > k is forced exactly when d_K <= 4 (rank >= 422);
     at d_K = 4 the plain pencil fails and the degree 1 filter still solves, at d_K = 3 the filter
     system is swamped by count.
  5  LLL on the saturated lattice C_6 cap Z^462 of five rational (1,2,2) atoms gives a smooth
     integral sextic with 35 bit coefficients, and the blind pencil lifts to exact Q on it.
  6  The 5 x 5 skew Pfaffian surface atom: rank 6 factorization N N^# = F I_6, the measured pair
     (codim I_{Z,6}, rank H_{P_Z}) = (106, 71), blind two atom recovery, and the graded family.

Modes.  `--quick` (default) replays recorded results with cheap exact recomputation and runs the
planted fault controls; `--full` re-runs every blind cascade, lattice reduction and lift from the
blind inputs on fresh scratch paths, so no cached intermediate is reused.
Usage:  python3 -B verify_wave3e_multiatom_and_qlift.py [--quick | --full] [--list]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import random
import shutil
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))

from hlib import (from_json_poly, ideal_degree_part, monomials, pclean, pdeg, rank_mod,  # noqa
                  row_space, run_hlab, to_json_poly)
from katom import atom_from_generators                                            # noqa: E402

DATA = ROOT / "data"
SCRATCH = ROOT / ".build_cache" / "scratch" / "verify"
INCID_OLD = ["inc17_cycle", "inc18_hub3", "inc19_hub6"]
INCID_NEW = ["inc20_bilin", "inc21_bilin8"]
INCID_NONADD = ["inc22_alpha", "inc22b_alpha"]
CHECKS: list[dict] = []


def check(name: str, tag: str, quick: bool = False):
    def deco(fn):
        CHECKS.append({"name": name, "tag": tag, "quick": quick, "fn": fn})
        return fn
    return deco


def load(name: str) -> dict:
    return json.loads((DATA / f"{name}.json").read_text())


def fresh(path: Path) -> str:
    """A scratch path with no dump and no cache key, so nothing recorded is reused."""
    path.parent.mkdir(parents=True, exist_ok=True)
    for q in (path, Path(str(path) + ".key")):
        if q.exists():
            q.unlink()
    return str(path)


# =======================================================================================
# quick checks
# =======================================================================================
@check("incidence configurations k = 20, 21, 22: nodes, no triple point, codim, dim C_6", "T1",
       quick=True)
def q_incidence() -> dict:
    from planegeo import common_sextics, incidence_graph
    rows, ok = [], True
    for tag in INCID_NEW + INCID_NONADD:
        inst = load(tag)
        m = inst["meta"]
        Rs = [np.array(R, dtype=np.int64) for R in inst["hidden"]["plane_rowspaces"]]
        inter, nodes, triple = incidence_graph(Rs)
        lines = [ab for ab, v in inter.items() if v > 1]
        C6, codim = common_sextics(Rs)
        k, mm = len(Rs), len(nodes)
        good = (mm == m["incidences"] and not triple and not lines
                and codim == 28 * k - mm and C6.shape[0] == m["common_degree6_dim"] >= 1)
        rows.append({"fixture": tag, "planes": k, "incidences": mm, "triple_points": len(triple),
                     "pairs_meeting_in_a_line": len(lines), "codim": int(codim),
                     "predicted_28k_minus_m": 28 * k - mm, "dim_C6": int(C6.shape[0]),
                     "hessian_rank_recorded": m.get("hessian_rank"), "ok": bool(good)})
        ok = ok and good
    return {"ok": ok, "detail": rows}


@check("sequential construction bound: each plane meets at most d earlier ones", "T1", quick=True)
def q_sequential_bound() -> dict:
    rows = []
    for k in (20, 21, 22, 23):
        need = 28 * k - 461
        row = {"k": k, "incidences_needed": need}
        for d in (5, 7, 8, 9):
            row[f"max_with_{d}_per_plane"] = sum(min(i, d) for i in range(k))
        rows.append(row)
    ok = (rows[0]["max_with_7_per_plane"] >= rows[0]["incidences_needed"]
          and rows[1]["max_with_7_per_plane"] < rows[1]["incidences_needed"]
          <= rows[1]["max_with_8_per_plane"]
          and rows[2]["max_with_9_per_plane"] == 153 < rows[2]["incidences_needed"] == 155)
    return {"ok": bool(ok), "detail": {"table": rows,
            "reading": "k = 20 needs 7 per plane, k = 21 needs 8, k = 22 is out of reach"}}


@check("blind pencil records: kernel PASS, total_rank 4k, c_scale 1, 0 mismatches, bijection",
       "T1", quick=True)
def q_pencil_records() -> dict:
    rows, ok = [], True
    for tag in INCID_OLD + INCID_NEW:
        rec = load(f"{tag}_w3e_pencil")
        k = int(load(tag)["meta"]["planes"])
        ker = rec.get("kernel") or {}
        sc = rec.get("score") or {}
        good = (rec["status"] == "solved" and rec["nprime_dim"] == k
                and ker.get("status") == "PASS" and ker.get("total_rank") == 4 * k
                and ker.get("c_scale") == 1 and ker.get("r12_mismatches") == 0
                and sc.get("matched") == k and sc.get("bijection") is True)
        rows.append({"fixture": tag, "rank": rec["hessian_rank"], "nprime_dim": rec["nprime_dim"],
                     "block_dims": sorted(set(rec["block_dims"])), "kernel": ker,
                     "matched": sc.get("matched"), "seconds": rec.get("wall_seconds"),
                     "ok": bool(good)})
        ok = ok and good
    return {"ok": ok, "detail": rows}


@check("recorded k = 21 solution: recovered triples cut planes inside X and match planted ideals",
       "T1", quick=True)
def q_replay() -> dict:
    inst = load("inc21_bilin8")
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    rec = load("inc21_bilin8_w3e_pencil")
    planted = [row_space(ideal_degree_part([from_json_poly(g) for g in at["gens"]], 6, p), p)
               for at in inst["hidden"]["atoms"]]
    rows, ok = [], True
    for gl in rec["recovered_generators"][:3]:
        gs = [from_json_poly(g) for g in gl]
        at = atom_from_generators(F, gs, p)
        I6 = row_space(ideal_degree_part(gs, 6, p), p)
        hit = next((j for j, B in enumerate(planted) if B.shape == I6.shape
                    and rank_mod(np.vstack([I6, B]), p) == I6.shape[0]), -1)
        rows.append({"koszul": at is not None, "planted_match": hit})
        ok = ok and at is not None and hit >= 0
    return {"ok": ok, "detail": rows}


@check("non additive k = 22 fixtures: pencil split absent, degree 1 tensor solves blind", "T1",
       quick=True)
def q_deg1_records() -> dict:
    rows, ok = [], True
    split = load("inc22_alpha_w3e_pencil")
    for tag in INCID_NONADD:
        rec = load(f"{tag}_w3e_deg1_g40")
        ker = rec.get("kernel") or {}
        f = rec.get("filter") or {}
        good = (rec["status"] == "solved" and ker.get("status") == "PASS"
                and ker.get("total_rank") == 88 and ker.get("c_scale") == 1
                and ker.get("r12_mismatches") == 0 and f.get("kernel_dim") == 22
                and rec["score"].get("bijection") is True)
        rows.append({"fixture": tag, "rank": rec.get("hessian_rank"),
                     "nprime_dim": rec.get("nprime_dim"), "filter_kernel_dim": f.get("kernel_dim"),
                     "unknowns": f.get("unknowns"), "kernel": ker,
                     "matched": rec["score"].get("matched"), "ok": bool(good)})
        ok = ok and good
    ok = ok and split["status"] == "pencil_failed" and split["nprime_dim"] == 22
    return {"ok": ok, "detail": {"deg1": rows, "pencil_on_inc22_alpha": {
        "status": split["status"], "nprime_dim": split["nprime_dim"],
        "eigenvalues_found": [t.get("eigenvalues") for t in split.get("pencil_tries", [])]}}}


@check("alpha plane dependency law: node condition rank 6 s - 20 for s >= 8", "T1", quick=True)
def q_alpha_law() -> dict:
    blob = load("w3e_alpha_waste")
    rows, ok = [], True
    for tag, lst in blob.items():
        for r in lst:
            if not r["subset"].startswith("alpha_"):
                continue
            s = r["planes"]
            pred = min(s * (s - 1) // 2, 6 * s - 20)
            good = r["node_rank_measured"] == pred
            rows.append({"fixture": tag, "s": s, "rank": r["rank"], "node_rank": r["node_rank_measured"],
                         "predicted": pred, "ok": bool(good)})
            ok = ok and good
        allr = next(r for r in lst if r["subset"] == "all")
        rows.append({"fixture": tag, "all_planes_rank": allr["rank"]})
    return {"ok": ok, "detail": rows}


@check("k = 23 alpha configuration forces the quadric into every sextic", "T1", quick=True)
def q_inc23() -> dict:
    r = load("w3e_inc23_obstruction")
    ok = (r["C6_inside_q_S4"] and r["measured_codim"] < r["predicted_codim"]
          and r["quadric_conditions_alpha"] + r["quadric_conditions_rulings"] > r["h0_OQ6"])
    return {"ok": bool(ok), "detail": r}


@check("phase transition law on every recorded kernel: dim(K_j R_6) = 426 j - C(j, 2)", "T1",
       quick=True)
def q_phase_law() -> dict:
    """Rank after j generic elements of Ann(P)_6 equals min(426 j - C(j, 2), 1751 - k)."""
    rows, ok = [], True
    law = load("w3e_phase_law")
    for tag, r in law.items():
        k = r["atoms"]
        prog = r["rank_progress"]
        pred = [min(426 * j - j * (j - 1) // 2, 1751 - k) for j in range(1, len(prog) + 1)]
        good = prog == pred and r["nprime_dim"] == k
        rows.append({"fixture": tag, "atoms": k, "d_K": r["d_K"], "progress": prog,
                     "nprime_dim": r["nprime_dim"], "ok": bool(good)})
        ok = ok and good
    cl = load("inc20_bilin_w3e_cliff")
    for j, r in sorted(cl.items()):
        jj = int(j)
        pred = [min(426 * i - i * (i - 1) // 2, 1731) for i in range(1, jj + 1)]
        good = r["rank_progress"][:jj] == pred and r["nprime_dim"] == 1751 - pred[-1]
        rows.append({"cliff_j": jj, "progress": r["rank_progress"], "nprime_dim": r["nprime_dim"],
                     "ok": bool(good)})
        ok = ok and good
    return {"ok": ok and len(law) >= 8, "detail": rows}


@check("the cliff: dim N' = 20, 53, 476 at j = 5, 4, 3; pencil and filter behaviour", "T1",
       quick=True)
def q_cliff() -> dict:
    cl = load("inc20_bilin_w3e_cliff")
    r5, r4, r3 = cl["5"], cl["4"], cl["3"]
    f4 = r4.get("filter") or {}
    f3 = r3.get("filter") or {}
    ok = (r5["nprime_dim"] == 20 and r5["pencil_status"] == "ok"
          and r4["nprime_dim"] == 53 == r4["count_lower_bound"]
          and r4["pencil_status"] == "no_clean_split"
          and f4.get("status") == "solved" and (f4.get("kernel") or {}).get("status") == "PASS"
          and f4.get("matched") == 20
          and r3["nprime_dim"] == 476 == r3["count_lower_bound"]
          and r3["pencil_status"] == "no_clean_split"
          and f3.get("status") == "kernel_swamped"
          and (f3.get("filter") or {}).get("kernel_dim", 0) >= r3["refined_kernel_lower_bound"]
          == 4 * 476 - (1686 - 3 * 246) == 956)
    return {"ok": bool(ok), "detail": {
        "j5": {"nprime": r5["nprime_dim"], "pencil": r5["pencil_status"]},
        "j4": {"nprime": r4["nprime_dim"], "pencil": r4["pencil_status"], "filter": f4},
        "j3": {"nprime": r3["nprime_dim"], "pencil": r3["pencil_status"], "filter": f3}}}


@check("rank filter inside N'(K_4): 422 generic, 380 on the atom span, 19 on single atoms", "T1",
       quick=True)
def q_rank_filter() -> dict:
    r = load("inc20_bilin_w3e_cliff_rankfilter")
    ok = (r["nprime_dim"] == 53 and r["rank_H_P"] == 380
          and all(x == 422 for x in r["random_in_nprime"])
          and all(x == 380 for x in r["random_in_atom_span"])
          and all(x == 19 for x in r["single_atom_classes"])
          and r["filter"]["kernel_dim"] == 20 and r["filter"]["unverified"] == 0)
    return {"ok": bool(ok), "detail": r}


@check("LLL fixture: F in every atom ideal exactly over Q, outside the product part, 35 bits",
       "T1", quick=True)
def q_lll_fixture() -> dict:
    from lattice122 import product_part
    from qq import zadd, zclean, zfrom_json, zmod, zmul
    inst = load("qk122_lll")
    F = zfrom_json(inst["blind"]["F_Z"])
    rows, ok = [], True
    for at in inst["hidden"]["atoms"]:
        u = [zfrom_json(f) for f in at["u"]]
        g = [zfrom_json(f) for f in at["g"]]
        acc: dict = {}
        for a, b in zip(u, g):
            acc = zadd(acc, zmul(a, b))
        exact = zclean(acc) == zclean(F)
        rows.append({"F_equals_sum_u_g_over_Q": bool(exact),
                     "u_degrees": [max(sum(m) for m in f) for f in u]})
        ok = ok and exact
    atoms = [[zfrom_json(f) for f in at["u"]] for at in inst["hidden"]["atoms"]]
    prod = product_part(atoms)
    p = 251
    mons = monomials(6)
    PP = np.array([[int(zmod(f, p).get(m, 0)) for m in mons] for f in prod], dtype=np.int64)
    Fv = np.array([int(zmod(F, p).get(m, 0)) for m in mons], dtype=np.int64)
    outside = rank_mod(np.vstack([PP, Fv]), p) > rank_mod(PP, p)
    m = inst["meta"]
    ok = ok and outside and m["F_coeff_bits"] <= 40 and m["rref_height_bits"] > 600
    return {"ok": bool(ok), "detail": {"atoms": rows, "F_outside_product_part": bool(outside),
            "F_coeff_bits": m["F_coeff_bits"], "rref_height_bits": m["rref_height_bits"],
            "lll_max_entries_product_part": m["lll_max_entries"][:16],
            "lll_max_entries_rest": m["lll_max_entries"][16:]}}


@check("blind exact Q lift of the five (1,2,2) atoms: A B = B A = F I_4, exact weights", "T1",
       quick=True)
def q_qlift() -> dict:
    rep = load("qk122_lll_w3e_qlift")
    inst = load("qk122_lll")
    ka = rep.get("kernel_acceptance") or {}
    ok = (rep.get("status") == "ok" and rep.get("mf_identity_over_Q") is True
          and rep.get("class_identity_over_Q") is True
          and rep.get("check_prime_agrees_all") is True
          and rep.get("weights_equal_planted") is True
          and rep.get("recovered_nets_equal_planted_as_sets") is True
          and all(v.get("status") == "PASS" for v in ka.values()))
    return {"ok": bool(ok), "detail": {k: rep.get(k) for k in (
        "status", "primes", "check_prime", "check_prime_agrees_all", "mf_identity_over_Q",
        "weights_over_Q", "weights_equal_planted", "class_identity_over_Q",
        "kernel_acceptance", "recovered_nets_equal_planted_as_sets", "wall_seconds")},
        "planted_weights": inst["hidden"]["weights"]}


@check("Pfaffian atom: N N^# = N^# N = F I_6 rebuilt from M and F, entries in degrees 1..5",
       "T1", quick=True)
def q_pfaffian_mf() -> dict:
    from hlib import check_mf
    from pfaff import border, mf_entry_degrees, pfaffian_mf
    rows, ok = [], True
    for tag in ("pfaff_single", "pfaff_plane"):
        inst = load(tag)
        p = inst["blind"]["p"]
        F = from_json_poly(inst["blind"]["F1"])
        M = [[from_json_poly(f) for f in row] for row in inst["hidden"]["M"]]
        N = border(M, F, p)
        A, B = pfaffian_mf(N, p)
        good = check_mf(A, B, F, p) and set(mf_entry_degrees(A, B)) <= {1, 2, 3, 4, 5}
        m = inst["meta"]
        rows.append({"fixture": tag, "mf_identity": bool(good),
                     "entry_degrees": mf_entry_degrees(A, B), "codim_IZ6": m["codim_IZ6_pfaffian"],
                     "single_atom_ranks": m["single_atom_ranks"], "target_rank": m["hessian_rank"],
                     "containment": m["containment"]})
        ok = ok and good and m["containment"]["I_Z6_inside_Ann6"]
    s = load("pfaff_single")["meta"]
    ok = ok and s["codim_IZ6_pfaffian"] == 106 and s["single_atom_ranks"] == [71]
    return {"ok": bool(ok), "detail": rows}


@check("Pfaffian blind two atom pencil: plane block and Pfaffian block, kernel PASS", "T1",
       quick=True)
def q_pfaffian_blind() -> dict:
    rec = load("pfaff_plane_w3e_pencil")
    ker = rec.get("kernel") or {}
    kinds = [a.get("kind", "ci") for a in rec.get("atoms", [])]
    ok = (rec["status"] == "solved" and ker.get("status") == "PASS"
          and ker.get("total_rank") == 10 and ker.get("c_scale") == 1
          and ker.get("r12_mismatches") == 0 and sorted(kinds) == ["ci", "pfaffian"]
          and rec["nprime_dim"] == 2 and rec["score"].get("bijection") is True)
    return {"ok": bool(ok), "detail": {"block_dims": rec.get("block_dims"), "kinds": kinds,
                                       "kernel": ker, "nprime_dim": rec.get("nprime_dim"),
                                       "score": rec.get("score")}}


@check("graded Pfaffian family: every measured ratio is below the plane ratio 19/28", "T1",
       quick=True)
def q_pfaffian_graded() -> dict:
    blob = load("w3e_pfaffian_graded")
    rows = [{"generators": r["generator_degrees"], "codim": r["codim_IZ6"],
             "rank": r["hessian_rank"], "ratio": r["ratio"],
             "containment": r["containment"]["I_Z6_inside_Ann6"]}
            for r in blob.values() if "hessian_rank" in r]
    rows.sort(key=lambda r: r["codim"])
    lin = load("pfaff_single")["meta"]
    ok = (len(rows) >= 5 and all(r["ratio"] < 19 / 28 for r in rows)
          and all(r["containment"] for r in rows)
          and all(r["ratio"] <= lin["pfaffian_ratio"] for r in rows))
    return {"ok": bool(ok), "detail": {"plane_ratio": round(19 / 28, 4),
                                       "linear_pfaffian_ratio": lin["pfaffian_ratio"], "graded": rows}}


@check("complete intersection contributions: Hilbert series of the 6 generator CI, and the measured "
       "Hessian ranks 141, 92, 19", "T1", quick=True)
def q_ci_series() -> dict:
    def series(degs):
        poly = np.array([1], dtype=np.int64)
        for d in list(degs) + [6 - d for d in degs]:
            poly = np.convolve(poly, np.ones(d, dtype=np.int64))
        return int(poly[6])
    from ratio import ci_hilbert
    rows = []
    for degs in ([1, 1, 1], [1, 1, 2], [1, 2, 2], [2, 2, 2], [2, 2, 3], [3, 3, 3], [1, 1, 4],
                 [2, 2, 4], [1, 1, 5]):
        h6 = ci_hilbert(degs, 6)
        old = h6 - sum(ci_hilbert(degs, d) for d in degs)
        new = series(degs)
        rows.append({"profile": degs, "H_Z(6)": h6, "w3c_formula": old, "hilbert_series": new,
                     "ratio": round(new / h6, 4)})
    fixed = {tuple(r["profile"]): r for r in rows}
    measured = load("w3e_ci_rank_check")
    for key, rec in measured.items():
        prof = tuple(int(c) for c in key)
        fixed[prof]["measured_hessian_rank"] = rec["hessian_rank"]
    ok_meas = all(fixed[tuple(int(c) for c in key)]["hilbert_series"] == rec["hessian_rank"]
                  for key, rec in measured.items()) and len(measured) == 3
    ok = (ok_meas and fixed[(3, 3, 3)]["hilbert_series"] == 141
          and fixed[(2, 2, 4)]["hilbert_series"] == 92
          and fixed[(1, 1, 5)]["hilbert_series"] == 19
          and all(r["ratio"] <= fixed[(1, 1, 1)]["ratio"] for r in rows)
          and all(r["w3c_formula"] == r["hilbert_series"] for r in rows
                  if max(a + b for i, a in enumerate(r["profile"])
                         for b in r["profile"][i + 1:]) < 6))
    return {"ok": bool(ok), "detail": rows}


# ------------------------------------------------------------------ planted faults
@check("planted fault: a corrupted recovered plane generator loses its Koszul factorization",
       "T1", quick=True)
def q_fault_plane() -> dict:
    inst = load("inc21_bilin8")
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    gl = [from_json_poly(g) for g in load("inc21_bilin8_w3e_pencil")["recovered_generators"][0]]
    bad = [dict(g) for g in gl]
    key = sorted(bad[0])[0]
    bad[0][key] = (bad[0][key] + 1) % p
    clean, broken = atom_from_generators(F, gl, p), atom_from_generators(F, bad, p)
    return {"ok": bool(clean is not None and broken is None),
            "detail": {"clean": clean is not None, "corrupted": broken is not None}}


@check("planted fault: one corrupted border entry of N breaks N N^# = F I_6", "T1", quick=True)
def q_fault_pfaffian() -> dict:
    from hlib import check_mf, padd
    from pfaff import border, pf_adjugate6
    inst = load("pfaff_single")
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    M = [[from_json_poly(f) for f in row] for row in inst["hidden"]["M"]]
    N = border(M, F, p)
    N2 = [[dict(f) for f in row] for row in N]
    N2[0][5] = padd(N2[0][5], {(4, 0, 0, 0, 0, 0): 1}, p)
    N2[5][0] = padd(N2[5][0], {(4, 0, 0, 0, 0, 0): p - 1}, p)
    return {"ok": bool(check_mf(N, pf_adjugate6(N, p), F, p)
                       and not check_mf(N2, pf_adjugate6(N2, p), F, p)),
            "detail": "the skew structure is kept, only one border quartic moves"}


@check("planted fault: F + x_0^6 leaves the atom ideal over Q, and a shifted weight breaks the "
       "exact class identity", "T1", quick=True)
def q_fault_lattice() -> dict:
    from gen_k122q import partner_exact_adaptive
    from qq import zadd, zclean, zfrom_json, zscale
    inst = load("qk122_lll")
    F = zfrom_json(inst["blind"]["F_Z"])
    Pt = zfrom_json(inst["blind"]["P_target_Z"])
    u = [zfrom_json(f) for f in inst["hidden"]["atoms"][0]["u"]]
    Fbad = zadd(F, {(6, 0, 0, 0, 0, 0): 1})
    g_bad = partner_exact_adaptive(u, Fbad, start=2)
    Js = [zfrom_json(a["J"]) for a in inst["hidden"]["atoms"]]
    w = list(inst["hidden"]["weights"])
    acc: dict = {}
    for J, wa in zip(Js, w):
        acc = zadd(acc, zscale(J, -wa))
    w2 = list(w)
    w2[0] += 1
    acc2: dict = {}
    for J, wa in zip(Js, w2):
        acc2 = zadd(acc2, zscale(J, -wa))
    ok = g_bad is None and zclean(acc) == zclean(Pt) and zclean(acc2) != zclean(Pt)
    return {"ok": bool(ok), "detail": {"perturbed_F_in_ideal": g_bad is not None,
                                       "planted_identity": zclean(acc) == zclean(Pt),
                                       "shifted_weight_identity": zclean(acc2) == zclean(Pt)}}


@check("planted fault: moving one plane off its node changes the recomputed incidence count",
       "T1", quick=True)
def q_fault_incidence() -> dict:
    from planegeo import incidence_graph
    inst = load("inc20_bilin")
    Rs = [np.array(R, dtype=np.int64) for R in inst["hidden"]["plane_rowspaces"]]
    _, nodes, _ = incidence_graph(Rs)
    R2 = [R.copy() for R in Rs]
    R2[-1][2] = (R2[-1][2] + np.eye(6, dtype=np.int64)[5] * 7) % 251
    _, nodes2, _ = incidence_graph(R2)
    return {"ok": bool(len(nodes) == inst["meta"]["incidences"] and len(nodes2) < len(nodes)),
            "detail": {"recorded": inst["meta"]["incidences"], "recomputed": len(nodes),
                       "after_moving_one_plane": len(nodes2)}}


# =======================================================================================
# full checks: everything re-derived from the blind inputs
# =======================================================================================
@check("blind pencil from (F, P_target) on k = 17, 18, 19, 20, 21, fresh scratch", "T1")
def f_pencil() -> dict:
    from w3d import score_against_hidden
    from w3e import solve_pencil
    rows, ok = [], True
    for tag in INCID_OLD + INCID_NEW:
        inst = load(tag)
        b = inst["blind"]
        k = int(inst["meta"]["planes"])
        out = solve_pencil(b["F1"], b["P_target"], b["p"], fresh(SCRATCH / f"{tag}.ann12"),
                           verbose=False, cid=f"verify_{tag}")
        sc = score_against_hidden(out, inst, b["p"])
        ker = out.get("kernel") or {}
        good = (out["status"] == "solved" and ker.get("total_rank") == 4 * k
                and ker.get("r12_mismatches") == 0 and ker.get("c_scale") == 1
                and sc.get("bijection") is True)
        rows.append({"fixture": tag, "status": out["status"], "nprime_dim": out.get("nprime_dim"),
                     "kernel": ker, "matched": sc.get("matched"), "ok": bool(good)})
        ok = ok and good
    return {"ok": ok, "detail": rows}


@check("degree 1 annihilator tensor from (F, P_target) on both k = 22 fixtures, fresh scratch",
       "T1")
def f_deg1() -> dict:
    from w3d import score_against_hidden
    from w3e import solve_deg1_blind
    rows, ok = [], True
    for tag in INCID_NONADD:
        inst = load(tag)
        b = inst["blind"]
        out = solve_deg1_blind(b["F1"], b["P_target"], b["p"], fresh(SCRATCH / f"{tag}.deg1"),
                               verbose=False, cid=f"verify_deg1_{tag}")
        sc = score_against_hidden(out, inst, b["p"]) if "_gens" in out else {}
        ker = out.get("kernel") or {}
        good = out["status"] == "solved" and ker.get("total_rank") == 88 and sc.get("bijection")
        rows.append({"fixture": tag, "status": out["status"], "kernel": ker,
                     "filter": out.get("filter"), "matched": sc.get("matched"), "ok": bool(good)})
        ok = ok and bool(good)
    return {"ok": ok, "detail": rows}


@check("phase transition probe on inc20_bilin at j = 5, 4, 3, fresh scratch", "T1")
def f_cliff() -> dict:
    import run_cliff_w3e as rc
    rc.SCRATCH = SCRATCH
    rows = {}
    for j in (5, 4, 3):
        for suffix in ("", ".key"):
            q = SCRATCH / f"inc20_bilin.cliff.g{j}.ann12{suffix}"
            if q.exists():
                q.unlink()
        rows[j] = rc.probe("inc20_bilin", j)
    ok = (rows[5]["nprime_dim"] == 20 and rows[5]["pencil_status"] == "ok"
          and rows[4]["nprime_dim"] == 53 and rows[4]["pencil_status"] != "ok"
          and rows[4]["filter"]["status"] == "solved"
          and rows[3]["nprime_dim"] == 476 and rows[3]["filter"]["status"] == "kernel_swamped"
          and rows[3]["filter"]["filter"]["kernel_dim"] >= 956)
    return {"ok": bool(ok), "detail": rows}


@check("every new fixture: smooth X and the recorded Hessian rank, recomputed", "T1")
def f_fixtures() -> dict:
    rows, ok = [], True
    for tag in INCID_NEW + INCID_NONADD + ["pfaff_single", "pfaff_plane"]:
        inst = load(tag)
        b = inst["blind"]
        sm = bool(run_hlab("tower", b["p"], {"F_monomials": b["F1"]}).get("smooth"))
        rk = run_hlab("hker", b["p"], {"F_monomials": b["F1"],
                                       "P_list": [b["P_target"]]})["results"][0]["rank"]
        good = sm and rk == inst["meta"]["hessian_rank"]
        rows.append({"fixture": tag, "smooth": sm, "rank": rk,
                     "recorded": inst["meta"]["hessian_rank"], "ok": bool(good)})
        ok = ok and good
    return {"ok": ok, "detail": rows}


@check("LLL fixture re-derived: C_6 over Q, saturation, LLL, same short vector", "T1")
def f_lll() -> dict:
    from gen_k122q import draw_atoms
    from lattice122 import c6_rational, lll_reduce, saturate
    inst = load("qk122_lll")
    atoms = draw_atoms(inst["meta"]["seed"])
    rec, used, fresh_p = c6_rational(atoms, start=40, step=4, log=lambda s: None)
    sat, info = saturate(rec)
    red = lll_reduce(sat)
    red.sort(key=lambda r: sum(x * x for x in r))
    maxes = [max(abs(x) for x in r) for r in red]
    F = {tuple(t[:6]): int(t[6]) for t in inst["blind"]["F_Z"]}
    mons = monomials(6)
    target = [F.get(m, 0) for m in mons]
    i = inst["meta"]["chosen_lll_index"]
    same = red[i] == target or red[i] == [-x for x in target]
    ok = same and maxes == inst["meta"]["lll_max_entries"]
    return {"ok": bool(ok), "detail": {"primes": len(used), "saturation": info,
                                       "same_vector": bool(same), "max_entries": maxes}}


@check("blind exact Q lift re-run from the integral (F, P_target)", "T1")
def f_qlift() -> dict:
    from qlift122 import lift
    from qq import zfrom_json
    inst = load("qk122_lll")
    F = zfrom_json(inst["blind"]["F_Z"])
    Pt = zfrom_json(inst["blind"]["P_target_Z"])
    d = SCRATCH / "qlift"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    from qq import zto_json
    rep = lift(F, Pt, 5, str(d), log=lambda s: None)
    atoms = rep.pop("_atoms", [])
    # the lift orders atoms by their rational linear form, so compare through the correspondence
    got = [json.dumps([zto_json(f) for f in a["u"]]) for a in atoms]
    hid = [json.dumps(at["u"]) for at in inst["hidden"]["atoms"]]
    perm = [hid.index(g) if g in hid else -1 for g in got]
    planted = [str(inst["hidden"]["weights"][j]) if j >= 0 else None for j in perm]
    ok = (rep.get("status") == "ok" and rep.get("class_identity_over_Q") is True
          and rep.get("mf_identity_over_Q") is True and sorted(got) == sorted(hid)
          and rep.get("weights_over_Q") == planted and rep.get("check_prime_agrees_all") is True)
    det = {k: rep.get(k) for k in ("status", "weights_over_Q", "class_identity_over_Q",
                                   "mf_identity_over_Q", "check_prime_agrees_all", "seconds")}
    det.update({"permutation_recovered_to_planted": perm, "planted_in_that_order": planted})
    return {"ok": bool(ok), "detail": det}


@check("Pfaffian plus plane: blind pencil from (F, P_target), fresh scratch", "T1")
def f_pfaffian_blind() -> dict:
    from w3d import score_against_hidden
    from w3e import solve_pencil
    inst = load("pfaff_plane")
    b = inst["blind"]
    out = solve_pencil(b["F1"], b["P_target"], b["p"], fresh(SCRATCH / "pfaff_plane.ann12"),
                       verbose=False, cid="verify_pfaff_plane")
    sc = score_against_hidden(out, inst, b["p"])
    ker = out.get("kernel") or {}
    ok = out["status"] == "solved" and ker.get("total_rank") == 10 and sc.get("bijection")
    return {"ok": bool(ok), "detail": {"status": out["status"], "kernel": ker,
                                       "block_dims": out.get("block_dims"), "score": sc}}


@check("alpha plane dependency law re-measured by sub-target Hessian ranks", "T1")
def f_alpha() -> dict:
    import subprocess
    subprocess.run([sys.executable, "-B", str(ROOT / "scripts" / "alpha_waste.py"),
                    "inc22_alpha", "inc22b_alpha"], check=True, capture_output=True)
    return q_alpha_law()


@check("negative control: the pencil refuses a random degree 12 target on inc20_bilin", "T2")
def f_random_target() -> dict:
    from w3e import solve_pencil
    inst = load("inc20_bilin")
    p = inst["blind"]["p"]
    rng = random.Random(4242)
    fake = [[*m, rng.randrange(1, p)] for m in rng.sample(monomials(12), 300)]
    out = solve_pencil(inst["blind"]["F1"], fake, p, fresh(SCRATCH / "randomP.ann12"),
                       verbose=False, run_kernel=False, cid="verify_randomP")
    return {"ok": out["status"] != "solved" and out["status"] != "solved_no_kernel",
            "detail": {"status": out["status"], "hessian_rank": out.get("hessian_rank"),
                       "nprime_dim": out.get("nprime_dim")}}


# =======================================================================================
def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:16]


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
    print(f"verify_wave3e_multiatom_and_qlift: {'--full' if full else '--quick'}, "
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
        failed += 0 if res.get("ok") else 1
        print(f"  [{c['tag']}] {status} ({dt} s)  {c['name']}", flush=True)
        if not res.get("ok"):
            print(f"        detail: {json.dumps(res.get('detail'), default=str)[:700]}", flush=True)
        results.append({"name": c["name"], "tag": c["tag"], "quick": c["quick"],
                        "ok": bool(res.get("ok")), "seconds": dt, "detail": res.get("detail")})
    total = round(time.time() - t0, 1)
    print(f"{len(todo) - failed} / {len(todo)} checks passed in {total} s", flush=True)
    out = {"mode": "full" if full else "quick", "checks": len(todo),
           "passed": len(todo) - failed, "seconds": total,
           "tags": sorted({c["tag"] for c in todo}), "results": results,
           "data_sha256_16": {p.name: sha(p) for p in sorted(DATA.glob("*.json"))}}
    (ROOT / "receipts").mkdir(exist_ok=True)
    name = "verify_full_last_run.json" if full else "verify_quick_last_run.json"
    (ROOT / "receipts" / name).write_text(json.dumps(out, default=str, indent=1))
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
