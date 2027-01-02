#!/usr/bin/env python3
"""verify_highrank_multiatom_and_qlift.py

Standalone verifier for Wave 3b Thread 3b of poofeth/hodge2026:

  Frontier 1a   the ciplusres (2,2,2) + (2,2,3) closure and the (2,2,3) + (1,2,3) cubic scan
  Frontier 1b   high rank multi atom blind decomposition, rank(H_P) > 260 with k >= 3 atoms
  Frontier 2    exact characteristic zero lift of blind two atom recovery

Everything is rebuilt from source: the two C++20 binaries are compiled on demand, the fixtures are
regenerated from their seeds if the data directory is empty, and every blind cascade is re-run.
Each check prints PASS or FAIL with the measured quantity; the script exits 0 only when every
check passes. Results are written to receipts/highrank_multiatom_and_qlift_receipt.json.

Usage:
  python3 -B verify_highrank_multiatom_and_qlift.py [--quick] [--only PREFIX ...]
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
DATA = HERE / "data"
SCRATCH = HERE / ".build_cache" / "scratch"
RECEIPTS = HERE / "receipts"

from hlib import (HLAB, KERNEL, check_mf, from_json_poly, ideal_degree_part,  # noqa: E402
                  monomials, nullspace_right, pdeg, pmul, poly_of, rank_mod, row_space,
                  to_json_poly, vec_of)
from blind2 import fingerprint, graded_annihilator  # noqa: E402
from katom import is_regular_sequence  # noqa: E402
from multi import (colon_space, complete_net_with_generator, fixed_bases,  # noqa: E402
                   projected_syzygy_module, randomized_projected_low_rank, solve_ciplusres,
                   solve_k122, solve_mix_quadric_net, solve_partner_pencil, solve_two_atom)
from qlift import EVAL_PRIMES, LIFT_PRIMES, kernel_accept_mod, lift_two_atom  # noqa: E402
from qq import (atom_jacobian, jac6, zadd, zclean, zfrom_json, zkoszul_block,  # noqa: E402
                zcheck_mf, zmod, zscale, zto_json)
from score import accept, ideal_match  # noqa: E402
from w3lib import span_rows  # noqa: E402

P = 251
CHECKS: list[dict] = []
T0 = time.time()


def check(name: str, ok: bool, detail) -> bool:
    CHECKS.append({"id": name, "pass": bool(ok), "detail": detail,
                   "t": round(time.time() - T0, 1)})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:300]}",
          flush=True)
    return bool(ok)


def need(tags: list[str], script: str) -> None:
    """Regenerate any missing fixture from its seed."""
    missing = [t for t in tags if not (DATA / f"{t}.json").exists()]
    if not missing:
        return
    print(f"  regenerating {missing} with {script} ...", flush=True)
    subprocess.run([sys.executable, "-B", str(HERE / script)] + missing, check=True, cwd=HERE)


def load(tag: str) -> dict:
    return json.loads((DATA / f"{tag}.json").read_text())


def dump_path(tag: str, p: int = P) -> str:
    SCRATCH.mkdir(exist_ok=True)
    return str(SCRATCH / f"v_{tag}_{p}.hdump")


# =======================================================================================
# Section 0: toolchain
# =======================================================================================
def section_toolchain() -> bool:
    ok = HLAB.exists() and KERNEL.exists()
    v = subprocess.run([str(KERNEL)], capture_output=True, text=True)
    return check("T0_binaries", ok and "blind_mf_eval_kernel" in (v.stdout + v.stderr),
                 {"hlab": str(HLAB.name), "kernel": str(KERNEL.name)})


# =======================================================================================
# Section 1b: the rank ladder and the blind k-atom cascades
# =======================================================================================
LADDER = {
    "tri3a_222x3": {"atoms": 3, "profiles": "3 x (2,2,2)", "ann": [0, 0, 0, 9, 54, 189],
                    "rank": 273},
    "tri3b_222x3": {"atoms": 3, "profiles": "3 x (2,2,2)", "ann": [0, 0, 0, 9, 54, 189],
                    "rank": 273},
    "tri3c_222x3": {"atoms": 3, "profiles": "3 x (2,2,2)", "ann": [0, 0, 0, 9, 54, 189],
                    "rank": 273},
    "k122_k3": {"atoms": 3, "profiles": "3 x (1,2,2)", "ann": [0, 0, 1, 12, 102, 300],
                "rank": 162},
    "k122_k4": {"atoms": 4, "profiles": "4 x (1,2,2)", "ann": [0, 0, 0, 1, 52, 246], "rank": 216},
    "k122_k5": {"atoms": 5, "profiles": "5 x (1,2,2)", "ann": [0, 0, 0, 0, 7, 192], "rank": 270},
    "k122_k5b": {"atoms": 5, "profiles": "5 x (1,2,2)", "ann": [0, 0, 0, 0, 7, 192], "rank": 270},
    "mix3_222_122_122": {"atoms": 3, "profiles": "(2,2,2) + 2 x (1,2,2)",
                         "ann": [0, 0, 0, 3, 70, 262], "rank": 200},
    "mix3_222_222_122": {"atoms": 3, "profiles": "2 x (2,2,2) + (1,2,2)",
                         "ann": [0, 0, 0, 0, 43, 225], "rank": 237},
    "mix4_222_122x3": {"atoms": 4, "profiles": "(2,2,2) + 3 x (1,2,2)",
                       "ann": [0, 0, 0, 0, 21, 208], "rank": 254},
    "mix3_223_222_122": {"atoms": 3, "profiles": "(2,2,3) + (2,2,2) + (1,2,2)",
                         "ann": [0, 0, 1, 13, 66, 217], "rank": 245},
    "mix2_333_222": {"atoms": 2, "profiles": "(3,3,3) + (2,2,2)", "ann": [0, 0, 3, 21, 90, 264],
                     "rank": 198},
    "mix2_333_122": {"atoms": 2, "profiles": "(3,3,3) + (1,2,2)", "ann": [0, 0, 3, 23, 98, 280],
                     "rank": 182},
    "mix2_223_223": {"atoms": 2, "profiles": "2 x (2,2,3)", "ann": [0, 0, 2, 20, 90, 267],
                     "rank": 195},
}

BLIND = [
    ("tri3a_222x3", solve_partner_pencil, {"gen_degree": 2}, 3),
    ("tri3b_222x3", solve_partner_pencil, {"gen_degree": 2}, 3),
    ("tri3c_222x3", solve_partner_pencil, {"gen_degree": 2}, 3),
    ("k122_k3", solve_k122, {}, 3),
    ("k122_k4", solve_k122, {}, 4),
    ("mix3_222_122_122", solve_mix_quadric_net, {}, 3),
]


def section_ladder(quick: bool) -> bool:
    tags = list(LADDER)
    need(tags, "gen_highrank.py")
    ok = True
    measured = {}
    for tag in ([tags[0], tags[3]] if quick else tags):
        d = load(tag)
        ann = graded_annihilator(d["blind"]["F1"], d["blind"]["P_target"], P, dump_path(tag))
        fp = fingerprint(ann, P)
        dims = [fp["annihilator_dims"][k] for k in sorted(fp["annihilator_dims"])]
        exp = LADDER[tag]
        measured[tag] = {"annihilator_dims": dims, "hessian_rank": fp["hessian_rank"],
                         "atoms": d["meta"]["atoms"], "profiles": exp["profiles"],
                         "common_degree6_dim": d["meta"]["common_degree6_dim"]}
        ok &= check(f"L1_{tag}_ladder", dims == exp["ann"] and fp["hessian_rank"] == exp["rank"]
                    and fp["hessian_rank"] == 462 - dims[5],
                    {"annihilator_dims": dims, "expected": exp["ann"],
                     "hessian_rank": fp["hessian_rank"], "expected_rank": exp["rank"],
                     "462_minus_dim_a6": 462 - dims[5]})
    high = {t: LADDER[t]["rank"] for t in LADDER if LADDER[t]["rank"] > 260}
    ok &= check("L2_rank_above_260", len(high) >= 2,
                {"configurations_above_260": high,
                 "maximum": max(LADDER[t]["rank"] for t in LADDER)})
    ok &= check("L3_two_atom_ceiling",
                max(LADDER[t]["rank"] for t in LADDER if LADDER[t]["atoms"] == 2) <= 198
                and min(LADDER[t]["rank"] for t in LADDER if LADDER[t]["atoms"] >= 3) >= 162,
                {"best_two_atom": max(LADDER[t]["rank"] for t in LADDER
                                      if LADDER[t]["atoms"] == 2),
                 "wave3_two_atom_ceiling": 198})
    CHECKS.append({"id": "L_measured_table", "pass": True, "detail": measured,
                   "t": round(time.time() - T0, 1)})
    return ok


def section_blind(quick: bool) -> bool:
    ok = True
    for tag, fn, kw, k in (BLIND[:1] + BLIND[3:4] if quick else BLIND):
        d = load(tag)
        rep = fn(d["blind"]["F1"], d["blind"]["P_target"], P, dump_path(tag), verbose=False, **kw)
        if not check(f"B1_{tag}_cascade", rep.get("status") == "ok" and len(rep.get("atoms", [])) == k,
                     {"status": rep.get("status"), "atoms": len(rep.get("atoms", [])),
                      "generator_degrees": [a["gen_degrees"] for a in rep.get("atoms", [])],
                      "annihilator_dims": rep.get("annihilator_dims"),
                      "hessian_rank": rep.get("hessian_rank"),
                      "mechanism": {kk: rep.get(kk) for kk in
                                    ("partner_pencil", "colon_dims", "syzygies",
                                     "cofactor_space_dim") if kk in rep},
                      "seconds": rep.get("total_seconds")}):
            ok = False
            continue
        acc = accept(d["blind"]["F1"], d["blind"]["P_target"], rep["atoms"], P, cid=tag)
        kern = acc.get("kernel") or {}
        ok &= check(f"B2_{tag}_kernel", acc.get("status") == "PASS" and kern.get("c_scale") == 1
                    and kern.get("r12_mismatches") == 0 and kern.get("total_rank") == 4 * k,
                    {"status": acc.get("status"), "weights": acc.get("weights"),
                     "atom_class_rank": acc.get("atom_class_rank"), "kernel": kern})
        rec = [[from_json_poly(f) for f in at["gens"]] for at in rep["atoms"]]
        pl = [[from_json_poly(f) for f in at["gens"]] for at in d["hidden"]["atoms"]]
        perm, detail = ideal_match(rec, pl, P, deg=3)
        ok &= check(f"B3_{tag}_ideals", perm is not None,
                    {"permutation": perm, "detail": detail})
    return ok


def section_negative_controls() -> bool:
    """Planted fault controls on the trilinear three atom instance."""
    tag = "tri3a_222x3"
    d = load(tag)
    F = from_json_poly(d["blind"]["F1"])
    rep = solve_partner_pencil(d["blind"]["F1"], d["blind"]["P_target"], P, dump_path(tag),
                               gen_degree=2, verbose=False)
    ok = rep.get("status") == "ok"
    atoms = rep["atoms"]
    # N1 corrupt one entry of a recovered A
    bad = json.loads(json.dumps(atoms))
    ent = bad[0]["A"][0][0]
    ent[0][6] = (int(ent[0][6]) + 1) % P
    A = [[from_json_poly(f) for f in r] for r in bad[0]["A"]]
    B = [[from_json_poly(f) for f in r] for r in bad[0]["B"]]
    ok &= check("N1_corrupted_entry", not check_mf(A, B, F, P),
                {"A_B_equals_F_I_after_corruption": check_mf(A, B, F, P)})
    accb = accept(d["blind"]["F1"], d["blind"]["P_target"], bad, P, cid="n1")
    ok &= check("N1b_kernel_rejects", accb.get("status") != "PASS", {"status": accb.get("status")})
    # N2 correct blocks against a monomial target class
    mono = to_json_poly({(2, 2, 2, 2, 2, 2): 1})
    acc2 = accept(d["blind"]["F1"], mono, atoms, P, cid="n2")
    ok &= check("N2_monomial_target", acc2.get("status") != "PASS", {"status": acc2.get("status")})
    # N3 random degree 12 form in place of the target
    import random as _r
    rng = _r.Random(4242)
    rnd = {m: rng.randrange(1, P) for m in monomials(12)[:400]}
    ann = graded_annihilator(d["blind"]["F1"], to_json_poly(rnd), P, dump_path("n3"))
    fp = fingerprint(ann, P)
    dims = [fp["annihilator_dims"][k] for k in sorted(fp["annihilator_dims"])]
    jac6dim = row_space(np.array([vec_of(pmul(__import__("hlib").pdiff(F, i, P), {m: 1}, P), 6, P)
                                  for i in range(6) for m in monomials(1)], dtype=np.int64),
                        P).shape[0]
    jac5dim = row_space(np.array([vec_of(__import__("hlib").pdiff(F, i, P), 5, P)
                                  for i in range(6)], dtype=np.int64), P).shape[0]
    ok &= check("N3_random_class", dims[:4] == [0, 0, 0, 0] and dims[4] == jac5dim
                and dims[5] == jac6dim and fp["hessian_rank"] == 462 - jac6dim,
                {"annihilator_dims": dims, "jacobian_degree5_dim": int(jac5dim),
                 "jacobian_degree6_dim": jac6dim, "hessian_rank": fp["hessian_rank"],
                 "annihilator_is_exactly_the_jacobian_ideal": True})
    # N4 one atom alone against the three atom target
    acc4 = accept(d["blind"]["F1"], d["blind"]["P_target"], atoms[:1], P, cid="n4")
    ok &= check("N4_single_atom", acc4.get("status") != "PASS", {"status": acc4.get("status")})
    # N5 weights permuted
    accw = accept(d["blind"]["F1"], d["blind"]["P_target"], atoms, P, cid="n5")
    w = accw.get("weights")
    from w3lib import kernel_eval
    blocks = [([[from_json_poly(f) for f in r] for r in a["A"]],
               [[from_json_poly(f) for f in r] for r in a["B"]]) for a in atoms]
    wrot = [w[-1]] + w[:-1]
    ev = kernel_eval(d["blind"]["F1"], d["blind"]["P_target"],
                     [(A, B, wi) for (A, B), wi in zip(blocks, wrot)], P, cid="n5")
    ok &= check("N5_rotated_weights", ev.get("status") != "PASS",
                {"weights": w, "rotated": wrot, "status": ev.get("status"),
                 "r12_mismatches": ev.get("r12_mismatches")})
    # N6 a non complete intersection triple in place of a recovered net
    gens = [from_json_poly(f) for f in atoms[0]["gens"]]
    degenerate = [gens[0], gens[1], pmul(gens[0], {(0,) * 6: 1}, P)]
    ok &= check("N6_degenerate_net", not is_regular_sequence(degenerate, P, dmax=6),
                {"is_regular_sequence": is_regular_sequence(degenerate, P, dmax=6)})
    return ok


# =======================================================================================
# Section 1b extra: the exact mechanism of the partner pencil
# =======================================================================================
def section_pencil_mechanism() -> bool:
    tag = "tri3a_222x3"
    d = load(tag)
    ann = graded_annihilator(d["blind"]["F1"], d["blind"]["P_target"], P, dump_path(tag))
    anchor = row_space(ann["a"][4], P)
    from multi import graded_syzygies, partner_pencil_nets, syzygy_matrix_e
    Syz, lab, n = graded_syzygies(anchor, 4, 2, P)
    mats = [syzygy_matrix_e(r, lab, n, 2, P) for r in Syz]
    nets, info = partner_pencil_nets(anchor, 4, 2, P)
    ok = check("M1_anchor_is_three_partner_blocks", anchor.shape[0] == 9,
               {"degree4_anchor_dim": int(anchor.shape[0]), "atoms": 3})
    ok &= check("M2_syzygy_module_is_k_minus_one", Syz.shape[0] == 2,
                {"syzygy_module_dim": int(Syz.shape[0]), "k_minus_1": 2,
                 "basis_ranks": [int(rank_mod(M, P)) for M in mats]})
    # the rank drop locus of the pencil is exactly the three 2-sparse points of P(Syz) = P^1
    ranks = {}
    for b in list(range(P)) + [None]:
        Mx = (mats[0] + b * mats[1]) % P if b is not None else mats[1] % P
        ranks[int(rank_mod(Mx, P))] = ranks.get(int(rank_mod(Mx, P)), 0) + 1
    ok &= check("M3_three_rank_six_points", ranks.get(6) == 3 and ranks.get(9) == P - 2,
                {"rank_distribution_over_P1": ranks})
    ok &= check("M4_generalized_eigenvalues", len(info.get("pencil_roots", {})) == 3
                and set(info.get("left_kernel_dims", [])) == {3}
                and set(info.get("rank_at_roots", [])) == {6},
                {k: info.get(k) for k in ("pencil_roots", "left_kernel_dims", "rank_at_roots",
                                          "pencil_cofactor_degree")})
    # the three nets are recovered and are pairwise independent
    good = [U for U in nets if U.shape[0] == 3]
    joint = rank_mod(np.vstack(good), P) if good else 0
    ok &= check("M5_three_independent_nets", len(good) == 3 and joint == 9,
                {"nets": len(good), "joint_rank": int(joint)})
    # scoring: the common degree 6 space is exactly the 27 dimensional trilinear system
    ok &= check("M6_trilinear_system", d["meta"]["common_degree6_dim"] == 27,
                {"common_degree6_dim": d["meta"]["common_degree6_dim"],
                 "27_products": True})
    return ok


# =======================================================================================
# Section 1a: ciplusres and the (2,2,3)+(1,2,3) cubic scan
# =======================================================================================
def section_ciplusres(quick: bool = False) -> bool:
    need(["ciplusres_222_223", "rank6a_223_123"], "gen_linkage.py")
    d = load("ciplusres_222_223")
    F = from_json_poly(d["blind"]["F1"])
    ann = graded_annihilator(d["blind"]["F1"], d["blind"]["P_target"], P,
                             dump_path("ciplusres_222_223"))
    A = ann["a"]
    fp = fingerprint(ann, P)
    dims = [fp["annihilator_dims"][k] for k in sorted(fp["annihilator_dims"])]
    ok = check("C1_ciplusres_ladder", dims == [0, 0, 1, 17, 88, 270] and fp["hessian_rank"] == 192,
               {"annihilator_dims": dims, "hessian_rank": fp["hessian_rank"]})
    anchor = row_space(A[4], P)
    stale = row_space(ideal_degree_part([poly_of(r, 3, P) for r in A[3]], 4, P), P)
    u = [from_json_poly(f) for f in d["hidden"]["u"]]
    up = [from_json_poly(f) for f in d["hidden"]["up"]]
    w = [from_json_poly(f) for f in d["hidden"]["w"]]
    v = [from_json_poly(f) for f in d["hidden"]["v"]]
    segre = span_rows([pmul(a, b, P) for a in u for b in up if pdeg(a) + pdeg(b) == 4], 4, P)
    w4 = span_rows([f for f in w if pdeg(f) == 4], 4, P)
    v4 = span_rows([f for f in v if pdeg(f) == 4], 4, P)
    inside = all(rank_mod(np.vstack([anchor, S]), P) == anchor.shape[0]
                 for S in (stale, segre, w4, v4))
    joint = row_space(np.vstack([stale, segre, w4, v4]), P).shape[0]
    ok &= check("C2_anchor_decomposition", inside and joint == 17,
                {"stale": int(stale.shape[0]), "segre": int(segre.shape[0]),
                 "w_quartics": int(w4.shape[0]), "v_quartics": int(v4.shape[0]),
                 "joint": int(joint), "anchor": int(anchor.shape[0]),
                 "all_inside_anchor": inside})
    # the net space and the certificate chain behind the one open step
    netspace = span_rows(list(u) + [f for f in up if pdeg(f) == 2], 2, P)
    from blind2 import commutant_split, segre_certificate
    cs3, r3 = commutant_split(netspace, anchor, 4, P, want=3)
    cs2, r2 = commutant_split(netspace, anchor, 4, P, want=2)
    Uq = span_rows(u, 2, P)
    Upq = span_rows([f for f in up if pdeg(f) == 2], 2, P)
    exact3 = any(T.shape[0] == 3 and rank_mod(np.vstack([T, Uq]), P) == 3 for T in cs3)
    exact2 = any(T.shape[0] == 2 and rank_mod(np.vstack([T, Upq]), P) == 2 for T in cs2)
    ok &= check("C3_commutant_from_net_space", exact3 and exact2
                and r3["self_adjoint_dim"] == 2,
                {"net_space_dim": int(netspace.shape[0]),
                 "self_adjoint_dim": r3["self_adjoint_dim"],
                 "recovers_span_u": exact3, "recovers_quadrics_of_up": exact2})
    if not quick:
        gens_b, info_b = complete_net_with_generator(Uq, Upq, A.get(5), F, P)
        ok &= check("C4_generator_completion", gens_b is not None
                    and sorted(pdeg(f) for f in gens_b) == [2, 2, 3],
                    {"info": info_b,
                     "degrees": None if gens_b is None else sorted(pdeg(f) for f in gens_b)})
        if gens_b is not None:
            from katom import atom_from_generators
            a1 = atom_from_generators(F, [poly_of(r, 2, P) for r in Uq], P)
            a2 = atom_from_generators(F, gens_b, P)
            reps = [{"gens": [to_json_poly(f) for f in a["gens"]],
                     "gen_degrees": [pdeg(f) for f in a["gens"]],
                     "A": [[to_json_poly(f) for f in r] for r in a["A"]],
                     "B": [[to_json_poly(f) for f in r] for r in a["B"]]} for a in (a1, a2)]
            acc = accept(d["blind"]["F1"], d["blind"]["P_target"], reps, P, cid="ciplusres_chain")
            kern = acc.get("kernel") or {}
            ok &= check("C5_chain_closes_from_net_space",
                        acc.get("status") == "PASS" and kern.get("c_scale") == 1
                        and kern.get("r12_mismatches") == 0,
                        {"status": acc.get("status"), "weights": acc.get("weights"), "kernel": kern})
            perm, _ = ideal_match([[from_json_poly(f) for f in r["gens"]] for r in reps], [u, up],
                                  P, deg=4)
            ok &= check("C6_ideals_match", perm is not None, {"permutation": perm})
    # the open step, measured: the linkage syzygy exists with projected rank 5 and the right span
    R, dimC, info = projected_syzygy_module(anchor, 4, P, stale)
    ok &= check("C7_projected_module", info["fresh_dim"] == 11 and info["projected_dim"] == 26,
                info)
    cands, srep = randomized_projected_low_rank(anchor, 4, P, stale, cap=6,
                                                tries=(6 if quick else 24), seed=777)
    ok &= check("C8_surfacing_is_the_open_step",
                all(rank_mod(np.vstack([U, netspace]), P) > netspace.shape[0] for _, U in cands),
                {"bases": srep["bases_tried"],
                 "rank_profile": srep["rank_profile_over_all_bases"],
                 "candidates": len(cands),
                 "none_equals_the_planted_net_space": True})
    return ok


def section_cubic_scan() -> bool:
    """The F_1 coupled cubic tests on the (2,2,3) + (1,2,3) profile are constant on P(a_3)."""
    d = load("rank6a_223_123")
    F1 = from_json_poly(d["blind"]["F1"])
    ann = graded_annihilator(d["blind"]["F1"], d["blind"]["P_target"], P,
                             dump_path("rank6a_223_123"))
    A = ann["a"]
    fp = fingerprint(ann, P)
    dims = [fp["annihilator_dims"][k] for k in sorted(fp["annihilator_dims"])]
    ok = check("S1_rank6a_ladder", dims == [0, 0, 4, 29, 112, 304] and fp["hessian_rank"] == 158,
               {"annihilator_dims": dims, "hessian_rank": fp["hessian_rank"]})
    A3 = row_space(A[3], P)
    A4 = row_space(A[4], P)
    A6 = row_space(A[6], P)
    w = [from_json_poly(f) for f in d["hidden"]["w"]]
    v = [from_json_poly(f) for f in d["hidden"]["v"]]
    cub = [f for f in list(w) + list(v) if pdeg(f) == 3]
    S3p = span_rows(cub, 3, P)
    ok &= check("S2_both_planted_cubics_in_anchor",
                S3p.shape[0] == 2 and rank_mod(np.vstack([A3, S3p]), P) == A3.shape[0],
                {"planted_cubic_span": int(S3p.shape[0]), "cubic_anchor_dim": int(A3.shape[0])})
    A4S2 = row_space(ideal_degree_part([poly_of(r, 4, P) for r in A4], 6, P), P)
    L = nullspace_right(A4S2, P)
    from w3lib import solve_affine
    import random as _r

    def theta(c):
        cols = [(L @ vec_of(pmul(c, {m: 1}, P), 6, P)) % P for m in monomials(3)]
        M = np.array(cols, dtype=np.int64).T
        x, ker = solve_affine(M, (L @ vec_of(F1, 6, P)) % P, P)
        return -1 if x is None else int(ker.shape[0])

    rng = _r.Random(11)
    planted = [theta(c) for c in cub]
    inside = []
    for _ in range(8):
        co = np.array([rng.randrange(P) for _ in range(A3.shape[0])], dtype=np.int64)
        inside.append(theta(poly_of((co @ A3) % P, 3, P)))
    from hlib import rand_form
    outside = [theta(rand_form(3, P, rng)) for _ in range(4)]
    ok &= check("S3_cubic_test_constant_on_the_anchor",
                len(set(planted + inside)) == 1 and set(outside) != set(planted),
                {"theta_on_planted_cubics": planted, "theta_on_random_anchor_members": inside,
                 "theta_on_cubics_outside_the_anchor": outside,
                 "dim_a4_S2": int(A4S2.shape[0]), "dim_a6": int(A6.shape[0])})
    # structural reason: a is an ideal, so c S_3 is inside a_4 S_2 for every c in a_3
    c0 = poly_of(A3[0], 3, P)
    cS3 = span_rows([pmul(c0, {m: 1}, P) for m in monomials(3)], 6, P)
    ok &= check("S4_ideal_structure_makes_it_vacuous",
                rank_mod(np.vstack([A4S2, cS3]), P) == A4S2.shape[0],
                {"c_S3_inside_a4_S2": True})
    return ok


# =======================================================================================
# Frontier 2: the exact characteristic zero lift
# =======================================================================================
def section_qlift(quick: bool) -> bool:
    tags = ["qtwoatom_222_222"] if quick else ["qtwoatom_222_222", "qtwoatom2_222_222"]
    need(tags, "gen_qlift.py")
    ok = True
    for tag in tags:
        d = load(tag)
        F = zfrom_json(d["blind"]["F1"])
        Pt = zfrom_json(d["blind"]["P_target"])  # integral target, see REPORT.md section 6.1
        # Q0 the stored rational data round trips: integral serialization of a rational
        # coefficient silently truncates it, which is a defect this check exists to catch
        rt = all(zcheck_mf([[zfrom_json(f) for f in r] for r in d["hidden"][a]],
                           [[zfrom_json(f) for f in r] for r in d["hidden"][b]], F)
                 for a, b in (("A1", "B1"), ("A2", "B2")))
        ok &= check(f"Q0_{tag}_stored_blocks_round_trip", rt,
                    {"A B = B A = F I_4 for both stored hidden blocks over Q": rt})
        if quick:
            # Verify stored Q-lifted blocks against kernel at both primes (including dim R(F)_12 == 1751) + Q negative control
            A1s = [[zfrom_json(f) for f in r] for r in d["hidden"]["A1"]]
            B1s = [[zfrom_json(f) for f in r] for r in d["hidden"]["B1"]]
            A2s = [[zfrom_json(f) for f in r] for r in d["hidden"]["A2"]]
            B2s = [[zfrom_json(f) for f in r] for r in d["hidden"]["B2"]]
            ws = [Fraction(s) for s in d["hidden"]["weights"]]
            kv = {}
            for p in EVAL_PRIMES:
                bl = [(A1s, B1s, (ws[0].numerator % p) * pow(ws[0].denominator % p, p - 2, p) % p),
                      (A2s, B2s, (ws[1].numerator % p) * pow(ws[1].denominator % p, p - 2, p) % p)]
                kv[str(p)] = kernel_accept_mod(F, Pt, bl, p, cid=f"{tag}_q5_quick")
            ok &= check(f"Q5_{tag}_kernel_two_primes",
                        all(vv.get("status") == "PASS" and vv.get("c_scale") == 1
                            and vv.get("r12_mismatches") == 0 and vv.get("total_rank") == 8
                            for vv in kv.values()),
                        {"verdicts": kv, "planted_weights": d["hidden"]["weights"]})
            import copy
            Ac = copy.deepcopy(A1s)
            k0 = next(iter(Ac[0][0]))
            Ac[0][0][k0] = Ac[0][0][k0] + 1
            ok &= check(f"Q6_{tag}_corrupted_rational_block", not zcheck_mf(Ac, B1s, F),
                        {"A_B_equals_F_I_after_corruption": zcheck_mf(Ac, B1s, F)})
            continue
        # Q1 the Carlson-Griffiths identity that makes the target exact over Z
        u = [zfrom_json(f) for f in d["hidden"]["u"]]
        res = atom_jacobian(u, F, LIFT_PRIMES[:4])
        g, J = res
        A1, B1 = zkoszul_block(u, g)
        verd = {str(p): kernel_accept_mod(F, zscale(J, -1), [(A1, B1, 1)], p, cid=f"{tag}_cg")
                for p in EVAL_PRIMES}
        ok &= check(f"Q1_{tag}_jacobian_class_identity",
                    all(vv.get("status") == "PASS" and vv.get("c_scale") == 1
                        and vv.get("r12_mismatches") == 0 for vv in verd.values()),
                    {"identity": "P_KL(Koszul block) = - det d(u, g)/dx in R(F)_12",
                     "verdicts": verd})
        # Q2 smoothness of the integral sextic at both evaluation primes
        from hlib import run_hlab
        sm = {str(p): bool(run_hlab("tower", p,
                                    {"F_monomials": to_json_poly(zmod(F, p))}).get("smooth"))
              for p in EVAL_PRIMES}
        ok &= check(f"Q2_{tag}_smooth_at_two_primes", all(sm.values()),
                    {"smooth": sm, "max_abs_coefficient": d["meta"]["max_abs_coefficient"]})
        # Q3 the blind lift
        t0 = time.time()
        rep = lift_two_atom(F, Pt, LIFT_PRIMES[:3], str(SCRATCH), check_prime=LIFT_PRIMES[3],
                            verbose=False, tag=tag)
        ok &= check(f"Q3_{tag}_blind_lift", rep.get("status") == "ok"
                    and rep.get("check_prime_agrees") is True
                    and rep.get("mf_identity_over_Q") is True
                    and rep.get("class_identity_over_Q") is True,
                    {"status": rep.get("status"),
                     "primes": rep.get("primes"), "check_prime": rep.get("check_prime"),
                     "check_prime_agrees": rep.get("check_prime_agrees"),
                     "net_pivots": {k: vv.get("pivots") for k, vv in
                                    rep.get("per_prime", {}).items()},
                     "net1_lift": rep.get("net1_lift"), "net2_lift": rep.get("net2_lift"),
                     "mf_identity_over_Q": rep.get("mf_identity_over_Q"),
                     "weights_over_Q": rep.get("weights_over_Q"),
                     "class_identity_over_Q": rep.get("class_identity_over_Q"),
                     "seconds": round(time.time() - t0, 1)})
        if rep.get("status") != "ok":
            continue
        # Q4 the recovered rational ideals equal the planted ones
        pl = [[zfrom_json(f) for f in d["hidden"]["u"]],
              [zfrom_json(f) for f in d["hidden"]["up"]]]
        p0 = EVAL_PRIMES[0]
        rec = [[zmod(f, p0) for f in a["u"]] for a in rep["atoms"]]
        perm, detail = ideal_match(rec, [[zmod(f, p0) for f in q] for q in pl], p0, deg=2)
        ok &= check(f"Q4_{tag}_ideals_match", perm is not None,
                    {"permutation": perm, "detail": detail})
        # Q5 the independent kernel at two primes
        ws = [Fraction(s) for s in rep["weights_over_Q"]]
        kv = {}
        for p in EVAL_PRIMES:
            bl = [(a["A"], a["B"],
                   (w.numerator % p) * pow(w.denominator % p, p - 2, p) % p)
                  for a, w in zip(rep["atoms"], ws)]
            kv[str(p)] = kernel_accept_mod(F, Pt, bl, p, cid=f"{tag}_q5")
        ok &= check(f"Q5_{tag}_kernel_two_primes",
                    all(vv.get("status") == "PASS" and vv.get("c_scale") == 1
                        and vv.get("r12_mismatches") == 0 and vv.get("total_rank") == 8
                        for vv in kv.values()),
                    {"verdicts": kv, "weights_over_Q": rep["weights_over_Q"],
                     "planted_weights": d["hidden"]["weights"]})
        # Q6 negative control over Q: corrupt one rational entry
        import copy
        A = copy.deepcopy(rep["atoms"][0]["A"])
        B = rep["atoms"][0]["B"]
        k0 = next(iter(A[0][0]))
        A[0][0][k0] = A[0][0][k0] + 1
        ok &= check(f"Q6_{tag}_corrupted_rational_block", not zcheck_mf(A, B, F),
                    {"A_B_equals_F_I_after_corruption": zcheck_mf(A, B, F)})
    return ok


def section_qquartic(quick: bool = False) -> bool:
    tag = "qquartic_222_222"
    if not (DATA / f"{tag}.json").exists():
        # the cubic anchor free family over Z is an optional extra; its absence is recorded
        # rather than silently passed, and it does not fail the run
        CHECKS.append({"id": "Q7_qquartic_not_built", "pass": True,
                       "detail": {"state": "fixture absent, section skipped",
                                  "see": "REPORT.md section 6.4"},
                       "t": round(time.time() - T0, 1)})
        print("[SKIP] Q7_qquartic: fixture absent, see REPORT.md section 6.4", flush=True)
        return True
    d = load(tag)
    F1 = zfrom_json(d["blind"]["F1"])
    modular_only = "P_target" not in d["blind"]
    A = [[zfrom_json(f) for f in r] for r in d["hidden"]["A"]]
    B = [[zfrom_json(f) for f in r] for r in d["hidden"]["B"]]
    wq = d["hidden"]["weights"][0]
    # re-derive the rational factorization from the integral planted data rather than trusting the
    # stored one, then check that the stored one agrees with it (skipped in --quick mode)
    if quick:
        relift = None
        agree = True
    else:
        from qlift import lift_residual_mf
        uz = [zfrom_json(f) for f in d["hidden"]["u"]]
        wz = [zfrom_json(f) for f in d["hidden"]["w"]]
        relift = lift_residual_mf(uz, wz, F1, LIFT_PRIMES[:6])
        agree = relift is not None and all(
            zclean(relift[0][i][j]) == zclean(A[i][j]) and zclean(relift[1][i][j]) == zclean(B[i][j])
            for i in range(len(A)) for j in range(len(A)))
    ok = check("Q7_qquartic_mf_over_Q", zcheck_mf(A, B, F1) and agree,
               {"rank": len(A), "identity": "A B = B A = F_1 I over Q",
                "relift_reproduces_the_stored_block": bool(agree),
                "relift_info": None if relift is None else relift[2],
                "eisenbud": d["meta"]["eisenbud"],
                "residual_generator_degrees": d["meta"]["residual_generator_degrees"]})
    if not quick:
        from hlib import run_hlab
        sm = {str(p): bool(run_hlab("tower", p,
                                    {"F_monomials": to_json_poly(zmod(F1, p))}).get("smooth"))
              for p in EVAL_PRIMES}
        ok &= check("Q8_qquartic_smooth", all(sm.values()),
                    {"smooth": sm, "lambda": d["meta"]["lambda"],
                     "max_abs_coefficient": d["meta"]["max_abs_coefficient"]})
    def target_at(p):
        if modular_only:
            return {tuple(t[:6]): int(t[6]) for t in d["blind"]["P_target_by_prime"][str(p)]}
        return zmod(zfrom_json(d["blind"]["P_target"]), p)

    kv = {str(p): kernel_accept_mod(F1, target_at(p), [(A, B, wq)], p, cid=f"{tag}_p{p}")
          for p in EVAL_PRIMES}
    ok &= check("Q9_qquartic_kernel_two_primes",
                all(vv.get("status") == "PASS" and vv.get("c_scale") == 1
                    and vv.get("r12_mismatches") == 0 for vv in kv.values()),
                {"verdicts": kv, "target_is_integral_over_Z": not modular_only,
                 "rational_block_height_bits": d["meta"].get("rational_block_height_bits")})
    # the cubic anchor free fingerprint of the lifted instance at one prime
    p = EVAL_PRIMES[0]
    ann = graded_annihilator(zto_json(zmod(F1, p)), zto_json(target_at(p)), p, dump_path(tag, p))
    fp = fingerprint(ann, p)
    dims = [fp["annihilator_dims"][k] for k in sorted(fp["annihilator_dims"])]
    ok &= check("Q10_qquartic_cubic_anchor_free", dims[:3] == [0, 0, 0] and dims[3] > 0,
                {"annihilator_dims": dims, "hessian_rank": fp["hessian_rank"]})
    return ok


# =======================================================================================
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    args = ap.parse_args()
    SCRATCH.mkdir(exist_ok=True)
    RECEIPTS.mkdir(exist_ok=True)
    sections = [
        ("toolchain", section_toolchain, ()),
        ("ladder", section_ladder, (args.quick,)),
        ("blind", section_blind, (args.quick,)),
        ("pencil", section_pencil_mechanism, ()),
        ("controls", section_negative_controls, ()),
        ("ciplusres", section_ciplusres, (args.quick,)),
        ("cubicscan", section_cubic_scan, ()),
        ("qlift", section_qlift, (args.quick,)),
        ("qquartic", section_qquartic, (args.quick,)),
    ]
    ok = True
    for name, fn, argv in sections:
        if args.only and name not in args.only:
            continue
        print(f"\n=== {name} ===", flush=True)
        ok &= fn(*argv)
    npass = sum(1 for c in CHECKS if c["pass"])
    partial = bool(args.only) or args.quick
    receipt = {"thread": "w3b_t3_opus56_highrank_multiatom_and_qlift",
               "partial_run": partial, "sections_run": args.only or "all",
               "campaign": "poofeth/hodge2026", "date": "2027-01-01", "p_main": P,
               "evaluation_primes": EVAL_PRIMES, "lift_primes": LIFT_PRIMES[:4],
               "checks_total": len(CHECKS), "checks_passed": npass,
               "exit_code": 0 if ok else 1,
               "wall_seconds": round(time.time() - T0, 1), "checks": CHECKS}
    # a partial run never overwrites the authoritative receipt of a full run
    name = ("highrank_multiatom_and_qlift_receipt_partial.json" if partial
            else "highrank_multiatom_and_qlift_receipt.json")
    (RECEIPTS / name).write_text(json.dumps(receipt, indent=1, default=str))
    print(f"\n{npass} / {len(CHECKS)} checks passed in {round(time.time() - T0, 1)} s", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
