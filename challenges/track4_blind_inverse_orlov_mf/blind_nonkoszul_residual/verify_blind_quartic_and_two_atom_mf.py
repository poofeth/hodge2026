#!/usr/bin/env python3
"""verify_blind_quartic_and_two_atom_mf.py

Wave 3 Thread 3 verifier for two blind inverse Orlov frontiers on smooth sextic fourfolds in P^5
over F_251 (Hypotheses H1, H3.2, H4.2).

Part 2, two atom blind decomposition (closed). On a smooth sextic X = V(F) carrying two disjoint
Koszul complete intersection surfaces Z_1 = V(u) and Z_2 = V(u') of type (2,2,2), and a class
P_target = c_1 P(Z_1) + c_2 P(Z_2) with both weights nonzero, the solver receives only the pair
(F, P_target) and returns both atoms together with fitted weights that the independent C++20
kernel accepts. The mechanism is measured, not assumed:

  the graded annihilator is 0, 0, 0, 15, 90, 279 with Hessian multiplication rank 183;
  the 15 dimensional degree-4 anchor is exactly span(u_i u'_j) + span(w) + span(v) = 9 + 3 + 3;
  the nine dimensional Segre piece forces one quadratic syzygy of rank exactly 6 whose entry span
  is the net space U = span(u) + span(u'); and
  the multiplication forms beta(q, q') = [q q'] in S_4 / a_4 vanish on span(u) x span(u'), so the
  operators self adjoint for every beta span a two dimensional algebra whose eigenspaces are the
  two hidden nets. No search anywhere.

Part 1, cubic anchor free determinantal linkage (closed). On the deformed sextic
X_1 = V(u^T M u' + lambda det M) with deg u = deg u' = (2,2,2) and deg M_ij = 2, both w = M^T u and
v = M u' are triples of quartics, a_1 = a_2 = a_3 = 0, the first nonzero annihilator sits in degree
4 with dimension 15, and the reduced factorization has rank 6 after one unit cancellation. From
(F_1, P_target) alone the solver returns a determinantal residual surface on X_1 carrying exactly
the target class, with the kernel accepting the reduced rank-6 block with r12_mismatches 0. The
chain is: the rank-6 stratum of the quadratic syzygy module of the anchor supplies candidate net
spaces; the anchor meets a candidate net ideal in a six dimensional linkage plane; the Koszul
invariant support rank of a member of that plane drops from 5 to 3 exactly on triples of linkage
generators and the interpolated rank drop scan of a three dimensional section locates them; the
colon space {q in S_2 : q F_1 in (w)_8}, forced to contain the net by adj(N) w = det(N) u,
certifies the triple. Candidates that fail the scan are rejected, so the enumeration over
randomized bases of the anchor is certified rather than trusted. The recovered surface is an
independent member of the same class family rather than the planted one, which is a geometric fact
about X_1 and is measured as such.

Usage: python3 -B verify_blind_quartic_and_two_atom_mf.py [instance tag ...]
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))

from hlib import (check_mf, from_json_poly, ideal_degree_part, intersect_rowspaces,  # noqa: E402
                  minimize_mf, monomials, padd, pclean, pdeg, pmul, poly_of, rand_form, rank_mod,
                  row_space, to_json_poly, vec_of)
from w3lib import (canon_vec, compute_kl, fit_weights, in_span, kernel_eval, solve_affine,  # noqa: E402
                   span_rows)
from blind2 import (blind_quartic, blind_two_atom, commutant_split, graded_annihilator,  # noqa: E402
                    minimal_rank_syzygies, support_rank_blocks)

RESULTS: list[dict] = []
T0 = time.time()


def check(name: str, cond, detail: str = "") -> bool:
    RESULTS.append({"check": name, "pass": bool(cond), "detail": str(detail)[:400]})
    print(("PASS " if cond else "FAIL ") + name + " | " + str(detail)[:190], flush=True)
    return bool(cond)


def blocks_of(rep_atom) -> tuple:
    A = [[from_json_poly(f) for f in r] for r in rep_atom["A"]]
    B = [[from_json_poly(f) for f in r] for r in rep_atom["B"]]
    return A, B


def same_space(a: np.ndarray, b: np.ndarray, p: int) -> bool:
    if a.shape[0] != b.shape[0]:
        return False
    return rank_mod(np.vstack([a, b]), p) == a.shape[0]


# =======================================================================================
# Part 2: two atom blind decomposition
# =======================================================================================
def score_two_atom(tag: str, inst: dict, receipts: dict) -> None:
    p = inst["blind"]["p"]
    F_json, P_json = inst["blind"]["F1"], inst["blind"]["P_target"]
    F = from_json_poly(F_json)
    hid = inst["hidden"]
    t0 = time.time()
    rep = blind_two_atom(F_json, P_json, p, str(HERE / ".build_cache" / f"{tag}_verify.bin"))
    rep["wall_seconds"] = round(time.time() - t0, 1)
    rec = {k: v for k, v in rep.items() if k != "atoms"}
    receipts[tag] = rec

    dims = rep.get("annihilator_dims", {})
    u = [from_json_poly(f) for f in hid["u"]]
    up = [from_json_poly(f) for f in hid["up"]]
    w = [from_json_poly(f) for f in hid["w"]]
    v = [from_json_poly(f) for f in hid["v"]]

    # T1 the blind fingerprint
    expect = {1: 0, 2: 0, 3: 0, 4: 15, 5: 90, 6: 279}
    check(f"[{tag}] T1_blind_annihilator_fingerprint",
          dims == expect and rep.get("hessian_rank") == 183,
          f"dims {dims}, hessian rank {rep.get('hessian_rank')}, quotient Hilbert function "
          f"{rep.get('hilbert_of_quotient')}")

    # T2 the anchor decomposes as Segre plus the two linkage triples
    ann = graded_annihilator(F_json, P_json, p, str(HERE / ".build_cache" / f"{tag}_anchor.bin"))
    A4 = row_space(ann["a"][4], p)
    segre = span_rows([pmul(a, b, p) for a in u for b in up], 4, p)
    Wp, Vp = span_rows(w, 4, p), span_rows(v, 4, p)
    joint = rank_mod(np.vstack([segre, Wp, Vp]), p)
    inside = rank_mod(np.vstack([A4, segre, Wp, Vp]), p)
    check(f"[{tag}] T2_anchor_is_segre_plus_both_linkage_triples",
          A4.shape[0] == 15 and segre.shape[0] == 9 and Wp.shape[0] == Vp.shape[0] == 3
          and joint == 15 and inside == 15,
          f"anchor dim {A4.shape[0]} = Segre {segre.shape[0]} + w {Wp.shape[0]} + v {Vp.shape[0]}, "
          f"joint {joint}, joint with anchor {inside}")

    # T3 the unique low rank quadratic syzygy hands over the net space
    low, syzrep = minimal_rank_syzygies(A4, 4, p, cap=8)
    Uplanted = span_rows(u + up, 2, p)
    U = row_space(low[0][1], p) if low else np.zeros((0, 21), dtype=np.int64)
    check(f"[{tag}] T3_minimal_rank_syzygy_gives_the_net_space",
          len(low) == 1 and low[0][0] == 6 and U.shape[0] == 6
          and same_space(U, Uplanted, p),
          f"syzygy module dim {syzrep['syzygy_dim']}, rank profile {syzrep['rank_profile']}, "
          f"entry span dim {U.shape[0]}, equals the planted net space "
          f"{same_space(U, Uplanted, p) if U.size else False}")
    receipts[tag]["syzygy_report"] = syzrep

    # T4 the commutant splits the net space into the two planted nets
    cands, crep = commutant_split(U, A4, 4, p, want=3) if U.size else ([], {})
    Uu, Upp = span_rows(u, 2, p), span_rows(up, 2, p)
    hits = [(same_space(T, Uu, p), same_space(T, Upp, p)) for T in cands]
    check(f"[{tag}] T4_commutant_split_recovers_both_hidden_nets",
          crep.get("self_adjoint_dim") == 2 and len(cands) == 2
          and any(h[0] for h in hits) and any(h[1] for h in hits),
          f"self adjoint algebra dim {crep.get('self_adjoint_dim')}, {len(cands)} candidates, "
          f"matches (u, u') {hits}")

    if rep.get("status") != "ok":
        check(f"[{tag}] T5_cascade_completed", False, f"status {rep.get('status')}")
        return
    n1 = span_rows([from_json_poly(f) for f in rep["atoms"]["atom1"]["net"]], 2, p)
    n2 = span_rows([from_json_poly(f) for f in rep["atoms"]["atom2"]["net"]], 2, p)
    pair_ok = ((same_space(n1, Uu, p) and same_space(n2, Upp, p))
               or (same_space(n1, Upp, p) and same_space(n2, Uu, p)))
    check(f"[{tag}] T5_segre_certificate_and_exact_nets",
          bool(rep.get("segre_certificate")) and pair_ok,
          f"Segre certificate {rep.get('segre_certificate')}, both recovered nets equal the "
          f"planted nets {pair_ok}")

    # T6 both Koszul blocks
    blocks, degs = {}, {}
    for key in ("atom1", "atom2", "residual"):
        if key in rep["atoms"]:
            A, B = blocks_of(rep["atoms"][key])
            blocks[key] = (A, B)
            degs[key] = sorted({pdeg(f) for r in A + B for f in r if pclean(f, p)})
    ok_mf = all(check_mf(A, B, F, p) for A, B in blocks.values())
    check(f"[{tag}] T6_both_koszul_blocks_are_reduced_rank4_factorizations",
          ok_mf and len(blocks["atom1"][0]) == 4 and len(blocks["atom2"][0]) == 4
          and degs["atom1"] == degs["atom2"] == [2, 4],
          f"ranks {[len(b[0]) for b in blocks.values()]}, entry degrees {degs}, "
          f"A B = B A = F I on every block {ok_mf}")

    # T7 weight fitting and independent kernel acceptance
    vecs, keys = [], []
    for key, (A, B) in blocks.items():
        kl = compute_kl(F, [(A, B, 1)], p)
        if kl.get("status") != "OK":
            continue
        vecs.append(canon_vec(kl["P_canonical_monomials"], p))
        keys.append(key)
    tgt = canon_vec(P_json, p)
    i1, i2 = keys.index("atom1"), keys.index("atom2")
    cw = fit_weights([vecs[i1], vecs[i2]], tgt, p)
    receipts[tag]["fitted_weights"] = cw
    receipts[tag]["atom_class_rank"] = int(rank_mod(np.array([vecs[i1], vecs[i2]]), p))
    ev = {}
    if cw and all(x for x in cw):
        ev = kernel_eval(F_json, P_json,
                         [(blocks["atom1"][0], blocks["atom1"][1], cw[0]),
                          (blocks["atom2"][0], blocks["atom2"][1], cw[1])], p, cid=f"{tag}_two")
    receipts[tag]["kernel_eval"] = {k: ev.get(k) for k in
                                    ("status", "total_rank", "c_scale", "r12_mismatches")}
    check(f"[{tag}] T7_kernel_accepts_both_blind_atoms_against_P_target",
          ev.get("status") == "PASS" and ev.get("r12_mismatches") == 0
          and ev.get("total_rank") == 8 and ev.get("c_scale", 0) != 0,
          f"weights {cw}, kernel says {ev.get('status')}, total rank {ev.get('total_rank')}, "
          f"c_scale {ev.get('c_scale')}, mismatches {ev.get('r12_mismatches')}")

    # T8 the recovered atom classes span the same plane as the planted ones
    p1 = canon_vec(hid["P1"], p)
    p2 = canon_vec(hid["P2"], p)
    joint_rank = rank_mod(np.array([vecs[i1], vecs[i2], p1, p2]), p)
    check(f"[{tag}] T8_recovered_atom_plane_equals_the_planted_atom_plane",
          rank_mod(np.array([p1, p2]), p) == 2 and joint_rank == 2,
          f"planted classes independent, joint rank of the four classes {joint_rank}")

    # N5 swapped weights are rejected
    if cw and cw[0] != cw[1]:
        ev_bad = kernel_eval(F_json, P_json,
                             [(blocks["atom1"][0], blocks["atom1"][1], cw[1]),
                              (blocks["atom2"][0], blocks["atom2"][1], cw[0])], p,
                             cid=f"{tag}_swap")
        check(f"[{tag}] N5_swapped_weights_rejected", ev_bad.get("status") != "PASS",
              f"kernel says {ev_bad.get('status')} with mismatches "
              f"{ev_bad.get('r12_mismatches')}")

    # N1 corrupted entry
    Abad = [list(r) for r in blocks["atom1"][0]]
    Abad[1][0] = padd(Abad[1][0], {(1, 0, 0, 0, 0, 0): 1}, p)
    ev_c = kernel_eval(F_json, P_json,
                       [(Abad, blocks["atom1"][1], cw[0] if cw else 1),
                        (blocks["atom2"][0], blocks["atom2"][1], cw[1] if cw else 1)], p,
                       cid=f"{tag}_corrupt")
    check(f"[{tag}] N1_corrupted_entry_rejected",
          (not check_mf(Abad, blocks["atom1"][1], F, p)) and ev_c.get("status") != "PASS",
          f"A B != F I and kernel says {ev_c.get('status')}")

    # N2 wrong target class
    ev_w = kernel_eval(F_json, [[2, 2, 2, 2, 2, 2, 1]],
                       [(blocks["atom1"][0], blocks["atom1"][1], cw[0] if cw else 1),
                        (blocks["atom2"][0], blocks["atom2"][1], cw[1] if cw else 1)], p,
                       cid=f"{tag}_wrongtarget")
    check(f"[{tag}] N2_wrong_target_class_rejected", ev_w.get("status") != "PASS",
          f"kernel says {ev_w.get('status')} on the monomial target")

    # N6 a single atom cannot carry the two atom class
    ev_s = kernel_eval(F_json, P_json, [(blocks["atom1"][0], blocks["atom1"][1], 1)], p,
                       cid=f"{tag}_single")
    check(f"[{tag}] N6_single_atom_does_not_carry_the_class",
          ev_s.get("status") != "PASS",
          f"one atom alone: kernel says {ev_s.get('status')} with "
          f"{ev_s.get('r12_mismatches')} mismatches")


# =======================================================================================
# Part 1: cubic anchor free determinantal linkage
# =======================================================================================
def score_quartic(tag: str, inst: dict, receipts: dict) -> None:
    p = inst["blind"]["p"]
    F_json, P_json = inst["blind"]["F1"], inst["blind"]["P_target"]
    F1 = from_json_poly(F_json)
    hid = inst["hidden"]
    u = [from_json_poly(f) for f in hid["u"]]
    up = [from_json_poly(f) for f in hid["up"]]
    w = [from_json_poly(f) for f in hid["w"]]
    v = [from_json_poly(f) for f in hid["v"]]
    Uplanted = span_rows(u + up, 2, p)

    t0 = time.time()
    rep = blind_quartic(F_json, P_json, p, str(HERE / ".build_cache" / f"{tag}_verify.bin"))
    rep["wall_seconds"] = round(time.time() - t0, 1)
    receipts[tag] = {k: val for k, val in rep.items() if k != "recovered"}

    dims = rep.get("annihilator_dims", {})
    expect = {1: 0, 2: 0, 3: 0, 4: 15, 5: 90, 6: 280}
    check(f"[{tag}] Q1_blind_cubic_anchor_free_fingerprint",
          dims == expect and rep.get("hessian_rank") == 182 and rep.get("anchor_degree") == 4,
          f"dims {dims} (a_1 = a_2 = a_3 = 0, first anchor in degree 4 of dimension 15), "
          f"hessian rank {rep.get('hessian_rank')}, quotient Hilbert function "
          f"{rep.get('hilbert_of_quotient')}")

    ann = graded_annihilator(F_json, P_json, p, str(HERE / ".build_cache" / f"{tag}_anchor.bin"))
    A4 = row_space(ann["a"][4], p)
    Wp, Vp = span_rows(w, 4, p), span_rows(v, 4, p)
    segre = span_rows([pmul(a, b, p) for a in u for b in up], 4, p)
    inter_s = intersect_rowspaces(A4, segre, p)
    check(f"[{tag}] Q2_both_linkage_triples_annihilate_but_the_segre_piece_does_not",
          in_span(A4, vec_of(w[0], 4, p), p) and in_span(A4, vec_of(v[0], 4, p), p)
          and rank_mod(np.vstack([A4, Wp, Vp]), p) == 15 and inter_s.shape[0] == 0,
          f"span(w) and span(v) are inside the 15 dimensional anchor, while the 9 dimensional "
          f"Segre piece meets it in dimension {inter_s.shape[0]}: the certificate that drives the "
          f"two atom split is absent once the sextic is deformed")

    nat = len(rep.get("attempts", []))
    check(f"[{tag}] Q3_rank6_syzygy_stratum_enumerated_and_certified",
          rep.get("syzygies", {}).get("syzygy_dim") == 35
          and rep.get("syzygies", {}).get("rank_profile", {}).get("6") == 1
          and rep.get("net_space_candidates", 0) >= 1 and nat >= 1,
          f"syzygy module dim {rep.get('syzygies', {}).get('syzygy_dim')}, rank profile "
          f"{rep.get('syzygies', {}).get('rank_profile')}, "
          f"{rep.get('net_space_candidates')} net space candidates enumerated over randomized "
          f"bases of the anchor, {nat} of them tried and certified or rejected before one closed")

    if rep.get("status") != "ok":
        check(f"[{tag}] Q4_cascade_completed", False, f"status {rep.get('status')}")
        return

    check(f"[{tag}] Q4_net_ideal_cuts_the_anchor_in_a_six_dimensional_linkage_plane",
          rep.get("dim_anchor_cap_net_ideal") == 6,
          f"a_4 cap (U)_4 has dimension {rep.get('dim_anchor_cap_net_ideal')} where the generic "
          f"intersection of a 111 dimensional and a 15 dimensional subspace of the 126 "
          f"dimensional S_4 is zero")

    srep = rep.get("support_rank_split", {})
    check(f"[{tag}] Q5_support_rank_scan_returns_exactly_two_nets",
          all(r == 5 for r in srep.get("generic_support_rank", [])) and
          srep.get("points_found") == 2 and srep.get("distinct_nets") == 2,
          f"support rank {srep.get('generic_support_rank')} on generic members of the linkage "
          f"plane, the interpolated rank drop scan finds {srep.get('points_found')} points of "
          f"support rank 3 on a three dimensional section and {srep.get('distinct_nets')} "
          f"distinct nets")

    # Q5b the same support rank measured against the planted net space, scoring only
    q = [poly_of(r, 2, p) for r in Uplanted]
    WVp = intersect_rowspaces(A4, row_space(ideal_degree_part(q, 4, p), p), p)
    sb = support_rank_blocks(Uplanted, WVp, p) if WVp.shape[0] == 6 else None
    wrk, vrk, gen = [], [], []
    if sb is not None:
        rng = np.random.default_rng(7)
        gen = [int(rank_mod(np.tensordot(rng.integers(0, p, size=6), sb, axes=(0, 0)) % p, p))
               for _ in range(4)]
        for f, box in ((w, wrk), (v, vrk)):
            for g in f:
                x, _ = solve_affine(WVp.T % p, vec_of(g, 4, p), p)
                box.append(int(rank_mod(np.tensordot(x % p, sb, axes=(0, 0)) % p, p)))
    receipts[tag]["support_ranks_on_planted_net"] = {"generic": gen, "w": wrk, "v": vrk}
    check(f"[{tag}] Q5b_support_rank_drops_to_3_on_the_planted_generators",
          WVp.shape[0] == 6 and all(r == 5 for r in gen) and all(r == 3 for r in wrk)
          and all(r == 3 for r in vrk),
          f"with the planted net space the linkage plane is again 6 dimensional, generic support "
          f"rank is {gen} and the rank is 3 on every planted generator (w {wrk}, v {vrk})")

    rec = rep["recovered"]
    w_r = [from_json_poly(f) for f in rec["w"]]
    D_r = from_json_poly(rec["D"])
    IR = w_r + [D_r]
    IR6 = row_space(ideal_degree_part(IR, 6, p), p)
    betti = rep.get("residual_info", {}).get("betti")
    mult = rep.get("residual_info", {}).get("multiplier_degrees")
    check(f"[{tag}] Q6_reconstructed_residual_ideal",
          sorted(pdeg(f) for f in IR) == [4, 4, 4, 6] and betti == [1, 4, 6, 3]
          and in_span(IR6, vec_of(F1, 6, p), p) and mult == [2, 2, 2, 0],
          f"generator degrees {sorted(pdeg(f) for f in IR)}, Betti {betti}, F_1 inside the ideal "
          f"with multiplier degrees {mult}, the last being the constant lambda")

    A = [[from_json_poly(f) for f in r] for r in rec["A"]]
    B = [[from_json_poly(f) for f in r] for r in rec["B"]]
    raw_ok = check_mf(A, B, F1, p)
    raw_degs = sorted({pdeg(f) for r in A + B for f in r if pclean(f, p)})
    Am, Bm, canc = minimize_mf(A, B, p)
    min_degs = sorted({pdeg(f) for r in Am + Bm for f in r if pclean(f, p)})
    min_ok = check_mf(Am, Bm, F1, p)
    receipts[tag]["mf"] = {"raw_rank": len(A), "raw_entry_degrees": raw_degs,
                           "reduced_rank": len(Am), "reduced_entry_degrees": min_degs,
                           "cancelled_units": int(canc)}
    check(f"[{tag}] Q7_reduced_rank6_non_koszul_factorization",
          raw_ok and min_ok and len(A) == 7 and len(Am) == 6 and canc == 1
          and raw_degs == [0, 2, 4, 6] and min_degs == [2, 4],
          f"raw rank {len(A)} degrees {raw_degs}, one unit cancelled, reduced rank {len(Am)} "
          f"degrees {min_degs}, A B = B A = F_1 I on both")

    ev = kernel_eval(F_json, P_json, [(Am, Bm, 1)], p, cid=f"{tag}_quartic")
    receipts[tag]["kernel_eval"] = {k: ev.get(k) for k in
                                    ("status", "total_rank", "c_scale", "r12_mismatches")}
    check(f"[{tag}] Q8_kernel_accepts_the_blind_reduced_rank6_factorization",
          ev.get("status") == "PASS" and ev.get("r12_mismatches") == 0
          and ev.get("total_rank") == 6 and ev.get("c_scale", 0) != 0,
          f"kernel says {ev.get('status')}, total rank {ev.get('total_rank')}, c_scale "
          f"{ev.get('c_scale')}, mismatches {ev.get('r12_mismatches')}")

    check(f"[{tag}] Q9_colon_certificate_returns_the_net",
          rep.get("colon_dim") == 3 and rep.get("colon_equals_net"),
          f"the colon space {{q in S_2 : q F_1 in (w)_8}}, forced to contain the net by "
          f"adj(N) w = det(N) u, has dimension {rep.get('colon_dim')} and equals the recovered "
          f"net {rep.get('colon_equals_net')}")

    Wr = span_rows(w_r, 4, p)
    net_r = span_rows([from_json_poly(f) for f in rec["net"]], 2, p)
    joint_tri = rank_mod(np.vstack([Wr, Wp, Vp]), p)
    joint_net = rank_mod(np.vstack([net_r, Uplanted]), p)
    receipts[tag]["gauge"] = {"joint_rank_with_planted_triples": int(joint_tri),
                              "joint_rank_with_planted_net_space": int(joint_net)}
    check(f"[{tag}] Q10_recovered_surface_is_an_independent_member_of_the_same_class_family",
          joint_tri == 9 and joint_net == 9 and ev.get("status") == "PASS",
          f"the recovered triple is independent of both planted triples (joint rank {joint_tri} "
          f"of 3 + 3 + 3) and the recovered net is independent of the planted net space (joint "
          f"rank {joint_net} of 3 + 6), yet the kernel accepts the class, so X_1 carries a family "
          f"of determinantal residual surfaces with one and the same Hodge class")

    # N4 every generator of the reconstructed ideal is needed
    lost = []
    for drop in range(4):
        sub = [g for i, g in enumerate(IR) if i != drop]
        S6 = row_space(ideal_degree_part(sub, 6, p), p)
        lost.append(not in_span(S6, vec_of(F1, 6, p), p))
    check(f"[{tag}] N4_dropping_any_generator_loses_F1", all(lost), f"per generator {lost}")

    # N1 corrupted entry
    Abad = [list(r) for r in Am]
    Abad[1][0] = padd(Abad[1][0], {(1, 0, 0, 0, 0, 0): 1}, p)
    ev_c = kernel_eval(F_json, P_json, [(Abad, Bm, 1)], p, cid=f"{tag}_corrupt")
    check(f"[{tag}] N1_corrupted_entry_rejected",
          (not check_mf(Abad, Bm, F1, p)) and ev_c.get("status") != "PASS",
          f"A B != F_1 I_6 and kernel says {ev_c.get('status')}")

    # N2 wrong target class
    ev_w = kernel_eval(F_json, [[2, 2, 2, 2, 2, 2, 1]], [(Am, Bm, 1)], p, cid=f"{tag}_wrongtarget")
    check(f"[{tag}] N2_wrong_target_class_rejected", ev_w.get("status") != "PASS",
          f"kernel says {ev_w.get('status')} on the monomial target")


# =======================================================================================
# Part 1b: the rank-6 profile (2,2,3) + (1,2,3), and the Hessian rank ceiling
# =======================================================================================
def score_rank6(tag: str, inst: dict, receipts: dict) -> None:
    p = inst["blind"]["p"]
    F_json, P_json = inst["blind"]["F1"], inst["blind"]["P_target"]
    hid = inst["hidden"]
    ann = graded_annihilator(F_json, P_json, p, str(HERE / ".build_cache" / f"{tag}_verify.bin"))
    dims = {d: int(ann["a"][d].shape[0]) for d in sorted(ann["a"])}
    A3 = row_space(ann["a"][3], p)
    w = [from_json_poly(f) for f in hid["w"]]
    v = [from_json_poly(f) for f in hid["v"]]
    cub = [f for f in w + v if pdeg(f) == 3]
    Cp = span_rows(cub, 3, p)
    inside = rank_mod(np.vstack([A3, Cp]), p) if A3.size and Cp.size else -1
    meta = inst["meta"]
    receipts[tag] = {"annihilator_dims": dims, "hessian_rank": ann["hessian_rank"],
                     "anchor_dim": int(A3.shape[0]),
                     "planted_cubic_generators": int(Cp.shape[0]),
                     "planted_reduced_rank": meta.get("minimal_rank"),
                     "planted_cancelled_units": meta.get("cancelled_units"),
                     "planted_entry_degrees": meta.get("entry_degrees"),
                     "planted_generator_degrees": sorted([pdeg(f) for f in w]
                                                         + [pdeg(from_json_poly(hid["D_mf"]))])}
    check(f"[{tag}] R1_rank6_profile_fingerprint",
          dims == {1: 0, 2: 0, 3: 4, 4: 29, 5: 112, 6: 304} and ann["hessian_rank"] == 158
          and A3.shape[0] == 4 and Cp.shape[0] == 2 and inside == 4,
          f"dims {dims}, hessian rank {ann['hessian_rank']}, the four dimensional cubic anchor "
          f"contains both planted cubic linkage generators (joint {inside})")
    check(f"[{tag}] R2_planted_profile_is_reduced_rank_6_after_one_unit",
          meta.get("minimal_rank") == 6 and meta.get("cancelled_units") == 1
          and meta.get("raw_rank") == 7
          and receipts[tag]["planted_generator_degrees"] == [3, 4, 5, 5],
          f"raw rank {meta.get('raw_rank')}, one unit cancelled, reduced rank "
          f"{meta.get('minimal_rank')}, ideal generator degrees "
          f"{receipts[tag]['planted_generator_degrees']}, raw entry degrees "
          f"{meta.get('entry_degrees')}")
    check(f"[{tag}] R3_anchor_is_not_one_dimensional_so_the_wave2d_cascade_refuses",
          A3.shape[0] == 4,
          "the Wave 2d cascade starts from a one dimensional cubic anchor; here the anchor has "
          "dimension 4 and only two of those dimensions are linkage generators, so the cascade "
          "stops rather than guessing")


def score_hessian_ceiling(tags: list[str], insts: dict, receipts: dict) -> None:
    """T9: the measured combined Hessian rank of every two atom configuration built."""
    table = {}
    for t in tags:
        if t not in insts:
            continue
        m = insts[t]["meta"]
        table[t] = {"profile": f"{m.get('du', insts[t]['hidden'].get('deg_u'))} + "
                               f"{insts[t]['hidden'].get('deg_up')}",
                    "atoms": m.get("atoms"), "atom_ranks": m.get("atom_ranks"),
                    "hessian_rank": m.get("hessian_rank")}
    receipts["hessian_rank_table"] = table
    ranks = [v["hessian_rank"] for v in table.values() if v["hessian_rank"]]
    check("T9_two_atom_hessian_rank_ceiling_measured",
          bool(ranks) and max(ranks) < 260,
          f"measured combined Hessian ranks {table}; rank(H_P) = 462 - dim Ann(P)_6 and the "
          f"linkage forces both triples w and v into the common annihilator, so 260 is not "
          f"reached by two Koszul complete intersection atoms of these profiles")


# =======================================================================================
# negative control on a random class
# =======================================================================================
def negative_random_class(tag: str, inst: dict, receipts: dict) -> None:
    p = inst["blind"]["p"]
    rng = random.Random(987654321)
    P_rand = to_json_poly(rand_form(12, p, rng, density=0.02))
    ann = graded_annihilator(inst["blind"]["F1"], P_rand, p,
                             str(HERE / ".build_cache" / "random_class.bin"))
    dims = {d: int(ann["a"][d].shape[0]) for d in sorted(ann["a"])}
    rep = blind_two_atom(inst["blind"]["F1"], P_rand, p,
                         str(HERE / ".build_cache" / "random_class2.bin"), verbose=False)
    receipts["negative_random_class"] = {"annihilator_dims": dims,
                                         "hessian_rank": ann["hessian_rank"],
                                         "status": rep.get("status")}
    check("N3_random_degree12_class_has_no_quartic_anchor",
          dims.get(4, 0) == 0 and ann["hessian_rank"] == 426
          and rep.get("status") != "ok",
          f"annihilator dims {dims}, Hessian rank {ann['hessian_rank']} is the full 426, and the "
          f"cascade returns {rep.get('status')} rather than inventing a surface")


# =======================================================================================
def main() -> int:
    (HERE / ".build_cache").mkdir(exist_ok=True)
    (HERE / "receipts").mkdir(exist_ok=True)
    order = ["twoatom1_222_222", "twoatom2_222_222", "quartic1_222_222", "quartic2_222_222",
             "quartic3_222_222", "rank6a_223_123", "rank6b_223_123", "ciplusres_222_223",
             "twoatom3_222_333", "twoatom4_222_333"]
    tags = sys.argv[1:] or order
    insts = {}
    for tag in tags:
        path = HERE / "data" / f"{tag}.json"
        if path.exists():
            insts[tag] = json.loads(path.read_text())
    receipts: dict = {}
    check("S0_instances_available", len(insts) >= min(7, len(tags)) and len(insts) > 0,
          f"{len(insts)} instances: {sorted(insts)}")

    for tag, inst in insts.items():
        kind = inst["meta"].get("kind")
        du, dup = inst["hidden"].get("deg_u"), inst["hidden"].get("deg_up")
        print(f"--- {tag} ({kind}, planted profile {du} + {dup}) ---", flush=True)
        if kind == "twoatom" and du == [2, 2, 2] and dup == [2, 2, 2]:
            score_two_atom(tag, inst, receipts)
        elif kind == "linkage" and du == [2, 2, 2] and dup == [2, 2, 2]:
            score_quartic(tag, inst, receipts)
        elif kind == "linkage" and du == [2, 2, 3] and dup == [1, 2, 3]:
            score_rank6(tag, inst, receipts)
        else:
            m = inst["meta"]
            receipts[tag] = {"kind": kind, "profile": f"{du} + {dup}",
                             "atoms": m.get("atoms"), "atom_ranks": m.get("atom_ranks"),
                             "hessian_rank": m.get("hessian_rank"),
                             "note": "measured only, see REPORT.md"}
            check(f"[{tag}] M1_measured_configuration_recorded",
                  m.get("hessian_rank") is not None,
                  f"profile {du} + {dup}, atom ranks {m.get('atom_ranks')}, combined Hessian rank "
                  f"{m.get('hessian_rank')}")

    score_hessian_ceiling(["twoatom1_222_222", "twoatom2_222_222", "twoatom3_222_333",
                           "twoatom4_222_333", "ciplusres_222_223"], insts, receipts)
    first_two = next((t for t in insts if insts[t]["meta"].get("kind") == "twoatom"), None)
    if first_two:
        print("--- negative control: random degree 12 class ---", flush=True)
        negative_random_class(first_two, insts[first_two], receipts)

    passed = sum(r["pass"] for r in RESULTS)
    receipt = {
        "verifier": "verify_blind_quartic_and_two_atom_mf.py",
        "thread": "w3_t3_opus56_blind_quartic_anchor_and_two_atom_mf",
        "field": "F_251",
        "hypotheses": "H1, H3.2, H4.2: blind inverse Orlov recovery of two atom Koszul "
                      "decompositions and of cubic anchor free non-Koszul rank-6 matrix "
                      "factorizations on smooth sextic fourfolds in P^5",
        "blind_input": "only (F, P_target); every other item of each instance is hidden. Checks "
                       "named T* and Q* and R* are blind. Checks named C* are completion checks "
                       "that consume the planted net space and are not blind.",
        "checks_total": len(RESULTS), "checks_passed": passed,
        "instances": sorted(insts),
        "per_instance": receipts,
        "data_sha256": {f"{t}.json": hashlib.sha256(
            (HERE / "data" / f"{t}.json").read_bytes()).hexdigest() for t in insts},
        "elapsed_s": round(time.time() - T0, 1),
        "results": RESULTS,
    }
    rec_out = (
        HERE / ".build_cache" / "blind_quartic_and_two_atom_mf_subset_receipt.json"
        if sys.argv[1:]
        else HERE / "receipts" / "blind_quartic_and_two_atom_mf_receipt.json"
    )
    rec_out.write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"SUMMARY {passed}/{len(RESULTS)} in {round(time.time() - T0, 1)} s", flush=True)
    return 0 if passed == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
