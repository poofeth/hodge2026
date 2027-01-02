#!/usr/bin/env python3
"""verify_wave3c_multiatom_and_qlift.py

Standalone verifier for Wave 3c thread 3.  Compiles both portable C++20 kernels on demand into
`.build_cache/`, regenerates any missing fixture from its recorded seed, and re-runs every blind
cascade from `(F, P_target)` rather than trusting fixture metadata.

  python3 verify_wave3c_multiatom_and_qlift.py            # quick mode, the default
  python3 verify_wave3c_multiatom_and_qlift.py --quick
  python3 verify_wave3c_multiatom_and_qlift.py --full
  python3 verify_wave3c_multiatom_and_qlift.py --list

Quick mode re-runs the five atom cone cascade end to end, including the independent C++20 kernel
acceptance, plus the cheap algebraic checks and one negative control.  Full mode adds every other
instance, the rank ladder on the sixteen plane configuration, the ciplusres colon profile, the
exact characteristic zero lifts and the quartic commutant wiring.

Exit code 0 when every selected check passes.
"""
from __future__ import annotations

import argparse
import json
import random
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))

SCRATCH = HERE / ".build_cache" / "scratch"
DATA = HERE / "data"

CHECKS: list[dict] = []
_T0 = time.time()


def record(cid: str, tier: str, ok: bool, detail, mode: str) -> bool:
    CHECKS.append({"id": cid, "tier": tier, "pass": bool(ok), "mode": mode,
                   "detail": detail, "t": round(time.time() - _T0, 1)})
    flag = "PASS" if ok else "FAIL"
    print(f"  [{flag}] {cid} ({tier}) {detail}", flush=True)
    return bool(ok)


def need_fixture(tag: str) -> Path:
    """Regenerate a missing fixture from the generator that owns it."""
    path = DATA / f"{tag}.json"
    if path.exists():
        return path
    gens = {"planes": "gen_planes.py", "q3atom": "gen_q3.py"}
    script = "gen_highrank.py"
    for pre, g in gens.items():
        if tag.startswith(pre):
            script = g
    print(f"    regenerating {tag} with {script} ...", flush=True)
    subprocess.run([sys.executable, "-B", str(HERE / script), tag], check=True, cwd=str(HERE))
    return path


# ---------------------------------------------------------------------------------------
# A. the two C++20 kernels
# ---------------------------------------------------------------------------------------
def check_kernels(mode: str) -> bool:
    import hlib
    ok = Path(hlib.HLAB).exists() and Path(hlib.KERNEL).exists()
    probe = hlib.run_hlab("tower", 251, {"F_monomials": [[6, 0, 0, 0, 0, 0, 1],
                                                         [0, 6, 0, 0, 0, 0, 1],
                                                         [0, 0, 6, 0, 0, 0, 1],
                                                         [0, 0, 0, 6, 0, 0, 1],
                                                         [0, 0, 0, 0, 6, 0, 1],
                                                         [0, 0, 0, 0, 0, 6, 1]]})
    ok = ok and probe.get("smooth") is True
    return record("A1", "T1", ok,
                  f"hlab and blind_mf_eval_kernel built into .build_cache, Fermat sextic smooth "
                  f"= {probe.get('smooth')}", mode)


# ---------------------------------------------------------------------------------------
# B. the cone rank one mechanism and the five atom cascade
# ---------------------------------------------------------------------------------------
def check_cone(tag: str, mode: str, expect_rank: int, expect_anchor: int,
               expect_atoms: int) -> bool:
    import w3c, score, deg5
    from hlib import NV, from_json_poly, check_mf, monomials, poly_of, rank_mod, row_space
    from blind2 import graded_annihilator
    inst = json.loads(need_fixture(tag).read_text())
    p = inst["blind"]["p"]
    rep = w3c.solve_k122_cone(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                              str(SCRATCH / f"{tag}.hdump"), verbose=False)
    good = rep.get("status") == "ok"
    good &= rep.get("hessian_rank") == expect_rank
    good &= rep.get("anchor_dim") == expect_anchor
    ct = rep.get("cone_tensor", {})
    good &= ct.get("sym_solution_dim") == 1 and ct.get("rank_one_points") == 1
    good &= len(rep.get("atoms", [])) == expect_atoms
    ok1 = record(f"B1.{tag}", "T1", good,
                 f"blind cone cascade: anchor dim {rep.get('anchor_dim')}, cone kernel dim "
                 f"{ct.get('kernel_dim')}, Sym^2 solution dim {ct.get('sym_solution_dim')}, "
                 f"{ct.get('rank_one_points')} rank one point, Hessian rank "
                 f"{rep.get('hessian_rank')}, {len(rep.get('atoms', []))} atoms, "
                 f"status {rep.get('status')}", mode)
    if not good:
        return False
    F = from_json_poly(inst["blind"]["F1"])
    mfs = []
    for at in rep["atoms"]:
        A = [[from_json_poly(f) for f in r] for r in at["A"]]
        B = [[from_json_poly(f) for f in r] for r in at["B"]]
        mfs.append(check_mf(A, B, F, p))
    ok2 = record(f"B2.{tag}", "T1", all(mfs),
                 f"A B = B A = F I_4 on all {len(mfs)} recovered rank 4 blocks", mode)
    # Quick mode asks the independent kernel to verify the recorded weight vector with one call;
    # full mode additionally re-fits the weights, which costs one Kapustin-Li computation per
    # block.  Either way the acceptance itself is the C++20 kernel's, not this script's.
    from w3lib import kernel_eval
    rec_path = DATA / f"{tag}_w3c_report.json"
    wrec = None
    if mode == "quick" and rec_path.exists():
        wrec = (json.loads(rec_path.read_text()).get("acceptance") or {}).get("weights")
    if wrec is not None:
        blocks = score.blocks_of(rep["atoms"])
        ev = kernel_eval(inst["blind"]["F1"], inst["blind"]["P_target"],
                         [(A, B, w) for (A, B), w in zip(blocks, wrec)], p, cid=f"verify_{tag}")
        acc = {"status": ev.get("status"), "weights": wrec,
               "kernel": {kk: ev.get(kk) for kk in ("status", "total_rank", "c_scale",
                                                    "r12_mismatches")}}
    else:
        acc = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"], p,
                           f"verify_{tag}")
    k = acc.get("kernel") or {}
    ok3 = record(f"B3.{tag}", "T1",
                 acc.get("status") == "PASS" and k.get("c_scale") == 1
                 and k.get("r12_mismatches") == 0 and k.get("total_rank") == 4 * expect_atoms,
                 f"independent C++20 kernel: {acc.get('status')}, total_rank "
                 f"{k.get('total_rank')}, c_scale {k.get('c_scale')}, r12_mismatches "
                 f"{k.get('r12_mismatches')}, weights {acc.get('weights')}", mode)
    planted = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    recov = [[from_json_poly(g) for g in at["gens"]] for at in rep["atoms"]]
    perm, _ = score.ideal_match(recov, planted, p, deg=3)
    ok4 = record(f"B4.{tag}", "T1", perm is not None,
                 f"every recovered ideal equals a planted one, permutation {perm}", mode)
    # negative control: the same mechanism on a random subspace of the same shape finds no cone
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"))
    rng = np.random.default_rng(20270118)
    nrand = ann["a"][5].shape[0]
    rr = row_space(rng.integers(0, p, size=(nrand, len(monomials(5)))), p)
    K, n, ir = deg5.cone_tensor(rr, 5, p)
    pts = deg5.rank_one_points(K, NV, n, p) if K.shape[0] else {"sym_solution_dim": 0,
                                                                "points": []}
    ok5 = record(f"N3.{tag}", "T1", len(pts["points"]) == 0,
                 f"planted fault, random degree 5 subspace of dimension {nrand}: cone kernel dim "
                 f"{K.shape[0]}, rank one points {len(pts['points'])} (expected 0)", mode)
    return ok1 and ok2 and ok3 and ok4 and ok5


# ---------------------------------------------------------------------------------------
# C. the degree 5 rank 2 syzygy cascade
# ---------------------------------------------------------------------------------------
def check_mix(mode: str) -> bool:
    import w3c, score
    from hlib import from_json_poly, check_mf
    tag = "mix4_222_122x3"
    inst = json.loads(need_fixture(tag).read_text())
    p = inst["blind"]["p"]
    rep = w3c.solve_mix_deg5(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"), verbose=False)
    sy = rep.get("deg5_syzygies", {})
    good = (rep.get("status") == "ok" and rep.get("hessian_rank") == 254
            and rep.get("anchor_dim") == 21 and sy.get("dim") == 3
            and sy.get("rank_profile") == {"2": 3} and rep.get("quadric_net_dim") == 3
            and rep.get("linear_product_degree") == 3 and len(rep.get("atoms", [])) == 4)
    ok1 = record("C1", "T1", good,
                 f"blind degree 5 syzygy cascade on {tag}: anchor dim {rep.get('anchor_dim')}, "
                 f"syzygy module dim {sy.get('dim')} rank profile {sy.get('rank_profile')}, "
                 f"quadric net dim {rep.get('quadric_net_dim')}, linear product degree "
                 f"{rep.get('linear_product_degree')}, Hessian rank {rep.get('hessian_rank')}, "
                 f"status {rep.get('status')}", mode)
    if not good:
        return False
    F = from_json_poly(inst["blind"]["F1"])
    mfs = [check_mf([[from_json_poly(f) for f in r] for r in at["A"]],
                    [[from_json_poly(f) for f in r] for r in at["B"]], F, p)
           for at in rep["atoms"]]
    ok2 = record("C2", "T1", all(mfs), f"A B = B A = F I_4 on all {len(mfs)} blocks", mode)
    acc = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"], p,
                       "verify_mix4")
    k = acc.get("kernel") or {}
    ok3 = record("C3", "T1",
                 acc.get("status") == "PASS" and k.get("total_rank") == 16
                 and k.get("c_scale") == 1 and k.get("r12_mismatches") == 0,
                 f"independent kernel: {acc.get('status')}, total_rank {k.get('total_rank')}, "
                 f"c_scale {k.get('c_scale')}, r12_mismatches {k.get('r12_mismatches')}", mode)
    planted = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    recov = [[from_json_poly(g) for g in at["gens"]] for at in rep["atoms"]]
    perm, _ = score.ideal_match(recov, planted, p, deg=3)
    ok4 = record("C4", "T1", perm is not None,
                 f"every recovered ideal equals a planted one, permutation {perm}", mode)
    # the measured boundary: mix3 has the structured syzygy but a reduced basis hides it
    tag3 = "mix3_222_222_122"
    inst3 = json.loads(need_fixture(tag3).read_text())
    rep3 = w3c.solve_mix_deg5(inst3["blind"]["F1"], inst3["blind"]["P_target"], p,
                              str(SCRATCH / f"{tag3}.hdump"), verbose=False)
    sy3 = rep3.get("deg5_syzygies", {})
    ok5 = record("C5", "T2",
                 rep3.get("status") != "ok" and rep3.get("anchor_dim") == 43
                 and sy3.get("dim") == 329 and sy3.get("rank_profile") == {"21": 329},
                 f"measured boundary on {tag3}: anchor dim {rep3.get('anchor_dim')}, syzygy "
                 f"module dim {sy3.get('dim')} rank profile {sy3.get('rank_profile')}, cascade "
                 f"refuses with status {rep3.get('status')!r} (source "
                 f"{43 * 21} above target dim S_7 = 792)", mode)
    return ok1 and ok2 and ok3 and ok4 and ok5


# ---------------------------------------------------------------------------------------
# D. the rank ladder closed form
# ---------------------------------------------------------------------------------------
def check_ladder(tags: list[str], mode: str) -> bool:
    import ladder
    from hlib import from_json_poly
    allok = True
    for tag in tags:
        inst = json.loads(need_fixture(tag).read_text())
        p = inst["blind"]["p"]
        F = from_json_poly(inst["blind"]["F1"])
        atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        b = ladder.pair_bound(F, atoms, p)
        meas = inst["meta"]["hessian_rank"]
        singles = [q["single_bound"] for q in b.get("per_atom", [])]
        ok = b.get("rank_bound") == meas
        allok &= record(f"D1.{tag}", "T1", ok,
                        f"linkage pair closed form {b.get('rank_bound')} equals the measured "
                        f"Hessian rank {meas}; per atom contributions "
                        f"{sorted(set(singles))} over {len(singles)} atoms", mode)
    return allok


# ---------------------------------------------------------------------------------------
# E. the sixteen plane configuration and its blind fingerprint
# ---------------------------------------------------------------------------------------
def check_planes(mode: str) -> bool:
    from blind2 import graded_annihilator, fingerprint
    from hlib import (from_json_poly, ideal_degree_part, intersect_rowspaces, pdiff, rank_mod,
                      row_space, vec_of)
    tag = "planes16"
    inst = json.loads(need_fixture(tag).read_text())
    p = inst["blind"]["p"]
    ok1 = record("E1", "T1", inst["meta"]["hessian_rank"] == 304 and inst["meta"]["atoms"] == 16,
                 f"fixture: {inst['meta']['atoms']} disjoint planes, common degree 6 system dim "
                 f"{inst['meta']['common_degree6_dim']}, measured Hessian rank "
                 f"{inst['meta']['hessian_rank']}", mode)
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"))
    fp = fingerprint(ann, p)
    ok2 = record("E2", "T1", fp["hessian_rank"] == 304,
                 f"re-measured blind: annihilator dims {fp['annihilator_dims']}, Hessian rank "
                 f"{fp['hessian_rank']}", mode)
    F = from_json_poly(inst["blind"]["F1"])
    J5 = row_space(np.array([vec_of(pdiff(F, j, p), 5, p) for j in range(6)], dtype=np.int64), p)
    a5 = row_space(ann["a"][5], p)
    joint = int(rank_mod(np.vstack([a5, J5]), p))
    ok3 = record("E3", "T2", joint == a5.shape[0] == J5.shape[0] == 6,
                 f"the degree 5 annihilator is exactly Jac(F)_5: dims {a5.shape[0]} and "
                 f"{J5.shape[0]}, joint rank {joint}, so it carries no atom structure", mode)
    C = None
    for at in inst["hidden"]["atoms"]:
        R = row_space(ideal_degree_part([from_json_poly(g) for g in at["gens"]], 6, p), p)
        C = R if C is None else intersect_rowspaces(C, R, p)
    a6 = row_space(ann["a"][6], p)
    inside = int(rank_mod(np.vstack([a6, C]), p)) == a6.shape[0]
    ok4 = record("E4", "T2", inside and C.shape[0] == 14 and a6.shape[0] == 158,
                 f"the common degree 6 system has dimension {C.shape[0]} inside the "
                 f"{a6.shape[0]} dimensional degree 6 annihilator: {inside}", mode)
    return ok1 and ok2 and ok3 and ok4


# ---------------------------------------------------------------------------------------
# F. the ciplusres colon profile
# ---------------------------------------------------------------------------------------
def check_ciplusres(mode: str) -> bool:
    from blind2 import graded_annihilator, fingerprint
    from hlib import from_json_poly, monomials, pmul, poly_of, rank_mod, row_space, vec_of
    from probe_ci import colon_dim
    from w3lib import in_span
    tag = "ciplusres_222_223"
    inst = json.loads(need_fixture(tag).read_text())
    p = inst["blind"]["p"]
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"))
    fp = fingerprint(ann, p)
    a4 = ann["a"][4]
    rng = np.random.default_rng(20270116)
    rand = [colon_dim(poly_of(rng.integers(0, p, size=len(monomials(2))), 2, p), a4, p)
            for _ in range(4)]
    u = [from_json_poly(t) for t in inst["hidden"]["u"]]
    up = [from_json_poly(t) for t in inst["hidden"]["up"]]
    tu = [colon_dim(f, a4, p) for f in u]
    tup = [colon_dim(f, a4, p) for f in up if max(sum(m) for m in f) == 2]
    segre = [in_span(a4, vec_of(pmul(a, b, p), 4, p), p)
             for a in u for b in up if max(sum(m) for m in b) == 2]
    net = np.array([vec_of(f, 2, p) for f in u + [g for g in up
                                                  if max(sum(m) for m in g) == 2]],
                   dtype=np.int64)
    ok = (fp["hessian_rank"] == 192 and all(t == 0 for t in rand) and tu == [2, 2, 2]
          and tup == [3, 3] and all(segre) and int(rank_mod(net, p)) == 5)
    return record("F1", "T3", ok,
                  f"colon profile tau: {rand} on random quadrics, {tu} on the (2,2,2) "
                  f"generators, {tup} on the (2,2,3) quadric generators; all "
                  f"{len(segre)} Segre products inside the anchor: {all(segre)}; planted net "
                  f"space dim {int(rank_mod(net, p))}; Hessian rank {fp['hessian_rank']}", mode)


# ---------------------------------------------------------------------------------------
# G. the exact characteristic zero lift of three atoms
# ---------------------------------------------------------------------------------------
def check_qlift(tag: str, mode: str) -> bool:
    import w3c
    from qlift import kernel_accept_mod
    from qq import zfrom_json, zcheck_mf, zmod, rref_frac
    from hlib import monomials
    inst = json.loads(need_fixture(tag).read_text())
    F = zfrom_json(inst["blind"]["F1"])
    P = zfrom_json(inst["blind"]["P_target"])
    solve = inst["meta"]["solve_primes"]
    rep = w3c.lift_k_atom(F, P, solve[:3], str(SCRATCH), 3, check_prime=solve[3], verbose=False,
                          tag=tag)
    good = (rep.get("status") == "ok" and rep.get("mf_identity_over_Q") is True
            and rep.get("class_identity_over_Q") is True
            and rep.get("check_prime_agrees") is True)
    piv = [rep["per_prime"][str(q)]["pivots"] for q in solve[:3]]
    good &= all(x == piv[0] for x in piv)
    ok1 = record(f"G1.{tag}", "T1", good,
                 f"blind lift at {solve[:3]}: identical net pivot tuples {piv[0]}, check prime "
                 f"{rep.get('check_prime')} agrees {rep.get('check_prime_agrees')}, "
                 f"A B = B A = F I_4 over Q {rep.get('mf_identity_over_Q')}, exact class "
                 f"identity {rep.get('class_identity_over_Q')}, status {rep.get('status')}",
                 mode)
    if not good:
        return False
    wq = [Fraction(x) for x in rep["weights_over_Q"]]
    planted = sorted(Fraction(x) for x in inst["hidden"]["weights"])
    ok2 = record(f"G2.{tag}", "T1", sorted(wq) == planted,
                 f"exact rational weights {[str(x) for x in wq]} equal the planted "
                 f"{inst['hidden']['weights']} as a multiset", mode)
    mons = monomials(2)

    def key(uu):
        R, pv = rref_frac([[Fraction(f.get(m, 0)) for m in mons] for f in uu])
        return (tuple(pv), tuple(tuple(r) for r in R if any(r)))

    pk = sorted(key([zfrom_json(g) for g in at["gens"]]) for at in inst["hidden"]["atoms"])
    rk = sorted(key(a["u"]) for a in rep["atoms"])
    ok3 = record(f"G3.{tag}", "T1", pk == rk,
                 "the three recovered nets equal the planted nets over Q, by canonical echelon "
                 "form", mode)
    kres = {}
    for q in inst["meta"]["eval_primes"]:
        wm = [(int(x.numerator) * pow(int(x.denominator), q - 2, q)) % q for x in wq]
        blocks = [(a["A"], a["B"], wm[i]) for i, a in enumerate(rep["atoms"])]
        kres[q] = kernel_accept_mod(F, P, blocks, q, cid=f"verify_{tag}_{q}")
    ok4 = record(f"G4.{tag}", "T1",
                 all(v.get("status") == "PASS" and v.get("total_rank") == 12
                     and v.get("c_scale") == 1 and v.get("r12_mismatches") == 0
                     for v in kres.values()),
                 f"independent kernel on the rational blocks reduced at "
                 f"{list(kres)}: {[v.get('status') for v in kres.values()]}, total_rank "
                 f"{[v.get('total_rank') for v in kres.values()]}", mode)
    # planted fault: one rational coefficient of a lifted block breaks the identity over Q
    Ab = [[dict(f) for f in r] for r in rep["atoms"][0]["A"]]
    for i in range(len(Ab)):
        for j in range(len(Ab[i])):
            if Ab[i][j]:
                k0 = sorted(Ab[i][j])[0]
                Ab[i][j][k0] = Ab[i][j][k0] + 1
                break
        else:
            continue
        break
    ok5 = record(f"Q6.{tag}", "T1", not zcheck_mf(Ab, rep["atoms"][0]["B"], F),
                 "planted fault: one corrupted rational coefficient breaks "
                 "A B = B A = F I_4 over Q", mode)
    return ok1 and ok2 and ok3 and ok4 and ok5


# ---------------------------------------------------------------------------------------
# H. the quartic commutant wiring
# ---------------------------------------------------------------------------------------
def check_quartic(mode: str) -> bool:
    """The commutant wiring, and the measured fact that the certified answer is not unique."""
    import w3c
    from blind2 import colon_certificate, graded_annihilator, residual_generators
    from hlib import (check_mf, minimize_mf, pclean, pdeg, poly_of, rank_mod, row_space, vec_of)
    from qlift import kernel_accept_mod
    from qq import zfrom_json, zmod, zto_json
    from w3lib import build_residual_mf, span_rows
    tag = "qquartic_222_222"
    inst = json.loads(need_fixture(tag).read_text())
    F = zfrom_json(inst["blind"]["F1"])
    P = zfrom_json(inst["blind"]["P_target"])
    pr = 251
    dump = str(SCRATCH / f"{tag}_{pr}.hdump")
    certified, spaces = [], []
    for bi in range(10):
        out, info = w3c.quartic_split_mod(F, P, pr, dump, basis_index=bi)
        if out is None:
            continue
        U = row_space(out["U"] % pr, pr)
        key = tuple(U.reshape(-1).tolist())
        if key not in spaces:
            spaces.append(key)
        certified.append((bi, out, info))
    ok1 = record("H1", "T1", len(certified) > 0,
                 f"prime independent quartic split at p = {pr} with integer bases certifies at "
                 f"basis indices {[c[0] for c in certified]} of 10", mode)
    if not certified:
        return False
    bi, out, info = certified[0]
    ok2 = record("H2", "T1",
                 info["hessian_rank"] == 182 and info["anchor_dim"] == 15
                 and info["linkage_plane_dim"] == 6 and out["commutant"].shape[0] == 2,
                 f"degree 4 anchor dim {info['anchor_dim']}, Hessian rank "
                 f"{info['hessian_rank']}, linkage plane dim {info['linkage_plane_dim']}, "
                 f"commutant algebra span(I, e) has dimension {out['commutant'].shape[0]}", mode)
    ok3 = record("H3", "T1",
                 info["support_plane_pivots"][0] == info["support_plane_pivots"][1],
                 f"the two support planes share the pivot tuple "
                 f"{info['support_plane_pivots'][0]}, so pivot ordering cannot order them and "
                 f"the commutant encoding is required", mode)
    # the certified answer is not the planted one, and it is still a valid blind solution
    u = [zfrom_json(t) for t in inst["hidden"]["u"]]
    up = [zfrom_json(t) for t in inst["hidden"]["up"]]
    Pl = row_space(np.array([vec_of(zmod(f, pr), 2, pr) for f in u + up], dtype=np.int64), pr)
    U = row_space(out["U"] % pr, pr)
    joint = int(rank_mod(np.vstack([U, Pl]), pr))
    ok4 = record("H4", "T3", joint == 12,
                 f"the certified six dimensional net space is transverse to the planted "
                 f"span(u) + span(u'): joint rank {joint} out of 6 plus 6", mode)
    F1 = zmod(F, pr)
    ann = graded_annihilator(zto_json(F1), zto_json(zmod(P, pr)), pr, dump)
    verdicts = []
    for a, T in enumerate(out["planes"]):
        q = [poly_of(r, 2, pr) for r in T]
        other = [poly_of(r, 2, pr) for r in out["planes"][1 - a]]
        w, winfo = residual_generators(ann["a"], q, other, pr)
        if w is None:
            continue
        col = colon_certificate(F1, span_rows(w, 4, pr), 4, pr)
        if not (col.shape[0] == 3
                and rank_mod(np.vstack([row_space(col, pr), row_space(T % pr, pr)]), pr) == 3):
            continue
        try:
            A, B, data = build_residual_mf(q, w, F1, pr)
        except Exception:
            continue
        Am, Bm, canc = minimize_mf(A, B, pr)
        degs = sorted({pdeg(f) for r in Am + Bm for f in r if pclean(f, pr)})
        ker = kernel_accept_mod(F1, zmod(P, pr), [(Am, Bm, 1)], pr, cid=f"verify_qq_{a}")
        verdicts.append({"plane": a, "w_degrees": winfo["generator_degrees"],
                         "raw_rank": len(A), "reduced_rank": len(Am), "entry_degrees": degs,
                         "mf": bool(check_mf(Am, Bm, F1, pr)), "kernel": ker})
    ok5 = record("H5", "T3",
                 len(verdicts) == 2
                 and all(v["mf"] and v["kernel"].get("status") == "PASS"
                         and v["kernel"].get("total_rank") == 6
                         and v["kernel"].get("r12_mismatches") == 0 for v in verdicts)
                 and all(v["kernel"].get("c_scale") == (pr + 1) // 2 for v in verdicts),
                 f"that transverse answer is still a valid blind solution: reduced rank "
                 f"{[v['reduced_rank'] for v in verdicts]}, entry degrees "
                 f"{verdicts[0]['entry_degrees'] if verdicts else None}, "
                 f"A B = B A = F_1 I_6 {[v['mf'] for v in verdicts]}, kernel "
                 f"{[v['kernel'].get('status') for v in verdicts]} with c_scale "
                 f"{[v['kernel'].get('c_scale') for v in verdicts]}, which is 1/2 modulo {pr}",
                 mode)
    ok6 = record("H6", "T3", len(spaces) > 1,
                 f"the certified answer is not unique: {len(spaces)} distinct net spaces over 10 "
                 f"fixed integer bases at p = {pr}, so no rational representative exists to CRT "
                 f"and the lift cannot close on this family", mode)
    return ok1 and ok2 and ok3 and ok4 and ok5 and ok6


# ---------------------------------------------------------------------------------------
# I. negative controls on the blind cascades
# ---------------------------------------------------------------------------------------
def check_controls(mode: str) -> bool:
    import w3c, score
    from hlib import from_json_poly, rand_form, to_json_poly
    from w3lib import kernel_eval
    tag = "k122_k5"
    inst = json.loads(need_fixture(tag).read_text())
    p = inst["blind"]["p"]
    rep = w3c.solve_k122_cone(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                              str(SCRATCH / f"{tag}.hdump"), verbose=False)
    if rep.get("status") != "ok":
        return record("N0", "T1", False, "the positive control cascade did not run", mode)
    rng = random.Random(20270119)
    Pr = to_json_poly(rand_form(12, p, rng))
    a2 = score.accept(inst["blind"]["F1"], Pr, rep["atoms"], p, "verifyN2")
    ok2 = record("N2", "T1", a2.get("status") != "PASS",
                 f"planted fault, random degree 12 target: {a2.get('status')}", mode)
    a4 = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"][:1], p,
                      "verifyN4")
    ok4 = record("N4", "T1", a4.get("status") != "PASS",
                 f"planted fault, one atom alone against the five atom target: "
                 f"{a4.get('status')}", mode)
    aref = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"], p,
                        "verifyN5ref")
    w = aref.get("weights")
    blocks = score.blocks_of(rep["atoms"])
    ev = kernel_eval(inst["blind"]["F1"], inst["blind"]["P_target"],
                     [(A, B, wi) for (A, B), wi in zip(blocks, w[1:] + w[:1])], p, cid="verifyN5")
    ok5 = record("N5", "T1", ev.get("status") != "PASS",
                 f"planted fault, the five fitted weights rotated: {ev.get('status')}", mode)
    tag4 = "mix4_222_122x3"
    inst4 = json.loads(need_fixture(tag4).read_text())
    rep6 = w3c.solve_mix_deg5(inst4["blind"]["F1"], to_json_poly(rand_form(12, p, rng)), p,
                              str(SCRATCH / "verifyN6.hdump"), verbose=False)
    ok6 = record("N6", "T1", rep6.get("status") != "ok",
                 f"planted fault, degree 5 syzygy cascade on a random target: "
                 f"{rep6.get('status')!r}", mode)
    return ok2 and ok4 and ok5 and ok6


# ---------------------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="every check")
    ap.add_argument("--quick", action="store_true", help="the default, under a minute")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list:
        print("quick: A1, then B1-B4 and N3 on k122_k5")
        print("full : the above plus k122_k5b, C1-C5, D1 on every fixture, E1-E4, F1, "
              "G1-G5 on both Z fixtures, H1-H6, N2, N4, N5, N6")
        return 0
    full = args.full and not args.quick
    mode = "full" if full else "quick"
    SCRATCH.mkdir(parents=True, exist_ok=True)
    print(f"Wave 3c verifier, mode = {mode}", flush=True)
    ok = True
    ok &= check_kernels(mode)
    ok &= check_cone("k122_k5", mode, 270, 7, 5)
    if full:
        ok &= check_ladder(["mix2_223_223"], mode)
        ok &= check_cone("k122_k5b", mode, 270, 7, 5)
        ok &= check_mix(mode)
        ok &= check_ladder(["tri3a_222x3", "k122_k5", "mix4_222_122x3", "mix3_222_222_122",
                            "k122_k3", "k122_k4", "mix2_333_222", "mix3_222_122_122",
                            "planes8", "planes16"], mode)
        ok &= check_planes(mode)
        ok &= check_ciplusres(mode)
        ok &= check_qlift("q3atom_222x3", mode)
        ok &= check_qlift("q3atom2_222x3", mode)
        ok &= check_quartic(mode)
        ok &= check_controls(mode)
    npass = sum(1 for c in CHECKS if c["pass"])
    print(f"\n{npass} / {len(CHECKS)} checks passed in {time.time() - _T0:.1f} s "
          f"(mode {mode})", flush=True)
    out = {"mode": mode, "checks": CHECKS, "passed": npass, "total": len(CHECKS),
           "seconds": round(time.time() - _T0, 1), "all_pass": bool(ok and npass == len(CHECKS))}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / f"verify_{mode}_last_run.json").write_text(
        json.dumps(out, indent=1, default=str))
    return 0 if (ok and npass == len(CHECKS)) else 1


if __name__ == "__main__":
    sys.exit(main())
