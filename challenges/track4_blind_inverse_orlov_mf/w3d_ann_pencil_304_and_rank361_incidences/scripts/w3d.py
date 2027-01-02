#!/usr/bin/env python3
"""w3d.py: the Wave 3d blind cascade built on the annihilator-ideal pencil of pencil.py.

One entry point, `solve_pencil`, takes the blind pair (F, P_target) and a prime and returns the
recovered atom ideals, the fitted weights and the verdict of the independent C++20 acceptance
kernel.  No profile hint, no oracle, no search, and no syzygy module surfacing step: the only
inputs are F, P_target and p.

The profile of each atom is read off the dimensions of Ann(P_a)_1, Ann(P_a)_2 and Ann(P_a)_3,
which the pencil makes computable by a tiny linear system.  A block is accepted as a complete
intersection atom when three minimal generators come back and they form a regular sequence whose
Koszul factorization of F exists; other blocks are reported and skipped, which is how the
overlap blocks of a configuration whose per atom ranks do not add are separated from the atoms.
"""
from __future__ import annotations

import random
import time
from itertools import combinations

import numpy as np

from hlib import (from_json_poly, inv_mod, pclean, pdeg, poly_of, rank_mod, row_space,
                  to_json_poly, vec_of)
from katom import atom_from_generators, is_regular_sequence
from pencil import (ann12, atom_annihilator, atom_generators, block_projectors,
                    pencil_blocks)
from w3lib import canon_vec, compute_kl, fit_weights, kernel_eval, solve_multipliers


def solve_pencil(F_json, P_json, p: int, dump_path: str, seed: int = 20270102,
                 max_gens: int = 40, verbose: bool = True, run_kernel: bool = True,
                 cid: str = "w3d", stale_limit: int = 16, dmax: int = 4,
                 cap: int = 6, randomize: bool = True) -> dict:
    """Blind multi atom recovery from (F, P_target) by the annihilator-ideal pencil."""
    t0 = time.time()
    F = from_json_poly(F_json)
    out: dict = {"status": "running", "p": int(p)}
    meta = ann12(F_json, P_json, p, dump_path, max_gens=max_gens,
                 stale_limit=stale_limit, seed=seed, randomize=randomize)
    if meta.get("status") != "OK":
        return {"status": "ann12_failed", "detail": str(meta)[:300]}
    out["hessian_rank"] = int(meta["hessian_rank"])
    out["nprime_dim"] = int(meta["nprime_dim"])
    out["cond_rank"] = int(meta["cond_rank"])
    out["r12"] = int(meta["r12"])
    out["ann6_dim_R6"] = int(meta["ann6_dim_R6"])
    out["ann12_seconds"] = round(time.time() - t0, 1)
    if verbose:
        print(f"  [pencil] hessian_rank {out['hessian_rank']}, dim N' {out['nprime_dim']}, "
              f"cond_rank {out['cond_rank']} of {out['r12']} ({out['ann12_seconds']} s)", flush=True)

    rng = random.Random(seed)
    rep = pencil_blocks(dump_path, p, rng)
    out["pencil_status"] = rep["status"]
    out["block_dims"] = rep.get("block_dims")
    out["eigenvalues"] = rep.get("eigenvalues")
    if rep["status"] != "ok":
        out["status"] = "pencil_failed"
        out["tries"] = rep.get("tries")
        return out
    if verbose:
        print(f"  [pencil] dim A_6 {rep['dim_A6']}, blocks {rep['block_dims']}", flush=True)

    proj = block_projectors(rep, p)
    atoms, skipped = [], []
    for a in range(len(rep["block_dims"])):
        info = atom_generators(proj, a, p, dmax=dmax, cap=cap)
        rec = {"block": int(rep["block_dims"][a]), "ann_dims": info["ann_dims"],
               "gen_degrees": info["degrees"]}
        gens = [g for g in info["gens"] if pclean(g, p)]
        if len(gens) < 3 or len(gens) > cap:
            rec["reject"] = f"{len(gens)} minimal generators, no triple tested"
            skipped.append(rec)
            continue
        # The annihilator also carries the residual generators and the Jacobian ideal, so the
        # triple that cuts the atom is selected by the Koszul factorization of F and nothing else.
        at, chosen, scanned = None, None, 0
        for trip in combinations(range(len(gens)), 3):
            cand = [gens[i] for i in trip]
            at = atom_from_generators(F, cand, p)
            if at is not None:
                chosen = [info["degrees"][i] for i in trip]
                break
        if at is None:
            # A graded piece of the annihilator can carry the atom generator only as a
            # combination: the complement in degree d mixes the atom generator with a residual
            # generator of the same degree.  When that complement is a pencil, every point of
            # P^1(F_p) is tested, which is a bounded scan of p + 1 candidates and no oracle.
            at, chosen, scanned = _pencil_line_scan(F, info, p)
        rec["line_scan_candidates"] = scanned
        if at is None:
            rec["reject"] = "no triple admits a Koszul factorization of F"
            skipped.append(rec)
            continue
        rec["chosen_degrees"] = chosen
        rec["entry_degrees"] = at["entry_degrees"]
        rec["partner_degrees"] = [pdeg(f) for f in at["partner"]]
        atoms.append({"block_index": a, "atom": at, "rec": rec})
    out["skipped_blocks"] = skipped
    out["atom_count"] = len(atoms)
    out["atoms"] = [x["rec"] for x in atoms]
    if verbose:
        print(f"  [pencil] {len(atoms)} complete intersection atoms, {len(skipped)} blocks skipped",
              flush=True)
    if not atoms:
        out["status"] = "no_atoms"
        return out

    kls = [compute_kl(F, [(x["atom"]["A"], x["atom"]["B"], 1)], p) for x in atoms]
    if any(k.get("status") != "OK" for k in kls):
        out["status"] = "kl_failed"
        return out
    vecs = [canon_vec(k["P_canonical_monomials"], p) for k in kls]
    out["atom_class_rank"] = int(rank_mod(np.array(vecs, dtype=np.int64), p))
    target = canon_vec(P_json, p)
    w = fit_weights(vecs, target, p)
    out["weights"] = w
    if w is None:
        out["status"] = "weight_fit_failed"
        return out
    if verbose:
        print(f"  [pencil] atom class rank {out['atom_class_rank']}, weights {w}", flush=True)
    blocks = [(x["atom"]["A"], x["atom"]["B"], int(wi)) for x, wi in zip(atoms, w)]
    out["_blocks"] = blocks
    out["_gens"] = [x["atom"]["gens"] for x in atoms]
    if run_kernel:
        ev = kernel_eval(F_json, P_json, blocks, p, cid=cid)
        out["kernel"] = {k: ev.get(k) for k in ("status", "total_rank", "c_scale",
                                                "r12_mismatches", "blocks_ok", "verdict")}
        out["kernel_raw_keys"] = sorted(ev.keys())
        ok = (ev.get("status") in ("PASS", "OK") or ev.get("verdict") == "PASS")
        out["status"] = "solved" if ok else "kernel_reject"
    else:
        out["status"] = "solved_no_kernel"
    out["seconds"] = round(time.time() - t0, 1)
    return out



def _pencil_line_scan(F: dict, info: dict, p: int, max_candidates: int = 8192):
    """Replaces one pencil of same degree minimal generators by each point of P^1(F_p).

    A graded piece of Ann(P_a) can mix the atom generator of degree d with a residual generator
    of the same degree, so the atom generator is only one point of that pencil.  Every point of
    P^1(F_p) is tested, a bounded scan of p + 1 candidates with no oracle anywhere.  Triples are
    ordered by total generator degree, and the test F in (g_1, g_2, c)_6 runs in the quotient
    S_6 / (g_1, g_2)_6, so the Koszul factorization is built only for a survivor.

    Returns (atom, chosen degrees, candidates tested).
    """
    from hlib import ideal_degree_part, padd, pscale, vec_of
    from w3lib import complement as _comp, in_span
    gens, degs = info["gens"], info["degrees"]
    by_deg: dict[int, list[int]] = {}
    for i, d in enumerate(degs):
        by_deg.setdefault(d, []).append(i)
    Fv = vec_of(F, 6, p)
    plans = []
    for d, idx in by_deg.items():
        if len(idx) != 2:
            continue
        others = [i for i in range(len(gens)) if i not in idx]
        for rest in combinations(others, 2):
            plans.append((d + degs[rest[0]] + degs[rest[1]], d, tuple(idx), rest))
    plans.sort()
    tested = 0
    for _, d, idx, rest in plans:
        a0, a1 = gens[idx[0]], gens[idx[1]]
        base = row_space(ideal_degree_part([gens[rest[0]], gens[rest[1]]], 6, p), p)
        if in_span(base, Fv, p):
            continue               # the pair alone already contains F, so it is not a pencil case
        # coordinates on S_6 / (g_1, g_2)_6, computed once per triple shape
        full = np.eye(len(Fv), dtype=np.int64)
        comp = _comp(full, base, p)
        Basis = np.vstack([base, comp]) % p
        Binv = inv_mod(Basis, p)
        nb = base.shape[0]
        Fq = (Fv @ Binv)[nb:] % p
        for t in range(p + 1):
            c = a1 if t == p else padd(pscale(a0, 1, p), pscale(a1, t, p), p)
            tested += 1
            Cq = (ideal_degree_part([c], 6, p) @ Binv)[:, nb:] % p
            if not in_span(row_space(Cq, p), Fq, p):
                continue
            at = atom_from_generators(F, [c, gens[rest[0]], gens[rest[1]]], p)
            if at is not None:
                return at, [d, degs[rest[0]], degs[rest[1]]], tested
            if tested >= max_candidates:
                return None, None, tested
    return None, None, tested


def score_against_hidden(out: dict, inst: dict, p: int) -> dict:
    """Compares the recovered atom IDEALS with the planted ones; scoring only, never used above.

    Two generating sets cut the same atom when their degree 6 ideal pieces agree, which is the
    invariant to compare: a (1,2,2) ideal has many generating triples, since q_1 and q_2 are only
    determined modulo l S_1, so comparing raw generator spans understates the match.
    """
    from hlib import ideal_degree_part
    if "_gens" not in out:
        return {"scored": False}
    planted = [[from_json_poly(g) for g in at["gens"]]
               for at in inst.get("hidden", {}).get("atoms", [])]
    if not planted and "u" in inst.get("hidden", {}):
        planted = [[from_json_poly(g) for g in inst["hidden"]["u"]]]
        if "up" in inst["hidden"]:
            planted.append([from_json_poly(g) for g in inst["hidden"]["up"]])
    pl6 = [row_space(ideal_degree_part(g, 6, p), p) for g in planted]
    perm, matched = [], 0
    for gens in out["_gens"]:
        R = row_space(ideal_degree_part(gens, 6, p), p)
        hit = -1
        for j, B in enumerate(pl6):
            if j in perm or R.shape != B.shape:
                continue
            if rank_mod(np.vstack([R, B]), p) == R.shape[0]:
                hit = j
                break
        perm.append(hit)
        if hit >= 0:
            matched += 1
    return {"scored": True, "planted_atoms": len(planted), "recovered": len(out["_gens"]),
            "matched": matched, "permutation": perm,
            "planted_gen_degrees": [sorted(pdeg(g) for g in gl) for gl in planted],
            "recovered_gen_degrees": [sorted(pdeg(g) for g in gl) for gl in out["_gens"]],
            "bijection": bool(matched == len(planted) == len(out["_gens"])
                              and len(set(perm)) == len(perm))}


# ---------------------------------------------------------------------------------------
# exact characteristic zero lift of the pencil
# ---------------------------------------------------------------------------------------
def pencil_atoms_mod(F: dict, P_target: dict, p: int, dump_path: str, gen_degree: int = 2,
                     seed: int = 20270102, max_gens: int = 40, stale_limit: int = 16):
    """Blind atom recovery modulo p with the atom ideals in a prime independent order.

    The canonical object per atom is the subspace Ann(P_a)_{gen_degree} of S_{gen_degree}, whose
    reduced row echelon pivot columns are an invariant of the subspace and therefore agree with
    the pivots over Q at every good prime.  Sorting the atoms by that tuple fixes one and the
    same order at every prime using nothing outside the blind data.
    """
    from hlib import rref
    from qq import zmod, zto_json
    meta = ann12(zto_json(zmod(F, p)), zto_json(zmod(P_target, p)), p, dump_path,
                 max_gens=max_gens, stale_limit=stale_limit, seed=seed)
    info = {"hessian_rank": meta.get("hessian_rank"), "nprime_dim": meta.get("nprime_dim"),
            "cond_rank": meta.get("cond_rank")}
    if meta.get("status") != "OK":
        info["error"] = f"ann12 failed: {str(meta)[:200]}"
        return None, info
    rng = random.Random(seed)
    rep = pencil_blocks(dump_path, p, rng)
    info["pencil_status"] = rep["status"]
    info["block_dims"] = rep.get("block_dims")
    if rep["status"] != "ok":
        info["error"] = f"pencil did not split: {rep['status']}"
        return None, info
    proj = block_projectors(rep, p)
    nets = []
    for a in range(len(rep["block_dims"])):
        A = atom_annihilator(proj, a, gen_degree, p)
        if A.shape[0] != 3:
            continue
        R, piv = rref(A % p, p)
        nets.append((tuple(piv), R))
    nets.sort(key=lambda t: t[0])
    info["pivots"] = [list(t[0]) for t in nets]
    info["nets"] = len(nets)
    if len({t[0] for t in nets}) != len(nets):
        info["error"] = "two atom ideals share their pivot columns at this prime"
        return None, info
    return [t[1] for t in nets], info


def lift_pencil(F: dict, P_target: dict, primes: list[int], dump_dir: str, k: int,
                gen_degree: int = 2, check_prime: int | None = None, verbose: bool = True,
                tag: str = "w3dlift") -> dict:
    """Exact Q recovery of k hidden atoms from (F, P_target) through the annihilator pencil."""
    from qlift import crt_subspace, check_reduction, rows_to_forms, _fit_weights_exact
    from qq import atom_jacobian, zkoszul_block, zcheck_mf, zadd, zscale, zclean
    rep: dict = {"primes": list(primes), "k": k, "gen_degree": gen_degree, "per_prime": {}}
    mods = []
    for p in primes:
        nets, info = pencil_atoms_mod(F, P_target, p, f"{dump_dir}/{tag}_{p}.ann12",
                                      gen_degree=gen_degree)
        rep["per_prime"][str(p)] = info
        if nets is None or len(nets) != k:
            rep["status"] = (f"blind cascade at p = {p} returned "
                             f"{0 if nets is None else len(nets)} atoms, expected {k}: "
                             f"{info.get('error')}")
            return rep
        mods.append(nets)
        if verbose:
            print(f"    p = {p}: dim N' {info['nprime_dim']}, blocks {info['block_dims']}, "
                  f"pivots {info['pivots']}, hessian rank {info['hessian_rank']}", flush=True)
    lifted = []
    for j in range(k):
        Xq, sub = crt_subspace([m[j] for m in mods], primes)
        rep[f"net{j + 1}_lift"] = sub
        if Xq is None:
            rep["status"] = f"rational reconstruction of atom {j + 1} failed: {sub}"
            return rep
        lifted.append(Xq)
    if check_prime is not None:
        nets_c, cinfo = pencil_atoms_mod(F, P_target, check_prime,
                                         f"{dump_dir}/{tag}_chk_{check_prime}.ann12",
                                         gen_degree=gen_degree)
        rep["check_prime"] = check_prime
        rep["check_prime_info"] = {kk: cinfo.get(kk) for kk in
                                   ("pivots", "hessian_rank", "nprime_dim", "block_dims")}
        if nets_c is None or len(nets_c) != k:
            rep["status"] = "the independent check prime failed the cascade"
            return rep
        rep["check_prime_agrees"] = all(check_reduction(lifted[j], nets_c[j], check_prime)
                                        for j in range(k))
        if not rep["check_prime_agrees"]:
            rep["status"] = "the lift disagrees with the independent check prime"
            return rep
    atoms = []
    for j in range(k):
        u = rows_to_forms(lifted[j], gen_degree)
        res = atom_jacobian(u, F, primes[:4])
        if res is None:
            rep["status"] = f"partner triple of atom {j + 1} does not exist over Q"
            return rep
        g, J = res
        A, B = zkoszul_block(u, g)
        if not zcheck_mf(A, B, F):
            rep["status"] = f"atom {j + 1} fails A B = B A = F I over Q"
            return rep
        atoms.append({"u": u, "g": g, "J": J, "A": A, "B": B})
    rep["mf_identity_over_Q"] = True
    w = _fit_weights_exact([zscale(a["J"], -1) for a in atoms], P_target)
    rep["weights_over_Q"] = [str(x) for x in w] if w else None
    if w is None:
        rep["status"] = "no rational weight vector reproduces the target class"
        return rep
    acc: dict = {}
    for a, wa in zip(atoms, w):
        acc = zadd(acc, zscale(a["J"], -wa))
    rep["class_identity_over_Q"] = bool(zclean(acc) == zclean(P_target))
    rep["status"] = "ok"
    rep["atoms"] = atoms
    return rep
