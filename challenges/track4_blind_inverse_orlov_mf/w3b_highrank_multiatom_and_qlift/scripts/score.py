#!/usr/bin/env python3
"""score.py: weight fitting, independent C++20 kernel acceptance, and hidden section scoring.

Nothing here is used by the blind cascades. The weight fit and the kernel call turn a list of
recovered matrix factorization blocks into the acceptance verdict, and the scoring functions
compare recovered ideals against the planted ones only after the blind work is finished.
"""
from __future__ import annotations

import numpy as np

from hlib import check_mf, from_json_poly, ideal_degree_part, pdeg, rank_mod, row_space
from w3lib import canon_vec, compute_kl, fit_weights, kernel_eval


def blocks_of(rep_atoms: list[dict]):
    """(A, B) matrices of every recovered atom, as sparse polynomial dictionaries."""
    out = []
    for at in rep_atoms:
        A = [[from_json_poly(f) for f in row] for row in at["A"]]
        B = [[from_json_poly(f) for f in row] for row in at["B"]]
        out.append((A, B))
    return out


def accept(F_json, P_json, rep_atoms: list[dict], p: int, cid: str, extra=None) -> dict:
    """Fit the unknown weights, then ask the independent kernel to accept the weighted sum."""
    F = from_json_poly(F_json)
    blocks = blocks_of(rep_atoms) + (extra or [])
    out: dict = {"blocks": len(blocks)}
    for i, (A, B) in enumerate(blocks):
        if not check_mf(A, B, F, p):
            out["status"] = f"block {i} fails A B = B A = F I"
            return out
    out["mf_identity_all_blocks"] = True
    kl_batch = compute_kl(F, [(A, B, 1) for A, B in blocks], p, emit_per_block=True)
    if kl_batch.get("status") != "OK" or "per_block_canonical_monomials" not in kl_batch:
        out["status"] = "kapustin-li computation failed"
        out["raw"] = str(kl_batch)[:160]
        return out
    vecs = [canon_vec(mons, p) for mons in kl_batch["per_block_canonical_monomials"]]
    out["atom_class_rank"] = int(rank_mod(np.array(vecs, dtype=np.int64), p))
    tgt = canon_vec(P_json, p)
    w = fit_weights(vecs, tgt, p)
    out["weights"] = w
    if w is None:
        out["status"] = "no weight vector reproduces the target class"
        return out
    ev = kernel_eval(F_json, P_json, [(A, B, wi) for (A, B), wi in zip(blocks, w)], p, cid=cid)
    out["kernel"] = {k: ev.get(k) for k in ("status", "total_rank", "c_scale",
                                            "r12_mismatches", "blocks_verified")}
    out["status"] = "PASS" if ev.get("status") == "PASS" else "FAIL"
    out["kernel_raw_status"] = ev.get("status")
    return out


def ideal_match(recovered: list[list[dict]], planted: list[list[dict]], p: int, deg: int = 3):
    """Match recovered complete intersections to planted ones by equality of the degree `deg`
    piece of the ideal. Returns (permutation or None, detail)."""
    R = [row_space(ideal_degree_part(r, deg, p), p) for r in recovered]
    Pl = [row_space(ideal_degree_part(q, deg, p), p) for q in planted]
    detail = []
    perm = []
    for i, Ri in enumerate(R):
        hit = None
        row = []
        for j, Pj in enumerate(Pl):
            joint = int(rank_mod(np.vstack([Ri, Pj]), p))
            row.append(joint)
            if joint == Ri.shape[0] == Pj.shape[0]:
                hit = j
        detail.append({"recovered": i, "dim": int(Ri.shape[0]), "joint_with_planted": row,
                       "equals_planted": hit})
        perm.append(hit)
    ok = (None not in perm) and len(set(perm)) == len(perm)
    return (perm if ok else None), detail


def gen_degree_profile(gens: list[list[dict]]) -> list[list[int]]:
    return [sorted(pdeg(f) for f in g) for g in gens]
