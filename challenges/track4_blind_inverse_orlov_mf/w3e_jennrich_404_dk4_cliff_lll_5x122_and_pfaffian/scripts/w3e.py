#!/usr/bin/env python3
"""w3e.py: Wave 3e helpers shared by the builders, the blind runs and the verifier.

  klmany          the Kapustin-Li class of every block of one sextic, reduced modulo Jac(F)_12 by a
                  single reducer build inside `hlab klmany`.  The normal form is the one the
                  acceptance kernel prints in --compute-kl mode, so the vectors are comparable with
                  every P_target written by the kernel.
  solve_pencil    the Wave 3d blind cascade of w3d.solve_pencil with the per atom kernel calls
                  replaced by one klmany call.  The acceptance test is still the independent kernel.
"""
from __future__ import annotations

import json
import random
import subprocess
import tempfile
import time
from itertools import combinations
from pathlib import Path

import numpy as np

from hlib import (HLAB, from_json_poly, left_kernel, mf_block_json, pclean, pdeg, rank_mod,
                  to_json_poly)
from katom import atom_from_generators
from pencil import ann12, atom_generators, block_projectors, pencil_blocks
from w3lib import canon_vec, fit_weights, kernel_eval


def klmany(F, blocks, p: int, targets=None, timeout: int = 7200) -> dict:
    """blocks: list of (A, B) or (A, B, w); returns {'classes': [vec], 'targets': [vec]}."""
    F_json = F if isinstance(F, list) else to_json_poly(F)
    payload = {"F_monomials": F_json,
               "blocks": [mf_block_json(b[0], b[1], weight=1) for b in blocks],
               "targets": [t if isinstance(t, list) else to_json_poly(t) for t in (targets or [])]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        path = fh.name
    try:
        proc = subprocess.run([str(HLAB), "klmany", str(p), path], capture_output=True,
                              text=True, timeout=timeout)
        out = json.loads(proc.stdout)
    finally:
        Path(path).unlink()
    if out.get("status") != "OK":
        return out
    out["class_vecs"] = [canon_vec(c, p) for c in out["classes"]]
    out["target_vecs"] = [canon_vec(c, p) for c in out["targets"]]
    return out


def solve_pencil(F_json, P_json, p: int, dump_path: str, seed: int = 20270102,
                 max_gens: int = 40, verbose: bool = True, run_kernel: bool = True,
                 cid: str = "w3e", stale_limit: int = 16, dmax: int = 4, cap: int = 6,
                 randomize: bool = True, skip_blocks_below: int = 0) -> dict:
    """Blind multi atom recovery from (F, P_target), identical logic to w3d.solve_pencil."""
    from w3d import _pencil_line_scan
    t0 = time.time()
    F = from_json_poly(F_json)
    out: dict = {"status": "running", "p": int(p)}
    meta = ann12(F_json, P_json, p, dump_path, max_gens=max_gens, stale_limit=stale_limit,
                 seed=seed, randomize=randomize)
    if meta.get("status") != "OK":
        return {"status": "ann12_failed", "detail": str(meta)[:300]}
    for k in ("hessian_rank", "nprime_dim", "cond_rank", "r12", "ann6_dim_R6", "gens_used"):
        out[k] = int(meta[k]) if k in meta else None
    out["rank_progress"] = meta.get("rank_progress")
    out["ann12_seconds"] = round(time.time() - t0, 1)
    if verbose:
        print(f"  [pencil] hessian_rank {out['hessian_rank']}, dim N' {out['nprime_dim']}, "
              f"cond_rank {out['cond_rank']} of {out['r12']} ({out['ann12_seconds']} s)",
              flush=True)
    rng = random.Random(seed)
    rep = pencil_blocks_refined(dump_path, p, rng)
    out["pencil_status"] = rep["status"]
    out["refinement_splits"] = rep.get("refinement_splits")
    out["block_dims"] = rep.get("block_dims")
    out["eigenvalues"] = rep.get("eigenvalues")
    out["pencil_tries"] = rep.get("tries")
    if rep["status"] != "ok":
        out["status"] = "pencil_failed"
        return out
    if verbose:
        print(f"  [pencil] dim A_6 {rep['dim_A6']}, blocks {rep['block_dims']} "
              f"({round(time.time() - t0, 1)} s)", flush=True)
    proj = block_projectors(rep, p)
    atoms, skipped = [], []
    for a in range(len(rep["block_dims"])):
        if rep["block_dims"][a] < skip_blocks_below:
            skipped.append({"block": int(rep["block_dims"][a]), "reject": "below size floor"})
            continue
        info = atom_generators(proj, a, p, dmax=dmax, cap=cap)
        rec = {"block": int(rep["block_dims"][a]), "ann_dims": info["ann_dims"],
               "gen_degrees": info["degrees"]}
        gens = [g for g in info["gens"] if pclean(g, p)]
        # Buchsbaum-Eisenbud branch: no linear annihilator and five quadrics in degree 2
        if info["ann_dims"].get(1, 0) == 0 and info["ann_dims"].get(2) == 5:
            from pfaff import pfaffian_atom_from_quadrics
            qs = [g for g, d in zip(info["gens"], info["degrees"]) if d == 2]
            pat, pinfo = pfaffian_atom_from_quadrics(F, qs, p)
            rec["pfaffian_test"] = pinfo
            if pat is not None:
                rec["kind"] = "pfaffian"
                rec["entry_degrees"] = pinfo.get("entry_degrees")
                atoms.append({"block_index": a, "rec": rec,
                              "atom": {"A": pat["A"], "B": pat["B"], "gens": pat["quadrics"],
                                       "partner": [], "entry_degrees": pinfo.get("entry_degrees")}})
                continue
        if len(gens) < 3 or len(gens) > cap:
            rec["reject"] = f"{len(gens)} minimal generators, no triple tested"
            skipped.append(rec)
            continue
        at, chosen, scanned = None, None, 0
        for trip in combinations(range(len(gens)), 3):
            at = atom_from_generators(F, [gens[i] for i in trip], p)
            if at is not None:
                chosen = [info["degrees"][i] for i in trip]
                break
        if at is None:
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
        print(f"  [pencil] {len(atoms)} complete intersection atoms, {len(skipped)} blocks "
              f"skipped ({round(time.time() - t0, 1)} s)", flush=True)
    if not atoms:
        out["status"] = "no_atoms"
        return out
    km = klmany(F_json, [(x["atom"]["A"], x["atom"]["B"]) for x in atoms], p, targets=[P_json])
    if km.get("status") != "OK":
        out["status"] = "kl_failed"
        out["kl_detail"] = str(km)[:300]
        return out
    vecs, target = km["class_vecs"], km["target_vecs"][0]
    out["atom_class_rank"] = int(rank_mod(np.array(vecs, dtype=np.int64), p))
    w = fit_weights(vecs, target, p)
    out["weights"] = w
    if w is None:
        out["status"] = "weight_fit_failed"
        return out
    if verbose:
        print(f"  [pencil] atom class rank {out['atom_class_rank']}, weights {w} "
              f"({round(time.time() - t0, 1)} s)", flush=True)
    blocks = [(x["atom"]["A"], x["atom"]["B"], int(wi)) for x, wi in zip(atoms, w)]
    out["_blocks"] = blocks
    out["_gens"] = [x["atom"]["gens"] for x in atoms]
    if run_kernel:
        ev = kernel_eval(F_json, P_json, blocks, p, cid=cid)
        out["kernel"] = {k: ev.get(k) for k in ("status", "total_rank", "c_scale",
                                                "r12_mismatches")}
        out["status"] = "solved" if ev.get("status") == "PASS" else "kernel_reject"
    else:
        out["status"] = "solved_no_kernel"
    out["seconds"] = round(time.time() - t0, 1)
    return out


def solve_deg1_blind(F_json, P_json, p: int, dump_path: str, max_gens: int = 40,
                     stale_limit: int = 16, seed: int = 20270102, verbose: bool = True,
                     run_kernel: bool = True, cid: str = "w3e_deg1", dump_limit: int = 256) -> dict:
    """Blind plane recovery from (F, P_target) by the degree 1 annihilator tensor inside N'.

    max_gens bounds the number of generic elements of Ann(P)_6 used to build N', so max_gens = j
    gives N'(K_j) for a random j dimensional subspace K_j, which is how the d_K <= 4 side of the
    phase transition is probed on a fixture whose own d_K is larger.
    """
    from annfilter import annihilator_from_hessian, solve_deg1
    from hlib import poly_of as _poly_of
    t0 = time.time()
    F = from_json_poly(F_json)
    meta = ann12x(F_json, P_json, p, dump_path, max_gens=max_gens, stale_limit=stale_limit,
                  seed=seed, dump_limit=dump_limit)
    out = {k: meta.get(k) for k in ("status", "hessian_rank", "nprime_dim", "cond_rank",
                                    "gens_used", "rank_progress", "dumped")}
    if meta.get("status") != "OK" or meta.get("dumped", 0) != meta.get("nprime_dim"):
        out["status"] = "ann12_failed_or_not_dumped"
        return out
    if verbose:
        print(f"  [deg1] hessian rank {meta['hessian_rank']}, generators used "
              f"{meta['gens_used']}, dim N' {meta['nprime_dim']} ({round(time.time() - t0, 1)} s)",
              flush=True)
    rep, data = solve_deg1(dump_path, p, verbose=verbose)
    out["filter"] = rep
    if data is None:
        out["status"] = "filter_" + rep["status"]
        return out
    atoms = []
    for cl in data["classes"]:
        A1 = annihilator_from_hessian(cl["H"], data["C6"], 1, p)
        rec = {"ann1_dim": int(A1.shape[0])}
        if A1.shape[0] == 3:
            forms = [_poly_of(r, 1, p) for r in A1]
            at = atom_from_generators(F, forms, p)
            if at is not None:
                atoms.append(at)
                rec["koszul"] = True
        out.setdefault("class_records", []).append(rec)
    out["atom_count"] = len(atoms)
    if verbose:
        print(f"  [deg1] {len(data['classes'])} terms, {len(atoms)} plane atoms "
              f"({round(time.time() - t0, 1)} s)", flush=True)
    if not atoms:
        out["status"] = "no_atoms"
        return out
    km = klmany(F_json, [(a["A"], a["B"]) for a in atoms], p, targets=[P_json])
    vecs, target = km["class_vecs"], km["target_vecs"][0]
    out["atom_class_rank"] = int(rank_mod(np.array(vecs, dtype=np.int64), p))
    w = fit_weights(vecs, target, p)
    out["weights"] = w
    if w is None:
        out["status"] = "weight_fit_failed"
        return out
    blocks = [(a["A"], a["B"], int(wi)) for a, wi in zip(atoms, w)]
    out["_gens"] = [a["gens"] for a in atoms]
    if run_kernel:
        ev = kernel_eval(F_json, P_json, blocks, p, cid=cid)
        out["kernel"] = {k: ev.get(k) for k in ("status", "total_rank", "c_scale",
                                                "r12_mismatches")}
        out["status"] = "solved" if ev.get("status") == "PASS" else "kernel_reject"
    else:
        out["status"] = "solved_no_kernel"
    out["seconds"] = round(time.time() - t0, 1)
    return out


def ann12x(F_json, P_json, p: int, dump_path: str, max_gens: int = 40, stale_limit: int = 16,
           seed: int = 20270102, randomize: bool = True, dump_limit: int = 256,
           timeout: int = 7200) -> dict:
    """`hlab ann12` with the rank progression, the dump cap, and no N' basis in the JSON."""
    import hashlib
    key = hashlib.sha256(json.dumps([F_json, P_json, int(p), int(max_gens), int(stale_limit),
                                     int(seed), bool(randomize), int(dump_limit), "x"],
                                    sort_keys=True).encode()).hexdigest()
    side = Path(dump_path + ".key")
    if Path(dump_path).exists() and side.exists():
        try:
            cached = json.loads(side.read_text())
            if cached.get("key") == key:
                return cached["meta"]
        except Exception:
            pass
    payload = {"F_monomials": F_json, "P_list": [P_json], "max_gens": int(max_gens),
               "stale_limit": int(stale_limit), "seed": int(seed), "randomize": bool(randomize),
               "dump_limit": int(dump_limit), "emit_nprime": False}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        inp = fh.name
    try:
        proc = subprocess.run([str(HLAB), "ann12", str(p), inp, dump_path],
                              capture_output=True, text=True, timeout=timeout)
        try:
            meta = json.loads(proc.stdout)
        except Exception:
            meta = {"status": "FAIL", "raw": proc.stdout[:400], "err": proc.stderr[:400]}
    finally:
        Path(inp).unlink()
    meta.pop("nprime", None)
    meta.pop("basis12", None)
    if meta.get("status") == "OK":
        side.write_text(json.dumps({"key": key, "meta": meta}))
    return meta


def pencil_blocks_refined(dump_path: str, p: int, rng, n_pencils: int = 3, max_tries: int = 6):
    """pencil.pencil_blocks followed by a common refinement over further random classes of N'.

    All operators T_Q = H_P^{-1} H_Q with Q in span(P_a) are diagonal in the atom basis, so they
    commute and every eigenspace of one is a sum of eigenspaces of the others.  Two atoms whose
    weight ratios collide for the first Q (probability about C(k, 2) / p) merge into one block;
    splitting each block again by the restriction of a second and third T_Q separates them.
    """
    from hlib import inv_mod as _inv
    from pencil import _rref_cols, min_poly_roots, pencil_blocks
    rep = pencil_blocks(dump_path, p, rng, max_tries=max_tries)
    if rep["status"] != "ok":
        return rep
    HP, HQs, U = rep["_HP"], rep["_HQs"], rep["_U"]
    MP = (U @ HP) % p
    _, piv = _rref_cols(MP, p)
    MPs_inv = _inv(MP[:, piv] % p, p)
    blocks = list(rep["_blocks"])
    splits = 0
    for _ in range(n_pencils):
        cc = [rng.randrange(p) for _ in range(len(HQs))]
        HQ = np.zeros_like(HP)
        for c, H in zip(cc, HQs):
            if c:
                HQ = (HQ + c * H) % p
        T = (((U @ HQ) % p)[:, piv] @ MPs_inv) % p
        new = []
        for V in blocks:
            d = V.shape[0]
            if d == 1:
                new.append(V)
                continue
            VT = (V @ T) % p
            _, pv = _rref_cols(V.copy(), p)
            C = (VT[:, pv] @ _inv(V[:, pv] % p, p)) % p        # V T = C V
            if ((C @ V) % p != VT).any():
                new.append(V)
                continue
            roots = min_poly_roots(C, p, rng)
            parts = []
            for mu in roots:
                Y = left_kernel((C - mu * np.eye(d, dtype=np.int64)) % p, p)
                if Y.shape[0]:
                    parts.append((Y @ V) % p)
            if sum(x.shape[0] for x in parts) == d and len(parts) > 1:
                new.extend(parts)
                splits += len(parts) - 1
            else:
                new.append(V)
        blocks = new
    rep["_blocks"] = blocks
    rep["block_dims"] = [int(b.shape[0]) for b in blocks]
    rep["refinement_splits"] = splits
    return rep
