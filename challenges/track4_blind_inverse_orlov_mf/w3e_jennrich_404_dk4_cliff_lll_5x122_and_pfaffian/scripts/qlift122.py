#!/usr/bin/env python3
"""qlift122.py: exact characteristic zero blind recovery of five (1,2,2) atoms by the pencil.

Input: the integral blind pair (F, P_target) of data/qk122_lll.json, nothing else.

At each 16 bit prime the annihilator-ideal pencil runs on (F mod p, P_target mod p), and every
block returns Ann(P_a)_1 (one linear form) and Ann(P_a)_2 (eight quadrics).  Canonical objects,
invariant under the choice of basis: l_a the reduced row echelon form of Ann(P_a)_1, and (q_a1, q_a2)
the reduced row echelon form of Ann(P_a)_2 reduced modulo the echelon basis of l_a S_1.

Matching the atoms across primes needs a prime independent label.  Generic eight dimensional
subspaces of S_2 all have the pivot tuple (0, ..., 7), so the Wave 3d pivot sort does not separate
them; instead the normalized l_a is reconstructed as a rational vector at each prime by itself
(its entries are ratios of integers of size at most 2, far inside the half modulus bound), and that
rational vector is the label.  The quadrics are then lifted by CRT over the primes, checked at an
independent prime, and everything after that is exact over Q: the partner triple by a verified
rational solve, A B = B A = F I_4 by exact polynomial arithmetic, and the weights by an exact
rational fit of sum_a w_a (-J_a) = P_target.
"""
from __future__ import annotations

import random
import time
from fractions import Fraction

import numpy as np

from hlib import monomials, nullspace_right, rref, vec_of
from pencil import atom_annihilator, block_projectors
from qq import (jac6, rational_reconstruct, reconstruct_array, zadd, zclean, zcheck_mf,
                zkoszul_block, zmod, zmul, zscale, zto_json)
from w3e import ann12x, pencil_blocks_refined

LIFT = [65521, 65519, 65497]
CHECK = 65479


def _canonical_mod(A1: np.ndarray, A2: np.ndarray, p: int):
    R1, _ = rref(A1 % p, p)
    l = R1[0] % p
    # l S_1 inside S_2, echelon form
    lf = {m: int(c) for m, c in zip(monomials(1), l) if c}
    LS = np.array([vec_of({tuple(a + b for a, b in zip(m1, m2)): c for m1, c in lf.items()}, 2, p)
                   for m2 in monomials(1)], dtype=np.int64) % p
    RL, pivL = rref(LS, p)
    R2, _ = rref(A2 % p, p)
    red = []
    for row in R2:
        r = row.copy() % p
        for lr, pc in zip(RL, pivL):
            if r[pc]:
                r = (r - r[pc] * lr) % p
        if r.any():
            red.append(r)
    Q, _ = rref(np.array(red, dtype=np.int64) % p, p)
    return l, Q


def _label(l: np.ndarray, p: int):
    out = []
    for x in l:
        v = rational_reconstruct(int(x), p, bound=int((p // 2) ** 0.5))
        if v is None:
            return None
        out.append(v)
    return tuple(out)


def atoms_mod(F, Pt, p: int, dump: str, seed: int = 20270102):
    F_json, P_json = zto_json(zmod(F, p)), zto_json(zmod(Pt, p))
    meta = ann12x(F_json, P_json, p, dump, max_gens=40, stale_limit=16, seed=seed)
    info = {k: meta.get(k) for k in ("status", "hessian_rank", "nprime_dim", "rank_progress")}
    if meta.get("status") != "OK":
        return None, info
    rep = pencil_blocks_refined(dump, p, random.Random(seed))
    info["block_dims"] = rep.get("block_dims")
    if rep["status"] != "ok":
        info["error"] = rep["status"]
        return None, info
    proj = block_projectors(rep, p)
    out = {}
    for a in range(len(rep["block_dims"])):
        A1 = atom_annihilator(proj, a, 1, p)
        A2 = atom_annihilator(proj, a, 2, p)
        if A1.shape[0] != 1 or A2.shape[0] != 8:
            continue
        l, Q = _canonical_mod(A1, A2, p)
        lab = _label(l, p)
        if lab is None or lab in out:
            info["error"] = "linear form label not reconstructible or repeated"
            return None, info
        out[lab] = (l, Q)
    info["atoms"] = len(out)
    return out, info


def lift(F, Pt, k: int, dump_dir: str, primes=LIFT, check=CHECK, log=print):
    from gen_k122q import partner_exact_adaptive
    from qlift import _fit_weights_exact
    t0 = time.time()
    rep = {"primes": list(primes), "check_prime": check, "per_prime": {}}
    mods = []
    for p in primes:
        at, info = atoms_mod(F, Pt, p, f"{dump_dir}/qk122_{p}.ann12")
        rep["per_prime"][str(p)] = info
        log(f"    p = {p}: rank {info.get('hessian_rank')}, dim N' {info.get('nprime_dim')}, "
            f"blocks {info.get('block_dims')}, atoms {info.get('atoms')} "
            f"({round(time.time() - t0, 1)} s)")
        if at is None or len(at) != k:
            rep["status"] = f"cascade at p = {p} returned {0 if at is None else len(at)} atoms"
            return rep
        mods.append(at)
    labels = sorted(mods[0].keys())
    if any(sorted(m.keys()) != labels for m in mods[1:]):
        rep["status"] = "the rational labels of the linear forms differ between primes"
        return rep
    rep["labels_agree_across_primes"] = True
    chk, cinfo = atoms_mod(F, Pt, check, f"{dump_dir}/qk122_chk_{check}.ann12")
    rep["check_prime_info"] = cinfo
    lifted = []
    for lab in labels:
        Qs = [m[lab][1] for m in mods]
        Xq = reconstruct_array(Qs, list(primes))
        if Xq is None:
            rep["status"] = "rational reconstruction of the quadrics failed"
            return rep
        l = {mm: c for mm, c in zip(monomials(1), lab) if c}
        qs = [{mm: Fraction(c) for mm, c in zip(monomials(2), row) if c != 0} for row in Xq]
        lifted.append([l] + qs)
        # independent check prime: the lifted canonical data reduces to the check prime output
        if chk is not None and lab in chk:
            lc, Qc = chk[lab]
            ok = all((c.numerator - int(Qc[i, j]) * c.denominator) % check == 0
                     for i, row in enumerate(Xq) for j, c in enumerate(row))
            rep.setdefault("check_prime_agrees", []).append(bool(ok))
    rep["check_prime_agrees_all"] = bool(rep.get("check_prime_agrees")) and all(
        rep["check_prime_agrees"])
    atoms = []
    for u in lifted:
        g = partner_exact_adaptive(u, F)
        if g is None:
            rep["status"] = "a lifted atom does not contain X over Q"
            return rep
        A, B = zkoszul_block(u, g)
        if not zcheck_mf(A, B, F):
            rep["status"] = "A B = B A = F I_4 fails over Q"
            return rep
        atoms.append({"u": u, "g": g, "J": jac6(list(u) + list(g)), "A": A, "B": B})
    rep["mf_identity_over_Q"] = True
    w = _fit_weights_exact([zscale(a["J"], -1) for a in atoms], Pt)
    rep["weights_over_Q"] = [str(x) for x in w] if w else None
    if w is None:
        rep["status"] = "no rational weight vector"
        return rep
    acc: dict = {}
    for a, wa in zip(atoms, w):
        acc = zadd(acc, zscale(a["J"], -wa))
    rep["class_identity_over_Q"] = bool(zclean(acc) == zclean(Pt))
    rep["status"] = "ok"
    rep["seconds"] = round(time.time() - t0, 1)
    rep["_atoms"] = atoms
    return rep
