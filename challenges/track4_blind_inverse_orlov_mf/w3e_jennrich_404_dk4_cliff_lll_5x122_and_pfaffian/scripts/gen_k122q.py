#!/usr/bin/env python3
"""gen_k122q.py: an integer smooth sextic with five rational (1,2,2) atoms, found by LLL.

Steps, all exact.
  1. Five disjoint integral (1,2,2) complete intersections Z_a = V(l_a, q_a1, q_a2) with
     coefficients in [-2, 2].
  2. The rational RREF basis of C_6 = cap_a (I_a)_6 by CRT over 31 bit primes, accepted only after
     it reduces correctly at two fresh primes.
  3. Saturation to C_6 cap Z^462 (lattice122.saturate) and LLL.
  4. F = the shortest LLL vector outside the 16 dimensional singular product part whose reduction
     is smooth at p = 251 and at p = 65521 (a sextic smooth modulo p is smooth over Q).
  5. Canonical integral data per atom: l_a in reduced row echelon form, q_a1, q_a2 the reduced row
     echelon complement of l_a S_1 inside (I_a)_2, the partner triple g_a as the canonical
     particular solution of F = l g_1 + q_1 g_2 + q_2 g_3 over Q, and J_a = det d(u_a, g_a)/dx.
  6. The blind target P_target = - sum_a w_a J_a with small planted integer weights, an exact
     integral degree 12 form, since the Kapustin-Li class of a Koszul block is - J in R(F)_12.

Usage: python3 -B scripts/gen_k122q.py [seed]
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from hlib import (ideal_degree_part, monomials, nullspace_right, rank_mod, row_space,  # noqa
                  run_hlab, to_json_poly, vec_of)
from katom import is_regular_sequence                                   # noqa: E402
from lattice122 import (PRIMES31, c6_rational, height_bits, lll_reduce,  # noqa: E402
                        product_part, saturate)
from qq import (jac6, rref_frac, zadd, zclean, zdeg, zmod, zmul, zscale, zto_json)  # noqa: E402

P0 = 251
ROOT = HERE.parent
WEIGHTS = [2, -3, 5, -7, 4]


def disjoint(u, v, p=P0, d=8):
    G = ideal_degree_part([zmod(f, p) for f in u + v], d, p)
    return rank_mod(G, p) == len(monomials(d))


def draw_atoms(seed: int):
    rng = random.Random(seed)

    def small_lin():
        while True:
            c = [rng.choice([-1, 0, 1, 1, 2, -2]) for _ in range(6)]
            if sum(1 for x in c if x) >= 3:
                f = {}
                for i, x in enumerate(c):
                    if x:
                        e = [0] * 6
                        e[i] = 1
                        f[tuple(e)] = x
                return f

    def small_quad(density=0.5):
        f = {}
        for m in monomials(2):
            if rng.random() < density:
                f[m] = rng.choice([-2, -1, 1, 1, 2])
        return f

    atoms = []
    while len(atoms) < 5:
        u = [small_lin(), small_quad(), small_quad()]
        if not is_regular_sequence([zmod(f, P0) for f in u], P0, dmax=6):
            continue
        if all(disjoint(u, v) for v in atoms):
            atoms.append(u)
    return atoms


def canonical_122(u: list[dict]):
    """(l, q1, q2) canonical over Q: RREF of I_1, RREF complement of l S_1 in I_2."""
    I1 = [[Fraction(x) for x in vec_of_z(f, 1)] for f in u if zdeg(f) == 1]
    R1, _ = rref_frac(I1)
    l = {m: c for m, c in zip(monomials(1), R1[0]) if c}
    gens2 = [zmul(l, {m: 1}) for m in monomials(1)] + [f for f in u if zdeg(f) == 2]
    R2, piv2 = rref_frac([[Fraction(x) for x in vec_of_z(f, 2)] for f in gens2])
    LS = [[Fraction(x) for x in vec_of_z(zmul(l, {m: 1}), 2)] for m in monomials(1)]
    RL, pivL = rref_frac(LS)
    red = []
    for row in R2:
        r = list(row)
        for lr, pc in zip(RL, pivL):
            if r[pc] != 0:
                c = r[pc]
                r = [a - c * b for a, b in zip(r, lr)]
        if any(r):
            red.append(r)
    Q, _ = rref_frac(red)
    qs = [{m: c for m, c in zip(monomials(2), row) if c} for row in Q]
    return [l] + qs


def vec_of_z(f: dict, d: int):
    idx = {m: i for i, m in enumerate(monomials(d))}
    v = [0] * len(idx)
    for m, c in f.items():
        v[idx[m]] = c
    return v


def partner_exact_adaptive(u, F, primes=PRIMES31, start=2, log=None):
    """Canonical particular solution of F = sum u_i g_i over Q, verified exactly."""
    from qq import ideal_columns, reconstruct_array
    from w3lib import solve_affine
    cols, lab = ideal_columns(u, 6)
    idx = {m: i for i, m in enumerate(monomials(6))}
    nrow = len(idx)
    sols, used = [], []
    for p in primes:
        Ap = np.zeros((nrow, len(cols)), dtype=np.int64)
        for j, f in enumerate(cols):
            for m, c in f.items():
                Ap[idx[m], j] = (c.numerator * pow(c.denominator, p - 2, p) % p
                                 if isinstance(c, Fraction) else int(c) % p)
        bp = np.zeros(nrow, dtype=np.int64)
        for m, c in F.items():
            bp[idx[m]] = int(c) % p
        x, _ = solve_affine(Ap, bp, p)
        if x is None:
            return None
        sols.append(x.reshape(1, -1))
        used.append(p)
        if len(used) < start:
            continue
        rec = reconstruct_array(sols, used)
        if rec is None:
            continue
        coeff = list(rec.reshape(-1))
        g = [dict() for _ in u]
        for c, (j, m) in zip(coeff, lab):
            if c:
                g[j] = zadd(g[j], {m: c})
        acc: dict = {}
        for ui, gi in zip(u, g):
            acc = zadd(acc, zmul(ui, gi))
        if zclean(acc) == zclean(F):
            if log:
                log(f"      partner triple exact after {len(used)} primes")
            return g
    return None


def smooth_mod(F, p):
    res = run_hlab("tower", p, {"F_monomials": zto_json(zmod(F, p))}, timeout=1800)
    return bool(res.get("smooth"))


def build(seed: int, log=print) -> dict:
    t0 = time.time()
    atoms = draw_atoms(seed)
    log(f"  atoms drawn, coefficient bound {max(abs(c) for u in atoms for f in u for c in f.values())}")
    rec, used, fresh = c6_rational(atoms, start=24, step=4, log=log)
    if rec is None:
        raise RuntimeError("C_6 reconstruction failed")
    hb = height_bits(rec)
    sat, sinfo = saturate(rec)
    log(f"  RREF basis height {hb} bits over {len(used)} primes; saturation {sinfo} "
        f"({round(time.time() - t0, 1)} s)")
    red = lll_reduce(sat)
    red.sort(key=lambda r: sum(x * x for x in r))
    maxes = [max(abs(x) for x in r) for r in red]
    log(f"  LLL done ({round(time.time() - t0, 1)} s), max entries {maxes}")
    prod = product_part(atoms)
    PP = np.array([[int(c) % P0 for c in vec_of_z(f, 6)] for f in prod], dtype=np.int64)
    prank = rank_mod(PP, P0)
    mons = monomials(6)
    chosen, tested = None, []
    for i, r in enumerate(red):
        v = np.array([x % P0 for x in r], dtype=np.int64)
        in_prod = rank_mod(np.vstack([PP, v.reshape(1, -1)]), P0) == prank
        entry = {"index": i, "max_abs": maxes[i], "in_product_part": bool(in_prod)}
        if in_prod:
            tested.append(entry)
            continue
        F = {mons[j]: int(x) for j, x in enumerate(r) if x}
        s1 = smooth_mod(F, P0)
        s2 = smooth_mod(F, 65521) if s1 else False
        entry.update({"smooth_251": s1, "smooth_65521": s2})
        tested.append(entry)
        log(f"    candidate {i}: max |coeff| {maxes[i]}, smooth mod 251 {s1}, mod 65521 {s2}")
        if s1 and s2:
            chosen = (i, F)
            break
    if chosen is None:
        raise RuntimeError("no smooth non product LLL vector")
    i, F = chosen
    # singularity of the product part, recorded for the report
    prod_sing = []
    for f in prod[:3]:
        prod_sing.append(smooth_mod(f, P0))
    data = []
    for u in atoms:
        cu = canonical_122(u)
        g = partner_exact_adaptive(cu, F, log=log)
        if g is None:
            raise RuntimeError("F not in an atom ideal over Q")
        J = jac6(list(cu) + list(g))
        data.append({"u": cu, "g": g, "J": J})
    Pt: dict = {}
    for w, d in zip(WEIGHTS, data):
        Pt = zadd(Pt, zscale(d["J"], -w))
    hP = max(abs(c.numerator) if isinstance(c, Fraction) else abs(c) for c in Pt.values())
    log(f"  exact data ready: |P_target| has {int(hP).bit_length()} bits, "
        f"{round(time.time() - t0, 1)} s")
    return {"meta": {"tag": "qk122_lll", "kind": "katom_Q", "seed": seed, "atoms": 5,
                     "atom_profiles": [[1, 2, 2]] * 5, "common_degree6_dim": 37,
                     "rref_height_bits": hb, "rref_primes": len(used),
                     "saturation": sinfo, "lll_max_entries": maxes,
                     "product_part_dim": int(prank), "chosen_lll_index": i,
                     "F_max_abs_coeff": max(abs(c) for c in F.values()),
                     "F_coeff_bits": max(abs(c) for c in F.values()).bit_length(),
                     "F_terms": len(F), "candidates": tested,
                     "product_members_smooth_at_251": prod_sing,
                     "smooth_primes": [P0, 65521], "weights_planted": WEIGHTS,
                     "P_target_coeff_bits": int(hP).bit_length(),
                     "build_seconds": round(time.time() - t0, 1)},
            "blind": {"F_Z": zto_json(F), "P_target_Z": zto_json(Pt)},
            "hidden": {"atoms": [{"u": [zto_json(f) for f in d["u"]],
                                  "g": [zto_json(f) for f in d["g"]],
                                  "J": zto_json(d["J"])} for d in data],
                       "weights": WEIGHTS}}


def main() -> int:
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 122007
    out = build(seed, log=lambda s: print(s, flush=True))
    (ROOT / "data" / "qk122_lll.json").write_text(json.dumps(out))
    print("  written data/qk122_lll.json", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
