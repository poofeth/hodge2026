#!/usr/bin/env python3
"""gen_q3.py: three atom (2,2,2) fixtures over Z for the exact characteristic zero lift.

Three nets of quadrics with small integer coefficients are drawn, the sextic is taken inside the
27 dimensional trilinear system span(u^(1)_i u^(2)_j u^(3)_k) with small integer structure
constants, and the generators of each net are replaced by the canonical reduced row echelon basis
of their span with denominators cleared.  A solver that recovers a net as a subspace of S_2 then
reproduces the same generators, the same deterministic partner triple and the same Jacobian
determinant, so the blind problem over Q has no residual gauge freedom.

The blind target is built from the Jacobian determinant identity

    P_KL(Koszul block of F = sum_i u_i g_i)  =  - det( d(u_0,u_1,u_2,g_0,g_1,g_2) / dx )

so (F, P_target) is an honest pair of integer polynomials with no modular normalization.

Usage: python3 -B gen_q3.py [tag ...]
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))

from hlib import monomials, run_hlab, to_json_poly, from_json_poly                 # noqa: E402
from katom import is_regular_sequence                                             # noqa: E402
from qq import (atom_jacobian, clear_denominators, zadd, zclean, zcheck_mf, zdeg,  # noqa: E402
                zmod, zmul, zscale, zto_json, zkoszul_block, rref_frac)
from fractions import Fraction                                                    # noqa: E402

SOLVE_PRIMES = [65521, 65519, 65497, 65479]
EVAL_PRIMES = [251, 1009]

CONFIGS = {
    "q3atom_222x3": {"seed": 5030011, "coeff": 2, "weights": [2, -3, 5]},
    "q3atom2_222x3": {"seed": 5030022, "coeff": 2, "weights": [1, 4, -2]},
}


def zrand_quadric(rng, bound: int) -> dict:
    mons = monomials(2)
    return {m: Fraction(rng.randint(-bound, bound)) for m in mons
            if rng.random() < 0.55} or {mons[0]: Fraction(1)}


def canonical_net(u: list[dict]) -> list[dict]:
    """Reduced row echelon basis of span(u) in S_2, denominators cleared."""
    mons = monomials(2)
    rows = [[Fraction(f.get(m, 0)) for m in mons] for f in u]
    R, piv = rref_frac(rows)
    out = []
    for r in R:
        if any(x for x in r):
            out.append({mons[j]: r[j] for j in range(len(mons)) if r[j]})
    return clear_denominators(out)


def smooth_at(F: dict, p: int) -> bool:
    return bool(run_hlab("tower", p, {"F_monomials": zto_json(zmod(F, p))}).get("smooth"))


def build(tag: str, cfg: dict) -> dict:
    t0 = time.time()
    for attempt in range(400):
        rng = random.Random(cfg["seed"] + 7919 * attempt)
        nets = []
        ok = True
        for _ in range(3):
            for _ in range(60):
                u = [zrand_quadric(rng, cfg["coeff"]) for _ in range(3)]
                uc = canonical_net(u)
                if len(uc) != 3:
                    continue
                if is_regular_sequence([zmod(f, 65521) for f in uc], 65521, dmax=6):
                    nets.append(uc)
                    break
            else:
                ok = False
                break
        if not ok or len(nets) != 3:
            continue
        # sextic inside the trilinear system, with a sparse small integer structure tensor
        F: dict = {}
        nz = 0
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    c = rng.choice([0, 0, 0, 1, -1, 1, -1, 2])
                    if not c:
                        continue
                    nz += 1
                    F = zadd(F, zscale(zmul(zmul(nets[0][i], nets[1][j]), nets[2][k]), c))
        F = zclean(F)
        if zdeg(F) != 6:
            continue
        # the Macaulay quotient tower is run only at the small evaluation primes; smoothness at
        # the 16 bit solve primes is established by the hdump run of the cascade itself, which
        # refuses to proceed at a prime where X is singular.
        if not all(smooth_at(F, p) for p in EVAL_PRIMES):
            continue
        atoms = []
        good = True
        for u in nets:
            res = atom_jacobian(u, F, SOLVE_PRIMES)
            if res is None:
                good = False
                break
            g, J = res
            A, B = zkoszul_block(u, g)
            if not zcheck_mf(A, B, F):
                good = False
                break
            atoms.append({"u": u, "g": g, "J": J})
        if not good:
            continue
        w = [Fraction(x) for x in cfg["weights"]]
        P: dict = {}
        for a, wa in zip(atoms, w):
            P = zadd(P, zscale(a["J"], -wa))
        P = zclean(P)
        if zdeg(P) != 12:
            continue
        hmax = max(abs(int(c)) for c in F.values())
        pmax = max(abs(int(c.numerator if isinstance(c, Fraction) else c))
                   for c in P.values())
        meta = {"tag": tag, "kind": "qlift3", "attempt": attempt, "atoms": 3,
                "atom_profiles": [[2, 2, 2]] * 3, "trilinear_nonzero_terms": nz,
                "F_height": hmax, "P_height": pmax, "solve_primes": SOLVE_PRIMES,
                "eval_primes": EVAL_PRIMES, "smooth_at": EVAL_PRIMES,
                "build_seconds": round(time.time() - t0, 1)}
        return {"meta": meta,
                "blind": {"F1": zto_json(F), "P_target": zto_json(P)},
                "hidden": {"atoms": [{"gens": zto_json_list(a["u"]),
                                      "partner": zto_json_list(a["g"]),
                                      "J": zto_json(a["J"])} for a in atoms],
                           "weights": [str(x) for x in w]}}
    raise RuntimeError(f"{tag}: no instance found")


def zto_json_list(fs):
    return [zto_json(f) for f in fs]


def main() -> int:
    tags = sys.argv[1:] or list(CONFIGS)
    (HERE / "data").mkdir(exist_ok=True)
    for tag in tags:
        print(f"building {tag} ...", flush=True)
        out = build(tag, CONFIGS[tag])
        (HERE / "data" / f"{tag}.json").write_text(json.dumps(out))
        m = out["meta"]
        print(f"  [{tag}] attempt {m['attempt']}, trilinear terms {m['trilinear_nonzero_terms']}, "
              f"F height {m['F_height']}, P height {m['P_height']}, {m['build_seconds']} s",
              flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
