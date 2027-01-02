#!/usr/bin/env python3
"""gen_planes.py: high rank blind fixtures built from disjoint planes, the (1,1,1) profile.

The rank ladder measurement of Wave 3c is that a single Koszul atom of profile (d_1,d_2,d_3)
contributes exactly

    H_Z(6) - dim ( image of I_{Z'} in H^0(O_Z(6)) )   =   H_Z(6) - sum_i H_Z(d_i)

to rank(H_P), with H_Z the Hilbert function of the complete intersection quotient and Z' the
residual of Z in X, and that the contributions of disjoint atoms add.  The ratio of contribution
to codimension is therefore 1 - sum_i H_Z(d_i) / H_Z(6), which is largest for the plane:
1 - 9/28 = 0.679, against 0.635 for (1,2,2) and 0.630 for (2,2,2).  Since the sextic has to lie in
every atom ideal, the codimension budget is about 462, so planes are the profile that reaches the
highest rank, and sixteen of them is the largest number whose common degree 6 system is nonempty.

Usage: python3 -B gen_planes.py [tag ...]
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

from hlib import pclean, pdeg, poly_of, rand_form, rank_mod, run_hlab, to_json_poly  # noqa: E402
from katom import atom_from_generators, common_degree6, is_regular_sequence          # noqa: E402
from w3lib import canon_vec, compute_kl                                              # noqa: E402

P = 251

CONFIGS = {
    "planes16": {"k": 16, "seed": 41016},
    "planes12": {"k": 12, "seed": 41012},
    "planes8": {"k": 8, "seed": 41008},
    "planes17": {"k": 17, "seed": 41017},
}


def smooth(F, p=P):
    return bool(run_hlab("tower", p, {"F_monomials": to_json_poly(F)}).get("smooth"))


def build(tag: str, cfg: dict) -> dict:
    k = cfg["k"]
    t0 = time.time()
    for attempt in range(30):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        atoms = []
        for _ in range(k):
            for _ in range(40):
                u = [rand_form(1, P, rng) for _ in range(3)]
                if is_regular_sequence(u, P, dmax=7):
                    atoms.append(u)
                    break
            else:
                atoms = None
                break
        if atoms is None or len(atoms) != k:
            continue
        C6 = common_degree6(atoms, P)
        print(f"  [{tag}] attempt {attempt}: common degree 6 dim {C6.shape[0]}", flush=True)
        if C6.shape[0] < 2:
            continue
        F = None
        for _ in range(8):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            cand = poly_of((c @ C6) % P, 6, P)
            if not pclean(cand, P) or pdeg(cand) != 6:
                continue
            if smooth(cand):
                F = cand
                break
        if F is None:
            print(f"  [{tag}] attempt {attempt}: no smooth member", flush=True)
            continue
        blocks, ok = [], True
        for u in atoms:
            at = atom_from_generators(F, u, P)
            if at is None:
                ok = False
                break
            blocks.append(at)
        if not ok:
            print(f"  [{tag}] attempt {attempt}: a Koszul block failed", flush=True)
            continue
        kls = [compute_kl(F, [(b["A"], b["B"], 1)], P) for b in blocks]
        if any(kl.get("status") != "OK" for kl in kls):
            print(f"  [{tag}] attempt {attempt}: kl failed", flush=True)
            continue
        vecs = [canon_vec(kl["P_canonical_monomials"], P) for kl in kls]
        rk = int(rank_mod(np.array(vecs, dtype=np.int64), P))
        print(f"  [{tag}] attempt {attempt}: {k} Koszul blocks, atom class rank {rk}", flush=True)
        if rk != k:
            continue
        weights = [rng.randrange(1, P) for _ in range(k)]
        klt = compute_kl(F, [(b["A"], b["B"], w) for b, w in zip(blocks, weights)], P, tower=True)
        if klt.get("status") != "OK" or not klt.get("smooth"):
            print(f"  [{tag}] attempt {attempt}: combined kl failed", flush=True)
            continue
        hidden = {"atoms": [{"gens": [to_json_poly(f) for f in b["gens"]],
                             "partner": [to_json_poly(f) for f in b["partner"]],
                             "gen_degrees": [pdeg(f) for f in b["gens"]],
                             "partner_degrees": [pdeg(f) for f in b["partner"]],
                             "entry_degrees": b["entry_degrees"],
                             "P": kl["P_canonical_monomials"],
                             "A": [[to_json_poly(f) for f in r] for r in b["A"]],
                             "B": [[to_json_poly(f) for f in r] for r in b["B"]]}
                            for b, kl in zip(blocks, kls)],
                  "weights": weights, "common_degree6_dim": int(C6.shape[0])}
        meta = {"tag": tag, "kind": "katom", "p": P, "attempt": attempt, "X_smooth": True,
                "atoms": k, "atom_profiles": [[1, 1, 1]] * k, "atom_ranks": [4] * k,
                "common_degree6_dim": int(C6.shape[0]),
                "hessian_rank": klt.get("hessian_rank"), "dim_R12": klt.get("dim_R12"),
                "build_seconds": round(time.time() - t0, 1)}
        return {"meta": meta,
                "blind": {"p": P, "F1": to_json_poly(F),
                          "P_target": klt["P_canonical_monomials"]},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


def main() -> int:
    tags = sys.argv[1:] or ["planes16"]
    (HERE / "data").mkdir(exist_ok=True)
    for tag in tags:
        print(f"building {tag} ({CONFIGS[tag]['k']} planes) ...", flush=True)
        try:
            out = build(tag, CONFIGS[tag])
        except RuntimeError as exc:
            print(f"  [{tag}] {exc}", flush=True)
            continue
        (HERE / "data" / f"{tag}.json").write_text(json.dumps(out))
        m = out["meta"]
        print(f"  [{tag}] built: {m['atoms']} planes, common degree 6 dim "
              f"{m['common_degree6_dim']}, hessian rank {m['hessian_rank']}, "
              f"{m['build_seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
