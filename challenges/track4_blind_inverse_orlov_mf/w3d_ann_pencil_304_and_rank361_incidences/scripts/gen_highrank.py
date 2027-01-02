#!/usr/bin/env python3
"""gen_highrank.py: build the Wave 3b high rank multi atom blind fixtures over F_251.

Every fixture carries a `blind` section holding only (F, P_target) and a `hidden` section that the
solver never opens and that is used solely for scoring.

  tri3_*     three disjoint (2,2,2) Koszul complete intersection surfaces on one smooth sextic.
             The common degree 6 space is exactly the 27 dimensional trilinear system
             span(u^(1)_i u^(2)_j u^(3)_k), so X = V(F) is a smooth trilinear sextic.

  k122_k*    k disjoint (1,2,2) Koszul complete intersection surfaces, k = 3, 4, 5. Each ideal
             has codimension 85 in S_6, so the common degree 6 space has dimension
             462 - 85 k for k <= 5 and collapses at k = 6.

  mix3_*     mixed profiles: (2,2,2) + (1,2,2) + (1,2,2) and (2,2,2) + (2,2,2) + (1,2,2).

Usage: python3 -B gen_highrank.py [tag ...]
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

from hlib import (pclean, pdeg, poly_of, rand_form, rank_mod, run_hlab,  # noqa: E402
                  to_json_poly)
from katom import (atom_from_generators, common_degree6, is_regular_sequence)  # noqa: E402
from w3lib import canon_vec, compute_kl  # noqa: E402

P = 251

PROFILES = {
    "tri3a_222x3": {"atoms": [[2, 2, 2]] * 3, "seed": 3010011},
    "tri3b_222x3": {"atoms": [[2, 2, 2]] * 3, "seed": 3020022},
    "k122_k3": {"atoms": [[1, 2, 2]] * 3, "seed": 3030033},
    "k122_k4": {"atoms": [[1, 2, 2]] * 4, "seed": 3040044},
    "k122_k5": {"atoms": [[1, 2, 2]] * 5, "seed": 3050055},
    "k122_k5b": {"atoms": [[1, 2, 2]] * 5, "seed": 3060066},
    "mix3_222_122_122": {"atoms": [[2, 2, 2], [1, 2, 2], [1, 2, 2]], "seed": 3070077},
    "mix3_222_222_122": {"atoms": [[2, 2, 2], [2, 2, 2], [1, 2, 2]], "seed": 3080088},
    # rank ladder probes: configurations whose per-atom codimension sum is larger still
    "mix4_222_122x3": {"atoms": [[2, 2, 2], [1, 2, 2], [1, 2, 2], [1, 2, 2]], "seed": 3090099},
    "mix3_223_222_122": {"atoms": [[2, 2, 3], [2, 2, 2], [1, 2, 2]], "seed": 3100110},
    "mix2_333_222": {"atoms": [[3, 3, 3], [2, 2, 2]], "seed": 3110121},
    "mix2_333_122": {"atoms": [[3, 3, 3], [1, 2, 2]], "seed": 3120132},
    "mix2_223_223": {"atoms": [[2, 2, 3], [2, 2, 3]], "seed": 3130143},
    "tri3c_222x3": {"atoms": [[2, 2, 2]] * 3, "seed": 3140154},
}


def smooth(F, p=P):
    return bool(run_hlab("tower", p, {"F_monomials": to_json_poly(F)}).get("smooth"))


def build(tag: str, cfg: dict) -> dict:
    specs = cfg["atoms"]
    k = len(specs)
    t0 = time.time()
    for attempt in range(40):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        atoms = []
        for s in specs:
            for _ in range(30):
                u = [rand_form(d, P, rng) for d in s]
                if is_regular_sequence(u, P, dmax=7):
                    atoms.append(u)
                    break
            else:
                atoms = None
                break
        if atoms is None or len(atoms) != k:
            continue
        C6 = common_degree6(atoms, P)
        if C6.shape[0] < 2:
            continue
        found = None
        for _ in range(8):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            F = poly_of((c @ C6) % P, 6, P)
            if not pclean(F, P) or pdeg(F) != 6:
                continue
            if smooth(F):
                found = F
                break
        if found is None:
            continue
        F = found
        blocks = []
        ok = True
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
            print(f"  [{tag}] attempt {attempt}: kl failed {str(kls)[:160]}", flush=True)
            continue
        vecs = [canon_vec(kl["P_canonical_monomials"], P) for kl in kls]
        if rank_mod(np.array(vecs, dtype=np.int64), P) != k:
            print(f"  [{tag}] attempt {attempt}: atom classes dependent", flush=True)
            continue
        weights = [rng.randrange(1, P) for _ in range(k)]
        klt = compute_kl(F, [(b["A"], b["B"], w) for b, w in zip(blocks, weights)], P, tower=True)
        if klt.get("status") != "OK" or not klt.get("smooth"):
            print(f"  [{tag}] attempt {attempt}: combined kl failed", flush=True)
            continue
        hidden = {
            "atoms": [{"gens": [to_json_poly(f) for f in b["gens"]],
                       "partner": [to_json_poly(f) for f in b["partner"]],
                       "gen_degrees": [pdeg(f) for f in b["gens"]],
                       "partner_degrees": [pdeg(f) for f in b["partner"]],
                       "entry_degrees": b["entry_degrees"],
                       "P": kl["P_canonical_monomials"],
                       "A": [[to_json_poly(f) for f in r] for r in b["A"]],
                       "B": [[to_json_poly(f) for f in r] for r in b["B"]]}
                      for b, kl in zip(blocks, kls)],
            "weights": weights,
            "common_degree6_dim": int(C6.shape[0]),
        }
        meta = {"tag": tag, "kind": "katom", "p": P, "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "X_smooth": True, "atoms": k,
                "atom_profiles": specs, "atom_ranks": [4] * k,
                "common_degree6_dim": int(C6.shape[0]),
                "hessian_rank": klt.get("hessian_rank"), "dim_R12": klt.get("dim_R12"),
                "build_seconds": round(time.time() - t0, 1)}
        return {"meta": meta,
                "blind": {"p": P, "F1": to_json_poly(F),
                          "P_target": klt["P_canonical_monomials"]},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


def main() -> int:
    tags = sys.argv[1:] or list(PROFILES)
    (HERE / "data").mkdir(exist_ok=True)
    for tag in tags:
        cfg = PROFILES[tag]
        print(f"building {tag} ({len(cfg['atoms'])} atoms, {cfg['atoms']}) ...", flush=True)
        out = build(tag, cfg)
        (HERE / "data" / f"{tag}.json").write_text(json.dumps(out))
        m = out["meta"]
        print(f"  [{tag}] built: atoms {m['atoms']}, common degree 6 dim "
              f"{m['common_degree6_dim']}, hessian rank {m['hessian_rank']}, "
              f"{m['build_seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
