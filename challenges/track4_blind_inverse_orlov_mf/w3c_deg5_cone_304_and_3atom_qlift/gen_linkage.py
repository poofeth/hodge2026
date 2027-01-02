#!/usr/bin/env python3
"""gen_linkage.py (Wave 3b): rebuild the Wave 3 linkage families this thread needs.

Identical construction and seeds to the Wave 3 generator, so the fixtures are reproducible here
without reading the predecessor data directory.

Four families, all over F_251, all with a blind section holding only (F, P_target) and a hidden
section that the solver never opens and that is used solely for scoring.

  quartic_*   cubic anchor free determinantal linkage, deg u = (2,2,2), deg u' = (2,2,2),
              deg M_ij = 2, D = det M of degree 6, F_1 = u^T M u' + lambda D with lambda a nonzero
              constant. Both w = M^T u and v = M u' are triples of quartics, so the first nonzero
              graded annihilator sits in degree 4 and the reduced matrix factorization has rank 6
              after one unit cancellation.

  rank6_*     deg u = (2,2,3), deg u' = (1,2,3), deg D = 5, F_1 = F + D b with b linear. Here
              deg w = (5,4,3) and deg v = (4,4,3), so there is a cubic anchor but its dimension is
              4 rather than 1, and the reduced rank is again 6.

  twoatom_*   two disjoint (2,2,2) Koszul complete intersection surfaces Z_1 = V(u), Z_2 = V(u')
              on one smooth sextic X = V(F) with F = u^T M u', and P_target = c_1 P(Z_1) + c_2 P(Z_2).

  ciplusres_* one (2,2,2) Koszul complete intersection Z_1 = V(u) together with the non Koszul
              determinantal residual surface R = V(w, D) of the (2,2,2) + (2,2,3) linkage on the
              same smooth sextic, and P_target = c_1 P(Z_1) + c_2 P(R).

Usage: python3 -B gen_linkage.py [tag ...]
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))

from hlib import (KERNEL, check_mf, mf_block_json, minimize_mf, monomials, padd,  # noqa: E402
                  pclean, pdeg, pmul, rand_form, rank_mod, row_space, to_json_poly, vec_of,
                  run_hlab, rref)
from w3lib import build_residual_mf, koszul_block, linkage_data, solve_multipliers, span_rows  # noqa: E402

P = 251

PROFILES = {
    "ciplusres_222_223": {"kind": "ciplusres", "du": [2, 2, 2], "dup": [2, 2, 3], "seed": 880088},
    "ciplusres2_222_223": {"kind": "ciplusres", "du": [2, 2, 2], "dup": [2, 2, 3], "seed": 1180088},
    "rank6a_223_123": {"kind": "linkage", "du": [2, 2, 3], "dup": [1, 2, 3], "seed": 440044},
    "rank6b_223_123": {"kind": "linkage", "du": [2, 2, 3], "dup": [1, 2, 3], "seed": 550055},
    "twoatom1_222_222": {"kind": "twoatom", "du": [2, 2, 2], "dup": [2, 2, 2], "seed": 660066},
    "quartic1_222_222": {"kind": "linkage", "du": [2, 2, 2], "dup": [2, 2, 2], "seed": 110011},
}


def compute_kl(F, blocks_with_weights, tower=False, timeout=3600):
    payload = {"F_monomials": to_json_poly(F),
               "blocks": [mf_block_json(A, B, weight=w) for (A, B, w) in blocks_with_weights]}
    if tower:
        payload["check_smooth_and_hessian"] = True
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        path = fh.name
    try:
        proc = subprocess.run([str(KERNEL), "--compute-kl", str(P), path],
                              capture_output=True, text=True, timeout=timeout)
        try:
            return json.loads(proc.stdout)
        except json.JSONDecodeError:
            return {"status": "FAIL", "raw": proc.stdout[:400], "err": proc.stderr[:400]}
    finally:
        Path(path).unlink()


def random_linkage(du, dup, rng):
    u = [rand_form(d, P, rng) for d in du]
    up = [rand_form(d, P, rng) for d in dup]
    M = [[rand_form(6 - du[i] - dup[j], P, rng) if 6 - du[i] - dup[j] >= 0 else {}
          for j in range(3)] for i in range(3)]
    if any(not pclean(M[i][j], P) for i in range(3) for j in range(3)):
        return None
    w, v, D, F = linkage_data(u, up, M, P)
    if not pclean(F, P) or not pclean(D, P) or pdeg(D) < 1:
        return None
    for trip, d in ((u, du), (up, dup)):
        if any(pdeg(f) != dd for f, dd in zip(trip, d)):
            return None
    return u, up, M, w, v, D, F


def smooth(F):
    return bool(run_hlab("tower", P, {"F_monomials": to_json_poly(F)}).get("smooth"))


def reduced_block(A, B, F):
    """Pick the block the kernel accepts: raw when its entry degrees already lie in 1..5."""
    degs = sorted({pdeg(f) for r in A + B for f in r if pclean(f, P)})
    Am, Bm, canc = minimize_mf(A, B, P)
    degs_m = sorted({pdeg(f) for r in Am + Bm for f in r if pclean(f, P)})
    if set(degs) <= {1, 2, 3, 4, 5}:
        return A, B, {"entry_degrees": degs, "entry_degrees_minimal": degs_m,
                      "cancelled_units": int(canc), "raw_rank": len(A), "minimal_rank": len(Am),
                      "used": "raw"}
    if set(degs_m) <= {1, 2, 3, 4, 5} and check_mf(Am, Bm, F, P):
        return Am, Bm, {"entry_degrees": degs, "entry_degrees_minimal": degs_m,
                        "cancelled_units": int(canc), "raw_rank": len(A),
                        "minimal_rank": len(Am), "used": "minimal"}
    return None, None, {"entry_degrees": degs, "entry_degrees_minimal": degs_m,
                        "cancelled_units": int(canc), "raw_rank": len(A), "minimal_rank": len(Am),
                        "used": "none"}


# ---------------------------------------------------------------------------------------
# family 1 and 2: single non Koszul determinantal residual atom on a deformed sextic
# ---------------------------------------------------------------------------------------
def build_linkage(tag, cfg):
    du, dup = cfg["du"], cfg["dup"]
    t0 = time.time()
    for attempt in range(60):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        got = random_linkage(du, dup, rng)
        if got is None:
            continue
        u, up, M, w, v, D, F = got
        if not smooth(F):
            continue
        bdeg = 6 - pdeg(D)
        if bdeg < 0:
            continue
        b_form = (rand_form(bdeg, P, rng) if bdeg > 0
                  else {(0, 0, 0, 0, 0, 0): rng.randrange(1, P)})
        if not pclean(b_form, P):
            continue
        F1 = padd(F, pmul(D, b_form, P), P)
        if not smooth(F1):
            continue
        try:
            A, B, data = build_residual_mf(u, w, F1, P)
        except Exception as exc:
            print(f"  [{tag}] attempt {attempt}: residual mf failed ({exc})", flush=True)
            continue
        if not check_mf(A, B, F1, P):
            continue
        uA, uB, minfo = reduced_block(A, B, F1)
        if uA is None:
            print(f"  [{tag}] attempt {attempt}: no kernel acceptable block {minfo}", flush=True)
            continue
        kl = compute_kl(F1, [(uA, uB, 1)], tower=True)
        if kl.get("status") != "OK" or not kl.get("smooth"):
            print(f"  [{tag}] attempt {attempt}: kl failed {str(kl)[:200]}", flush=True)
            continue
        hidden = {"u": [to_json_poly(f) for f in u], "up": [to_json_poly(f) for f in up],
                  "M": [[to_json_poly(f) for f in r] for r in M],
                  "w": [to_json_poly(f) for f in w], "v": [to_json_poly(f) for f in v],
                  "D_planted": to_json_poly(D), "D_mf": to_json_poly(data["D"]),
                  "b": to_json_poly(b_form), "F": to_json_poly(F),
                  "deg_u": du, "deg_up": dup, "deg_w": [pdeg(f) for f in w],
                  "deg_v": [pdeg(f) for f in v], "deg_D": pdeg(D), "deg_b": pdeg(b_form),
                  "mf_A": [[to_json_poly(f) for f in r] for r in uA],
                  "mf_B": [[to_json_poly(f) for f in r] for r in uB]}
        meta = {"tag": tag, "kind": "linkage", "p": P, "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "X_smooth": True, "X1_smooth": True,
                "atoms": 1, "mf_rank": len(uA), "hessian_rank": kl.get("hessian_rank"),
                "dim_R12": kl.get("dim_R12"), "E_degrees": data["E_degrees"],
                "betti": data["betti"], "homotopy_identities": data["homotopy_identities"],
                "det_N_equals_planted_D": bool(pclean(data["D"], P) == pclean(D, P)),
                "build_seconds": round(time.time() - t0, 1), **minfo}
        return {"meta": meta,
                "blind": {"p": P, "F1": to_json_poly(F1),
                          "P_target": kl["P_canonical_monomials"]},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


# ---------------------------------------------------------------------------------------
# family 3: two disjoint Koszul atoms on one undeformed sextic
# ---------------------------------------------------------------------------------------
def build_twoatom(tag, cfg):
    du, dup = cfg["du"], cfg["dup"]
    t0 = time.time()
    for attempt in range(60):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        got = random_linkage(du, dup, rng)
        if got is None:
            continue
        u, up, M, w, v, D, F = got
        if not smooth(F):
            continue
        A1, B1 = koszul_block(u, v, P)
        A2, B2 = koszul_block(up, w, P)
        if not (check_mf(A1, B1, F, P) and check_mf(A2, B2, F, P)):
            continue
        degs = sorted({pdeg(f) for r in A1 + B1 + A2 + B2 for f in r if pclean(f, P)})
        if not set(degs) <= {1, 2, 3, 4, 5}:
            continue
        c1, c2 = rng.randrange(1, P), rng.randrange(1, P)
        kl1 = compute_kl(F, [(A1, B1, 1)])
        kl2 = compute_kl(F, [(A2, B2, 1)])
        klt = compute_kl(F, [(A1, B1, c1), (A2, B2, c2)], tower=True)
        if any(k.get("status") != "OK" for k in (kl1, kl2, klt)) or not klt.get("smooth"):
            continue
        # the two atom classes must be independent in R(F)_12
        v1 = canon_vec(kl1["P_canonical_monomials"])
        v2 = canon_vec(kl2["P_canonical_monomials"])
        if rank_mod(np.vstack([v1, v2]), P) != 2:
            print(f"  [{tag}] attempt {attempt}: atom classes dependent", flush=True)
            continue
        hidden = {"u": [to_json_poly(f) for f in u], "up": [to_json_poly(f) for f in up],
                  "M": [[to_json_poly(f) for f in r] for r in M],
                  "w": [to_json_poly(f) for f in w], "v": [to_json_poly(f) for f in v],
                  "D_planted": to_json_poly(D), "deg_u": du, "deg_up": dup,
                  "c1": c1, "c2": c2,
                  "P1": kl1["P_canonical_monomials"], "P2": kl2["P_canonical_monomials"],
                  "atom1": "Koszul CI V(u)", "atom2": "Koszul CI V(u')",
                  "mf_A1": [[to_json_poly(f) for f in r] for r in A1],
                  "mf_B1": [[to_json_poly(f) for f in r] for r in B1],
                  "mf_A2": [[to_json_poly(f) for f in r] for r in A2],
                  "mf_B2": [[to_json_poly(f) for f in r] for r in B2]}
        meta = {"tag": tag, "kind": "twoatom", "p": P, "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "X_smooth": True, "atoms": 2,
                "atom_ranks": [4, 4], "entry_degrees": degs,
                "hessian_rank": klt.get("hessian_rank"), "dim_R12": klt.get("dim_R12"),
                "build_seconds": round(time.time() - t0, 1)}
        return {"meta": meta,
                "blind": {"p": P, "F1": to_json_poly(F),
                          "P_target": klt["P_canonical_monomials"]},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


def canon_vec(mons):
    v = np.zeros(len(monomials(12)), dtype=np.int64)
    idx = {m: i for i, m in enumerate(monomials(12))}
    for t in mons:
        v[idx[tuple(t[:6])]] = int(t[6]) % P
    return v.reshape(1, -1)


# ---------------------------------------------------------------------------------------
# family 4: one Koszul atom plus the non Koszul determinantal residual atom
# ---------------------------------------------------------------------------------------
def build_ciplusres(tag, cfg):
    du, dup = cfg["du"], cfg["dup"]
    t0 = time.time()
    for attempt in range(60):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        got = random_linkage(du, dup, rng)
        if got is None:
            continue
        u, up, M, w, v, D, F = got
        if not smooth(F):
            continue
        A1, B1 = koszul_block(u, v, P)
        if not check_mf(A1, B1, F, P):
            continue
        try:
            A2, B2, data = build_residual_mf(u, w, F, P)
        except Exception as exc:
            print(f"  [{tag}] attempt {attempt}: residual mf failed ({exc})", flush=True)
            continue
        if not check_mf(A2, B2, F, P):
            continue
        uA2, uB2, minfo = reduced_block(A2, B2, F)
        if uA2 is None:
            continue
        degs = sorted({pdeg(f) for r in A1 + B1 + uA2 + uB2 for f in r if pclean(f, P)})
        if not set(degs) <= {1, 2, 3, 4, 5}:
            continue
        c1, c2 = rng.randrange(1, P), rng.randrange(1, P)
        kl1 = compute_kl(F, [(A1, B1, 1)])
        kl2 = compute_kl(F, [(uA2, uB2, 1)])
        klt = compute_kl(F, [(A1, B1, c1), (uA2, uB2, c2)], tower=True)
        if any(k.get("status") != "OK" for k in (kl1, kl2, klt)) or not klt.get("smooth"):
            continue
        v1 = canon_vec(kl1["P_canonical_monomials"])
        v2 = canon_vec(kl2["P_canonical_monomials"])
        if rank_mod(np.vstack([v1, v2]), P) != 2:
            print(f"  [{tag}] attempt {attempt}: atom classes dependent", flush=True)
            continue
        hidden = {"u": [to_json_poly(f) for f in u], "up": [to_json_poly(f) for f in up],
                  "M": [[to_json_poly(f) for f in r] for r in M],
                  "w": [to_json_poly(f) for f in w], "v": [to_json_poly(f) for f in v],
                  "D_planted": to_json_poly(D), "D_mf": to_json_poly(data["D"]),
                  "deg_u": du, "deg_up": dup, "deg_w": [pdeg(f) for f in w],
                  "deg_D": pdeg(D), "c1": c1, "c2": c2,
                  "P1": kl1["P_canonical_monomials"], "P2": kl2["P_canonical_monomials"],
                  "atom1": "Koszul CI V(u)", "atom2": "determinantal residual V(w, D)",
                  "mf_A1": [[to_json_poly(f) for f in r] for r in A1],
                  "mf_B1": [[to_json_poly(f) for f in r] for r in B1],
                  "mf_A2": [[to_json_poly(f) for f in r] for r in uA2],
                  "mf_B2": [[to_json_poly(f) for f in r] for r in uB2]}
        meta = {"tag": tag, "kind": "ciplusres", "p": P, "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "X_smooth": True, "atoms": 2,
                "atom_ranks": [4, len(uA2)], "entry_degrees": degs,
                "hessian_rank": klt.get("hessian_rank"), "dim_R12": klt.get("dim_R12"),
                "E_degrees": data["E_degrees"], "betti": data["betti"],
                "build_seconds": round(time.time() - t0, 1), **minfo}
        return {"meta": meta,
                "blind": {"p": P, "F1": to_json_poly(F),
                          "P_target": klt["P_canonical_monomials"]},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


BUILDERS = {"linkage": build_linkage, "twoatom": build_twoatom, "ciplusres": build_ciplusres}


def main():
    tags = sys.argv[1:] or list(PROFILES)
    (HERE / "data").mkdir(exist_ok=True)
    for tag in tags:
        cfg = PROFILES[tag]
        print(f"building {tag} ({cfg['kind']}, {cfg['du']} + {cfg['dup']}) ...", flush=True)
        out = BUILDERS[cfg["kind"]](tag, cfg)
        (HERE / "data" / f"{tag}.json").write_text(json.dumps(out))
        m = out["meta"]
        print(f"  [{tag}] built: atoms {m['atoms']}, ranks "
              f"{m.get('atom_ranks', m.get('mf_rank'))}, entry degrees "
              f"{m.get('entry_degrees')}, hessian rank {m['hessian_rank']}, "
              f"{m['build_seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
