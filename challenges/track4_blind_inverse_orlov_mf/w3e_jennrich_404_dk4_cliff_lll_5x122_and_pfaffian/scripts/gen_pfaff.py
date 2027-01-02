#!/usr/bin/env python3
"""gen_pfaff.py: the 5 x 5 skew Pfaffian surface atom on smooth sextic fourfolds over F_251.

  pfaff_single   one quintic del Pezzo Z = V(Pf_4(M)) on X = V(F), F random in (I_Z)_6, with the
                 rank 6 factorization N N^# = F I_6.  Measures codim I_{Z,6}, rank(H_{P_Z}), the
                 containment I_{Z,6} in Ann(P_Z)_6, and the contribution to codimension ratio.
  pfaff_plane    the same surface plus a disjoint plane Pi, F random in (I_Z cap I_Pi)_6, blind
                 target P = w_1 P_Z + w_2 P_Pi, for the two atom pencil test.
  pfaff_122      the surface plus a disjoint (1,2,2) complete intersection.

Usage: python3 -B scripts/gen_pfaff.py <tag> [...]
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from hlib import (ideal_degree_part, linform, monomials, pclean, pdeg, poly_of, rand_form,  # noqa
                  rank_mod, read_hdump, run_hlab, row_space, to_json_poly, vec_of)
from katom import atom_from_generators, common_degree6, is_regular_sequence   # noqa: E402
from pfaff import border, mf_entry_degrees, pf_vector5, pfaffian_mf, random_skew_linear  # noqa
from hlib import check_mf as check_mf_pf  # noqa: E402
from w3e import klmany                                                          # noqa: E402

P = 251
ROOT = HERE.parent
SEEDS = {"pfaff_single": 550001, "pfaff_plane": 550002, "pfaff_122": 550003}


def hilbert(gens, d, p=P):
    return len(monomials(d)) - (rank_mod(ideal_degree_part(gens, d, p), p) if gens else 0)


def disjoint(g1, g2, p=P, d=8):
    return rank_mod(ideal_degree_part(list(g1) + list(g2), d, p), p) == len(monomials(d))


def smooth(F, p=P):
    return bool(run_hlab("tower", p, {"F_monomials": to_json_poly(F)}, timeout=1800).get("smooth"))


def hessian_data(F_json, Ps, p=P, dump=None):
    payload = {"F_monomials": F_json, "P_list": Ps}
    if dump:
        res = run_hlab("hdump", p, payload, out_path=dump, timeout=3600)
    else:
        res = run_hlab("hker", p, payload, timeout=3600)
    return [r.get("rank") for r in res.get("results", [])]


def containment(F_json, P_json, gens, dump, p=P):
    """dim of I_{Z,6} mod Jac inside Ann(P)_6, read off an hdump of H_P."""
    hessian_data(F_json, [P_json], p, dump=dump)
    _, C6, Hs = read_hdump(dump)
    I6 = row_space(ideal_degree_part(gens, 6, p), p)
    img = (I6 @ C6) % p                                   # I_{Z,6} in R_6 coordinates
    killed = not ((img @ Hs[0]) % p).any()
    return {"I_Z6_dim": int(I6.shape[0]), "I_Z6_in_R6_dim": int(rank_mod(img, p)),
            "I_Z6_inside_Ann6": bool(killed)}


def build(tag: str, seed: int, log=print) -> dict:
    t0 = time.time()
    rng = random.Random(seed)
    for attempt in range(12):
        M = random_skew_linear(rng, P)
        q = pf_vector5(M, P)
        hz = [hilbert(q, d) for d in range(8)]
        if hz != [1, 6, 16, 31, 51, 76, 106, 141]:
            continue
        others = []
        if tag == "pfaff_plane":
            R = np.array([[rng.randrange(P) for _ in range(6)] for _ in range(3)], dtype=np.int64)
            from hlib import nullspace_right
            L = nullspace_right(R % P, P)
            others = [[linform([int(x) for x in r], P) for r in L]]
        elif tag == "pfaff_122":
            l = linform([rng.randrange(P) for _ in range(6)], P)
            others = [[l, rand_form(2, P, rng), rand_form(2, P, rng)]]
        if any(not disjoint(q, o) for o in others):
            continue
        C6 = common_degree6([q] + others, P)
        log(f"  [{tag}] attempt {attempt}: H_Z = {hz}, dim C_6 {C6.shape[0]}")
        F = None
        for trial in range(6):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            cand = poly_of((c @ C6) % P, 6, P)
            if pclean(cand, P) and pdeg(cand) == 6 and smooth(cand):
                F = cand
                break
        if F is None:
            continue
        N = border(M, F, P)
        A, B = pfaffian_mf(N, P)
        if not check_mf_pf(A, B, F, P):
            continue
        blocks = [(A, B)]
        gens_all = [q]
        kinds = ["pfaffian"]
        for o in others:
            at = atom_from_generators(F, o, P)
            if at is None:
                break
            blocks.append((at["A"], at["B"]))
            gens_all.append(o)
            kinds.append("ci")
        if len(blocks) != 1 + len(others):
            continue
        km = klmany(F, blocks, P)
        vecs = km["class_vecs"]
        weights = [rng.randrange(1, P) for _ in blocks]
        acc: dict = {}
        for w, cl in zip(weights, km["classes"]):
            for t in cl:
                key = tuple(t[:6])
                acc[key] = (acc.get(key, 0) + w * int(t[6])) % P
        Pt = to_json_poly({m: c for m, c in acc.items() if c})
        F_json = to_json_poly(F)
        single = [km["classes"][i] for i in range(len(blocks))]
        ranks = hessian_data(F_json, single + [Pt])
        scratch = ROOT / ".build_cache" / "scratch"
        scratch.mkdir(parents=True, exist_ok=True)
        cont = containment(F_json, km["classes"][0], q, str(scratch / f"{tag}_PZ.hdump"))
        crk = int(rank_mod(np.array(vecs, dtype=np.int64), P))
        log(f"  [{tag}] smooth X, single ranks {ranks[:-1]}, target rank {ranks[-1]}, class rank "
            f"{crk}, containment {cont}, {round(time.time() - t0, 1)} s")
        return {"meta": {"tag": tag, "kind": "pfaffian", "p": P, "seed": seed, "attempt": attempt,
                         "atoms": len(blocks), "atom_kinds": kinds, "H_Z_pfaffian": hz,
                         "codim_IZ6_pfaffian": hz[6], "common_degree6_dim": int(C6.shape[0]),
                         "X_smooth": True, "single_atom_ranks": ranks[:-1],
                         "hessian_rank": ranks[-1], "atom_class_rank": crk,
                         "pfaffian_ratio": round(ranks[0] / hz[6], 4),
                         "pfaffian_mf_rank": 6, "pfaffian_entry_degrees": mf_entry_degrees(A, B),
                         "containment": cont, "build_seconds": round(time.time() - t0, 1)},
                "blind": {"p": P, "F1": F_json, "P_target": Pt},
                "hidden": {"weights": weights,
                           "M": [[to_json_poly(f) for f in row] for row in M],
                           "atoms": [{"gens": [to_json_poly(f) for f in g], "kind": kd,
                                      "P": cl}
                                     for g, kd, cl in zip(gens_all, kinds, km["classes"])]}}
    raise RuntimeError(f"{tag}: no configuration")


def main() -> int:
    for tag in sys.argv[1:]:
        print(f"building {tag} ...", flush=True)
        out = build(tag, SEEDS[tag], log=lambda s: print(s, flush=True))
        (ROOT / "data" / f"{tag}.json").write_text(json.dumps(out))
        print(f"  [{tag}] written", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
