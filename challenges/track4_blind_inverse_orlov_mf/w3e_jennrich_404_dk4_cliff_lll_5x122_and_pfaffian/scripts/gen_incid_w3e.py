#!/usr/bin/env python3
"""gen_incid_w3e.py: pairwise incident plane configurations at k = 20, 21, 22, 23 on smooth sextics.

For k planes meeting pairwise in m distinct points with no triple point the planes impose
28 k - m conditions on sextics when they impose independent conditions, so a sextic through all of
them needs m >= 28 k - 461.  The Wave 3d construction added planes one at a time, each meeting at
most five earlier ones.  A plane has nine moduli, so a generic sequential construction can give a
plane at most nine prescribed incidences, and then a graph on k vertices has at most 9 k - 45 edges:
153 at k = 22, below the 155 that k = 22 needs.  So k = 22 cannot be reached by prescribing
incidences one plane at a time, whatever the solver.  Two constructions are used.

  inc20_bilin   6 mutually incident hubs plus 14 spokes, spoke j meeting all 6 hubs and spoke j - 1,
                so up to 7 prescribed planes per new plane, solved by the bilinear two node scan of
                planegeo.plane_meeting.  m = 15 + 84 + 13 = 112.
  inc21_bilin8  7 mutually incident hubs plus 14 spokes, spoke j meeting all 7 hubs and spoke j - 1,
                so 8 prescribed planes per spoke, solved by planegeo.plane_meeting8, m = 21 + 111 = 132.
  inc21_alpha   12 alpha planes of a smooth quadric (all 66 incidences free) plus 9 ruling planes,
                each meeting 9 alpha planes, m = 66 + 81 = 147.
  inc22_alpha   13 alpha planes plus 9 ruling planes, m = 78 + 81 = 159.
  inc23_alpha   16 alpha planes plus 7 ruling planes, m = 120 + 63 = 183, so 28 k - m = 461 and the
                sextic is unique up to scalar.  Used for the rank 422 to 426 phase transition.

A random element of GL_6(F_p) is applied at the end, so no coordinate is special.
Usage: python3 -B scripts/gen_incid_w3e.py <tag> [--seed N]
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from hlib import (pclean, pdeg, poly_of, rank_mod, run_hlab, to_json_poly)  # noqa: E402
from katom import atom_from_generators                                      # noqa: E402
from planegeo import (alpha_plane, common_sextics, incidence_graph, plane_forms,  # noqa: E402
                      plane_meeting, quadric_through, ruling_planes)
from w3e import klmany                                                      # noqa: E402

P = 251
ROOT = HERE.parent

SPECS = {
    "inc20_bilin": {"kind": "bilin", "hubs": 6, "spokes": 14, "spoke_chain": True},
    "inc21_bilin8": {"kind": "bilin", "hubs": 7, "spokes": 14, "spoke_chain": True},
    "inc21_alpha": {"kind": "alpha", "s": 12, "e": 9},
    "inc22_alpha": {"kind": "alpha", "s": 13, "e": 9},
    "inc22b_alpha": {"kind": "alpha", "s": 12, "e": 10},
    "inc23_alpha": {"kind": "alpha", "s": 16, "e": 7},
}
SEEDS = {"inc20_bilin": 520020, "inc21_bilin8": 521821, "inc21_alpha": 521021, "inc22_alpha": 522022,
         "inc22b_alpha": 522122, "inc23_alpha": 523023}


def general_points(s, rng, p=P):
    """s points of P^3(F_p), no three collinear."""
    while True:
        V = [np.array([rng.randrange(p) for _ in range(4)], dtype=np.int64) for _ in range(s)]
        if all(rank_mod(np.vstack([V[a], V[b], V[c]]), p) == 3
               for a, b, c in itertools.combinations(range(s), 3)):
            return V


def clean_config(Rs, p=P):
    inter, nodes, triple = incidence_graph(Rs, p)
    lines = [ab for ab, v in inter.items() if v > 1]
    return (not triple and not lines), inter, nodes, triple


def build_alpha(s, e, rng, p=P, log=print):
    V = general_points(s, rng, p)
    Rs = [alpha_plane(v, p) for v in V]
    info = {"alpha_points": [[int(x) for x in v] for v in V], "ruling_subsets": []}
    uses = [0] * s
    tries = 0
    while len(Rs) < s + e and tries < 400:
        tries += 1
        # balance: prefer the alpha planes hit least often so far
        order = sorted(range(s), key=lambda i: (uses[i] + 2.0 * rng.random()))
        sub = sorted(order[:9])
        Qs = quadric_through([V[i] for i in sub], p)
        if len(Qs) != 1:
            continue
        A = Qs[0]
        on = [i for i in range(s) if int(V[i] @ A @ V[i]) % p == 0]
        if on != sub:
            continue                      # an unplanned tenth point on S: skip this surface
        rp = ruling_planes(A, rng, p)
        if rp is None:
            continue
        for R in rp:
            if len(Rs) >= s + e:
                break
            trial = Rs + [R]
            ok, _, _, _ = clean_config(trial, p)
            if not ok:
                continue
            Rs = trial
            info["ruling_subsets"].append(sub)
            for i in sub:
                uses[i] += 1
        log(f"    ruling planes so far {len(Rs) - s} of {e} (surface attempts {tries})")
    if len(Rs) < s + e:
        return None, info
    return Rs, info


def build_bilin(hubs, spokes, chain, rng, p=P, log=print):
    Rs = []
    info = {"prescribed": []}
    for j in range(hubs):
        req = list(range(j))
        R, _ = plane_meeting([Rs[i] for i in req], rng, p)
        if R is None:
            return None, info
        Rs.append(R)
        info["prescribed"].append(req)
    for j in range(spokes):
        req = list(range(hubs)) + ([hubs + j - 1] if chain and j > 0 else [])
        R = None
        for _ in range(12):
            R, _ = plane_meeting([Rs[i] for i in req], rng, p)
            if R is None:
                continue
            ok, _, _, _ = clean_config(Rs + [R], p)
            if ok:
                break
            R = None
        if R is None:
            log(f"    spoke {j}: no admissible plane found")
            return None, info
        Rs.append(R)
        info["prescribed"].append(req)
        log(f"    spoke {j} built, meets {len(req)} earlier planes")
    return Rs, info


def smooth(F, p=P):
    res = run_hlab("tower", p, {"F_monomials": to_json_poly(F)}, timeout=1800)
    return bool(res.get("smooth"))


def hessian_rank(F_json, P_json, p=P):
    res = run_hlab("hker", p, {"F_monomials": F_json, "P_list": [P_json]}, timeout=3600)
    return res.get("results", [{}])[0].get("rank")


def build(tag: str, seed: int, log=print) -> dict:
    spec = SPECS[tag]
    t0 = time.time()
    for attempt in range(6):
        rng = random.Random(seed + 7919 * attempt)
        if spec["kind"] == "alpha":
            Rs, cinfo = build_alpha(spec["s"], spec["e"], rng, log=log)
        else:
            Rs, cinfo = build_bilin(spec["hubs"], spec["spokes"], spec["spoke_chain"], rng, log=log)
        if Rs is None:
            log(f"  [{tag}] attempt {attempt}: construction failed")
            continue
        # random change of coordinates
        while True:
            g = np.array([[rng.randrange(P) for _ in range(6)] for _ in range(6)], dtype=np.int64)
            if rank_mod(g, P) == 6:
                break
        Rs = [(R @ g) % P for R in Rs]
        ok, inter, nodes, triple = clean_config(Rs)
        k, m = len(Rs), len(nodes)
        C6, codim = common_sextics(Rs)
        log(f"  [{tag}] attempt {attempt}: k {k}, m {m}, clean {ok}, codim {codim} "
            f"(predicted {28 * k - m}), dim C_6 {C6.shape[0]} (predicted {462 - 28 * k + m}), "
            f"{round(time.time() - t0, 1)} s")
        if not ok or C6.shape[0] < 1:
            continue
        F = None
        for trial in range(8 if C6.shape[0] > 1 else 1):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            if C6.shape[0] == 1:
                c[0] = 1
            cand = poly_of((c @ C6) % P, 6, P)
            if not pclean(cand, P) or pdeg(cand) != 6:
                continue
            sm = smooth(cand)
            log(f"    member {trial}: smooth {sm} ({round(time.time() - t0, 1)} s)")
            if sm:
                F = cand
                break
        if F is None:
            log(f"  [{tag}] attempt {attempt}: no smooth member found")
            continue
        gens = [plane_forms(R) for R in Rs]
        blocks = []
        for gl in gens:
            at = atom_from_generators(F, gl, P)
            if at is None:
                break
            blocks.append(at)
        if len(blocks) != k:
            log(f"  [{tag}] attempt {attempt}: a Koszul block failed")
            continue
        km = klmany(F, [(b["A"], b["B"]) for b in blocks], P)
        vecs = km["class_vecs"]
        crk = int(rank_mod(np.array(vecs, dtype=np.int64), P))
        weights = [rng.randrange(1, P) for _ in range(k)]
        acc: dict = {}
        for w, cl in zip(weights, km["classes"]):
            for t in cl:
                key = tuple(t[:6])
                acc[key] = (acc.get(key, 0) + w * int(t[6])) % P
        Pt = to_json_poly({mm: c for mm, c in acc.items() if c})
        F_json = to_json_poly(F)
        hr = hessian_rank(F_json, Pt)
        log(f"  [{tag}] atom class rank {crk}, hessian rank {hr} (19 k = {19 * k}), "
            f"{round(time.time() - t0, 1)} s")
        edges = sorted(nodes.keys())
        deg = [0] * k
        for a, b in edges:
            deg[a] += 1
            deg[b] += 1
        return {"meta": {"tag": tag, "kind": "incid_w3e", "construction": spec, "p": P,
                         "attempt": attempt, "seed": seed, "planes": k, "incidences": m,
                         "edges": [list(e) for e in edges], "degrees": deg,
                         "triple_points": len(triple), "predicted_codim6": 28 * k - m,
                         "measured_codim6": int(codim), "common_degree6_dim": int(C6.shape[0]),
                         "X_smooth": True, "atom_class_rank": crk, "hessian_rank": hr,
                         "atoms": k, "atom_profiles": [[1, 1, 1]] * k,
                         "construction_info": cinfo,
                         "build_seconds": round(time.time() - t0, 1)},
                "blind": {"p": P, "F1": F_json, "P_target": Pt},
                "hidden": {"weights": weights,
                           "plane_rowspaces": [[[int(x) for x in r] for r in R] for R in Rs],
                           "atoms": [{"gens": [to_json_poly(f) for f in gl],
                                      "partner": [to_json_poly(f) for f in b["partner"]],
                                      "P": cl}
                                     for gl, b, cl in zip(gens, blocks, km["classes"])]}}
    raise RuntimeError(f"{tag}: no configuration found")


def main() -> int:
    args = sys.argv[1:]
    seed = None
    if "--seed" in args:
        i = args.index("--seed")
        seed = int(args[i + 1])
        args = args[:i] + args[i + 2:]
    (ROOT / "data").mkdir(exist_ok=True)
    for tag in args:
        print(f"building {tag} ...", flush=True)
        out = build(tag, seed if seed is not None else SEEDS[tag],
                    log=lambda s: print(s, flush=True))
        (ROOT / "data" / f"{tag}.json").write_text(json.dumps(out))
        print(f"  [{tag}] written", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
