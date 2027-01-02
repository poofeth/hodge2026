#!/usr/bin/env python3
"""gen_incid.py: plane configurations with prescribed incidences, to break the 313 rank ceiling.

Wave 3c capped every complete intersection atom family at about 0.679 times a codimension budget
of 461, which is 313, by the per atom ratio

    contribution / codimension  =  ( H_Z(6) - sum_i H_Z(d_i) ) / H_Z(6) ,

largest for the plane at 19 / 28.  That argument assumes the atoms impose independent conditions
on S_6, which holds only for pairwise disjoint atoms.  For a union W of k planes meeting pairwise
in m distinct points, with no point on three planes,

    codim I_{W,6}  =  28 k - m ,

since each node identifies one value of the two restrictions, while the rank contribution stays
19 per plane: the per atom condition is "g restricted to Z_a lies in Jac(F)_6 restricted to Z_a",
and a node forces no relation between the two because Jac(F)_6 has empty base locus, so the
evaluation at the node is not a well defined functional on the quotient.  The effective ratio is
therefore 19 k / (28 k - m), which exceeds 19 / 28 as soon as m is positive.

Smoothness survives an incidence: at a node q the differential dF_q annihilates V_a + V_b, which
is five dimensional for two planes meeting in a point, so dF_q lies in a one dimensional space and
is generically nonzero.  A point on three planes would force dF_q to annihilate a six dimensional
space, hence to vanish, so triple points are excluded and every node has degree two.

Configurations built here.

  inc17_cycle : 17 planes, a 17 cycle of incidences, m = 17.
  inc17_deg3  : 17 planes, a circulant cubic graph, m = 25.
  inc18_hub3  : 3 mutually incident hub planes plus 15 spokes, every spoke meeting all 3 hubs,
                m = 48.  A spoke is the span of one chosen point on each hub, so its three nodes
                are free, which is what keeps the moduli count positive.
  inc19_hub5  : 5 mutually incident hubs plus 14 spokes meeting 3 hubs each, m = 52.

Usage: python3 -B gen_incid.py [tag ...]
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

from hlib import (NV, linform, monomials, pclean, pdeg, poly_of, rank_mod, run_hlab,  # noqa: E402
                  to_json_poly, vec_of)
from katom import atom_from_generators, common_degree6, is_regular_sequence       # noqa: E402
from w3lib import canon_vec, compute_kl                                           # noqa: E402

P = 251


def rand_pt(rng, p=P):
    while True:
        v = [rng.randrange(p) for _ in range(NV)]
        if any(v):
            return np.array(v, dtype=np.int64)


def plane_from_points(pts, p=P):
    """The 3 x 6 row space of the points, and the 3 linear forms cutting the plane, or None."""
    M = np.array(pts, dtype=np.int64) % p
    from hlib import nullspace_right, row_space
    R = row_space(M, p)
    if R.shape[0] != 3:
        return None
    L = nullspace_right(R, p)          # rows l with R l^T = 0
    if L.shape[0] != 3:
        return None
    return R, [linform([int(x) for x in r], p) for r in L]


def rand_pt_on(R, rng, p=P):
    """A random point of the plane with row space R."""
    while True:
        c = np.array([rng.randrange(p) for _ in range(R.shape[0])], dtype=np.int64)
        if c.any():
            v = (c @ R) % p
            if v.any():
                return v


def plane_through(Rs_req, rng, p=P):
    """A plane meeting each required plane in exactly a point, for up to five requirements.

    Up to three requirements the plane is the span of one free point on each.  Beyond that the
    extra requirements are one determinant condition each, linear in the third point once the
    first two are fixed, so the third point is read off a null space of size (d - 3) x 3.
    """
    from hlib import nullspace_right, rank_mod as _rk
    d = len(Rs_req)
    if d <= 3:
        pts = [rand_pt_on(R, rng, p) for R in Rs_req]
        while len(pts) < 3:
            pts.append(rand_pt(rng, p))
        return plane_from_points(pts[:3], p), pts[:d]
    if d > 5:
        return None, None
    for _ in range(40):
        p1 = rand_pt_on(Rs_req[0], rng, p)
        p2 = rand_pt_on(Rs_req[1], rng, p)
        B3 = Rs_req[2]
        rows = []
        for j in range(3, d):
            Bj = Rs_req[j]
            # det [ p1 ; p2 ; x ; Bj ] = 0 is linear in the coordinates of x on B3
            coef = []
            for t in range(3):
                M = np.vstack([p1.reshape(1, -1), p2.reshape(1, -1), B3[t].reshape(1, -1), Bj]) % p
                from hlib import det_mod
                coef.append(int(det_mod(M, p)))
            rows.append(coef)
        K = nullspace_right(np.array(rows, dtype=np.int64) % p, p)
        if K.shape[0] == 0:
            continue
        c = K[rng.randrange(K.shape[0])] if K.shape[0] > 1 else K[0]
        p3 = (c @ B3) % p
        if not p3.any():
            continue
        res = plane_from_points([p1, p2, p3], p)
        if res is None:
            continue
        Rnew = res[0]
        pts = [p1, p2, p3]
        ok = True
        for j in range(3, d):
            if 6 - int(_rk(np.vstack([Rnew, Rs_req[j]]), p)) != 1:
                ok = False
                break
        if ok:
            return res, pts
    return None, None


def incidence_spec(tag: str):
    """(k, edges) with edges a list of (a, b) plane index pairs meeting in one point."""
    if tag == "inc17_cycle":
        k = 17
        return k, [(a, (a + 1) % k) for a in range(k)]
    if tag == "inc17_deg3":
        k = 17
        e = [(a, (a + 1) % k) for a in range(k)] + [(a, (a + 4) % k) for a in range(0, k - 1, 2)]
        return k, e[:25]
    if tag == "inc18_hub3":
        hubs, s = 3, 15
        e = [(0, 1), (0, 2), (1, 2)]
        for j in range(s):
            for h in range(hubs):
                e.append((h, hubs + j))
        return hubs + s, e
    if tag == "inc19_hub6":
        hubs, s = 6, 13
        e = [(a, b) for a in range(hubs) for b in range(a + 1, hubs)]
        for j in range(s):
            for t in range(5):
                e.append(((j + t) % hubs, hubs + j))
        return hubs + s, e
    if tag == "inc19_hub5":
        hubs, s = 5, 14
        e = [(a, b) for a in range(hubs) for b in range(a + 1, hubs)]
        for j in range(s):
            for h in (j % hubs, (j + 1) % hubs, (j + 2) % hubs):
                e.append((h, hubs + j))
        return hubs + s, e
    raise KeyError(tag)


def build_planes(k: int, edges, rng, p=P, tries: int = 60):
    """Planes realizing the incidence graph: hubs first, then every other plane from its nodes."""
    nb = {a: [] for a in range(k)}
    for (a, b) in edges:
        nb[a].append(b)
        nb[b].append(a)
    order = sorted(range(k), key=lambda a: -len(nb[a]))
    for _ in range(tries):
        R = {}
        nodes = {}
        ok = True
        for a in order:
            earlier = [b for b in nb[a] if b in R]
            req = [R[b] for b in earlier]
            if len(req) <= 3:
                pts = [nodes[tuple(sorted((a, b)))] if tuple(sorted((a, b))) in nodes
                       else rand_pt_on(R[b], rng, p) for b in earlier]
                for b, q in zip(earlier, pts):
                    nodes[tuple(sorted((a, b)))] = q
                while len(pts) < 3:
                    pts.append(rand_pt(rng, p))
                res = plane_from_points(pts[:3], p)
            else:
                res, used = plane_through(req, rng, p)
                if res is not None:
                    for b, q in zip(earlier[:3], used[:3]):
                        nodes[tuple(sorted((a, b)))] = q
            if res is None:
                ok = False
                break
            R[a], _ = res
            # every already fixed node of a must lie on the plane just built
            for b in nb[a]:
                key = tuple(sorted((a, b)))
                if key in nodes:
                    from hlib import rank_mod as _rk
                    if _rk(np.vstack([R[a], nodes[key].reshape(1, -1)]), p) != 3:
                        ok = False
                        break
            if not ok:
                break
        if not ok:
            continue
        # fill in the nodes of pairs where the second plane came first
        want = {tuple(sorted(e)) for e in edges}
        Rs = [R[a] for a in range(k)]
        gens, good = [], True
        for a in range(k):
            res = plane_from_points(Rs[a], p)
            if res is None:
                good = False
                break
            gens.append(res[1])
        if not good:
            continue
        inter = {}
        for a in range(k):
            for b in range(a + 1, k):
                d = int(rank_mod(np.vstack([Rs[a], Rs[b]]), p))
                inter[(a, b)] = 6 - d          # dim of the linear intersection
        bad = [(ab, v) for ab, v in inter.items()
               if (v != 1 if ab in want else v != 0)]
        if bad:
            continue
        if any(not is_regular_sequence(g, p, dmax=7) for g in gens):
            continue
        return Rs, gens, inter
    return None, None, None


def smooth(F, p=P):
    return bool(run_hlab("tower", p, {"F_monomials": to_json_poly(F)}).get("smooth"))


def build(tag: str, seed: int, want_hessian: bool = False) -> dict:
    k, edges = incidence_spec(tag)
    m = len({tuple(sorted(e)) for e in edges})
    t0 = time.time()
    for attempt in range(8):
        rng = random.Random(seed + 7919 * attempt)
        Rs, gens, inter = build_planes(k, edges, rng)
        if Rs is None:
            print(f"  [{tag}] attempt {attempt}: incidence realization failed", flush=True)
            continue
        C6 = common_degree6(gens, P)
        print(f"  [{tag}] attempt {attempt}: k {k}, m {m}, predicted codim {28 * k - m}, "
              f"dim C_6 {C6.shape[0]} (predicted {462 - 28 * k + m})", flush=True)
        if C6.shape[0] < 1:
            continue
        F = None
        for _ in range(10):
            c = np.array([rng.randrange(P) for _ in range(C6.shape[0])], dtype=np.int64)
            cand = poly_of((c @ C6) % P, 6, P)
            if not pclean(cand, P) or pdeg(cand) != 6:
                continue
            if smooth(cand):
                F = cand
                break
        if F is None:
            print(f"  [{tag}] attempt {attempt}: no smooth member of C_6", flush=True)
            continue
        from ladder import pair_bound
        pb = pair_bound(F, gens, P)
        print(f"  [{tag}] attempt {attempt}: SMOOTH, ladder bound B = {pb.get('rank_bound')} "
              f"(sum of single bounds {pb.get('sum_of_single_bounds')}), "
              f"{round(time.time() - t0, 1)} s", flush=True)
        out = {"meta": {"tag": tag, "kind": "incid", "p": P, "attempt": attempt, "planes": k,
                        "incidences": m, "edges": sorted({tuple(sorted(e)) for e in edges}),
                        "predicted_codim6": 28 * k - m, "common_degree6_dim": int(C6.shape[0]),
                        "X_smooth": True, "ladder_bound": pb.get("rank_bound"),
                        "sum_single_bounds": pb.get("sum_of_single_bounds"),
                        "atom_profiles": [[1, 1, 1]] * k,
                        "intersection_dims": {f"{a},{b}": int(v) for (a, b), v in inter.items()
                                              if v},
                        "build_seconds": round(time.time() - t0, 1)},
               "blind": {"p": P, "F1": to_json_poly(F)},
               "hidden": {"atoms": [{"gens": [to_json_poly(f) for f in g]} for g in gens]}}
        if want_hessian:
            blocks = []
            for g in gens:
                at = atom_from_generators(F, g, P)
                if at is None:
                    out["meta"]["block_failure"] = True
                    break
                blocks.append(at)
            if len(blocks) == k:
                kls = [compute_kl(F, [(b["A"], b["B"], 1)], P) for b in blocks]
                if all(kl.get("status") == "OK" for kl in kls):
                    vecs = [canon_vec(kl["P_canonical_monomials"], P) for kl in kls]
                    rk = int(rank_mod(np.array(vecs, dtype=np.int64), P))
                    out["meta"]["atom_class_rank"] = rk
                    weights = [rng.randrange(1, P) for _ in range(k)]
                    klt = compute_kl(F, [(b["A"], b["B"], w) for b, w in zip(blocks, weights)],
                                     P, tower=True)
                    out["meta"]["hessian_rank"] = klt.get("hessian_rank")
                    out["meta"]["kl_status"] = klt.get("status")
                    out["blind"]["P_target"] = klt.get("P_canonical_monomials")
                    out["hidden"]["weights"] = weights
                    for b, kl, at in zip(blocks, kls, out["hidden"]["atoms"]):
                        at["partner"] = [to_json_poly(f) for f in b["partner"]]
                        at["entry_degrees"] = b["entry_degrees"]
                        at["P"] = kl["P_canonical_monomials"]
                        at["A"] = [[to_json_poly(f) for f in r] for r in b["A"]]
                        at["B"] = [[to_json_poly(f) for f in r] for r in b["B"]]
                    print(f"  [{tag}] atom class rank {rk}, hessian rank "
                          f"{out['meta'].get('hessian_rank')}, "
                          f"{round(time.time() - t0, 1)} s", flush=True)
            out["meta"]["build_seconds"] = round(time.time() - t0, 1)
        return out
    raise RuntimeError(f"{tag}: no configuration found")


SEEDS = {"inc17_cycle": 517017, "inc17_deg3": 517317, "inc18_hub3": 518318,
         "inc19_hub5": 519519, "inc19_hub6": 519619}


def main() -> int:
    tags = sys.argv[1:] or ["inc17_cycle"]
    want_h = "--hessian" in tags
    tags = [t for t in tags if not t.startswith("--")]
    (HERE.parent / "data").mkdir(exist_ok=True)
    for tag in tags:
        print(f"building {tag} ...", flush=True)
        try:
            out = build(tag, SEEDS.get(tag, 4242), want_hessian=want_h)
        except (RuntimeError, KeyError) as exc:
            print(f"  [{tag}] {exc}", flush=True)
            continue
        (HERE.parent / "data" / f"{tag}.json").write_text(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
