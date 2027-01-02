#!/usr/bin/env python3
"""probe_k5.py: measure the degree 5 anchor of k122_k5 and test the cone rank one mechanism."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from hlib import (NV, from_json_poly, monomials, pmul, poly_of, rank_mod, row_space, vec_of,
                  pdiff, to_json_poly)
from blind2 import graded_annihilator, fingerprint
from w3lib import in_span, span_rows
import deg5

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)


def main(tag="k122_k5"):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    F = from_json_poly(inst["blind"]["F1"])
    P = from_json_poly(inst["blind"]["P_target"])
    t0 = time.time()
    ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                             str(SCRATCH / f"{tag}.hdump"))
    fp = fingerprint(ann, p)
    print(f"[{tag}] annihilator dims {fp['annihilator_dims']} hessian_rank {fp['hessian_rank']} "
          f"({time.time()-t0:.1f}s)")
    a = ann["a"]
    d0 = fp["anchor_degree"]
    anchor = a[d0]
    print(f"  anchor degree {d0} dim {anchor.shape[0]}")

    # ---- diagnosis only: confirm the planted product of linear forms sits in the anchor -------
    atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    lins = [g for at in atoms for g in at if max(sum(m) for m in g) == 1]
    print(f"  planted linear generators: {len(lins)}")
    Pi = {(0,) * NV: 1}
    for l in lins:
        Pi = pmul(Pi, l, p)
    vPi = vec_of(Pi, len(lins), p)
    if len(lins) == d0:
        print(f"  product of the {len(lins)} linear forms in a_{d0}? "
              f"{in_span(anchor, vPi, p)}")

    # ---- the cone tensor -------------------------------------------------------------------
    t1 = time.time()
    K, n, rk = deg5.cone_tensor(anchor, d0, p)
    print(f"  cone tensor: source {NV}x{n}={NV*n}, target dim S_{d0-1}={len(monomials(d0-1))}, "
          f"image rank {rk}, kernel dim {K.shape[0]} ({time.time()-t1:.1f}s)")

    if K.shape[0] == 0:
        return

    # the planted rank one element, for diagnosis: vertex = common zero of the linear forms
    Lm = np.array([[int(l.get(tuple(1 if j == i else 0 for j in range(NV)), 0)) % p
                    for i in range(NV)] for l in lins], dtype=np.int64)
    from hlib import nullspace_right
    vert = nullspace_right(Lm, p)
    print(f"  planted vertex space dim {vert.shape[0]}")
    if vert.shape[0] == 1:
        v = vert[0]
        # coefficients of Pi in the anchor basis
        from w3lib import solve_affine
        cc, _ = solve_affine(anchor.T % p, vPi % p, p)
        if cc is not None:
            Z = np.zeros((NV, n), dtype=np.int64)
            for j in range(NV):
                for kk in range(n):
                    Z[j, kk] = (int(v[j]) * int(cc[kk])) % p
            print(f"  planted rank one tensor in kernel? {in_span(K, Z.reshape(-1) % p, p)}  "
                  f"rank {rank_mod(Z, p)}")

    # ---- rank one extraction by quadratic linearization -------------------------------------
    t2 = time.time()
    res = deg5.rank_one_points(K, NV, n, p)
    print(f"  Sym^2 solution dim {res['sym_solution_dim']}, rank one points {len(res['points'])} "
          f"({time.time()-t2:.1f}s)")
    for i, pt in enumerate(res["points"]):
        c = pt["row"]
        g = poly_of((pt["M"][np.nonzero(pt["M"].any(axis=1))[0][0]]), 0, p) if False else None
        zz = pt["z"]
        print(f"   point {i}: col span dim {pt['col'].shape[0]} row span dim {c.shape[0]}")


if __name__ == "__main__":
    main(*sys.argv[1:])
