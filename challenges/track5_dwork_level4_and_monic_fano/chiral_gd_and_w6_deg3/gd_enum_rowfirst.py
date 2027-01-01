#!/usr/bin/env python3
"""gd_enum_rowfirst.py: complete enumeration of the type configurations of reduced G_D-equivariant matrix
factorisations of the Dwork sextic with rank r <= RMAX for RMAX in {16, 17, 18}, organised row-first.

By the slot-count theorem every such configuration is multiplicity-free and repeat-free, every row has exactly
six power columns and every one of its 30 slots is served exactly once.  Fix the root row R_0 = (0, 0) with
degree vector d (sorted, S_6 symmetry), columns K_u = R_0 - d_u e_u.  The server of the slot (K_u, v) is
K_u + f e_v: the 2-cycle partner P_uv = R_0 - d_u e_u - d_v e_v + 6 when f = 6 - d_v, a single-sharer otherwise.
With r = 1 + s_2 + s_1 + s_0 and 2 s_2 + s_1 = 30: s_1 = 2 |M| where M is the set of pairs {u, v} whose partner is
absent (both slots then have single-sharers), and s_0 <= RMAX - 16 - |M| strangers (rows sharing no column with
R_0).  For every d, M with |M| <= RMAX - 16 and every choice of the 2|M| single-sharer degrees f (four each), the
seed (R_0, partners, single-sharers; columns K_u) is completed by the deficit DFS of gd_enum_repeatfree.py
(coverage filter: a new column must already see >= 6 - (RMAX - #rows) symbols, a new row >= 6 - (RMAX - #cols)).
Strangers appear as rows added for deficient columns.  Runs the d-vectors in a multiprocessing pool.
Writes data/gd_rowfirst_configs_r<RMAX>.json.
"""
from __future__ import annotations

import itertools
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import NV, ZERO, col_type, row_type  # noqa: E402
from gd_enum_repeatfree import RFEnumerator  # noqa: E402


def seeds_for_d(d, rmax):
    R0 = (0, ZERO)
    K = [col_type(R0, u, d[u]) for u in range(NV)]
    pairs = list(itertools.combinations(range(NV), 2))
    out = []
    for nM in range(0, rmax - 16 + 1):
        for M in itertools.combinations(pairs, nM):
            partners = [row_type(K[u], v, 6 - d[v]) for (u, v) in pairs if (u, v) not in M]
            slots = []
            for (u, v) in M:
                slots.append((u, v))
                slots.append((v, u))
            fchoices = [[f for f in range(1, 6) if f != 6 - d[v]] for (u, v) in slots]
            for fs in itertools.product(*fchoices):
                singles = [row_type(K[u], v, f) for (u, v), f in zip(slots, fs)]
                rows = [R0] + partners + singles
                if len(set(rows)) != len(rows):
                    continue
                out.append((rows, list(K)))
    return out


def work(args):
    d, rmax = args
    E = RFEnumerator(rmax, log=lambda *a, **k: None)
    found = {}
    nseeds = 0
    nodes = 0
    for rows, cols in seeds_for_d(d, rmax):
        nseeds += 1
        E.seen = set()
        E.found = {}
        E.nodes = 0
        E.dfs(rows, cols)
        nodes += E.nodes
        for cf, desc in E.found.items():
            found[cf] = desc
    return d, nseeds, nodes, found


def run(rmax, log=print, workers=None):
    t0 = time.time()
    ds = list(itertools.combinations_with_replacement(range(1, 6), NV))
    allfound = {}
    tot_seeds = tot_nodes = 0
    with mp.Pool(workers or max(1, mp.cpu_count() - 2)) as pool:
        for k, (d, nseeds, nodes, found) in enumerate(pool.imap_unordered(work, [(d, rmax) for d in ds])):
            tot_seeds += nseeds
            tot_nodes += nodes
            for cf, desc in found.items():
                if cf not in allfound:
                    allfound[cf] = desc
                    log(f"  FOUND rank {desc['rank']}: {desc} (d = {d})")
            if (k + 1) % 20 == 0:
                log(f"  {k+1}/{len(ds)} degree vectors, seeds {tot_seeds}, nodes {tot_nodes}, configs {len(allfound)} ({time.time()-t0:.0f}s)")
    return allfound, tot_seeds, tot_nodes, len(ds)


def main(rmax):
    t0 = time.time()
    allfound, tot_seeds, tot_nodes, nds = run(rmax)
    ds = list(range(nds))
    out = {"rmax": rmax, "n_degree_vectors": len(ds), "n_seeds": tot_seeds, "n_nodes": tot_nodes, "n_configs": len(allfound),
           "configs": [{"key": [[list(T) + [n] for T, n in cf[0]], [list(T) + [m] for T, m in cf[1]]], "describe": desc}
                       for cf, desc in sorted(allfound.items(), key=lambda kv: (kv[1]["rank"], kv[0]))],
           "elapsed_s": round(time.time() - t0, 1)}
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / f"gd_rowfirst_configs_r{rmax}.json").write_text(json.dumps(out, default=str))
    print(f"rmax {rmax}: seeds {tot_seeds}, nodes {tot_nodes}, configurations {len(allfound)} ({time.time()-t0:.0f}s); wrote data/gd_rowfirst_configs_r{rmax}.json")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 17)
