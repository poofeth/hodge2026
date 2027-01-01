#!/usr/bin/env python3
"""gd_enum_types.py: exhaustive enumeration of the minimal complete TYPE CONFIGURATIONS of reduced G_D-equivariant
matrix factorisations of the Dwork sextic with rank <= RMAX (default 16).

A type configuration is a pair of multisets (row types with multiplicities n_R, column types with multiplicities
m_K).  It is COMPLETE when every row type R has, for every symbol u, u-power column types (kappa = rho - d e_u,
a = b - d, d in 1..5) of total multiplicity >= n_R, and dually every column type has u-power row types of total
multiplicity >= m_K.  These are necessary conditions for an actual factorisation: the x_u^6 coefficient of
(A B)_ii and of (B A)_jj must be 1 for every actual row and column.

The search starts from a root row type (0, 0) of multiplicity n0 and repairs the first deficit (in a fixed order)
by adding one unit of multiplicity to one of the five candidate types; every complete configuration of rank
<= RMAX contains a minimal complete sub-configuration that this search reaches from one of its row types.
Pruning: total multiplicity per side <= RMAX; a new row covers at most one symbol slot of any column (and dually),
so #rows_final >= #rows + max_K (uncovered symbols of K) and similarly for columns; multiplicities <= 2 (r < 18).
Writes data/gd_type_configs_r<RMAX>.json with the canonical forms of all minimal complete configurations.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import (NV, canonical_form, col_type, config_from_key, config_key, deficits, describe, row_type,  # noqa: E402
                     total, ZERO)

sys.setrecursionlimit(10000)


def uncovered_symbols(rows, cols):
    """max over column types of the number of symbols with NO row in the window, and dually"""
    mc = 0
    for K in cols:
        c = 0
        for u in range(NV):
            if not any(row_type(K, u, f) in rows for f in range(1, 6)):
                c += 1
        mc = max(mc, c)
    mr = 0
    for R in rows:
        c = 0
        for u in range(NV):
            if not any(col_type(R, u, d) in cols for d in range(1, 6)):
                c += 1
        mr = max(mr, c)
    return mr, mc


class Enumerator:
    def __init__(self, rmax, n0, log=print):
        self.rmax = rmax
        self.n0 = n0
        self.log = log
        self.seen_states = set()
        self.found = {}
        self.nodes = 0
        self.t0 = time.time()

    def run(self):
        rows = {(0, ZERO): self.n0}
        cols = {}
        self.dfs(rows, cols)
        return self.found

    def dfs(self, rows, cols):
        self.nodes += 1
        if self.nodes % 200000 == 0:
            self.log(f"  nodes {self.nodes}, states {len(self.seen_states)}, found {len(self.found)} ({time.time()-self.t0:.0f}s)")
        key = config_key(rows, cols)
        if key in self.seen_states:
            return
        self.seen_states.add(key)
        tr, tc = total(rows), total(cols)
        if tr > self.rmax or tc > self.rmax:
            return
        mr, mc = uncovered_symbols(rows, cols)
        if tc + mr > self.rmax or tr + mc > self.rmax:
            return
        defs = deficits(rows, cols)
        if not defs:
            if tr == tc:
                cf = canonical_form(rows, cols)
                if cf not in self.found:
                    self.found[cf] = describe(rows, cols)
                    self.log(f"  FOUND rank {tr}: {self.found[cf]} ({time.time()-self.t0:.0f}s)")
            return
        # necessary balance: the final configuration needs tr_final = tc_final; cheap bound below
        defs.sort()
        kind, T, u, need = defs[0]
        if kind == "row":
            if tc + 1 > self.rmax:
                return
            for d in range(1, 6):
                K = col_type(T, u, d)
                m = cols.get(K, 0)
                if m >= 2:
                    continue
                ncols = dict(cols)
                ncols[K] = m + 1
                self.dfs(rows, ncols)
        else:
            if tr + 1 > self.rmax:
                return
            for f in range(1, 6):
                R = row_type(T, u, f)
                n = rows.get(R, 0)
                if n >= 2:
                    continue
                nrows = dict(rows)
                nrows[R] = n + 1
                self.dfs(nrows, cols)


def main(rmax=16):
    t0 = time.time()
    allfound = {}
    for n0 in (1, 2):
        print(f"== root multiplicity {n0}, rmax {rmax}")
        E = Enumerator(rmax, n0)
        found = E.run()
        print(f"   nodes {E.nodes}, distinct states {len(E.seen_states)}, complete minimal configs {len(found)} ({time.time()-t0:.0f}s)")
        for cf, d in found.items():
            allfound[cf] = d
    out = {"rmax": rmax, "n_configs": len(allfound),
           "configs": [{"key": [[list(T) + [n] for T, n in cf[0]], [list(T) + [m] for T, m in cf[1]]], "describe": d}
                       for cf, d in sorted(allfound.items(), key=lambda kv: (kv[1]["rank"], kv[0]))],
           "elapsed_s": round(time.time() - t0, 1)}
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / f"gd_type_configs_r{rmax}.json").write_text(json.dumps(out, default=str))
    print(f"wrote data/gd_type_configs_r{rmax}.json: {len(allfound)} configurations")
    return allfound


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 16)
