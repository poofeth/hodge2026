#!/usr/bin/env python3
"""gd_enum_repeatfree.py: exhaustive enumeration of the repeat-free, multiplicity-free type configurations of
reduced G_D-equivariant matrix factorisations of the Dwork sextic with rank r <= RMAX (RMAX <= 18).

By the slot-count theorem (gd_slot_count_theorem.py) every reduced G_D-equivariant MF of rank <= 31 is
multiplicity-free, and for r <= 18 every row and every column type has EXACTLY six power cells (one per symbol):
5 c(R) <= 2 (r - 1) < 35.  Moreover (C6) every slot is served exactly once and there are no monochromatic shares.
So the power pattern is an r x r (0,1)-matrix with all line sums 6, any two rows (columns) sharing at most two
power columns (rows), every shared pair a 2-cycle rectangle, and the types form a subset of Gamma = Z^6/L_0.

Search.  The root row R_0 = (0, 0) receives its six columns K_u = R_0 - d_u e_u with d sorted (S_6 symmetry).
Then the first deficit (a column missing a symbol v gets a row K + f e_v, a row missing a symbol u gets a column
R - d e_u, five candidates each) is repaired, with the following exact pruning:
  * repeat-free (no row or column sees a symbol twice), pairwise shares <= 2;
  * budget: |rows|, |cols| <= RMAX; a new type must already have at least 6 - (RMAX - |other side|) of its six
    symbols served by existing types (every further symbol needs a new type of the other side, one per symbol);
  * rows sharing exactly one column with R_0 (single-sharers) number at most 2 (RMAX - 16), rows sharing none
    (strangers) at most RMAX - 16 - (single-sharers)/2, since 2 s_2 + s_1 = 30 and r = 1 + s_2 + s_1 + s_0.
Writes data/gd_repeatfree_configs_r<RMAX>.json with the canonical forms of every complete configuration.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import (NV, ZERO, canonical_form, col_type, csub, describe, e_vec, row_type)  # noqa: E402

sys.setrecursionlimit(10000)


def power_symbol(R, K):
    e = R[0] - K[0]
    if 1 <= e <= 5:
        chi = csub(R[1], K[1])
        for u in range(NV):
            if chi == e_vec(u, e):
                return u
    return None


class RFEnumerator:
    def __init__(self, rmax, log=print):
        self.rmax = rmax
        self.log = log
        self.seen = set()
        self.found = {}
        self.nodes = 0
        self.t0 = time.time()
        self.R0 = (0, ZERO)

    def run(self):
        for d in itertools.combinations_with_replacement(range(1, 6), NV):
            cols = [col_type(self.R0, u, d[u]) for u in range(NV)]
            self.dfs([self.R0], cols)
        return self.found

    def incidence(self, rows, cols):
        rsym = {R: {} for R in rows}
        csym = {K: {} for K in cols}
        for R in rows:
            for K in cols:
                u = power_symbol(R, K)
                if u is None:
                    continue
                if u in rsym[R] or u in csym[K]:
                    return None, None
                rsym[R][u] = K
                csym[K][u] = R
        return rsym, csym

    def dfs(self, rows, cols):
        self.nodes += 1
        if self.nodes % 100000 == 0:
            self.log(f"  nodes {self.nodes}, states {len(self.seen)}, found {len(self.found)} ({time.time()-self.t0:.0f}s)")
        key = (tuple(sorted(rows)), tuple(sorted(cols)))
        if key in self.seen:
            return
        self.seen.add(key)
        rmax = self.rmax
        s, t = len(rows), len(cols)
        if s > rmax or t > rmax:
            return
        rsym, csym = self.incidence(rows, cols)
        if rsym is None:
            return
        # pairwise shares <= 2
        rowcols = {R: set(rsym[R].values()) for R in rows}
        colrows = {K: set(csym[K].values()) for K in cols}
        for A, B in itertools.combinations(rows, 2):
            if len(rowcols[A] & rowcols[B]) > 2:
                return
        for A, B in itertools.combinations(cols, 2):
            if len(colrows[A] & colrows[B]) > 2:
                return
        # R_0 slot accounting
        c0 = rowcols[self.R0]
        s1 = sum(1 for R in rows if R != self.R0 and len(rowcols[R] & c0) == 1)
        s0 = sum(1 for R in rows if R != self.R0 and len(rowcols[R] & c0) == 0)
        if s1 > 2 * (rmax - 16) or 2 * s0 + s1 > 2 * (rmax - 16):
            return
        row_missing = {R: [u for u in range(NV) if u not in rsym[R]] for R in rows}
        col_missing = {K: [u for u in range(NV) if u not in csym[K]] for K in cols}
        need_rows = max([len(v) for v in col_missing.values()] + [0])
        need_cols = max([len(v) for v in row_missing.values()] + [0])
        if s + need_rows > rmax or t + need_cols > rmax:
            return
        defs = [("col", K, u) for K in sorted(cols) for u in col_missing[K]] + [("row", R, u) for R in sorted(rows) for u in row_missing[R]]
        if not defs:
            if s == t:
                rd = {R: 1 for R in rows}
                cd = {K: 1 for K in cols}
                cf = canonical_form(rd, cd)
                if cf not in self.found:
                    self.found[cf] = describe(rd, cd)
                    self.log(f"  FOUND rank {s}: {self.found[cf]} ({time.time()-self.t0:.0f}s)")
            return
        kind, T, u = defs[0]
        if kind == "col":
            # new row R = T + f e_u; it must already see >= 6 - (rmax - t) symbols among existing columns
            for f in range(1, 6):
                R = row_type(T, u, f)
                if R in rows:
                    continue
                seen_syms = set()
                ok = True
                for K in cols:
                    v = power_symbol(R, K)
                    if v is None:
                        continue
                    if v in seen_syms or v in csym[K]:
                        ok = False
                        break
                    seen_syms.add(v)
                if not ok or len(seen_syms) < 6 - (rmax - t):
                    continue
                self.dfs(rows + [R], cols)
        else:
            for d in range(1, 6):
                K = col_type(T, u, d)
                if K in cols:
                    continue
                seen_syms = set()
                ok = True
                for R in rows:
                    v = power_symbol(R, K)
                    if v is None:
                        continue
                    if v in seen_syms or v in rsym[R]:
                        ok = False
                        break
                    seen_syms.add(v)
                if not ok or len(seen_syms) < 6 - (rmax - s):
                    continue
                self.dfs(rows, cols + [K])


def main(rmax):
    t0 = time.time()
    E = RFEnumerator(rmax)
    found = E.run()
    print(f"rmax {rmax}: nodes {E.nodes}, states {len(E.seen)}, complete configurations {len(found)} ({time.time()-t0:.0f}s)")
    out = {"rmax": rmax, "n_configs": len(found), "nodes": E.nodes, "states": len(E.seen),
           "configs": [{"key": [[list(T) + [n] for T, n in cf[0]], [list(T) + [m] for T, m in cf[1]]], "describe": d}
                       for cf, d in sorted(found.items(), key=lambda kv: (kv[1]["rank"], kv[0]))],
           "elapsed_s": round(time.time() - t0, 1)}
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / f"gd_repeatfree_configs_r{rmax}.json").write_text(json.dumps(out, default=str))
    print(f"wrote data/gd_repeatfree_configs_r{rmax}.json")
    return found


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 16)
