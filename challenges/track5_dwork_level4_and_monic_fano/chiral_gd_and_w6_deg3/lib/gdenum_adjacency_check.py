#!/usr/bin/env python3
"""gdenum_adjacency_check.py: exhaustive certificate of the triple-column lemma that explains why the repeat-free
enumeration collapses (Wave 3c Task 1(b)); it is NOT used as a pruning rule by the enumerator.

Setting.  Root row R_0 = 0 with power columns K_u = R_0 - d_u e_u (d in [1,5]^6).  The rows sharing a column with R_0
are the types K_a + f e_b (a != b, f in [1,5]): the partners P_ab = K_a + (6 - d_b) e_b and the single-sharers.
Let P_uv be a partner, w a third symbol and X = P_uv - x e_w (x in [1,5]) a candidate for its w-column.

LEMMA (triple columns).  The rows K_a + f e_b that are power-adjacent to X are exactly
    P_uv                      (symbol w, degree x),
    K_u + (6 - x) e_w         (symbol v, degree d_v),
    K_v + (6 - x) e_w         (symbol u, degree d_u),
and, only when d_u = d_v = 3 = x, the rows K_a + 3 e_b with a, b in the complement of {u, v, w} and d_a = 3
(symbol: the third element of the complement, degree 3).
Consequence.  A column of a present partner that is not a column of the root has at most three rows sharing a
column with the root unless d_u = d_v = 3 = x, so at least three of its six rows are strangers of the root.  With
s_0 = r - 16 - |M| strangers available: if s_0 <= 2 (in particular for every root when r <= 18) every present
partner P_uv has d_u = d_v = 3 and all its further columns have degree 3 (this is the structural reason behind the
Wave 3b result that rank <= 18 forces the biplane); for r = 19, 20, 21 roots with few absent partners have
s_0 >= 3, the lemma alone does not decide, and the enumeration is needed.

The check runs over the 210 sorted degree vectors, the 15 pairs {u, v}, the 4 symbols w, the 5 degrees x and the 150
types K_a + f e_b (63000 cases), with Gamma arithmetic on integer lifts (c in Z^6 modulo L_0 = {sum 0, all coordinates
congruent mod 6}).
"""
from __future__ import annotations

import itertools
import json
import sys
import time

NV = 6


def in_L0(w):
    return sum(w) == 0 and len({t % 6 for t in w}) == 1


def gkey(c):
    return (sum(c), tuple((t - c[0]) % 6 for t in c))


def power(Rc, Kc):
    """symbol of the power cell between the lifts Rc (row) and Kc (column), or None"""
    e = sum(Rc) - sum(Kc)
    if not 1 <= e <= 5:
        return None
    diff = [a - b for a, b in zip(Rc, Kc)]
    for u in range(NV):
        t = list(diff)
        t[u] -= e
        if in_L0(t):
            return u
    return None


def run():
    t0 = time.time()
    tot = bad = 0
    hist = {}
    for d in itertools.combinations_with_replacement(range(1, 6), NV):
        K = []
        for u in range(NV):
            c = [0] * NV
            c[u] = -d[u]
            K.append(c)
        cand = {}
        for a in range(NV):
            for b in range(NV):
                if a == b:
                    continue
                for f in range(1, 6):
                    c = list(K[a])
                    c[b] += f
                    cand.setdefault(gkey(c), c)
        for u, v in itertools.combinations(range(NV), 2):
            P = list(K[u])
            P[v] += 6 - d[v]
            comp = [t for t in range(NV) if t not in (u, v)]
            for w in comp:
                rest = [t for t in comp if t != w]
                for x in range(1, 6):
                    X = list(P)
                    X[w] -= x
                    got = {}
                    for key, c in cand.items():
                        s = power(c, X)
                        if s is not None:
                            got[key] = s
                    exp = {gkey(P): w}
                    c = list(K[u])
                    c[w] += 6 - x
                    exp[gkey(c)] = v
                    c = list(K[v])
                    c[w] += 6 - x
                    exp[gkey(c)] = u
                    if d[u] == 3 and d[v] == 3 and x == 3:
                        for a in rest:
                            for b in rest:
                                if a != b and d[a] == 3:
                                    y = [t for t in rest if t not in (a, b)][0]
                                    c = list(K[a])
                                    c[b] += 3
                                    exp[gkey(c)] = y
                    tot += 1
                    bad += got != exp
                    hist[len(got)] = hist.get(len(got), 0) + 1
    ok = bad == 0 and tot == 63000 and set(hist) <= {3, 5, 6} and hist.get(3, 0) == 62360
    return ok, {"cases": tot, "violations": bad, "root_sharing_rows_adjacent_to_X_histogram": dict(sorted(hist.items())),
                "elapsed_s": round(time.time() - t0, 1)}


if __name__ == "__main__":
    ok, detail = run()
    print(("PASS " if ok else "FAIL ") + json.dumps(detail))
    sys.exit(0 if ok else 1)
