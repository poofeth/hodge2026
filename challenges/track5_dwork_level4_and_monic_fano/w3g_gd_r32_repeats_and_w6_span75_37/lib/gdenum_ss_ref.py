#!/usr/bin/env python3
"""gdenum_ss_ref.py: Python statement of the single-sharer monomial-cancellation rule of src/gd_enum_ss.cpp (Wave 3d,
Task 1(a)), computed from the definitions with lib/gdtypes.py, plus positive controls (type configurations of
tensor products of two-variable cycle factorisations with Koszul factorisations: genuine single-sharers).

Rule (rows).  Rows R_0, R_1 sharing exactly one column K, R_0 - K = d e_u, R_1 - K = f e_v.  With d_v the degree
of the v-column of R_0 and f_u the degree of the u-column of R_1 (both must be present for the rule to be
decided), s = d_v + f, t = f_u + d:
    s >= 7 and t <= 5  ->  some column R_0 - a e_u - b e_v, 1 <= a <= d - 1, 1 <= b <= 5 - f, is present;
    s <= 5 and t >= 7  ->  some column R_1 - a e_v - b e_u, 1 <= a <= f - 1, 1 <= b <= 5 - d, is present.
Rule (columns).  Columns K_1, K_2 sharing exactly one row R, R - K_1 = d e_u, R - K_2 = f e_v; e_v the A-degree of
the v-row of K_1, e_u the A-degree of the u-row of K_2, sigma = e_v + f, tau = e_u + d:
    sigma <= 5 and tau >= 7  ->  some row K_2 + a e_u + b e_v, 1 <= a <= 5 - d, 1 <= b <= f - 1, is present;
    sigma >= 7 and tau <= 5  ->  some row K_1 + a e_v + b e_u, 1 <= a <= 5 - f, 1 <= b <= d - 1, is present.
Proof: header of src/gd_enum_ss.cpp.
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gdtypes import NV, ZERO, cadd, canon  # noqa: E402
import gdenum_ref as G  # noqa: E402


def add_e(T, u, d):
    return G.add_e(T, u, d)


# ----------------------------------------------------------------------------------------------------------
# demands from the definitions
# ----------------------------------------------------------------------------------------------------------
def ss_demands_ref(rows, cols, fault=0):
    """list of demands: dict(kind='col'|'row' (kind of generator demanded), pair=(index, index), raw=[types],
    case=1|2).  Only DECIDED pairs (both auxiliary degrees known) that are mixed appear (fault 7: every decided
    single-sharer pair demands the first rectangle; fault 6: the rectangles are swapped)."""
    links = G.state_links(rows, cols)
    assert links is not None, "state is not repeat-free"
    rsym, csym = links
    rcols = {R: set(rsym[R].values()) for R in rows}
    crows = {K: set(csym[K].values()) for K in cols}
    out = []
    for i, k in itertools.combinations(range(len(rows)), 2):
        R0, R1 = rows[i], rows[k]
        sh = rcols[R0] & rcols[R1]
        if len(sh) != 1:
            continue
        K = next(iter(sh))
        u = next(w for w in range(NV) if rsym[R0].get(w) == K)
        v = next(w for w in range(NV) if rsym[R1].get(w) == K)
        assert u != v
        d, f = R0[0] - K[0], R1[0] - K[0]
        if v not in rsym[R0] or u not in rsym[R1]:
            continue
        dv = R0[0] - rsym[R0][v][0]
        fu = R1[0] - rsym[R1][u][0]
        s, t = dv + f, fu + d
        assert s != 6 and t != 6, "partner disguised as single-sharer"
        mode = 1 if (s >= 7 and t <= 5) else (2 if (s <= 5 and t >= 7) else 0)
        if fault == 7:
            mode = 1
        if fault == 6 and mode:
            mode = 3 - mode
        if not mode:
            continue
        if mode == 1:
            raw = [add_e(add_e(R0, u, -a), v, -b) for a in range(1, d) for b in range(1, 6 - f)]
        else:
            raw = [add_e(add_e(R1, v, -a), u, -b) for a in range(1, f) for b in range(1, 6 - d)]
        out.append({"kind": "col", "pair": (i, k), "raw": raw, "case": mode, "s": s, "t": t})
    for j, l in itertools.combinations(range(len(cols)), 2):
        K1, K2 = cols[j], cols[l]
        sh = crows[K1] & crows[K2]
        if len(sh) != 1:
            continue
        R = next(iter(sh))
        u = next(w for w in range(NV) if csym[K1].get(w) == R)
        v = next(w for w in range(NV) if csym[K2].get(w) == R)
        assert u != v
        d, f = R[0] - K1[0], R[0] - K2[0]
        if v not in csym[K1] or u not in csym[K2]:
            continue
        ev = csym[K1][v][0] - K1[0]
        eu = csym[K2][u][0] - K2[0]
        sg, ta = ev + f, eu + d
        assert sg != 6 and ta != 6, "partner column pair disguised as single-sharer"
        mode = 1 if (sg <= 5 and ta >= 7) else (2 if (sg >= 7 and ta <= 5) else 0)
        if fault == 7:
            mode = 1
        if fault == 6 and mode:
            mode = 3 - mode
        if not mode:
            continue
        if mode == 1:
            raw = [add_e(add_e(K2, u, a), v, b) for a in range(1, 6 - d) for b in range(1, f)]
        else:
            raw = [add_e(add_e(K1, v, a), u, b) for a in range(1, 6 - f) for b in range(1, d)]
        out.append({"kind": "row", "pair": (j, l), "raw": raw, "case": mode, "sigma": sg, "tau": ta})
    return out


def feasible_type(kind, X, rows, cols, rmax, forbidden=()):
    """feasibility of a candidate generator type exactly as for deficit candidates (gdenum_ref): not present, not
    forbidden (rows), repeat-free against the state, coverage within rmax.  Returns the set of linked generators
    or None."""
    rsym, csym = G.state_links(rows, cols)
    if kind == "row":
        if X in rows or X in set(forbidden) or len(rows) + 1 > rmax:
            return None
        seen = {}
        for K in cols:
            w = G.power_symbol(X, K)
            if w is None:
                continue
            if w in seen or w in csym[K]:
                return None
            seen[w] = K
        if len(cols) + (NV - len(seen)) > rmax:
            return None
        return set(seen.values())
    else:
        if X in cols or len(cols) + 1 > rmax:
            return None
        seen = {}
        for R in rows:
            w = G.power_symbol(R, X)
            if w is None:
                continue
            if w in seen or w in rsym[R]:
                return None
            seen[w] = R
        if len(rows) + (NV - len(seen)) > rmax:
            return None
        return set(seen.values())


def open_demands_ref(rows, cols, rmax, forbidden=(), fault=0):
    """(open demands with their feasible candidates, failing rule) ; failing rule 8 (row pair without feasible
    column) or 9 (column pair without feasible row), else 0"""
    dems = ss_demands_ref(rows, cols, fault)
    present_rows, present_cols = set(rows), set(cols)
    out = []
    for D in dems:
        present = present_cols if D["kind"] == "col" else present_rows
        if any(X in present for X in D["raw"]):
            continue
        feas = [X for X in D["raw"] if feasible_type(D["kind"], X, rows, cols, rmax, forbidden) is not None]
        if not feas:
            return out, (8 if D["kind"] == "col" else 9)
        out.append({**D, "feasible": feas})
    return out, 0


def disjoint_count(open_dems, kind):
    used = set()
    n = 0
    for D in open_dems:
        if D["kind"] != kind:
            continue
        cand = set(D["feasible"])
        if cand & used:
            continue
        used |= cand
        n += 1
    return n


def full_verdict_ss_ref(rows, cols, rmax, forbidden=(), fault=0, ss=1):
    """Python statement of the full rule set WITH the single-sharer rule, in the order of src/gd_enum_ss.cpp
    (evalFull): 1 size; 2, 3 budgets; 8, 9 open demand without feasible candidate; 4 counting; 10 counting with
    the demand hitting-set bound; 5 deficit without feasible candidate; 6, 7 look-ahead.  Returns the rule number
    (0 = survives)."""
    S, T = len(rows), len(cols)
    if S > rmax or T > rmax:
        return 1
    ev = G.state_eval_ref(rows, cols, forbidden)
    rsym, csym = G.state_links(rows, cols)
    budget = rmax - 16
    lb = max(S, T)
    verdict = 0
    beta_r, beta_c = {}, {}
    for R in rows:
        e = ev["rows"][R]
        s0 = e["s0"] if e["miss"] == 0 else 0
        if e["D"] + s0 > budget and not verdict:
            verdict = 2
        if e["miss"] == 0:
            beta_r[R] = budget - e["D"] - s0
        lb = max(lb, 16 + e["D"] + s0)
    for K in cols:
        e = ev["cols"][K]
        s0 = e["s0"] if e["miss"] == 0 else 0
        if e["D"] + s0 > budget and not verdict:
            verdict = 3
        if e["miss"] == 0:
            beta_c[K] = budget - e["D"] - s0
        lb = max(lb, 16 + e["D"] + s0)
    if verdict:
        return verdict
    needR = needC = 0
    if ss:
        od, drule = open_demands_ref(rows, cols, rmax, forbidden, fault)
        if drule:
            return drule
        needC, needR = disjoint_count(od, "col"), disjoint_count(od, "row")
    cm = [ev["cols"][K]["miss"] for K in cols]
    rm = [ev["rows"][R]["miss"] for R in rows]
    okr = okr0 = False
    for r in range(lb, rmax + 1):
        nr, nc = r - S, r - T
        if max(cm + [0]) <= nr and max(rm + [0]) <= nc and sum(cm) <= 6 * nr and sum(rm) <= 6 * nc and 6 * nr - sum(cm) <= nr * nc:
            okr0 = True
            if needR <= nr and needC <= nc:
                okr = True
                break
    if not okr:
        return 10 if okr0 else 4
    defs = G.feasible_candidates_ref(rows, cols, rmax, forbidden)
    if any(not d[3] for d in defs):
        return 5
    for R in rows:
        if R not in beta_r:
            continue
        mine = set(rsym[R].values())
        per_col = {}
        for kind, idx, sym, cands in defs:
            if kind != "col":
                continue
            if all(not (seen & mine) for _, seen in cands):
                per_col[idx] = per_col.get(idx, 0) + 1
        if per_col and max(per_col.values()) > beta_r[R]:
            return 6
    for K in cols:
        if K not in beta_c:
            continue
        mine = set(csym[K].values())
        per_row = {}
        for kind, idx, sym, cands in defs:
            if kind != "row":
                continue
            if all(not (seen & mine) for _, seen in cands):
                per_row[idx] = per_row.get(idx, 0) + 1
        if per_row and max(per_row.values()) > beta_c[K]:
            return 7
    return 0


# ----------------------------------------------------------------------------------------------------------
# positive controls: tensor products of two-variable cycle factorisations with Koszul factorisations
# ----------------------------------------------------------------------------------------------------------
def cycle_config(u, v, dx, fy, base=(0, ZERO)):
    """type configuration of a pure 2n-cycle in the symbols u (degrees dx) and v (degrees fy): rows R_i, columns
    K_i with R_i - K_i = dx[i] e_u, R_i - K_{i+1} = fy[i] e_v.  Closing needs sum dx = sum fy = 0 mod 6 (in
    Gamma: sum dx = sum fy).  A pure cycle with sums 6 is the type configuration of an actual graded equivariant
    factorisation of x_u^6 + x_v^6 (the cyclic matrix with entries x_u^(dx_i) on the diagonal and x_v^(fy_i) on
    the superdiagonal, one sign adjusted, B = adj(A)); cycles with sums 12 need interior one-sided entries
    (example: dx = fy = (4,4,4), A with -x_u^2 x_v^2 at the three remaining positions, B the cyclic (2,2,2) matrix)."""
    n = len(dx)
    assert len(fy) == n and sum(dx) == sum(fy) and sum(dx) % 6 == 0
    rows, cols = [], []
    K = base
    for i in range(n):
        cols.append(K)
        R = add_e(K, u, dx[i])
        rows.append(R)
        K = add_e(R, v, -fy[i])
    assert K == base, "cycle does not close"
    return rows, cols


def koszul_config_vars(vars_, degs):
    """generalised Koszul configuration on a subset of the variables (rank 2^(k-1)): rows = even subsets S with
    type -sum_{v in S} d_v e_v + 6 |S|/2, columns = odd subsets with 6 (|S| - 1)/2 (the convention of
    gdenum_ref.koszul_config restricted to vars_)."""
    rows, cols = [], []
    for k in range(len(vars_) + 1):
        for S in itertools.combinations(range(len(vars_)), k):
            T = (0, ZERO)
            for i in S:
                T = add_e(T, vars_[i], -degs[i])
            if k % 2 == 0:
                rows.append((T[0] + 6 * (k // 2), T[1]))
            else:
                cols.append((T[0] + 6 * ((k - 1) // 2), T[1]))
    return rows, cols


def tensor_config(c1, c2):
    """type configuration of the tensor product of two matrix factorisations with type configurations
    c1 = (rows1, cols1), c2 = (rows2, cols2) of polynomials in disjoint variable sets:
    rows = {R + R'} + {K + K' + 6}, cols = {K + R'} + {R + K'}  (degree-6 shift on the odd-odd part)."""
    r1, k1 = c1
    r2, k2 = c2

    def plus(X, Y, shift=0):
        return (X[0] + Y[0] + shift, cadd(X[1], Y[1]))
    rows = [plus(R, Rp) for R in r1 for Rp in r2] + [plus(K, Kp, 6) for K in k1 for Kp in k2]
    cols = [plus(K, Rp) for K in k1 for Rp in r2] + [plus(R, Kp) for R in r1 for Kp in k2]
    return rows, cols


def control_rank48(dx=(2, 2, 2), fy=(2, 2, 2), kdeg=(5, 5, 5, 5)):
    """(3-cycle in x_0, x_1) tensor (Koszul in x_2..x_5): rank 48, repeat-free, with genuine single-sharers"""
    return tensor_config(cycle_config(0, 1, dx, fy), koszul_config_vars([2, 3, 4, 5], kdeg))


def single_sharer_census(rows, cols):
    """numbers of row pairs sharing 2, 1, 0 columns and of column pairs sharing 2, 1, 0 rows"""
    rsym, csym = G.state_links(rows, cols)
    rc = {R: set(rsym[R].values()) for R in rows}
    cr = {K: set(csym[K].values()) for K in cols}
    hr = [0, 0, 0]
    for A, B in itertools.combinations(rows, 2):
        hr[len(rc[A] & rc[B])] += 1
    hc = [0, 0, 0]
    for A, B in itertools.combinations(cols, 2):
        hc[len(cr[A] & cr[B])] += 1
    return {"rows_sharing_2_1_0": hr[::-1], "cols_sharing_2_1_0": hc[::-1]}


if __name__ == "__main__":
    rows, cols = control_rank48()
    print("rank", len(rows), len(cols), "distinct", len(set(rows)), len(set(cols)))
    print("complete repeat-free:", G.is_complete_repeatfree(rows, cols))
    print(single_sharer_census(rows, cols))
    dems = ss_demands_ref(rows, cols)
    print("decided mixed demands:", len(dems))
