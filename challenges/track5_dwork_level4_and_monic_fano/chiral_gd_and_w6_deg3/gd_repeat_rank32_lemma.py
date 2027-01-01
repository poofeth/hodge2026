#!/usr/bin/env python3
"""gd_repeat_rank32_lemma.py: certificate for the REPEAT LEMMA on reduced G_D-equivariant matrix factorisations of
the Dwork sextic (any psi):

    a row type with two power columns of the same symbol (a "repeat"), or dually a column type with two power rows
    of the same symbol, forces rank r >= 32; the bound is attained (Kummer extension with |U| = 1).

Together with the multiplicity bound r >= 16 n of Wave 3b this gives: for r <= 31 every row and every column type
has EXACTLY six power cells, one per symbol, and every slot is served exactly once.  (The Wave 3b bound
5 c(R) <= 2 (r - 1) only excluded repeats for r <= 18, and allowed one repeat per row at r = 19, 20.)

Proof.  Types are elements of Gamma = Z^6 / L_0, L_0 = {l : sum l = 0, all l_a congruent mod 6}; R_0 = 0.
 (B)  Balanced classes and matching.  Setting x_l = 0 for l != a turns (A, B) into a reduced graded matrix
      factorisation of x_a^6 over k[x_a] whose nonzero entries join types in the same a-class (coset of Z e_a).
      Over the graded principal ideal domain k[x_a] a reduced factorisation of x^6 is a direct sum of rank-one
      factorisations (x^e, x^(6-e)), 1 <= e <= 5, and the generator degrees are isomorphism invariants: in every
      a-class there is a bijection rows -> columns with position differences in [1, 5].
 (R1) Let R_0 have the a-columns K_1 = R_0 - d_1 e_a, K_2 = R_0 - d_2 e_a.  At least one of them is matched to a row
      R_1 != R_0, R_1 = R_0 + s e_a with s in [-d_j + 1, -d_j + 5], so s in [-4, 4] and s != 0 (multiplicity-free).
 (M)  A monochromatic row R_0 + s e_a (s != 0) serves no slot of R_0, and conversely.
 (L1) Slot lemma: a row serves two slots (K, v), (K', v') of R_0 iff K, K' carry different symbols u, u' at R_0,
      v = u', v' = u and the degrees are complementary; no row serves two slots at one column.
 (C0) Choose one u-column K_u of R_0 for each u != a.  The 10 slots (K_i, u) need 10 distinct rows, none of which
      serves any of the 20 slots (K_u, v), v not in {a, u} (by L1 the second slot of such a row is (K_u, a)); the 20
      slots need 10 more rows.  So the set S_0 of servers of these 30 slots has at least 20 rows.
 (C1) Choose one u-column K'_u of R_1 for each u != a.  The 20 slots (K'_u, v), v not in {a, u}, of R_1 need a set
      S_1 of at least 10 rows.
 (D)  S_0 and S_1 are disjoint: no row K_i + f e_u (D1) and no row K_u + f e_x, x not in {a, u} (D2) equals a row
      K'_v + f' e_w with w not in {a, v}, for any s in [-4, 4] other than 0 and any degrees.  Exhaustive below (all six a; and for a = 0
      over the wider range |s| <= 12, which shows that only s != 0 matters).
 Hence r >= |{R_0, R_1}| + |S_0| + |S_1| >= 2 + 20 + 10 = 32.  The column statement is the row statement for the
 transposed factorisation (B^T, A^T).

The script certifies (M), (L1), (D1), (D2) exhaustively, and exhibits equality: in the rank-32 Kummer extension
with U = {0} every Kummer row has a repeat (symbol 0, degrees 1 and 3), |S_0| = 20, |S_1| = 10.
Writes receipts/gd_repeat_rank32_lemma.json; exit 0 iff all checks pass.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))

NV = 6
DEG = range(1, 6)


def in_L0(w):
    return sum(w) == 0 and len({x % 6 for x in w}) == 1


def vec(*terms):
    """terms: (coefficient, symbol)"""
    w = [0] * NV
    for c, u in terms:
        w[u] += c
    return w


def check_L1():
    total = two = 0
    viol = 0
    for (u, d), (up, dp) in itertools.permutations([(u, d) for u in range(NV) for d in DEG], 2):
        for v in range(NV):
            if v == u:
                continue
            for f in DEG:
                for vp in range(NV):
                    if vp == up:
                        continue
                    for fp in DEG:
                        total += 1
                        eq = in_L0(vec((-d, u), (f, v), (dp, up), (-fp, vp)))
                        partner = (u != up and v == up and vp == u and f == 6 - dp and fp == 6 - d)
                        viol += eq != partner
                        two += eq
    same = 0
    for u in range(NV):
        for d in DEG:
            for v, vp in itertools.permutations([x for x in range(NV) if x != u], 2):
                for f in DEG:
                    for fp in DEG:
                        same += in_L0(vec((f, v), (-fp, vp)))
            for v in range(NV):
                if v == u:
                    continue
                for f, fp in itertools.permutations(DEG, 2):
                    same += in_L0(vec((f - fp, v)))
    ok = viol == 0 and same == 0 and two == 750 and total == 543750
    return ok, {"pairs_checked": total, "two_slot_coincidences": two, "violations": viol, "two_slots_at_one_column": same}


def check_M(smax=60):
    bad = 0
    n = 0
    for a in range(NV):
        for s in range(-smax, smax + 1):
            if s == 0:
                continue
            for w in range(NV):
                for d in DEG:
                    for v in range(NV):
                        if v == w:
                            continue
                        for f in DEG:
                            n += 1
                            # R_0 + s e_a serves the slot (R_0 - d e_w, v): s e_a + d e_w = f e_v
                            bad += in_L0(vec((s, a), (d, w), (-f, v)))
    return bad == 0, {"cases": n, "monochromatic_slot_servers": bad, "s_range": [-smax, smax],
                      "symbolic": "a vector with at most three nonzero coordinates in L_0 has all coordinates divisible by 6; d and f are not"}


def check_D():
    n1 = bad1 = n2 = bad2 = 0
    S = [s for s in range(-4, 5) if s != 0]
    for a in range(NV):
        others = [u for u in range(NV) if u != a]
        for s in S:
            for v in others:
                for dp in DEG:
                    for w in others:
                        if w == v:
                            continue
                        for fp in DEG:
                            # the R_1-server  R_0 + s e_a - dp e_v + fp e_w
                            base = vec((s, a), (-dp, v), (fp, w))
                            # D1: R_0 - d e_a + f e_u
                            for d in DEG:
                                for u in others:
                                    for f in DEG:
                                        n1 += 1
                                        t = base[:]
                                        t[a] += d
                                        t[u] -= f
                                        bad1 += in_L0(t)
                            # D2: R_0 - d e_u + f e_x, x not in {a, u}
                            for u in others:
                                for d in DEG:
                                    for x in others:
                                        if x == u:
                                            continue
                                        for f in DEG:
                                            n2 += 1
                                            t = base[:]
                                            t[u] += d
                                            t[x] -= f
                                            bad2 += in_L0(t)
    return bad1 == 0 and bad2 == 0, {"D1_cases": n1, "D1_coincidences": bad1, "D2_cases": n2, "D2_coincidences": bad2,
                                     "s_values": S}


def check_D_wide_range():
    """(D) again for a = 0 and all 0 < |s| <= 12: the disjointness only needs s != 0"""
    a = 0
    others = list(range(1, NV))
    n = bad = 0
    for s in range(-12, 13):
        if s == 0:
            continue
        for v in others:
            for dp in DEG:
                for w in others:
                    if w == v:
                        continue
                    for fp in DEG:
                        base = vec((s, a), (-dp, v), (fp, w))
                        for d in DEG:
                            for u in others:
                                for f in DEG:
                                    n += 1
                                    t = base[:]
                                    t[a] += d
                                    t[u] -= f
                                    bad += in_L0(t)
                        for u in others:
                            for d in DEG:
                                for x in others:
                                    if x == u:
                                        continue
                                    for f in DEG:
                                        n += 1
                                        t = base[:]
                                        t[u] += d
                                        t[x] -= f
                                        bad += in_L0(t)
    return bad == 0, {"cases": n, "coincidences": bad, "s_range": [-12, 12]}


def check_D_control():
    """negative control (the check is not vacuous): if the slots (K'_v, a) of R_1 were counted as well, a server of
    a slot (K_i, u) of R_0 could serve them (K_i + f e_u = R_1 - d' e_u + f' e_a with f + d' = 6, s = 6 - d - f')."""
    hits = 0
    a = 0
    for s in [x for x in range(-4, 5) if x != 0]:
        for d in DEG:
            for u in range(1, NV):
                for f in DEG:
                    for v in range(1, NV):
                        for dp in DEG:
                            for fp in DEG:
                                hits += in_L0(vec((-d, a), (f, u), (-s, a), (dp, v), (-fp, a)))
    return hits > 0, {"coincidences_when_the_a_slots_of_R1_are_included": hits}


def check_equality_example():
    import kummer32 as K32
    rows, cols = K32.constant_config((0,))
    r = len(rows)
    cell = {}
    for i, R in enumerate(rows):
        for j, K in enumerate(cols):
            ps = K32.power_symbol(R, K)
            if ps:
                cell[(i, j)] = ps
    rowcells = [{j: cell[(i, j)] for j in range(r) if (i, j) in cell} for i in range(r)]
    colcells = [{i: cell[(i, j)] for i in range(r) if (i, j) in cell} for j in range(r)]
    rep_rows = [i for i in range(r) if len(rowcells[i]) != len({s for s, _ in rowcells[i].values()})]
    rep_cols = [j for j in range(r) if len(colcells[j]) != len({s for s, _ in colcells[j].values()})]
    i0 = 0                                    # Kummer row, repeat of symbol a = 0
    a = 0
    K12 = [j for j, (s, _) in rowcells[i0].items() if s == a]
    Ku = {s: j for j, (s, _) in rowcells[i0].items() if s != a}
    # R_1: the other row in the a-class (a row having an a-cell with K_1 or K_2)
    R1 = next(i for j in K12 for i, (s, _) in colcells[j].items() if s == a and i != i0)
    S0 = set()
    for j in K12:
        S0 |= {i for i, (s, _) in colcells[j].items() if s != a}
    for u, j in Ku.items():
        S0 |= {i for i, (s, _) in colcells[j].items() if s not in (a, u)}
    Kpu = {s: j for j, (s, _) in rowcells[R1].items() if s != a}
    S1 = set()
    for u, j in Kpu.items():
        S1 |= {i for i, (s, _) in colcells[j].items() if s not in (a, u)}
    ok = len(rep_rows) == 32 and len(rep_cols) == 32 and len(K12) == 2 and len(S0) == 20 and len(S1) == 10 and not (S0 & S1) \
        and i0 not in S0 | S1 and R1 not in S0 | S1 and 2 + len(S0) + len(S1) == r
    return ok, {"rank": r, "rows_with_a_repeat": len(rep_rows), "cols_with_a_repeat": len(rep_cols),
                "degrees_of_the_repeated_symbol_at_row_0": sorted(rowcells[i0][j][1] for j in K12), "S0": len(S0), "S1": len(S1),
                "S0_meets_S1": bool(S0 & S1), "count": "2 + 20 + 10 = 32"}


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    for name, fn in (("L1_slot_lemma_exhaustive", check_L1), ("M_monochromatic_rows_serve_no_slot", check_M),
                     ("D_servers_of_R0_and_R1_are_disjoint", check_D), ("D_wide_range_a0", check_D_wide_range), ("N_negative_control_a_slots_of_R1", check_D_control),
                     ("E_equality_at_rank_32_kummer_extension_U1", check_equality_example)):
        t1 = time.time()
        ok, detail = fn()
        rec["checks"][name] = {"passed": bool(ok), "detail": detail, "elapsed_s": round(time.time() - t1, 1)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({round(time.time()-t1,1)}s): {json.dumps(detail, default=str)[:500]}", flush=True)
    rec["theorem"] = ("Repeat lemma: a repeated power symbol in a row or a column of a reduced G_D-equivariant matrix factorisation of the "
                      "Dwork sextic forces rank >= 32 (sharp).  For rank <= 31 every row and column has exactly six power cells.")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "gd_repeat_rank32_lemma.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
