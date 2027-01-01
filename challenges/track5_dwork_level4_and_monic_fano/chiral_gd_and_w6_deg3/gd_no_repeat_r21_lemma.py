#!/usr/bin/env python3
"""gd_no_repeat_r21_lemma.py: machine certificate for the repeat lemma of Wave 3c.

LEMMA.  Let (A, B) be a reduced graded G_D-equivariant matrix factorisation of the Dwork sextic F_psi (any psi) of
rank r.  If some row type carries a power symbol twice (two power columns K_1 = R_0 - d_1 e_a, K_2 = R_0 - d_2 e_a
of the same symbol a, d_1 != d_2), then r >= 22.  The same holds for a column type with two power rows of one
symbol.  Hence every reduced G_D-equivariant factorisation of rank <= 21 is repeat-free: every row type and every
column type has exactly six power cells, one per symbol, and every slot is served exactly once.  (Wave 3b, C3,
only gave "no repeats for r <= 18, at most one repeat per row for r <= 20".)

Notation.  Gamma = Z^6 / L_0, L_0 = {l : sum l = 0, all l_a congruent mod 6}.  A power cell (R, K) of symbol u and
degree d in [1,5] is R - K = d e_u.  For a row type R_0 with power column K (symbol u at R_0) and v != u, the pair
(K, v) is a SLOT; a row type R' serves it if R' - K = f e_v with f in [1,5].  The x_v^6 coefficient of
(B A)_{KK} = F forces every slot to be served.

PROOF (each step is certified below).
 (i)   Slot lemma L1 (exhaustive over all pairs of distinct power columns (u, d) != (u', d') of R_0 and all pairs of
       slots, 543750 cases): a row type serves the two slots (K, v), (K', v') iff u != u', v = u', v' = u,
       f = 6 - d', f' = 6 - d, i.e. it is the 2-cycle partner R_0 - d e_u - d' e_u' + 6.  In particular no row
       serves slots at two columns carrying the SAME symbol at R_0, no row serves two slots at one column, no row
       serves three slots, and R_0 serves none of its own slots.
 (ii)  Monochromatic rows serve nothing: R_0 + s e_a (s != 0) serves no slot of R_0 (for every integer s; the
       coordinate sum forces s = f - d, so |s| <= 4 is the only range where equality could occur, and we test
       |s| <= 40).
 (iii) Balanced classes.  Put x_l = 0 for l != a.  F restricts to x_a^6 and A| B| = x_a^6 I_r, so A| is invertible
       over k(x_a).  The entry A_{RK}| is the pure power part c x_a^e of A_{RK}; the monomial x_a^e lies in the
       isotypic component of R - K iff R - K = e e_a in Gamma (certified for all degrees e <= 17 against
       lib/gdtypes.components), so A| is block diagonal with respect to the cosets of Z e_a (the a-classes) and
       every block is square: each a-class contains as many rows as columns (with multiplicity).  The a-class of
       R_0 contains the two different column types K_1, K_2, hence a second row R_1 = R_0 + s e_a, s != 0 (for
       r <= 31 all multiplicities are 1 by the slot-count theorem; for r >= 32 the lemma is void).  By (ii) R_1
       serves no slot of R_0.
 (iv)  Counting.  Take the two a-columns K_1, K_2 and one power column K_u for each of the five other symbols.
       These seven columns carry 35 slots: (K_i, u) (10 slots), (K_u, a) (5 slots), (K_u, v) with u, v != a
       (20 slots).  By (i) every row serves at most two of them, and the rows serving two are exactly the twenty
       partners P(K_i, K_u) (serving (K_i, u) and (K_u, a)) and P(K_u, K_v) (serving (K_u, v) and (K_v, u)).
       The minimal number of rows serving all 35 slots is therefore 35 - nu, nu the matching number of the graph
       on the slots whose edges are the partners.  The edges P(K_1, K_u), P(K_2, K_u) share the vertex (K_u, a),
       so nu = 5 + 10 = 15 and at least 20 rows are needed; none of them is R_0 or R_1.  Hence
       r >= 1 + 1 + 20 = 22.  The certificate recomputes the slot graph from Gamma arithmetic alone and its
       matching number for every repeat pattern (a in {0, 5}; d_1 < d_2; all 5^5 degree vectors of the other
       symbols; 62500 root types), and as a control recovers r >= 16 for the 15625 repeat-free root types.
 (v)   Dual.  x -> -x is an automorphism of Gamma exchanging the roles of rows and columns (R - K = d e_u iff
       (-K) - (-R) = d e_u), and the transposed factorisation (B^T, A^T) is again a reduced G_D-equivariant
       factorisation; the certificate reruns (iv) in the column picture.
Controls: the Kummer biplane (rank 16) and the Koszul configuration (rank 32) are repeat-free with balanced classes;
a planted fake row serving the slots (K_1, u) and (K_2, u') at the two columns of the repeated symbol (which step (i)
excludes) lowers the bound to 21.
Writes receipts/gd_no_repeat_r21_lemma.json; exit 0 iff every check passes.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import NV, ZERO, canon, col_type, components, csub, e_vec, row_type  # noqa: E402


# ---------------------------------------------------------------------------------------------------------------
# Gamma arithmetic on integer lifts (independent of lib/gdtypes.py)
# ---------------------------------------------------------------------------------------------------------------
def in_L0(w):
    return sum(w) == 0 and len({x % 6 for x in w}) == 1


def lift(u, d):
    v = [0] * NV
    v[u] = d
    return v


def vadd(*vs):
    out = [0] * NV
    for v in vs:
        for i in range(NV):
            out[i] += v[i]
    return out


def vneg(v):
    return [-x for x in v]


def gkey(c):
    """canonical key of the class of c in Gamma = Z^6 / L_0: (degree, residues relative to coordinate 0)"""
    return (sum(c), tuple((x - c[0]) % 6 for x in c))


# ---------------------------------------------------------------------------------------------------------------
# (i) slot lemma
# ---------------------------------------------------------------------------------------------------------------
def check_L1():
    cols = [(u, d) for u in range(NV) for d in range(1, 6)]
    total = two_slot = same_symbol_pairs = same_symbol_coinc = 0
    violations = []
    for (u, d), (up, dp) in itertools.permutations(cols, 2):
        for v in range(NV):
            if v == u:
                continue
            for f in range(1, 6):
                Rp = vadd(vneg(lift(u, d)), lift(v, f))
                for vp in range(NV):
                    if vp == up:
                        continue
                    for fp in range(1, 6):
                        total += 1
                        Rpp = vadd(vneg(lift(up, dp)), lift(vp, fp))
                        eq = in_L0(vadd(Rp, vneg(Rpp)))
                        partner = (u != up and v == up and vp == u and f == 6 - dp and fp == 6 - d)
                        if eq != partner:
                            violations.append(((u, d, v, f), (up, dp, vp, fp)))
                        two_slot += eq
                        if u == up:
                            same_symbol_pairs += 1
                            same_symbol_coinc += eq
    # one column, two different symbols: never the same row
    same_col = 0
    for (u, d) in cols:
        for v, vp in itertools.permutations([x for x in range(NV) if x != u], 2):
            for f in range(1, 6):
                for fp in range(1, 6):
                    same_col += in_L0(vadd(lift(v, f), vneg(lift(vp, fp))))
    # R_0 itself serves none of its slots: R_0 - K = d e_u is never f e_v with v != u
    self_serving = 0
    for (u, d) in cols:
        for v in range(NV):
            if v == u:
                continue
            for f in range(1, 6):
                self_serving += in_L0(vadd(lift(u, d), vneg(lift(v, f))))
    ok = not violations and two_slot > 0 and same_symbol_coinc == 0 and same_col == 0 and self_serving == 0 and total == 543750
    return ok, {"pairs_checked": total, "two_slot_coincidences": two_slot, "violations": violations[:5],
                "same_symbol_column_pairs_checked": same_symbol_pairs, "rows_serving_slots_at_two_columns_of_one_symbol": same_symbol_coinc,
                "rows_serving_two_slots_at_one_column": same_col, "root_serving_its_own_slot": self_serving}


# ---------------------------------------------------------------------------------------------------------------
# (ii) monochromatic rows
# ---------------------------------------------------------------------------------------------------------------
def check_monochromatic(smax=40):
    bad = 0
    tested = 0
    for a in range(NV):
        for s in range(-smax, smax + 1):
            if s == 0:
                continue
            for w in range(NV):
                for d in range(1, 6):
                    for v in range(NV):
                        if v == w:
                            continue
                        for f in range(1, 6):
                            tested += 1
                            # R_0 + s e_a - (R_0 - d e_w) = f e_v ?
                            bad += in_L0(vadd(lift(a, s), lift(w, d), vneg(lift(v, f))))
    return bad == 0, {"tested": tested, "s_range": [-smax, smax], "monochromatic_slot_servers": bad,
                      "note": "coordinate sum forces s = f - d, so |s| <= 4 is the only range where equality could occur"}


# ---------------------------------------------------------------------------------------------------------------
# (iii) pure powers and a-classes; balanced classes on the known configurations
# ---------------------------------------------------------------------------------------------------------------
def check_pure_power_criterion(emax=17):
    """x_a^e lies in the isotypic component chi of degree e iff chi = class(e e_a); and for a cell R - K of degree
    e >= 1 this is equivalent to R - K = e e_a in Gamma (in_L0 test on lifts)."""
    bad = 0
    tested = 0
    for e in range(1, emax + 1):
        comp = components(e)
        for a in range(NV):
            mono = tuple(e if i == a else 0 for i in range(NV))
            holders = [chi for chi, mons in comp.items() if mono in mons]
            tested += 1
            if holders != [canon(lift(a, e))]:
                bad += 1
        # every character of this degree: contains a pure power x_a^e iff it is the class of e e_a
        for chi, mons in comp.items():
            for a in range(NV):
                has = tuple(e if i == a else 0 for i in range(NV)) in mons
                # chi is a tuple with first coordinate 0 and sum congruent to e mod 6; lift it to degree e
                c = list(chi)
                c[0] += e - sum(chi)
                is_class = in_L0(vadd(c, vneg(lift(a, e))))
                tested += 1
                bad += has != is_class
    return bad == 0, {"degrees": [1, emax], "tests": tested, "violations": bad}


def class_balance(rows, cols):
    """for every symbol a: multiset of a-classes (cosets of Z e_a) of rows and of columns"""
    out = {}
    ok = True
    for a in range(NV):
        def cls(T):
            # invariant of the coset T + Z e_a: subtract b e_a (degree becomes 0)
            b, rho = T
            v = list(rho)
            v[a] -= b
            return canon(v)
        cr, cc = {}, {}
        for R in rows:
            cr[cls(R)] = cr.get(cls(R), 0) + 1
        for K in cols:
            cc[cls(K)] = cc.get(cls(K), 0) + 1
        ok &= cr == cc
        out[a] = {"classes": len(cr), "sizes": sorted(set(cr.values())), "balanced": cr == cc}
    return ok, out


def koszul_types(d=(5, 5, 5, 5, 5, 5)):
    rows, cols = [], []
    for k in range(NV + 1):
        for S in itertools.combinations(range(NV), k):
            c = [0] * NV
            for v in S:
                c[v] -= d[v]
            if k % 2 == 0:
                c[0] += 6 * (k // 2)
                rows.append(gkey(c))
            else:
                c[0] += 6 * ((k - 1) // 2)
                cols.append(gkey(c))
    return rows, cols


def power_symbol(R, K):
    e = R[0] - K[0]
    if 1 <= e <= 5:
        chi = csub(R[1], K[1])
        for u in range(NV):
            if chi == e_vec(u, e):
                return u
    return None


def repeat_free_complete(rows, cols):
    for R in rows:
        syms = [power_symbol(R, K) for K in cols]
        syms = [s for s in syms if s is not None]
        if sorted(syms) != list(range(NV)):
            return False
    for K in cols:
        syms = [power_symbol(R, K) for R in rows]
        syms = [s for s in syms if s is not None]
        if sorted(syms) != list(range(NV)):
            return False
    return len(rows) == len(cols)


def check_known_configs():
    cf = json.loads((HERE / "data" / "gd_rowfirst_configs_r18.json").read_text())["configs"][0]["key"]
    brows = [(int(t[0]), tuple(int(x) for x in t[1])) for t in cf[0]]
    bcols = [(int(t[0]), tuple(int(x) for x in t[1])) for t in cf[1]]
    out = {}
    ok = True
    for name, (rows, cols) in (("kummer_biplane_16", (brows, bcols)), ("koszul_32", koszul_types()),
                               ("koszul_32_d_123455", koszul_types((1, 2, 3, 4, 5, 5)))):
        rf = repeat_free_complete(rows, cols)
        bal, detail = class_balance(rows, cols)
        out[name] = {"rank": len(rows), "repeat_free_complete": rf, "all_classes_balanced": bal,
                     "class_sizes": sorted({s for a in detail.values() for s in a["sizes"]})}
        ok &= rf and bal
    return ok, out


# ---------------------------------------------------------------------------------------------------------------
# (iv) counting: slot graph and matching number
# ---------------------------------------------------------------------------------------------------------------
def max_matching(nv, edges):
    """exact maximum matching of a small graph.  Components that are paths or cycles (maximal degree <= 2, the
    case occurring here) are solved in closed form; any other component falls back to exhaustive branching."""
    edges = sorted(set(tuple(sorted(e)) for e in edges))
    adj = {}
    for a, b in edges:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    seen = set()
    total = 0
    for start in adj:
        if start in seen:
            continue
        comp = []
        stack = [start]
        seen.add(start)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        cedges = [e for e in edges if e[0] in comp]
        if max(len(adj[x]) for x in comp) <= 2:
            # a path with n vertices has a maximum matching of floor(n / 2) edges, and so has a cycle
            total += len(comp) // 2
        else:
            best = 0
            used = set()

            def rec(k, size):
                nonlocal best
                if size + (len(cedges) - k) <= best:
                    return
                if k == len(cedges):
                    best = max(best, size)
                    return
                a, b = cedges[k]
                if a not in used and b not in used:
                    used.add(a)
                    used.add(b)
                    rec(k + 1, size + 1)
                    used.discard(a)
                    used.discard(b)
                rec(k + 1, size)

            rec(0, 0)
            total += best
    return total


_KEY_CACHE = {}


def server_key(u, d, v, f, sign):
    """Gamma key of the candidate server of the slot ((u, d), v) of degree f.  Row picture (sign = +1): the root
    row is 0, its power column is K = -d e_u and the server is the row K + f e_v.  Column picture (sign = -1): the
    root column is 0, its power row is R = +d e_u and the server is the column R - f e_v."""
    k = (u, d, v, f, sign)
    if k not in _KEY_CACHE:
        _KEY_CACHE[k] = gkey(vadd(lift(u, -sign * d), lift(v, sign * f)))
    return _KEY_CACHE[k]


_MONO = None


def mono_keys():
    global _MONO
    if _MONO is None:
        _MONO = {gkey(lift(x, s)) for x in range(NV) for s in range(-12, 13)}   # includes the root (s = 0)
    return _MONO


def analyse_root(columns, sign=+1, fake_edge=False):
    """columns: list of (symbol, degree) of the power columns of the root.  Builds the slot graph from Gamma
    arithmetic alone: slots (column index, symbol v != symbol of the column), candidate servers of every slot
    (five degrees f), servers grouped by their class in Gamma."""
    slots = []
    for ci, (u, d) in enumerate(columns):
        for v in range(NV):
            if v != u:
                slots.append((ci, v))
    servers = {}
    for si, (ci, v) in enumerate(slots):
        u, d = columns[ci]
        for f in range(1, 6):
            servers.setdefault(server_key(u, d, v, f, sign), set()).add(si)
    mono = mono_keys()
    max_served = max(len(v) for v in servers.values())
    touches_root_or_mono = any(k in mono for k in servers)
    edges = [tuple(sorted(v)) for v in servers.values() if len(v) == 2]
    kinds = {}
    for e in edges:
        (c1, v1), (c2, v2) = slots[e[0]], slots[e[1]]
        u1, u2 = columns[c1][0], columns[c2][0]
        kind = "partner" if (u1 != u2 and v1 == u2 and v2 == u1) else "OTHER"
        kinds[kind] = kinds.get(kind, 0) + 1
    if fake_edge:
        # planted fault: pretend one row serves the slots (K_1, u) and (K_2, u') at the two columns of the repeated
        # symbol (u != u' the first two other symbols); step (i) excludes such a row
        i1 = slots.index((0, columns[2][0]))
        i2 = slots.index((1, columns[3][0]))
        edges.append((i1, i2))
    nu = max_matching(len(slots), edges)
    return {"slots": len(slots), "two_slot_servers": len(edges), "max_slots_per_server": max_served, "kinds": kinds,
            "root_or_monochromatic_server": touches_root_or_mono, "matching": nu, "min_servers": len(slots) - nu}


def check_counting():
    t0 = time.time()
    rec = {}
    ok = True
    # repeat patterns: symbol a in {0, 5} (S_6 symmetry makes one value enough; two guard against encoding
    # artefacts of the canonical form, which treats coordinate 0 specially), d_1 < d_2, all other degree vectors
    for sign, name in ((+1, "row_with_repeat"), (-1, "column_with_repeat")):
        hist = {}
        n = 0
        bad = 0
        for a in (0, 5):
            others = [u for u in range(NV) if u != a]
            for d1, d2 in itertools.combinations(range(1, 6), 2):
                for ds in itertools.product(range(1, 6), repeat=5):
                    columns = [(a, d1), (a, d2)] + [(u, d) for u, d in zip(others, ds)]
                    r = analyse_root(columns, sign)
                    n += 1
                    good = (r["slots"] == 35 and r["two_slot_servers"] == 20 and r["max_slots_per_server"] == 2 and r["kinds"] == {"partner": 20}
                            and not r["root_or_monochromatic_server"] and r["matching"] == 15 and r["min_servers"] == 20)
                    bad += not good
                    hist[r["min_servers"]] = hist.get(r["min_servers"], 0) + 1
        rec[name] = {"root_types": n, "violations": bad, "min_servers_histogram": hist, "rank_bound": "1 (root) + 1 (monochromatic) + 20 = 22"}
        ok &= bad == 0 and n == 62500 and hist == {20: 62500}
    # control: repeat-free roots give 15 servers, i.e. r >= 16 (Wave 3b, C1)
    hist = {}
    n = 0
    bad = 0
    for ds in itertools.product(range(1, 6), repeat=NV):
        r = analyse_root([(u, d) for u, d in enumerate(ds)], +1)
        n += 1
        good = r["slots"] == 30 and r["two_slot_servers"] == 15 and r["max_slots_per_server"] == 2 and r["matching"] == 15 and r["min_servers"] == 15
        bad += not good
        hist[r["min_servers"]] = hist.get(r["min_servers"], 0) + 1
    rec["control_repeat_free_roots"] = {"root_types": n, "violations": bad, "min_servers_histogram": hist, "rank_bound": "1 + 15 = 16"}
    ok &= bad == 0 and n == 15625
    # planted fault: a fake row serving (K_1, u) and (K_2, u') would lower the bound to 21 (step (i) excludes it)
    r = analyse_root([(0, 1), (0, 2)] + [(u, 3) for u in range(1, NV)], +1, fake_edge=True)
    rec["planted_fake_row_serving_both_columns_of_the_repeated_symbol"] = {"matching": r["matching"], "min_servers": r["min_servers"],
                                                                           "bound_would_be": 2 + r["min_servers"]}
    ok &= r["matching"] == 16 and r["min_servers"] == 19
    rec["elapsed_s"] = round(time.time() - t0, 1)
    return ok, rec


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    steps = (("i_slot_lemma_L1_exhaustive", check_L1), ("ii_monochromatic_rows_serve_no_slot", check_monochromatic),
             ("iii_pure_power_cells_stay_in_one_a_class", check_pure_power_criterion),
             ("iii_controls_known_configurations_balanced_and_repeat_free", check_known_configs),
             ("iv_v_counting_min_servers_20_rows_and_columns", check_counting))
    for name, fn in steps:
        t1 = time.time()
        ok, detail = fn()
        rec["checks"][name] = {"passed": bool(ok), "detail": detail, "elapsed_s": round(time.time() - t1, 1)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({round(time.time() - t1, 1)}s): {json.dumps(detail, default=str)[:520]}")
    rec["lemma"] = ("A row type (or column type) with a repeated power symbol forces rank >= 22: the two columns of the repeated symbol a lie in one "
                    "a-class, which is balanced, so a second (monochromatic) row exists and serves no slot; the 35 slots of the seven columns need "
                    "at least 35 - 15 = 20 further rows.  Hence every reduced G_D-equivariant factorisation of rank <= 21 is repeat-free and "
                    "(rank <= 31) multiplicity-free: exactly six power cells in every row and column, every slot served exactly once.")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "gd_no_repeat_r21_lemma.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
