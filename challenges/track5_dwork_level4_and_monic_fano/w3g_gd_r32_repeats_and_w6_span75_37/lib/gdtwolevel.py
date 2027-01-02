#!/usr/bin/env python3
"""gdtwolevel.py: the two-level lemma (Theorem 31), the degree-3 divisibility (Theorem 32) and the counting of level
profiles that close the in-class ranks 36..40 (Wave 3g, Task 1b).

Types, cells and levels as in lib/gdlevels.py: a type is (b, rho) in Gamma = Z^6 / L_0, a power cell of symbol u and
degree d in [1, 5] between a row R and a column K means R - K = d e_u, and lev_{z,w}(T) = rho_w(T) - rho_z(T) mod 6.

THEOREM 31 (two-level lemma).  Let (rows, cols) be finite sets (or multisets) of types, z != w two symbols, and
suppose lev_{z,w} takes at most two values lam_1, lam_2 on rows and columns together.  Then every power cell of
symbol w has degree lev(R) - lev(K) mod 6 and every power cell of symbol z has degree lev(K) - lev(R) mod 6, with
lev(K) != lev(R).  Hence a row of level lam_1 has all its w-cells of the single degree (lam_1 - lam_2) mod 6 and
all its z-cells of the degree (lam_2 - lam_1) mod 6: it has no repeat in z or w, and d_z(R) + d_w(R) = 6; dually
for columns.  (Proof: a cell R - K = d e_w changes rho_w by d and nothing else, so lev(K) = lev(R) - d, which is
different from lev(R) because 1 <= d <= 5; a cell of symbol z gives lev(K) = lev(R) + d.)

THEOREM 32 (symbols of degree 3).  Let X be complete, repeat-free and multiplicity-free in six symbols and S a set
of m <= 4 symbols all of whose cells have degree 3.  Then 2^m divides rank(X); in particular 16 divides the rank if
four symbols have degree 3.  (Proof in logs/notes_task1b.md: the rows are a union of free orbits of the group
Lambda' = {3 n : n in Z^S, sum n = 0}, of order 2^(m-1); for u outside S the map alpha(orbit of R) = orbit of
R - d_u(R) e_u + 3 e_s permutes the row orbits, and every cycle of alpha has even length because a sixth symbol v
with zero coordinate forces all coordinates of the closing lattice vector to vanish mod 6.)

Everything here is exact integer combinatorics; the functions return counters and lists of violations.
"""
from __future__ import annotations

import itertools
from collections import Counter, defaultdict

import gdlevels as L

NV = 6


# ---------------------------------------------------------------------------------------------------------
# cells (repeats allowed)
# ---------------------------------------------------------------------------------------------------------
def all_cells(rows, cols, syms=range(NV)):
    """list of (R, K, u, d) over all power cells of the symbols syms (a row may see a symbol several times)"""
    cset = set(cols)
    out = []
    for R in set(rows):
        for u in syms:
            for d in range(1, 6):
                K = L.add_e(R, u, -d)
                if K in cset:
                    out.append((R, K, u, d))
    return out


def level_values(rows, cols, z, w):
    return sorted({L.level(T, z, w) for T in rows} | {L.level(T, z, w) for T in cols})


def level_ranks(rows, cols, z, w):
    cr, cc = Counter(L.level(T, z, w) for T in rows), Counter(L.level(T, z, w) for T in cols)
    return {lam: (cr.get(lam, 0), cc.get(lam, 0)) for lam in sorted(set(cr) | set(cc))}


# ---------------------------------------------------------------------------------------------------------
# Theorem 31
# ---------------------------------------------------------------------------------------------------------
def check_two_level_pair(rows, cols, z, w, z_active=True, cells=None):
    """For a pair with at most two levels: the statement of Theorem 31.  Returns (applies, violations).
    z_active = False: z is not a symbol of the configuration (n < 6 symbols; the level is T_w mod 6), then only the
    w-part of the statement is tested."""
    vals = level_values(rows, cols, z, w)
    if len(vals) > 2:
        return False, []
    bad = []
    cells = cells if cells is not None else all_cells(rows, cols)
    dw, dz = defaultdict(set), defaultdict(set)
    fw, fz = defaultdict(set), defaultdict(set)
    for (R, K, u, d) in cells:
        if u == w:
            if (L.level(R, z, w) - L.level(K, z, w)) % 6 != d:
                bad.append(("w-cell degree", R, K, d))
            dw[R].add(d)
            fw[K].add(d)
        elif u == z and z_active:
            if (L.level(K, z, w) - L.level(R, z, w)) % 6 != d:
                bad.append(("z-cell degree", R, K, d))
            dz[R].add(d)
            fz[K].add(d)
    for name, a, b, gens in (("row", dw, dz, rows), ("column", fw, fz, cols)):
        for T in set(gens):
            if len(a[T]) != 1:
                bad.append((name + " w-cells", T, sorted(a[T])))
            if z_active:
                if len(b[T]) != 1:
                    bad.append((name + " z-cells", T, sorted(b[T])))
                elif len(a[T]) == 1 and next(iter(a[T])) + next(iter(b[T])) != 6:
                    bad.append((name + " degree sum", T, sorted(a[T]), sorted(b[T])))
    return True, bad


def check_theorem31(rows, cols, syms=range(NV), inactive=None):
    """all pairs {z, w} of active symbols (and, if inactive is a symbol outside syms, the pairs (inactive, w)):
    returns dict(n_pairs, n_two_level, violations, two_level_pairs)"""
    syms = tuple(sorted(syms))
    cells = all_cells(rows, cols, syms)
    n_pairs, two, bad = 0, [], []
    for z, w in itertools.combinations(syms, 2):
        n_pairs += 1
        ap, v = check_two_level_pair(rows, cols, z, w, True, cells)
        if ap:
            two.append((z, w))
            bad += v
    if inactive is not None:
        for w in syms:
            n_pairs += 1
            ap, v = check_two_level_pair(rows, cols, inactive, w, False, cells)
            if ap:
                two.append((inactive, w))
                bad += v
    return {"n_pairs": n_pairs, "n_two_level": len(two), "two_level_pairs": two, "violations": bad}


def three_level_counterexample_control(rows, cols, syms=range(NV)):
    """True if some pair with three or more levels has a row with d_z + d_w != 6 (so the hypothesis 'two levels'
    cannot be dropped on this configuration)"""
    syms = tuple(sorted(syms))
    lk = L.links(rows, cols, syms)
    if lk is None:
        return False
    rl, _ = lk
    for z, w in itertools.combinations(syms, 2):
        if len(level_values(rows, cols, z, w)) >= 3 and any(rl[R][z][1] + rl[R][w][1] != 6 for R in rows):
            return True
    return False


# ---------------------------------------------------------------------------------------------------------
# Theorem 32
# ---------------------------------------------------------------------------------------------------------
def degree3_symbols(rows, cols, syms=range(NV), cells=None):
    cells = cells if cells is not None else all_cells(rows, cols, syms)
    degs = defaultdict(set)
    for (_, _, u, d) in cells:
        degs[u].add(d)
    return tuple(u for u in sorted(syms) if degs[u] == {3})


def orbit_structure(rows, cols, S, u):
    """For a repeat-free configuration with degree 3 in the symbols S and a symbol u outside S: the orbits of
    Lambda' = {3 n : n in Z^S, sum n = 0} on the rows, and the cycle lengths of alpha (row orbit -> orbit of
    R - d_u(R) e_u + 3 e_s).  Returns dict(n_orbits, orbit_sizes, alpha_cycles, ok_closed, d_u_constant)."""
    S = tuple(S)
    rset = set(rows)
    rl, _ = L.links(rows, cols, tuple(sorted(set(S) | {u})))
    s0 = S[0]
    gens = [(s0, t) for t in S[1:]]
    orbit_of, orbits = {}, []
    ok_closed = True
    for R in rows:
        if R in orbit_of:
            continue
        orb, stack = {R}, [R]
        while stack:
            X = stack.pop()
            for (a, b) in gens:
                for sg in (1, -1):
                    Y = L.add_e(L.add_e(X, a, 3 * sg), b, -3 * sg)
                    if Y not in rset:
                        ok_closed = False
                        continue
                    if Y not in orb:
                        orb.add(Y)
                        stack.append(Y)
        for X in orb:
            orbit_of[X] = len(orbits)
        orbits.append(orb)
    d_const = all(len({rl[X][u][1] for X in orb}) == 1 for orb in orbits)
    alpha = {}
    for i, orb in enumerate(orbits):
        R = next(iter(orb))
        Y = L.add_e(L.add_e(R, u, -rl[R][u][1]), s0, 3)
        alpha[i] = orbit_of.get(Y)
    seen, cyc = set(), []
    for i in alpha:
        if i in seen:
            continue
        n, j = 0, i
        while j is not None and j not in seen:
            seen.add(j)
            n += 1
            j = alpha[j]
        cyc.append(n)
    return {"n_orbits": len(orbits), "orbit_sizes": sorted(Counter(len(o) for o in orbits).items()), "alpha_cycles": sorted(cyc),
            "ok_closed": ok_closed and all(v is not None for v in alpha.values()), "d_u_constant": d_const}


def check_theorem32(rows, cols, syms=range(NV)):
    """Applies when at least one symbol has all its cells of degree 3.  With n active symbols, the theorem is used
    for a set S of m degree-3 symbols such that an active symbol u outside S exists and a further symbol v outside
    S and different from u has zero coordinate in all closing vectors (an inactive symbol if n < 6, a sixth symbol
    if n = 6): m <= n - 1 for n < 6 and m <= 4 for n = 6.  Returns dict(applies, m, S, rank, divisible, orbits)."""
    syms = tuple(sorted(syms))
    n = len(syms)
    S = degree3_symbols(rows, cols, syms)
    r = len(rows)
    if not S:
        return {"applies": False, "m": 0, "S": [], "rank": r}
    mmax = min(len(S), 4 if n == NV else n - 1)
    if mmax < 1:
        return {"applies": False, "m": len(S), "S": list(S), "rank": r}
    Suse = S[:mmax]
    others = [u for u in syms if u not in Suse]
    out = {"applies": True, "m": len(Suse), "S": list(Suse), "all_degree3_symbols": list(S), "rank": r, "divisible": r % (2 ** len(Suse)) == 0, "orbits": []}
    for u in others:
        o = orbit_structure(rows, cols, Suse, u)
        o["u"] = u
        o["ok"] = bool(o["ok_closed"] and o["d_u_constant"] and o["orbit_sizes"] == [(2 ** (len(Suse) - 1), o["n_orbits"])] and all(c % 2 == 0 for c in o["alpha_cycles"]))
        out["orbits"].append(o)
    out["ok"] = bool(out["divisible"] and out["orbits"] and all(o["ok"] for o in out["orbits"]))
    return out


def lattice_facts():
    """the finite lattice computations used in the proofs, by brute force on boxes of representatives:
      (i)   the group Lambda' = {3 n : n in Z^S, sum n = 0} has 2^(m-1) elements in Gamma for |S| = m <= 5;
      (ii)  the types R_0 + 3 n, n in Z^6, sum n = 0, are 16 in number (all degrees 3: at most 16 row types);
      (iii) closing vectors: for |S| <= 4 a vector -D e_u + 3 sum_i e_(s_i) - 3 m (m in Z^S, sum m = 0, k steps,
            u = 0, a further symbol with coordinate 0) lies in L_0 only for even k (tested for k <= 6);
      (iv)  for |S| = 5 (no symbol with coordinate 0) an odd k occurs (the biplane: k = 1, D = 3)."""
    def in_L0(v):
        return sum(v) == 0 and len({x % 6 for x in v}) == 1

    def canon_gamma(v):
        return (sum(v), tuple((x - v[0]) % 6 for x in v))

    facts = {}
    for m in range(1, 6):
        S = list(range(6 - m, 6))
        seen = set()
        for nn in itertools.product(range(-2, 3), repeat=m):
            if sum(nn) != 0:
                continue
            v = [0] * 6
            for s, x in zip(S, nn):
                v[s] = 3 * x
            seen.add(canon_gamma(v))
        facts[f"order_Lambda_m{m}"] = len(seen)
    seen = set()
    for nn in itertools.product(range(-2, 3), repeat=6):
        if sum(nn) == 0:
            seen.add(canon_gamma([3 * x for x in nn]))
    facts["types_all_degree3"] = len(seen)
    for m in range(1, 6):
        S = list(range(6 - m, 6))
        ks = set()
        boxes = [ms for ms in itertools.product(range(-2, 3), repeat=m) if sum(ms) == 0]
        for k in range(1, 7):
            found = False
            for cs in itertools.product(range(0, k + 1), repeat=m):
                if sum(cs) != k:
                    continue
                for D in range(k, 5 * k + 1):                     # k cells of degree 1..5
                    for ms in boxes:
                        v = [0] * 6
                        v[0] = -D
                        for s, c, mm in zip(S, cs, ms):
                            v[s] = 3 * c - 3 * mm
                        if in_L0(v):
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                ks.add(k)
        facts[f"closing_k_m{m}"] = sorted(ks)
    return facts


# ---------------------------------------------------------------------------------------------------------
# counting of level profiles
# ---------------------------------------------------------------------------------------------------------
def level_compositions(max_rank, component_ranks, koszul=8):
    """all multisets of component ranks with sum <= max_rank: a level of a six-symbol configuration is a disjoint
    union of connected four-symbol configurations, K_4 (rank 8) or non-Koszul (ranks in component_ranks)"""
    parts = sorted({koszul} | set(component_ranks))
    out = []

    def rec(start, chosen, total):
        if chosen:
            out.append(tuple(chosen))
        for i in range(start, len(parts)):
            if total + parts[i] > max_rank:
                break
            rec(i, chosen + [parts[i]], total + parts[i])

    rec(0, [], 0)
    return out


def admissible_profiles(r, nonkoszul_components, max_levels=6, koszul=8, allowed_levels=None):
    """all profiles (multisets of levels, each level a multiset of component ranks) of a six-symbol configuration
    of rank r for one pair: sum r, every level <= r / 2, at most max_levels levels, components K_4 or connected
    non-Koszul with rank in nonkoszul_components.  allowed_levels, if given, is a predicate on a level (tuple of
    component ranks) that encodes what the seeded searches exclude.  Returns the list of profiles."""
    levels = [lv for lv in level_compositions(r // 2, nonkoszul_components, koszul) if allowed_levels is None or allowed_levels(lv)]
    levels = sorted(set(levels), key=lambda lv: (sum(lv), lv))
    out = []

    def rec(start, chosen, total):
        if total == r and len(chosen) >= 2:
            out.append(tuple(chosen))
            return
        if len(chosen) == max_levels:
            return
        for i in range(start, len(levels)):
            if total + sum(levels[i]) > r:
                break
            rec(i, chosen + [levels[i]], total + sum(levels[i]))

    rec(0, [], 0)
    return out


def profile_kind(profile, koszul=8):
    """'koszul' if every component of every level is a K_4, 'two_level' if there are exactly two levels, else 'other'"""
    if all(c == koszul for lv in profile for c in lv):
        return "koszul"
    return "two_level" if len(profile) == 2 else "other"


def rank_window_analysis(r, whole_level_excluded, connected_ranks=(12, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23), known_exception=None):
    """The counting behind the corollaries.  whole_level_excluded: set of ranks s such that the seeded searches show
    that no configuration of rank r has a connected non-Koszul four-symbol configuration of rank s as a WHOLE level
    (apart from the listed classes).  A non-Koszul component of rank s in a level of rank <= r / 2 is the whole
    level when s + 8 > r / 2.  Returns dict with the admissible profiles for a pair that has a non-Koszul level
    component and for a pair without one."""
    def allowed(lv):
        if len(lv) == 1 and lv[0] != 8 and lv[0] in whole_level_excluded:
            return False
        return True

    comps = [s for s in connected_ranks if s <= r // 2]
    profs = admissible_profiles(r, comps, allowed_levels=allowed)
    kinds = Counter(profile_kind(p) for p in profs)
    return {"rank": r, "n_profiles": len(profs), "kinds": dict(kinds),
            "nonkoszul_profiles": [p for p in profs if profile_kind(p) != "koszul"],
            "koszul_profiles": [p for p in profs if profile_kind(p) == "koszul"]}
