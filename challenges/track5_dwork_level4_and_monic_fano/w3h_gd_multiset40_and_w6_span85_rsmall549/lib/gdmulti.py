#!/usr/bin/env python3
"""gdmulti.py: multiset type configurations (types with multiplicity) for graded G_D-equivariant matrix
factorisations of the Dwork sextic (Wave 3h, Task 1).

Types, lines, power cells and the axis condition (N1) as in lib/gdrep.py (Wave 3g), whose functions accept lists
with repeated entries; a MULTISET CONFIGURATION is a pair of lists (rows, cols) of types in which a type may occur
twice (multiplicity two; the slot-count law r >= 16 n_0 of Wave 3b excludes multiplicity three below rank 48).
A configuration is an RA-configuration when (N1) holds on every line with multiplicities.

Facts used (all from REPORT_W3G.md, Theorem 28 and Corollary 28b, whose proofs do not use multiplicity-freeness):
  * levels and nested classes of a multiset RA-configuration are multiset RA-configurations in fewer symbols;
  * an RA-configuration in k <= 5 symbols with a type of multiplicity two, or with a repeat, has rank >= 2^k, and in
    six symbols >= 32; the rank-32 configurations with a double type are the fold of K(3^6) = the doubled biplane
    (Theorem 10 of Wave 3c), and no reduced factorisation has rank 33, 34, 35 (Corollary 30b).

Everything here is exact integer combinatorics.
"""
from __future__ import annotations

import itertools
from collections import Counter

import gdrep as G

NV = 6
ZERO = G.ZERO


def multiset(rows):
    return Counter(rows)


def rank(rows):
    return len(rows)


def max_mult(rows, cols):
    return max(max(Counter(rows).values()), max(Counter(cols).values()))


def double_types(rows, cols):
    """types of multiplicity >= 2 among rows and among columns"""
    return sorted(t for t, n in Counter(rows).items() if n >= 2), sorted(t for t, n in Counter(cols).items() if n >= 2)


def is_ra(rows, cols, syms=range(NV)):
    return G.is_ra_configuration(list(rows), list(cols), syms)


def power_partners_row(R, ccount, u):
    """(degree, column type, multiplicity) of the power columns of R in symbol u, with multiplicity"""
    out = []
    for d in range(1, 6):
        K = G.add_e(R, u, -d)
        if ccount.get(K, 0):
            out.append((d, K, ccount[K]))
    return out


def power_partners_col(K, rcount, u):
    out = []
    for f in range(1, 6):
        R = G.add_e(K, u, f)
        if rcount.get(R, 0):
            out.append((f, R, rcount[R]))
    return out


def repeats(rows, cols, syms=range(NV)):
    """('row' | 'col', type, symbol, degrees with multiplicity) for every generator type with >= 2 power partners
    (counted with multiplicity) in one symbol; a double partner type counts twice"""
    rc, cc = Counter(rows), Counter(cols)
    out = []
    for R in sorted(rc):
        for u in syms:
            pp = power_partners_row(R, cc, u)
            if sum(m for _, _, m in pp) >= 2:
                out.append(("row", R, u, tuple(sorted(d for d, _, m in pp for _ in range(m)))))
    for K in sorted(cc):
        for u in syms:
            pp = power_partners_col(K, rc, u)
            if sum(m for _, _, m in pp) >= 2:
                out.append(("col", K, u, tuple(sorted(f for f, _, m in pp for _ in range(m)))))
    return out


def is_in_class(rows, cols, syms=range(NV)):
    """complete, repeat-free, multiplicity-free: an RA-configuration without repeated types in which every row has
    exactly one power column per symbol and dually"""
    if max_mult(rows, cols) > 1:
        return False
    return is_ra(rows, cols, syms) and not repeats(rows, cols, syms)


# ---------------------------------------------------------------------------------------------------------
# canonical forms under S_6 x translations (and optionally the shift and the transposition)
# ---------------------------------------------------------------------------------------------------------
def _sig_row(R, rc, cc, syms):
    """permutation- and translation-invariant signature of a row type: its multiplicity and, per symbol (sorted),
    the sorted tuple of (degree, multiplicity) of its power columns"""
    per = []
    for u in syms:
        per.append(tuple(sorted((d, m) for d, _, m in power_partners_row(R, cc, u))))
    return (rc[R], tuple(sorted(per)))


def canonical_form(rows, cols, syms=range(NV), use_shift=False, use_transpose=False):
    """minimum over base rows of minimal signature, symbol permutations (restricted to those sorting the base row's
    per-symbol profile) and, optionally, the shift (B, A) and the transposition (A^T, B^T); the key lists the
    translated rows and columns WITH multiplicity, so multiset configurations with different multiplicities
    never share a key"""
    syms = tuple(syms)
    variants = [(list(rows), list(cols))]
    if use_shift:
        variants.append(G.dual(rows, cols))
    if use_transpose:
        variants.append(G.negate(rows, cols))
    if use_shift and use_transpose:
        variants.append(G.dual(*G.negate(rows, cols)))
    best = None
    for rws, cls in variants:
        rc, cc = Counter(rws), Counter(cls)
        sig = {R: _sig_row(R, rc, cc, syms) for R in rc}
        smin = min(sig.values())
        for B in [R for R in rc if sig[R] == smin]:
            tr = [G.sub_types(T, B) for T in rws]
            tc = [G.sub_types(T, B) for T in cls]
            tcc = Counter(tc)
            base_prof = [tuple(sorted((d, m) for d, _, m in power_partners_row(ZERO, tcc, u))) for u in syms]
            for pm in itertools.permutations(syms):
                ps = [None] * len(syms)
                for i, u in enumerate(syms):
                    ps[syms.index(pm[i])] = base_prof[i]
                if ps != sorted(ps):
                    continue
                perm = list(range(NV))
                for i, u in enumerate(syms):
                    perm[u] = pm[i]
                key = (smin, tuple(sorted(G.perm_type(T, perm) for T in tr)), tuple(sorted(G.perm_type(T, perm) for T in tc)))
                if best is None or key < best:
                    best = key
    return best


def cfg_line(rows, cols):
    return G.cfg_line(sorted(rows), sorted(cols))


def parse_cfg(line):
    return G.parse_cfg(line)


# ---------------------------------------------------------------------------------------------------------
# known multiset configurations
# ---------------------------------------------------------------------------------------------------------
def doubled_biplane():
    """the fold of K(3,3,3,3,3,3): every type of the biplane with multiplicity two (rank 32)"""
    rows, cols = G.koszul_config((3,) * 6)
    return sorted(rows), sorted(cols)


def biplane():
    rows, cols = G.koszul_config((3,) * 6)
    return sorted(set(rows)), sorted(set(cols))


def level_profiles(rows, cols):
    """{(z, w): sorted level ranks} with multiplicities"""
    prof = {}
    for z in range(NV):
        for w in range(z + 1, NV):
            dec = G.level_decomposition(list(rows), list(cols), z, w)
            prof[(z, w)] = tuple(sorted(len(a) for a, _ in dec.values()))
    return prof


def describe(rows, cols):
    rc, cc = Counter(rows), Counter(cols)
    rep = repeats(rows, cols)
    degs = Counter()
    npow = 0
    for R, n in rc.items():
        for u in range(NV):
            for d, K, m in power_partners_row(R, cc, u):
                degs[d] += n * m
                npow += n * m
    return {"rank": len(rows), "row_types": len(rc), "col_types": len(cc), "double_row_types": sum(1 for n in rc.values() if n >= 2),
            "double_col_types": sum(1 for n in cc.values() if n >= 2), "max_mult": max_mult(rows, cols), "power_cells_with_mult": npow,
            "power_degrees": dict(sorted(degs.items())), "row_repeats": sum(1 for x in rep if x[0] == "row"),
            "col_repeats": sum(1 for x in rep if x[0] == "col"), "repeat_symbols": sorted({x[2] for x in rep}),
            "is_ra": is_ra(rows, cols), "connected": G.is_connected(sorted(set(rows)), sorted(set(cols)))}


def check_level_theorem(rows, cols):
    """Theorem 28 with multiplicities: every level of every pair is an RA-configuration in the other four symbols,
    2 r_lam <= r; plus the floors of Corollary 28b: a level containing a double type or an internal repeat has
    rank >= 16"""
    r = len(rows)
    rc, cc = Counter(rows), Counter(cols)
    ok, why, prof = True, None, {}
    for z in range(NV):
        for w in range(z + 1, NV):
            V = tuple(v for v in range(NV) if v not in (z, w))
            dec = G.level_decomposition(list(rows), list(cols), z, w)
            ranks = []
            for lam, (a, b) in dec.items():
                if len(a) != len(b) or not G.is_ra_configuration(a, b, V):
                    ok, why = False, ("level not an RA-configuration", z, w, lam)
                if 2 * len(a) > r:
                    ok, why = False, ("doubling bound", z, w, lam)
                dbl = any(rc[t] >= 2 for t in a) or any(cc[t] >= 2 for t in b)
                rep = any(x[2] in V for x in repeats(a, b, V))
                if (dbl or rep) and len(a) < 16:
                    ok, why = False, ("floor 16 violated", z, w, lam)
                ranks.append(len(a))
            prof[(z, w)] = tuple(sorted(ranks))
    return {"ok": ok, "why": why, "profiles": prof}
