#!/usr/bin/env python3
"""gdfamilies.py: constructions of complete, repeat-free, multiplicity-free type configurations of rank 32..48 that
are not generalised Koszul configurations (Wave 3e, Task 1).

Types are elements (degree, character) of Gamma = Z^6 / L_0 as in lib/gdtypes.py.  A configuration in the symbols
of a subset V of the variables (|V| = n < 6) is embedded by extending characters by zero; for n <= 5 the embedding
Gamma_V -> Gamma is injective, so a power cell R - K = d e_u with u in V means the same thing in both.

Building blocks
  compositions(total, parts)          ordered compositions with parts in [1, 5]
  cycle(u, v, dx, fy)                 the 2n-cycle in two symbols (lib/gdenum_ss_ref.cycle_config)
  koszul(vars, degs)                  generalised Koszul configuration on a subset of the variables
  tensor(c1, c2)                      tensor product configuration (disjoint variable sets)
  dual(rows, cols)                    the transposed factorisation (degrees d -> 6 - d)
  census(rows, cols)                  completeness, repeats, duplicates, Jacobian and prodx cells, degree spectrum,
                                      absent partners D and strangers s_0 of every row (r = 16 + D + s_0)
  is_koszul_type(rows, cols)          True iff the configuration is canonically a K(d) (partner-complete at rank 32)
  canon_n(rows, cols, nsym)           canonical form under permutations of the first nsym symbols, translation and
                                      (optionally) duality
Families
  f1_cycles3()                        the rotation classes of 3-cycles with degree sums 6 (34 ordered pairs)
  f1_configs()                        C_3(dx; fy) on (x_0, x_1) tensor K_4(d) on (x_2..x_5): 34 x 70 configurations
"""
from __future__ import annotations

import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gdenum_ref as G  # noqa: E402
import gdenum_ss_ref as SS  # noqa: E402
from gdtypes import NV, ZERO, cadd, canon, csub, dual_config, e_set, e_vec, perm_char  # noqa: E402

PAIRS = list(itertools.combinations(range(NV), 2))


# ----------------------------------------------------------------------------------------------------------
# building blocks
# ----------------------------------------------------------------------------------------------------------
def compositions(total, parts):
    return [c for c in itertools.product(range(1, 6), repeat=parts) if sum(c) == total]


def cycle(u, v, dx, fy):
    return SS.cycle_config(u, v, tuple(dx), tuple(fy))


def koszul(vars_, degs):
    return SS.koszul_config_vars(list(vars_), tuple(degs))


def tensor(c1, c2):
    return SS.tensor_config(c1, c2)


def dual(rows, cols):
    """(B^T, A^T): rows = columns shifted by 6, columns = rows (lib/gdtypes.dual_config on lists)"""
    nr, nc = dual_config({R: 1 for R in rows}, {K: 1 for K in cols})
    return sorted(nr), sorted(nc)


def add_e(T, u, d):
    return G.add_e(T, u, d)


def sorted_degree_vectors(n):
    return list(itertools.combinations_with_replacement(range(1, 6), n))


# ----------------------------------------------------------------------------------------------------------
# census
# ----------------------------------------------------------------------------------------------------------
def links(rows, cols):
    """power cells: returns (rsym, csym, repeats) with rsym[i][u] = list of (column index, degree)"""
    rsym = [dict() for _ in rows]
    csym = [dict() for _ in cols]
    for i, R in enumerate(rows):
        for j, K in enumerate(cols):
            e = R[0] - K[0]
            if 1 <= e <= 5:
                chi = csub(R[1], K[1])
                for u in range(NV):
                    if chi == e_vec(u, e):
                        rsym[i].setdefault(u, []).append((j, e))
                        csym[j].setdefault(u, []).append((i, e))
                        break
    return rsym, csym


def census(rows, cols, nsym=NV):
    """completeness / repeats / duplicates / P-cell census of a configuration in the first nsym symbols"""
    r = len(rows)
    rsym, csym = links(rows, cols)
    complete = len(rows) == len(cols) and all(len(rsym[i].get(u, [])) >= 1 for i in range(r) for u in range(nsym)) and \
        all(len(csym[j].get(u, [])) >= 1 for j in range(r) for u in range(nsym))
    repeats = sum(1 for i in range(r) for u in rsym[i] if len(rsym[i][u]) > 1) + sum(1 for j in range(r) for u in csym[j] if len(csym[j][u]) > 1)
    foreign = sum(1 for i in range(r) for u in rsym[i] if u >= nsym)
    dup = (len(rows) - len(set(rows))) + (len(cols) - len(set(cols)))
    degs = {}
    njac = 0
    for i in range(r):
        for u, lst in rsym[i].items():
            for (_, e) in lst:
                degs[e] = degs.get(e, 0) + 1
                if e in (1, 5):
                    njac += 1
    nprodx = 0
    prodx_sizes = {}
    rowP = [False] * r
    colP = [False] * r
    for i, R in enumerate(rows):
        for j, K in enumerate(cols):
            e = R[0] - K[0]
            if 2 <= e <= 4:
                chi = csub(R[1], K[1])
                for T in itertools.combinations(range(NV), e):
                    if chi == e_set(T):
                        nprodx += 1
                        prodx_sizes[e] = prodx_sizes.get(e, 0) + 1
                        rowP[i] = colP[j] = True
                        break
    for i in range(r):
        for u, lst in rsym[i].items():
            for (j, e) in lst:
                if e in (1, 5):
                    rowP[i] = True
                    colP[j] = True
    out = {"rank": r, "complete": bool(complete), "repeats": repeats, "foreign_power_cells": foreign, "duplicate_types": dup,
           "repeat_free_multiplicity_free": bool(complete and repeats == 0 and dup == 0 and foreign == 0),
           "power_degree_spectrum": {str(k): v for k, v in sorted(degs.items())}, "n_jacobian": njac, "n_prodx": nprodx,
           "prodx_sizes": {str(k): v for k, v in sorted(prodx_sizes.items())}, "P_cell_everywhere": bool(all(rowP) and all(colP))}
    if out["repeat_free_multiplicity_free"] and nsym == NV:
        # absent partners and strangers of every row: r = 16 + D + s_0
        rc = [set(j for u in rsym[i] for (j, _) in rsym[i][u]) for i in range(r)]
        prof = {}
        for i in range(r):
            s2 = sum(1 for k in range(r) if k != i and len(rc[i] & rc[k]) == 2)
            s1 = sum(1 for k in range(r) if k != i and len(rc[i] & rc[k]) == 1)
            s0 = sum(1 for k in range(r) if k != i and len(rc[i] & rc[k]) == 0)
            assert 2 * s2 + s1 == 30 and 1 + s2 + s1 + s0 == r
            key = f"D{15 - s2}_s{s0}"
            prof[key] = prof.get(key, 0) + 1
        out["row_profiles_D_s0"] = prof
    return out


def power_graph_components(rows, cols):
    """number of connected components of the graph of power cells (rows and columns as vertices)"""
    rsym, _ = links(rows, cols)
    r = len(rows)
    parent = list(range(2 * r))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for i in range(r):
        for u, lst in rsym[i].items():
            for (j, _) in lst:
                parent[find(i)] = find(r + j)
    return len({find(x) for x in range(2 * r)})


def is_koszul_type(rows, cols):
    """True iff the configuration is a generalised Koszul configuration K(d): rank 32, every row has all fifteen
    2-cycle partners and the graph of power cells is connected (a union of two translates of the Kummer biplane
    is partner-complete of rank 32 as well, with two components)."""
    if len(rows) != 32:
        return False
    rsym, csym = links(rows, cols)
    rowset = set(rows)
    for i, R in enumerate(rows):
        if any(len(rsym[i].get(u, [])) != 1 for u in range(NV)):
            return False
        for u, v in PAIRS:
            (ju, du), (jv, dv) = rsym[i][u][0], rsym[i][v][0]
            if add_e(cols[ju], v, 6 - dv) not in rowset:
                return False
    return power_graph_components(rows, cols) == 1


def canon_n(rows, cols, nsym=NV, use_dual=True):
    """canonical key under permutations of the first nsym symbols (the others fixed), translation by a row type,
    and duality"""
    best = None
    variants = [(list(rows), list(cols))]
    if use_dual:
        variants.append(dual(rows, cols))
    for rws, cls in variants:
        for perm0 in itertools.permutations(range(nsym)):
            perm = list(perm0) + list(range(nsym, NV))
            prow = [(T[0], perm_char(T[1], perm)) for T in rws]
            pcol = [(T[0], perm_char(T[1], perm)) for T in cls]
            for base in prow:
                srow = tuple(sorted((T[0] - base[0], csub(T[1], base[1])) for T in prow))
                scol = tuple(sorted((T[0] - base[0], csub(T[1], base[1])) for T in pcol))
                key = (srow, scol)
                if best is None or key < best:
                    best = key
    return best


# ----------------------------------------------------------------------------------------------------------
# family F1: 3-cycles in two symbols tensor Koszul in four
# ----------------------------------------------------------------------------------------------------------
def cycle_rotations(dx, fy):
    n = len(dx)
    return [(tuple(dx[k:] + dx[:k]), tuple(fy[k:] + fy[:k])) for k in range(n)]


def cycle_swap(dx, fy):
    """the same cycle read in the opposite direction with the two symbols exchanged: rows R'_i = R_{-i}, columns
    K'_j = K_{1-j}; then R'_i - K'_i = fy[-i] e_v and R'_i - K'_{i+1} = dx[-i] e_u"""
    n = len(dx)
    return tuple(fy[(-i) % n] for i in range(n)), tuple(dx[(-i) % n] for i in range(n))


def f1_cycles3(total=6):
    """rotation classes of ordered pairs (dx, fy) of compositions of `total` into 3 parts: list of representatives
    (lexicographically minimal in the class)"""
    comps = compositions(total, 3)
    seen, reps = set(), []
    for dx in comps:
        for fy in comps:
            if (dx, fy) in seen:
                continue
            cls = cycle_rotations(dx, fy)
            seen.update(cls)
            reps.append(min(cls))
    return sorted(reps)


def f1_swap_class(dx, fy):
    """minimal representative of the class under rotation and the swap symmetry (exchange of the two symbols)"""
    cl = set(cycle_rotations(dx, fy)) | set(cycle_rotations(*cycle_swap(dx, fy)))
    return min(cl)


def f1_config(dx, fy, kd):
    return tensor(cycle(0, 1, dx, fy), koszul([2, 3, 4, 5], kd))


def f1_configs(total=6):
    for (dx, fy) in f1_cycles3(total):
        for kd in sorted_degree_vectors(4):
            yield {"family": "F1", "params": {"dx": list(dx), "fy": list(fy), "kd": list(kd)},
                   "id": "F1_c" + "".join(map(str, dx)) + "_" + "".join(map(str, fy)) + "_k" + "".join(map(str, kd))}, f1_config(dx, fy, kd)


# ----------------------------------------------------------------------------------------------------------
# n-symbol configurations from the extended enumerator src/gd_enum_w3e.cpp
# ----------------------------------------------------------------------------------------------------------
ENUM_SRC = HERE.parent / "src" / "gd_enum_w3e.cpp"
ENUM_BIN = HERE.parent / ".build_cache" / "gd_enum_w3e"


def enum_bin():
    import gdgate
    return gdgate.build(ENUM_SRC, ENUM_BIN)


def run_enum(args, stdin_text=None, timeout=None):
    import subprocess
    proc = subprocess.run([str(enum_bin())] + [str(a) for a in args], input=stdin_text, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"gd_enum_w3e {' '.join(map(str, args))} failed ({proc.returncode}): {proc.stderr[:400]}")
    return proc.stdout


def enum_nsym(nsym, rmax, threads=4, branch=2, ss=1, maxnodes=0, text=None):
    """complete repeat-free configurations in the first nsym symbols of rank <= rmax (msets mode, orbit-reduced).
    Returns (summary dict, list of raw configurations (rows, cols)).  `text`: parse a stored log instead of running."""
    if text is None:
        text = run_enum(["msets", rmax, threads, f"--nsym={nsym}", "--orbits=1", f"--ss={ss}", f"--branch={branch}", f"--maxnodes={maxnodes}"])
    parsed = G.parse_enum_output(text)
    return parsed["summary"], parsed["configs"]


def canonical_classes(configs, nsym, use_dual=False):
    """dict canonical key -> representative (rows, cols)"""
    out = {}
    for rows, cols in configs:
        key = canon_n(rows, cols, nsym, use_dual)
        if key not in out:
            out[key] = (list(key[0]), list(key[1]))
    return out


def base_rank(nsym):
    return 1 + nsym * (nsym - 1) // 2


def koszul_keys(nsym):
    """canonical keys of the generalised Koszul configurations in the first nsym symbols"""
    return {canon_n(*koszul(range(nsym), d), nsym, False) for d in sorted_degree_vectors(nsym)}


def cycle3_tensor_keys(nsym):
    """canonical keys (no duality) of C_3(dx; fy) on two of the nsym symbols tensor K_(nsym-2) on the others, for
    cycles of degree sums 6 and 12 (rank 3 * 2^(nsym-2))"""
    keys = {}
    for total in (6, 12):
        for (dx, fy) in f1_cycles3(total):
            for kd in sorted_degree_vectors(nsym - 2):
                cfg = tensor(cycle(0, 1, dx, fy), koszul(range(2, nsym), kd)) if nsym > 2 else cycle(0, 1, dx, fy)
                keys.setdefault(canon_n(*cfg, nsym, False), (total, dx, fy, kd))
    return keys


def tensor_with_koszul(cfg, nsym, kd):
    """X_n (on symbols 0..nsym-1) tensor K_(6-nsym)(kd) on the symbols nsym..5"""
    if nsym == NV:
        return cfg
    return tensor(cfg, koszul(range(nsym, NV), kd))


def kd_even_flip_class(kd):
    """minimal sorted representative of a Koszul degree vector under permutations and flips d_v -> 6 - d_v on an even
    number of positions (translation of the configuration by a Koszul row type)"""
    n = len(kd)
    best = None
    for mask in range(1 << n):
        if bin(mask).count("1") % 2:
            continue
        cand = tuple(sorted((6 - d) if (mask >> i) & 1 else d for i, d in enumerate(kd)))
        if best is None or cand < best:
            best = cand
    return best


def f1_class(dx, fy, kd):
    """symmetry class of C_3(dx; fy) x K_4(kd) under rotation of the cycle, exchange of its two symbols, permutation
    of the Koszul symbols and translation by Koszul row types (no duality)"""
    return (f1_swap_class(tuple(dx), tuple(fy)), kd_even_flip_class(tuple(kd)))


# ----------------------------------------------------------------------------------------------------------
# family F3: block configurations (unions of translates of complete configurations with prodx cross cells)
# ----------------------------------------------------------------------------------------------------------
def tadd(X, Y):
    return (X[0] + Y[0], cadd(X[1], Y[1]))


def tsub(X, Y):
    return (X[0] - Y[0], csub(X[1], Y[1]))


def shift(cfg, tau):
    rows, cols = cfg
    return [tadd(R, tau) for R in rows], [tadd(K, tau) for K in cols]


E_SETS = [(len(T), e_set(T)) for k in (2, 3, 4) for T in itertools.combinations(range(NV), k)]


def union(*cfgs):
    rows, cols = [], []
    for r, c in cfgs:
        rows += list(r)
        cols += list(c)
    return rows, cols


def valid_union(*cfgs):
    """complete, repeat-free, multiplicity-free in six symbols (no cross power cells, no common types)"""
    rows, cols = union(*cfgs)
    return len(set(rows)) == len(rows) and len(set(cols)) == len(cols) and G.is_complete_repeatfree(rows, cols)


def shifts_covering_rows(rows1, cols2):
    """dict tau -> set of indices i such that row i of block 1 has a prodx cell with a column of (block 2 + tau):
    R_i - (K + tau) = e_T"""
    out = {}
    for i, R in enumerate(rows1):
        for K in cols2:
            d = tsub(R, K)
            for E in E_SETS:
                out.setdefault(tsub(d, E), set()).add(i)
    return out


def shifts_covering_cols(cols1, rows2):
    """dict tau -> set of indices j such that column j of block 1 has a prodx cell with a row of (block 2 + tau):
    (R + tau) - K_j = e_T"""
    out = {}
    for j, K in enumerate(cols1):
        for R in rows2:
            d = tsub(K, R)
            for E in E_SETS:
                out.setdefault(tadd(d, E), set()).add(j)
    return out


def own_P_cover(cfg):
    """(set of row indices, set of column indices) of a block that meet a Jacobian or prodx cell inside the block"""
    rows, cols = cfg
    rset, cset = set(), set()
    esets = {E for E in E_SETS}
    for i, R in enumerate(rows):
        for j, K in enumerate(cols):
            e = R[0] - K[0]
            if e in (1, 5):
                chi = csub(R[1], K[1])
                if any(chi == e_vec(u, e) for u in range(NV)):
                    rset.add(i)
                    cset.add(j)
            if 2 <= e <= 4 and (e, csub(R[1], K[1])) in esets:
                rset.add(i)
                cset.add(j)
    return rset, cset


def pair_extensions(c1, c2):
    """all shifts tau such that c1 union (c2 + tau) is a valid union in which every generator of both blocks meets a
    Jacobian or prodx cell (inside its block or with the other block)"""
    r1, k1 = c1
    r2, k2 = c2
    own1, own2 = own_P_cover(c1), own_P_cover(c2)
    cov_r1 = shifts_covering_rows(r1, k2)              # tau -> rows of block 1 covered by columns of block 2 + tau
    cov_k1 = shifts_covering_cols(k1, r2)
    # rows of block 2 + tau covered by columns of block 1: (R2 + tau) - K1 = e_T  <=>  tau = K1 + e_T - R2: same set as
    # cov_k1 with the roles of the indices exchanged; compute directly
    cov_r2, cov_k2 = {}, {}
    for i, R in enumerate(r2):
        for K in k1:
            d = tsub(K, R)
            for E in E_SETS:
                cov_r2.setdefault(tadd(d, E), set()).add(i)
    for j, K in enumerate(k2):
        for R in r1:
            d = tsub(R, K)
            for E in E_SETS:
                cov_k2.setdefault(tsub(d, E), set()).add(j)
    need_r1 = set(range(len(r1))) - own1[0]
    need_k1 = set(range(len(k1))) - own1[1]
    need_r2 = set(range(len(r2))) - own2[0]
    need_k2 = set(range(len(k2))) - own2[1]
    cands = set(cov_r1) | set(cov_k1) | set(cov_r2) | set(cov_k2)
    out = []
    for tau in cands:
        if not need_r1 <= cov_r1.get(tau, set()) or not need_k1 <= cov_k1.get(tau, set()):
            continue
        if not need_r2 <= cov_r2.get(tau, set()) or not need_k2 <= cov_k2.get(tau, set()):
            continue
        if valid_union(c1, shift(c2, tau)):
            out.append(tau)
    return sorted(out)


def cover_map(cA, cB):
    """dict tau -> frozenset of generators of block A (row i -> i, column j -> 1000 + j) that have a prodx cell with a
    generator of (block B + tau)"""
    rA, kA = cA
    rB, kB = cB
    out = {}
    for i, R in enumerate(rA):
        for K in kB:
            d = tsub(R, K)
            for E in E_SETS:
                out.setdefault(tsub(d, E), set()).add(i)
    for j, K in enumerate(kA):
        for R in rB:
            d = tsub(K, R)
            for E in E_SETS:
                out.setdefault(tadd(d, E), set()).add(1000 + j)
    return {t: frozenset(s) for t, s in out.items()}


def translation_stabiliser(cfg, window=0):
    """translations s of degree 0 with cfg + s = cfg (as sets of types)"""
    rows, cols = cfg
    rs, cs = set(rows), set(cols)
    out = []
    for R in rows:
        s = tsub(R, rows[0])
        if {tadd(X, s) for X in rows} == rs and {tadd(X, s) for X in cols} == cs:
            out.append(s)
    return out


def neg(t):
    return tsub((0, ZERO), t)


def biplane_triples(B=None, log=None):
    """all unordered pairs {tau_1, tau_2} (modulo the translation stabiliser of the biplane B) such that
    B u (B + tau_1) u (B + tau_2) is a valid union (rank 48, repeat-free, multiplicity-free, no cross power cell) in
    which every generator meets a prodx cell.  Returns the list of (tau_1, tau_2, rows, cols)."""
    if B is None:
        B = G.biplane_config()
    stab = translation_stabiliser(B)
    CB = cover_map(B, B)
    full = frozenset(list(range(16)) + [1000 + j for j in range(16)])

    def rep(t):
        return min(tadd(t, s) for s in stab)
    classes = {}
    for t, cov in CB.items():
        classes.setdefault(rep(t), cov)
    reps = sorted(classes)
    inv = {}
    for t in reps:
        for g in classes[t]:
            inv.setdefault(g, set()).add(t)
    valid_pair = {}

    def vp(t):
        if t not in valid_pair:
            valid_pair[t] = valid_union(B, shift(B, t))
        return valid_pair[t]

    def cov(t):
        return classes.get(rep(t), frozenset())
    found = {}
    for n, t1 in enumerate(reps):
        if not vp(t1):
            continue
        U0 = full - cov(t1)
        U1 = full - cov(neg(t1))
        if U0:
            g0 = min(U0)
            cands = [t2 for t2 in inv.get(g0, ()) if U0 <= classes[t2]]
        elif U1:
            g1 = min(U1)
            cands = [rep(tadd(t, t1)) for t in inv.get(g1, ())]          # cover of block 1 by block 2: CB[tau_2 - tau_1]
        else:
            h0 = 0
            cands = {rep(neg(t)) for t in inv.get(h0, ())} | {rep(tsub(t1, t)) for t in inv.get(h0, ())}
        for t2 in set(cands):
            if t2 == t1 or t2 == (0, ZERO) or not vp(t2):
                continue
            d21 = tsub(t2, t1)
            if not (full <= cov(t1) | cov(t2)) or not (full <= cov(neg(t1)) | cov(d21)) or not (full <= cov(neg(t2)) | cov(neg(d21))):
                continue
            key = tuple(sorted((t1, t2)))
            if key in found:
                continue
            cfg = union(B, shift(B, t1), shift(B, t2))
            if valid_union(B, shift(B, t1), shift(B, t2)):
                found[key] = cfg
        if log and n % 200 == 0:
            log(f"   biplane_triples: {n}/{len(reps)} shift classes, {len(found)} triples")
    return [(k[0], k[1], v[0], v[1]) for k, v in sorted(found.items())]


def cheap_invariant(rows, cols):
    """invariant under S_6, translation and duality used to group block configurations: rank, sorted multiset of
    (degree vector of the power cells of a generator, sorted), prodx census and the profile of (D, s_0)"""
    c = census(rows, cols)
    rsym, csym = links(rows, cols)
    dr = sorted(tuple(sorted(rsym[i][u][0][1] for u in range(NV))) for i in range(len(rows)))
    dc = sorted(tuple(sorted(6 - csym[j][u][0][1] for u in range(NV))) for j in range(len(cols)))
    a, b = (tuple(dr), tuple(dc)), (tuple(dc), tuple(dr))
    # duality exchanges the two lists (degrees d -> 6 - d on both): take the smaller of the two presentations
    dual_a = (tuple(sorted(tuple(sorted(6 - x for x in t)) for t in dc)), tuple(sorted(tuple(sorted(6 - x for x in t)) for t in dr)))
    return (c["rank"], min(a, dual_a), c["n_jacobian"], c["n_prodx"], tuple(sorted(c["prodx_sizes"].items())), tuple(sorted(c.get("row_profiles_D_s0", {}).items())))


def is_koszul_n(rows, cols, nsym):
    """True iff a configuration in the first nsym symbols has rank 2^(nsym-1) and every row has all its 2-cycle
    partners (then it is the tensor product of nsym rank-one factors)"""
    if len(rows) != 2 ** (nsym - 1) or len(cols) != len(rows):
        return False
    rsym, csym = links(rows, cols)
    rowset = set(rows)
    for i, R in enumerate(rows):
        if any(len(rsym[i].get(u, [])) != 1 for u in range(nsym)):
            return False
        for u, v in itertools.combinations(range(nsym), 2):
            (ju, du), (jv, dv) = rsym[i][u][0], rsym[i][v][0]
            if add_e(cols[ju], v, 6 - dv) not in rowset:
                return False
    return True
