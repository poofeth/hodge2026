#!/usr/bin/env python3
"""biplane16_search.py: the minimal conceivable G_D-equivariant structure, rank 16 on a (16, 6, 2) biplane.

By gd_equivariant_rank_floor.py, a multiplicity-free reduced G_D-equivariant MF of the Dwork sextic has rank >= 16,
and rank 16 forces: power cells = incidence of a symmetric (16, 6, 2) design; every pair of rows meets in a 2-cycle
rectangle (s(i,j) = s(k,j'), s(i,j') = s(k,j)) with complementary degrees d_ij + d_kj' = 6.

This script:
  1. builds the (16,6,2) biplanes from Hadamard difference sets in the abelian groups of order 16 and sorts them
     into isomorphism classes by an invariant (triple-intersection multiset);
  2. for each biplane computes the symbol classes forced by the 2-cycle rule (cells identified across rectangles) and
     checks whether they form 6 perfect matchings (a valid symbol assignment);
  3. solves the degree system b_i + b_k - a_j - a_j' = 6 (all pairs) with 1 <= b_i - a_j <= 5 on power cells and
     reports whether any solution has a Jacobian-type cell (degree 1 or 5) in EVERY row and column, which is
     necessary for the prod x term of F_psi with psi != 0;
  4. for the Fermat value (all degrees 3) solves the character consistency and the sign system
     (every rectangle product of the four signs = -1), i.e. a weighing matrix W(16, 6) on the biplane support, and
     verifies A B = F_0 I_16 exactly for the resulting rank-16 monomial MF of the Fermat sextic.
Writes receipts/biplane16_search.json.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import nullspace_right, rank_mod, rref  # noqa: E402


# ---------------------------------------------------------------- groups of order 16 (abelian) ----------------
GROUPS = {"Z2^4": (2, 2, 2, 2), "Z4xZ4": (4, 4), "Z4xZ2xZ2": (4, 2, 2), "Z8xZ2": (8, 2), "Z16": (16,)}


def elements(orders):
    return list(itertools.product(*[range(o) for o in orders]))


def gadd(x, y, orders):
    return tuple((a + b) % o for a, b, o in zip(x, y, orders))


def gneg(x, orders):
    return tuple((-a) % o for a, o in zip(x, orders))


def difference_sets(orders):
    """All 6-subsets D containing 0 with every nonzero g represented exactly twice as d - d'."""
    els = elements(orders)
    zero = els[0]
    idx = {e: i for i, e in enumerate(els)}
    out = []
    for rest in itertools.combinations(els[1:], 5):
        D = (zero,) + rest
        cnt = Counter()
        for d in D:
            for dp in D:
                if d != dp:
                    cnt[gadd(d, gneg(dp, orders), orders)] += 1
        if all(cnt[g] == 2 for g in els[1:]):
            out.append(D)
    return out


def incidence_from_ds(D, orders):
    els = elements(orders)
    idx = {e: i for i, e in enumerate(els)}
    N = np.zeros((16, 16), dtype=int)
    Dset = set(D)
    for i, gi in enumerate(els):
        for j, gj in enumerate(els):
            if gadd(gj, gneg(gi, orders), orders) in Dset:   # column j incident to row i iff j - i in D
                N[i, j] = 1
    return N


def design_invariant(N):
    rows = [set(np.nonzero(N[i])[0]) for i in range(16)]
    trip = Counter(len(rows[a] & rows[b] & rows[c]) for a, b, c in itertools.combinations(range(16), 3))
    cols = [set(np.nonzero(N[:, j])[0]) for j in range(16)]
    tripc = Counter(len(cols[a] & cols[b] & cols[c]) for a, b, c in itertools.combinations(range(16), 3))
    return (tuple(sorted(trip.items())), tuple(sorted(tripc.items())))


def check_biplane(N):
    G = N @ N.T
    return all(N[i].sum() == 6 for i in range(16)) and all(N[:, j].sum() == 6 for j in range(16)) and \
        all(G[i, k] == 2 for i in range(16) for k in range(16) if i != k)


def symbol_classes(N):
    """Union-find on incidence cells with (i,j) ~ (k,j') and (i,j') ~ (k,j) for every pair of rows and their two
    common columns.  Returns the classes."""
    cells = [(i, j) for i in range(16) for j in range(16) if N[i, j]]
    parent = {c: c for c in cells}

    def find(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    rows = [sorted(np.nonzero(N[i])[0]) for i in range(16)]
    for i in range(16):
        for k in range(i + 1, 16):
            common = sorted(set(rows[i]) & set(rows[k]))
            assert len(common) == 2
            j, jp = common
            union((i, j), (k, jp))
            union((i, jp), (k, j))
    classes = {}
    for c in cells:
        classes.setdefault(find(c), []).append(c)
    cls = list(classes.values())
    matchings = all(len(c) == 16 and len({i for i, _ in c}) == 16 and len({j for _, j in c}) == 16 for c in cls)
    return cls, matchings


def degree_system(N, sym):
    """Unknowns a_0..a_15 (columns), b_0..b_15 (rows).  Equations for each pair of rows."""
    a = sp.symbols('a0:16')
    b = sp.symbols('b0:16')
    rows = [sorted(np.nonzero(N[i])[0]) for i in range(16)]
    eqs = []
    for i in range(16):
        for k in range(i + 1, 16):
            j, jp = sorted(set(rows[i]) & set(rows[k]))
            eqs.append(sp.Eq(b[i] + b[k] - a[j] - a[jp], 6))
    sol = sp.solve(eqs, list(a) + list(b), dict=True)
    assert len(sol) == 1
    sol = sol[0]
    free = sorted({s for v in sol.values() for s in v.free_symbols} | {s for s in list(a) + list(b) if s not in sol}, key=str)
    dexpr = {}
    for i in range(16):
        for j in rows[i]:
            bi = sol.get(b[i], b[i])
            aj = sol.get(a[j], a[j])
            dexpr[(i, j)] = sp.expand(bi - aj)
    return free, dexpr


def enumerate_degrees(free, dexpr, N, window=range(-8, 9)):
    rows = [sorted(np.nonzero(N[i])[0]) for i in range(16)]
    good = []
    for vals in itertools.product(window, repeat=len(free)):
        sub = dict(zip(free, vals))
        dv = {c: int(v.subs(sub)) for c, v in dexpr.items()}
        if all(1 <= x <= 5 for x in dv.values()):
            rowsJ = all(any(dv[(i, j)] in (1, 5) for j in rows[i]) for i in range(16))
            colsJ = all(any(dv[(i, j)] in (1, 5) for i in range(16) if N[i, j]) for j in range(16))
            good.append((vals, sorted(set(dv.values())), rowsJ and colsJ))
    return good


def character_consistency(N, sym, deg):
    """Solve rho_i - kappa_j = deg_ij e_{sym(i,j)} in (Z/6)^6 / <1> over the incidence support (BFS) and check."""
    def cc(v):
        return tuple((x - v[0]) % 6 for x in v)
    rho, kappa = {}, {0: (0,) * 6}
    cells = {(i, j): cc([deg[(i, j)] if t == sym[(i, j)] else 0 for t in range(6)]) for (i, j) in sym}
    changed = True
    while changed:
        changed = False
        for (i, j), c in cells.items():
            if j in kappa and i not in rho:
                rho[i] = cc([x + y for x, y in zip(kappa[j], c)]); changed = True
            elif i in rho and j not in kappa:
                kappa[j] = cc([x - y for x, y in zip(rho[i], c)]); changed = True
    ok = all(cc([x - y for x, y in zip(rho[i], kappa[j])]) == c for (i, j), c in cells.items())
    return ok, rho, kappa


def rectangle_matrix(N):
    """Integer matrix E (rows = row pairs, columns = incidence cells) of the rectangle equations
    l_ij + l_kj' - l_ij' - l_kj = 1/2 (mod 1), i.e. alpha_ij alpha_kj' / (alpha_ij' alpha_kj) = -1."""
    cells = [(i, j) for i in range(16) for j in range(16) if N[i, j]]
    idx = {c: t for t, c in enumerate(cells)}
    rows = [sorted(np.nonzero(N[i])[0]) for i in range(16)]
    E = []
    for i in range(16):
        for k in range(i + 1, 16):
            j, jp = sorted(set(rows[i]) & set(rows[k]))
            v = [0] * len(cells)
            v[idx[(i, j)]] += 1
            v[idx[(k, jp)]] += 1
            v[idx[(i, jp)]] -= 1
            v[idx[(k, j)]] -= 1
            E.append(v)
    return cells, idx, E


def solve_mod_2s(E, rhs, s):
    """Solve E x = rhs over Z/2^s (local ring elimination with minimal-valuation pivots).  Returns x or None."""
    mod = 1 << s
    m, n = len(E), len(E[0])
    M = [[E[i][j] % mod for j in range(n)] + [rhs[i] % mod] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]   # x = V y

    def val2(v):
        return (v & -v).bit_length() - 1
    rank = 0
    pivvals = []
    for step in range(min(m, n)):
        best = None
        for i in range(step, m):
            for j in range(step, n):
                v = M[i][j]
                if v:
                    vv = val2(v)
                    if best is None or vv < best[0]:
                        best = (vv, i, j)
        if best is None:
            break
        vv, pi, pj = best
        M[step], M[pi] = M[pi], M[step]
        for row in M:
            row[step], row[pj] = row[pj], row[step]
        for row in V:
            row[step], row[pj] = row[pj], row[step]
        piv = M[step][step]
        u = piv >> vv
        uinv = pow(u, -1, mod)
        for i in range(m):
            if i != step and M[i][step]:
                f = ((M[i][step] >> vv) * uinv) % mod
                M[i] = [(a - f * b) % mod for a, b in zip(M[i], M[step])]
        for j in range(n):
            if j != step and M[step][j]:
                g = ((M[step][j] >> vv) * uinv) % mod
                for i in range(m):
                    M[i][j] = (M[i][j] - g * M[i][step]) % mod
                for i in range(n):
                    V[i][j] = (V[i][j] - g * V[i][step]) % mod
        pivvals.append((vv, u))
        rank += 1
    y = [0] * n
    for k, (vv, u) in enumerate(pivvals):
        r = M[k][n]
        if r % (1 << vv):
            return None
        y[k] = ((r >> vv) * pow(u, -1, mod)) % mod
    for i in range(rank, m):
        if M[i][n] % mod:
            return None
    x = [sum(V[i][j] * y[j] for j in range(n)) % mod for i in range(n)]
    return x


def fermat_mf_over_Fp(N, sym, cells, x, s, p):
    """alpha_c = g^(x_c (p-1)/2^s) with g a primitive root; A_ij = alpha x^3, B_ji = alpha^-1 x^3."""
    from dwork_kl import Fp, check_mf, dwork_F, lam_psi, pvar, pscale
    R = Fp(p)
    # primitive root
    g = next(a for a in range(2, p) if all(pow(a, (p - 1) // q, p) != 1 for q in {f for f in range(2, p) if (p - 1) % f == 0 and all(f % d for d in range(2, int(f ** 0.5) + 1))}))
    step = (p - 1) >> s
    alpha = {c: pow(g, (x[t] * step) % (p - 1), p) for t, c in enumerate(cells)}
    A = [[{} for _ in range(16)] for _ in range(16)]
    B = [[{} for _ in range(16)] for _ in range(16)]
    for (i, j), a in alpha.items():
        A[i][j] = pvar(R, sym[(i, j)], 3, a)
        B[j][i] = pvar(R, sym[(i, j)], 3, pow(a, p - 2, p))
    F0 = dwork_F(R, 0)
    ok, msg = check_mf(R, A, B, F0)
    return R, A, B, F0, alpha, ok


def hlab_kl(p, F, A, B):
    import subprocess, tempfile, os
    from hlib import HLAB  # auto-compiled into .build_cache
    def jp(P):
        return [list(m) + [int(c) % p] for m, c in sorted(P.items())]
    blk = {"weight": 1, "rank": len(A), "A": [[jp(A[i][j]) for j in range(len(A))] for i in range(len(A))],
           "B": [[jp(B[i][j]) for j in range(len(A))] for i in range(len(A))]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump({"F_monomials": jp(F), "blocks": [blk]}, fh)
        path = fh.name
    try:
        out = subprocess.run([str(HLAB), "kl", str(p), path], capture_output=True, text=True, timeout=1800)
        res = json.loads(out.stdout.strip())
    finally:
        os.unlink(path)
    return {tuple(t[:6]): t[6] % p for t in res["P_KL_monomials"]}


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True, "biplanes": []}
    classes = {}
    for gname, orders in GROUPS.items():
        dss = difference_sets(orders)
        print(f"{gname}: {len(dss)} difference sets containing 0 ({time.time()-t0:.1f}s)")
        seen = set()
        for D in dss:
            N = incidence_from_ds(D, orders)
            assert check_biplane(N)
            inv = design_invariant(N)
            if inv in seen:
                continue
            seen.add(inv)
            classes.setdefault(inv, []).append((gname, D, N))
    print(f"distinct design invariants: {len(classes)}")
    results = []
    for inv, reps in classes.items():
        gname, D, N = reps[0]
        cls, matchings = symbol_classes(N)
        entry = {"group": gname, "difference_set": [list(d) for d in D], "groups_realising": sorted({g for g, _, _ in reps}),
                 "n_symbol_classes": len(cls), "symbol_classes_are_perfect_matchings": matchings,
                 "triple_intersection_invariant": str(inv[0])}
        print(f"  biplane from {gname}: symbol classes {len(cls)}, matchings {matchings}")
        if len(cls) == 6 and matchings:
            sym = {}
            for t, c in enumerate(cls):
                for cell in c:
                    sym[cell] = t
            free, dexpr = degree_system(N, sym)
            good = enumerate_degrees(free, dexpr, N)
            nJ = sum(1 for g in good if g[2])
            degsets = sorted({tuple(g[1]) for g in good})
            entry.update({"degree_free_params": [str(f) for f in free], "n_admissible_degree_assignments": len(good),
                          "n_with_jacobian_cells_everywhere": nJ, "degree_value_sets": [list(x) for x in degsets]})
            print(f"     degree system: free {free}, admissible {len(good)}, with J-cells everywhere {nJ}, value sets {degsets}")
            # Fermat point: degrees 3, characters, coefficient system over Z/2^s, explicit MF over F_p, KL class
            deg3 = {c: 3 for c in sym}
            cons, rho, kappa = character_consistency(N, sym, deg3)
            entry["fermat_degree3_character_consistent"] = cons
            entry["distinct_row_types"] = len(set(rho.values()))
            entry["distinct_col_types"] = len(set(kappa.values()))
            cells, idx, E = rectangle_matrix(N)
            sol_s = None
            for s_ in (1, 2, 3, 4):
                xs_ = solve_mod_2s(E, [1 << (s_ - 1)] * len(E), s_)
                entry[f"coefficient_system_solvable_mod_2^{s_}"] = xs_ is not None
                if xs_ is not None and sol_s is None:
                    sol_s = (s_, xs_)
            if sol_s is not None:
                s_, xs_ = sol_s
                entry["minimal_2_power_for_coefficients"] = s_
                # primes with 2^s | p - 1 among the brief's primes plus extras
                for p in (13, 61, 73, 97):
                    if (p - 1) % (1 << s_):
                        continue
                    sys.path.insert(0, str(HERE / "lib"))
                    from dwork_kl import lam_psi
                    R, A, B, F0, alpha, okmf = fermat_mf_over_Fp(N, sym, cells, xs_, s_, p)
                    P = hlab_kl(p, F0, A, B)
                    lam0 = lam_psi(R, P, 0)
                    entry[f"fermat_rank16_mf_p{p}"] = {"AB_eq_F0_I16": okmf, "kl_monomials": len(P), "lam_0": lam0,
                                                       "coeff_(2,2,2,2,2,2)": P.get((2, 2, 2, 2, 2, 2), 0)}
                    print(f"     Fermat rank-16 MF over F_{p}: A B = F_0 I_16: {okmf}; KL support {len(P)}; lam_0 = {lam0}")
                    if okmf:
                        entry["fermat_rank16_monomial_mf_verified"] = True
                        entry["alpha_exponents_mod_2^s"] = [[int(xs_[idx[(i, j)]]) if (i, j) in idx else -1 for j in range(16)] for i in range(16)]
                        entry["symbols"] = [[int(sym.get((i, j), -1)) for j in range(16)] for i in range(16)]
            else:
                print("     Fermat: coefficient system unsolvable mod 2^s for s <= 4")
        results.append(entry)
    rec["biplanes"] = results
    # summary checks
    rec["checks"]["at_least_one_biplane_with_valid_symbols"] = any(r.get("symbol_classes_are_perfect_matchings") and r.get("n_symbol_classes") == 6 for r in results)
    rec["checks"]["no_degree_assignment_with_jacobian_cells"] = all(r.get("n_with_jacobian_cells_everywhere", 0) == 0 for r in results)
    rec["checks"]["fermat_rank16_mf_exists"] = any(r.get("fermat_rank16_monomial_mf_verified") for r in results)
    rec["theorem_C"] = ("For every (16,6,2) biplane the pair equations b_i + b_k - a_j - a_j' = 6 force all power degrees to be 3: "
                        "summing over the 15 pairs through a row gives 14 u + U 1 = 5 N a (u = b - 3), dually 14 a + S 1 = 5 N^T u, "
                        "and N N^T = 4 I + 2 J then gives 196 u' = 100 u' for the mean-zero parts, so u' = a' = 0.  Hence a multiplicity-free "
                        "G_D-equivariant MF of rank 16 has no Jacobian cells and exists at most for the Fermat sextic; for psi != 0 the "
                        "multiplicity-free rank is at least 17.")
    rec["all_passed"] = all(rec["checks"].values())
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "biplane16_search.json").write_text(json.dumps(rec, indent=1, default=str))
    print(json.dumps(rec["checks"]), "ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
