#!/usr/bin/env python3
"""
new_families.py (w3_2).  Complete-intersection (1,1,3) surfaces inside Long's sextic fourfolds Z_s built from
the quadric structure: F_s is a quadratic form in the six cubes X_j = x_j^3 with Gram matrix
diag(1,1,1) (+) M(s).  A Fermat pair x_i = alpha x_j (i, j in {0,1,5}, alpha^6 = -1) kills x_i^6 + x_j^6;
a second pair x_k = kappa x_l reduces F_s to a ternary quadratic form q in the cubes of the three remaining
variables; q factors as C * C' exactly when det Gram(q) = 0, which gives (with K = kappa^3) on the curve:
    pair (x_f, x_4), f the third Fermat variable:   K^2 = -s^2 (3 - s^2)/(1 + s^2)      [Family III, order-6 branch]
    pair (x_f, x_2) or (x_f, x_3):                   K^2 = -1                             [Family IV, unbranched]
    pair (x_2, x_3):                                 K = -(1 -+ i s)/(1 +- i s)            [Family V, cube-root at +-i]
    pair (x_2, x_4) or (x_3, x_4):                   K = i/s (Family I planes) or K = -i (1+s^2)/(s (3-s^2)) (Family II)
Each solution gives Koszul blocks F_s = f1 g1 + f2 g2 + f3 g3 with f1 = x_i - alpha x_j, f2 = x_k - kappa x_l,
f3 = C(cubes), and the Villaflor residue det J / 6^3 mod Jac(F_s).
"""
from __future__ import annotations

from itertools import product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from referee_core_w7_readonly_copy import (  # noqa: E402
    Fp, CurveSeries, Reducer, jacobian_det, zeta12_mod_p, ser_const, poly_add, poly_neg, poly_mul, poly_scale,
    x_var, x_pow, check_block_factorization,
)
from eigen_gm import fp_rank  # noqa: E402

FERMAT = (0, 1, 5)
GVARS = (2, 3, 4)


def nth_roots(p, c, n):
    c %= p
    return [x for x in range(p) if pow(x, n, p) == c]


def const_poly(K, c):
    return {(0, 0, 0, 0, 0, 0): ser_const(K, K.from_int(c) if isinstance(c, int) else c, 0)}


def substitute(K, P, k, l, kappa):
    """P with x_k -> kappa x_l."""
    out = {}
    for e, c in P.items():
        m = e[k]
        ne = list(e)
        ne[k] = 0
        ne[l] += m
        ne = tuple(ne)
        coef = K.mul(c[0], K.pow(kappa, m))
        if ne in out:
            coef = K.add(out[ne][0], coef)
        if K.is_zero(coef):
            out.pop(ne, None)
        else:
            out[ne] = [coef]
    return out


def divide_by_linear_pair(K, P, k, l, kappa):
    """Return g with P - P|_{x_k = kappa x_l} = (x_k - kappa x_l) g."""
    g = {}
    for e, c in P.items():
        m = e[k]
        if m == 0:
            continue
        for t in range(m):
            ne = list(e)
            ne[k] = m - 1 - t
            ne[l] = e[l] + t
            ne = tuple(ne)
            coef = K.mul(c[0], K.pow(kappa, t))
            if ne in g:
                coef = K.add(g[ne][0], coef)
            if K.is_zero(coef):
                g.pop(ne, None)
            else:
                g[ne] = [coef]
    return g


def fermat_pair_polys(K, i, j, alpha):
    f = poly_add(K, x_var(K, i, 0), poly_scale(K, ser_const(K, K.neg(alpha), 0), x_var(K, j, 0)))
    g = {}
    for m in range(6):
        e = [0] * 6
        e[i] = 5 - m
        e[j] = m
        g[tuple(e)] = [K.pow(alpha, m)]
    return f, g


def ternary_form_in_cubes(K, R2, vars3):
    """R2 is a polynomial in cubes of vars3 (degree 6); return 3x3 Gram matrix over K (symmetric, q = v^T G v)."""
    G = [[K.zero] * 3 for _ in range(3)]
    for e, c in R2.items():
        idx = [vars3.index(v) for v in range(6) if e[v]]
        exps = [e[v] for v in range(6) if e[v]]
        assert all(x % 3 == 0 for x in exps) and sum(exps) == 6, (e, exps)
        if len(idx) == 1:
            G[idx[0]][idx[0]] = K.add(G[idx[0]][idx[0]], c[0])
        else:
            half = K.mul(c[0], K.inv(K.from_int(2)))
            G[idx[0]][idx[1]] = K.add(G[idx[0]][idx[1]], half)
            G[idx[1]][idx[0]] = K.add(G[idx[1]][idx[0]], half)
    return G


def factor_rank2_ternary(K, G):
    """Factor q = v^T G v (rank <= 2) as (c . v)(d . v); returns list of (c, d) pairs or [] if not factorable over K."""
    p = K.p
    # find radical vector r (G r = 0) by Gaussian elimination
    rows = [list(r) for r in G]
    # kernel
    M = [list(r) for r in rows]
    piv_cols = []
    rk = 0
    for col in range(3):
        piv = next((r for r in range(rk, 3) if not K.is_zero(M[r][col])), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = K.inv(M[rk][col])
        M[rk] = [K.mul(inv, x) for x in M[rk]]
        for r in range(3):
            if r != rk and not K.is_zero(M[r][col]):
                f = M[r][col]
                M[r] = [K.sub(x, K.mul(f, y)) for x, y in zip(M[r], M[rk])]
        piv_cols.append(col)
        rk += 1
    if rk == 3:
        return []
    if rk <= 1:
        return []  # rank 1 (square) or zero: not the generic cubic case
    free = [c for c in range(3) if c not in piv_cols][0]
    r = [K.zero] * 3
    r[free] = K.one
    for row_i, pc in enumerate(piv_cols):
        r[pc] = K.neg(M[row_i][free])
    # choose two coordinates complementary to r: use variables u, w = piv_cols; q restricted to the plane spanned by
    # unit vectors e_u, e_w (since r has nonzero component at 'free', every v = a e_u + b e_w + t r and q(v) = q(a e_u + b e_w))
    u, w = piv_cols
    A = G[u][u]
    B = K.add(G[u][w], G[w][u])
    C = G[w][w]
    # binary form A a^2 + B a b + C b^2 as a function of (a, b); need to express a, b as linear functions of v:
    # v = a e_u + b e_w + t r  =>  v_free = t r_free = t, v_u = a + t r_u, v_w = b + t r_w  => a = v_u - r_u v_free, b = v_w - r_w v_free
    def lin(coef_a, coef_b):
        c = [K.zero] * 3
        c[u] = coef_a
        c[w] = coef_b
        c[free] = K.sub(K.zero, K.add(K.mul(coef_a, r[u]), K.mul(coef_b, r[w])))
        return c
    out = []
    if K.is_zero(A) and K.is_zero(C):
        # q = B a b
        out.append((lin(B, K.zero), lin(K.zero, K.one)))
        return out
    if K.is_zero(A):
        # q = b (B a + C b)
        out.append((lin(K.zero, K.one), lin(B, C)))
        return out
    disc = K.sub(K.mul(B, B), K.mul(K.from_int(4), K.mul(A, C)))
    sq = next((x for x in range(p) if (x * x) % p == disc), None)
    if sq is None:
        return []
    inv2A = K.inv(K.mul(K.from_int(2), A))
    r1 = K.mul(K.add(K.neg(B), sq), inv2A)
    r2 = K.mul(K.sub(K.neg(B), sq), inv2A)
    # q = A (a - r1 b)(a - r2 b)
    out.append((lin(A, K.mul(A, K.neg(r1))), lin(K.one, K.neg(r2))))
    return out


def cube_linear_to_poly(K, c, vars3):
    P = {}
    for coef, v in zip(c, vars3):
        if not K.is_zero(coef):
            P[tuple(3 if t == v else 0 for t in range(6))] = [coef]
    return P


def build_113_blocks(K, cs: CurveSeries, s0, i_val, pairF, alpha, pair2, kappa):
    """All (1,1,3) Koszul blocks for the given pairs/roots; returns list of (tag, polys)."""
    i, j = pairF
    k, l = pair2
    F = cs.F_poly()
    f1, g1 = fermat_pair_polys(K, i, j, alpha)
    R1 = poly_add(K, F, poly_neg(K, poly_mul(K, f1, g1)))
    assert all(e[i] == 0 and e[j] == 0 for e in R1), "Fermat pair did not cancel"
    f2 = poly_add(K, x_var(K, k, 0), poly_scale(K, ser_const(K, K.neg(kappa), 0), x_var(K, l, 0)))
    g2 = divide_by_linear_pair(K, R1, k, l, kappa)
    R2 = substitute(K, R1, k, l, kappa)
    vars3 = [v for v in range(6) if v not in (i, j, k)]
    G = ternary_form_in_cubes(K, R2, vars3)
    facs = factor_rank2_ternary(K, G)
    blocks = []
    for fi, (c, d) in enumerate(facs):
        f3 = cube_linear_to_poly(K, c, vars3)
        g3 = cube_linear_to_poly(K, d, vars3)
        polys = [f1, g1, f2, g2, f3, g3]
        if not check_block_factorization(K, polys, F):
            continue
        blocks.append((fi, polys))
        # also the swapped roles f3 <-> g3 give the residual surface; included via (d, c)
        blocks.append((fi + 10, [f1, g1, f2, g2, g3, f3]))
    return blocks


def kappa_candidates(K, p, s0, i_val, pair2):
    """Roots kappa in F_p for the degeneracy condition of pair2 at the curve point s0."""
    k, l = pair2
    a = K.from_frac(__import__("fractions").Fraction(1, 2))
    a = K.mul(a, K.sub(K.one, K.mul(s0, s0)))  # (1 - s^2)/2
    gset = set(GVARS)
    pair = {k, l}
    if pair == {2, 3}:
        # K^3 = -(1 - i s)/(1 + i s) or -(1 + i s)/(1 - i s)
        out = []
        for sign in (1, -1):
            num = K.sub(K.one, K.mul(K.from_int(sign), K.mul(i_val, s0)))
            den = K.add(K.one, K.mul(K.from_int(sign), K.mul(i_val, s0)))
            if K.is_zero(den):
                continue
            Kv = K.neg(K.mul(num, K.inv(den)))
            out += nth_roots(p, Kv, 3)
        return sorted(set(out))
    if 4 in pair and pair & set(FERMAT):
        # K^2 = -s^2 (3 - s^2)/(1 + s^2)
        s2 = K.mul(s0, s0)
        den = K.add(K.one, s2)
        if K.is_zero(den):
            return []
        K2 = K.neg(K.mul(K.mul(s2, K.sub(K.from_int(3), s2)), K.inv(den)))
        # build_113_blocks eliminates x_f through x_f = kappa x_4, so kappa is the INVERSE of the constant kappa' of the
        # convention x_4 = kappa' x_f used in the report and in verify_3 (kappa'^6 = K2).  At s = 1 both are roots of -1.
        # Fixed in Epoch 5: the roots of K2 itself were returned before, which silently produced no Family III block
        # off the Fermat point (the ternary form stayed nondegenerate there).
        if K.is_zero(K2):
            return []
        return nth_roots(p, K.inv(K2), 6)
    if pair & set(FERMAT) and (2 in pair or 3 in pair):
        return nth_roots(p, p - 1, 6)  # kappa^6 = -1
    if 4 in pair and pair & {2, 3}:
        # Family I/II: K = i/s or K = -i(1+s^2)/(s(3-s^2))
        out = []
        if not K.is_zero(s0):
            out += nth_roots(p, K.mul(i_val, K.inv(s0)), 3)
            s2 = K.mul(s0, s0)
            den = K.mul(s0, K.sub(K.from_int(3), s2))
            if not K.is_zero(den):
                out += nth_roots(p, K.neg(K.mul(i_val, K.mul(K.add(K.one, s2), K.inv(den)))), 3)
        return sorted(set(out))
    return []


def family_name(pair2):
    pair = set(pair2)
    if pair == {2, 3}:
        return "V"
    if 4 in pair and pair & set(FERMAT):
        return "III"
    if pair & set(FERMAT):
        return "IV"
    return "I/II"


def enumerate_blocks(K, p, s0, i_val, cs, families=("III", "IV", "V")):
    blocks = []
    for pairF in ((0, 1), (0, 5), (1, 5)):
        f = [v for v in FERMAT if v not in pairF][0]
        pair2s = [(f, 4), (f, 2), (f, 3), (2, 3), (2, 4), (3, 4)]
        for pair2 in pair2s:
            fam = family_name(pair2)
            if fam not in families:
                continue
            for alpha in nth_roots(p, p - 1, 6):
                for kappa in kappa_candidates(K, p, s0, i_val, pair2):
                    for fi, polys in build_113_blocks(K, cs, s0, i_val, pairF, alpha, pair2, kappa):
                        blocks.append(({"family": fam, "pairF": pairF, "alpha": alpha, "pair2": pair2, "kappa": kappa, "factor": fi}, polys))
    return blocks


def residue(K, red, polys):
    D = jacobian_det(K, polys, 0)
    inv216 = K.inv(K.from_int(216))
    D = {e: [K.mul(inv216, c[0])] for e, c in D.items()}
    nf = red.normal_form(D)
    return {"".join(str(x) for x in e): c[0] for e, c in nf.items() if c[0] % K.p}


def eigen_ranks(p, residues):
    groups = {}
    for m, res in enumerate(residues):
        for key, c in res.items():
            e = tuple(int(ch) for ch in key)
            b = (e[0], e[1], e[5])
            chi = (e[2] % 3, e[3] % 3, e[4] % 3)
            S = e[2] + e[3] + e[4]
            groups.setdefault((b, S, chi), {}).setdefault(m, {})[(e[2], e[3], e[4])] = c
    ranks = {}
    total = 0
    for (b, S, chi), bym in groups.items():
        mons = sorted({e for d in bym.values() for e in d})
        rows = [[d.get(e, 0) for e in mons] for d in bym.values()]
        rk = fp_rank(p, rows)
        ranks[f"b={b},S={S},chi={chi}"] = {"rank": rk, "dim_R_S_chi": len(mons), "blocks_touching": len(bym)}
        total += rk
    return ranks, total


def main(p: int, s0_int: int = 1, families=("III", "IV", "V")):
    t0 = time.time()
    K = Fp(p)
    u = zeta12_mod_p(p)
    i_val = pow(u, 3, p)
    s0 = K.from_int(s0_int)
    cs = CurveSeries(K, s0, i_val, 0)
    red = Reducer(K, cs, fermat_pivot=(s0_int % p == 1))
    blocks = enumerate_blocks(K, p, s0, i_val, cs, families)
    residues = []
    labels = []
    for lbl, polys in blocks:
        residues.append(residue(K, red, polys))
        labels.append(lbl)
    ranks, total = eigen_ranks(p, residues)
    allmons = sorted({k for r in residues for k in r})
    full_rank = fp_rank(p, [[r.get(k, 0) for k in allmons] for r in residues]) if residues else 0
    receipt = {
        "p": p, "s0": s0_int, "families": list(families), "blocks": len(blocks),
        "full_rank_mod_p": full_rank, "sum_of_eigenspace_ranks": total, "eigen_ranks": ranks,
        "labels": labels, "residues": residues, "wall_seconds": round(time.time() - t0, 1),
    }
    tag = "blocks_new_fermat" if s0_int == 1 else f"blocks_new_s{s0_int}"
    (ROOT / "receipts").mkdir(exist_ok=True)
    (ROOT / "receipts" / f"{tag}_p{p}.json").write_text(json.dumps(receipt) + "\n")
    fams = {}
    for lbl in labels:
        fams[lbl["family"]] = fams.get(lbl["family"], 0) + 1
    print(f"p={p} s0={s0_int}: {len(blocks)} new blocks {fams}, full rank {full_rank}, sum eigen ranks {total}, {time.time()-t0:.1f}s")


if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 397
    s0 = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    main(p, s0)
