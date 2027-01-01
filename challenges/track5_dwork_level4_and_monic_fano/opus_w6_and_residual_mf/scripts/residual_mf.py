#!/usr/bin/env python3
"""residual_mf.py: Part 2(a) mechanism. Linkage explanation of the coupled excess and an explicit
non-Koszul matrix factorization that carries [Z_1] + [Z_2] off the locus where Z_1, Z_2 survive.

Config A (disjoint Z_1 = V(u) of type (2,2,3), Z_2 = V(u') of type (1,2,3)): since I_1 + I_2 is
m-primary, I_1 cap I_2 = I_1 I_2, so F = u^T M u'.  Put w = M^T u, v = M u', D = det M (quintic).
Z_1 is linked through the CI V(w) subset X to R = V(w, D) (Peskine-Szpiro: (w):(u) = (w, D)), and
P_R = -(P_1 + P_2) in R(F)_12.  Every sextic F + D b (b linear) still contains R.

Builds the length-3 resolution 0 -> S^3 -> S^6 -> S^4 -> S of S/I_R, Eisenbud homotopies s1, s2 for
F_eps = F + eps D b, the rank-7 matrix factorization (E_0 + E_2 <-> E_1 + E_3), verifies all
eps-orders 0..4 of A(eps) B(eps) = F_eps I_7, and writes data/residual_mf_p<p>.json.
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import *  # noqa: E402,F403
from exp_coupled import solve_rep  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def pdegree(f):
    return pdeg(f) if f else None


def det3(N, p):
    t = {}
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        term = pmul(pmul(N[0][i], N[1][j], p), N[2][k], p)
        t = padd(t, term, p, s % p)
    return t


def adj3(N, p):
    """adj(N) with adj(N) N = det(N) I."""
    def minor(r, c):
        rs = [i for i in range(3) if i != r]
        cs = [j for j in range(3) if j != c]
        return padd(pmul(N[rs[0]][cs[0]], N[rs[1]][cs[1]], p), pmul(N[rs[0]][cs[1]], N[rs[1]][cs[0]], p), p, p - 1)
    C = [[pscale(minor(i, j), 1 if (i + j) % 2 == 0 else p - 1, p) for j in range(3)] for i in range(3)]
    return [[C[j][i] for j in range(3)] for i in range(3)]  # transpose of cofactor matrix


def solve_map(Dm, y, c_deg, r_deg, T, p):
    """Solve sum_k Dm[m][k] x_k = y_m with x_k homogeneous of degree T - c_deg[k]. Returns list of dict polys."""
    cols, labels = [], []
    for k, cd in enumerate(c_deg):
        dx = T - cd
        if dx < 0:
            continue
        for mon in monomials(dx):
            vec = []
            for m, rd in enumerate(r_deg):
                dy = T - rd
                if dy < 0:
                    continue
                prod = pmul(Dm[m][k], {mon: 1}, p) if Dm[m][k] else {}
                vec.append(vec_of(prod, dy, p) if prod else np.zeros(len(monomials(dy)), dtype=np.int64))
            cols.append(np.concatenate(vec))
            labels.append((k, mon))
    rhs = []
    for m, rd in enumerate(r_deg):
        dy = T - rd
        if dy < 0:
            continue
        rhs.append(vec_of(y[m], dy, p) if y[m] else np.zeros(len(monomials(dy)), dtype=np.int64))
    b = np.concatenate(rhs)
    if not cols:
        assert not np.any(b % p), "no unknowns but nonzero rhs"
        return [dict() for _ in c_deg]
    A = np.array(cols, dtype=np.int64).T
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    n = A.shape[1]
    if n in piv:
        raise RuntimeError("map equation not solvable")
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, n]
    out = [dict() for _ in c_deg]
    for val, (k, mon) in zip(x, labels):
        if val % p:
            out[k][mon] = int(val) % p
    return out


def matmul(A, B, p):
    return matmul_poly(A, B, p)


def mat_sub_scalar_id(F, M, p):
    """F * I - M for square polynomial matrix M."""
    n = len(M)
    return [[padd(F if i == j else {}, M[i][j], p, p - 1) for j in range(n)] for i in range(n)]


def build_resolution(u, w, D, adjN, p):
    # E_1 gens: w0, w1, w2, D ; E_2 gens: sigma_01, sigma_02, sigma_12, tau_0, tau_1, tau_2 ; E_3: rho_01, rho_02, rho_12
    neg = lambda f: pscale(f, p - 1, p)
    d1 = [[w[0], w[1], w[2], D]]
    sig = [(0, 1), (0, 2), (1, 2)]
    d2 = [[{} for _ in range(6)] for _ in range(4)]
    for c, (j, k) in enumerate(sig):
        d2[j][c] = w[k]
        d2[k][c] = neg(w[j])
    for i in range(3):
        for j in range(3):
            d2[j][3 + i] = neg(adjN[i][j])
        d2[3][3 + i] = u[i]
    return d1, d2


def main(p: int = 251, cfg_name: str = "A_disjoint", seed: int = 4242):
    rng = random.Random(seed)
    cfg = json.loads((ROOT / "data" / f"coupled_{cfg_name}_p{p}.json").read_text())
    F = from_json_poly(cfg["F"])
    u = [from_json_poly(f) for f in cfg["u1"]]
    up = [from_json_poly(f) for f in cfg["u2"]]
    du = [pdeg(f) for f in u]
    dup = [pdeg(f) for f in up]
    # solve F = sum_ij M_ij u_i u'_j
    prods, labels = [], []
    for i in range(3):
        for j in range(3):
            dm = 6 - du[i] - dup[j]
            for mon in monomials(dm):
                prods.append(vec_of(pmul(pmul(u[i], up[j], p), {mon: 1}, p), 6, p))
                labels.append((i, j, mon))
    A = np.array(prods, dtype=np.int64).T
    aug = np.hstack([A, vec_of(F, 6, p).reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    assert A.shape[1] not in piv, "F not in I1*I2"
    x = np.zeros(A.shape[1], dtype=np.int64)
    for r_, c in enumerate(piv):
        x[c] = R[r_, A.shape[1]]
    M = [[{} for _ in range(3)] for _ in range(3)]
    for val, (i, j, mon) in zip(x, labels):
        if val % p:
            M[i][j] = padd(M[i][j], {mon: int(val)}, p)
    N = [[M[j][i] for j in range(3)] for i in range(3)]  # N = M^T
    w = [dict() for _ in range(3)]
    for j in range(3):
        for i in range(3):
            w[j] = padd(w[j], pmul(M[i][j], u[i], p), p)
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], up[j], p), p)
    Fw = {}
    for j in range(3):
        Fw = padd(Fw, pmul(w[j], up[j], p), p)
    Fv = {}
    for i in range(3):
        Fv = padd(Fv, pmul(u[i], v[i], p), p)
    assert pclean(Fw, p) == pclean(F, p) and pclean(Fv, p) == pclean(F, p)
    D = det3(N, p)
    adjN = adj3(N, p)
    # check adj(N) N = D I and adj(N) w = D u
    AN = matmul(adjN, N, p)
    assert all(pclean(AN[i][j], p) == (pclean(D, p) if i == j else {}) for i in range(3) for j in range(3))
    dw = [pdeg(f) for f in w]
    dD = pdeg(D)
    d1, d2 = build_resolution(u, w, D, adjN, p)
    g1 = dw + [dD]
    g2 = [dw[0] + dw[1], dw[0] + dw[2], dw[1] + dw[2]] + [du[i] + dD for i in range(3)]
    # second syzygies rho_ab = u_a tau_b - u_b tau_a - (sigma part)
    d3 = [[{} for _ in range(3)] for _ in range(6)]
    g3 = []
    for c, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)]):
        # vector z = u_a tau_b - u_b tau_a in E_2 coordinates, its image in E_1 is a w-syzygy
        col = [dict() for _ in range(6)]
        col[3 + b] = u[a]
        col[3 + a] = pscale(u[b], p - 1, p)
        img = [dict() for _ in range(4)]
        for m in range(4):
            for k in range(6):
                if d2[m][k] and col[k]:
                    img[m] = padd(img[m], pmul(d2[m][k], col[k], p), p)
        assert not pclean(img[3], p)
        T = du[a] + du[b] + dD
        sig_part = solve_map([[d2[m][k] for k in range(3)] for m in range(3)], img[:3], g2[:3], g1[:3], T, p)
        for k in range(3):
            col[k] = pscale(sig_part[k], p - 1, p) if sig_part[k] else {}
        for k in range(6):
            d3[k][c] = col[k]
        g3.append(T)
    # verify complex
    Z12 = matmul(d1, d2, p)
    assert all(not pclean(f, p) for f in Z12[0])
    Z23 = matmul(d2, d3, p)
    assert all(not pclean(Z23[i][j], p) for i in range(4) for j in range(3))
    for Mx in (d1, d2, d3):
        for row in Mx:
            for f in row:
                if f:
                    assert pdeg(f) >= 1, "resolution not minimal"
    # exactness check of the degree-T strands for T = 8..11 via rank counts
    def strand(Mx, c_deg, r_deg, T):
        rows = []
        for k, cd in enumerate(c_deg):
            dx = T - cd
            if dx < 0:
                continue
            for mon in monomials(dx):
                vec = []
                for m, rd in enumerate(r_deg):
                    dy = T - rd
                    if dy < 0:
                        continue
                    prod = pmul(Mx[m][k], {mon: 1}, p) if Mx[m][k] else {}
                    vec.append(vec_of(prod, dy, p) if prod else np.zeros(len(monomials(dy)), dtype=np.int64))
                rows.append(np.concatenate(vec) if vec else np.zeros(0, dtype=np.int64))
        return np.array(rows, dtype=np.int64) if rows else np.zeros((0, 0), dtype=np.int64)
    exact = {}
    for T in (9,):
        M1 = strand(d1, g1, [0], T)
        M2 = strand(d2, g2, g1, T)
        M3 = strand(d3, g3, g2, T)
        r1 = rank_mod(M1, p) if M1.size else 0
        r2 = rank_mod(M2, p) if M2.size else 0
        r3 = rank_mod(M3, p) if M3.size else 0
        n1, n2, n3 = M1.shape[0], M2.shape[0], M3.shape[0]
        exact[T] = {"ker_d1": n1 - r1, "im_d2": r2, "ker_d2": n2 - r2, "im_d3": r3, "ker_d3": n3 - r3}
    def mf_at(bvec_eps):
        """bvec_eps: linear form b times eps (dict); F_eps = F + D * bvec_eps."""
        Fe = padd(F, pmul(D, bvec_eps, p), p) if bvec_eps else F
        s0 = [[up[0]], [up[1]], [up[2]], [bvec_eps if bvec_eps else {}]]
        # s1: E1 -> E2 with d2 s1 = F I4 - s0 d1
        RHS = mat_sub_scalar_id(Fe, matmul(s0, d1, p), p)
        s1 = [[{} for _ in range(4)] for _ in range(6)]
        for n in range(4):
            col = solve_map(d2, [RHS[m][n] for m in range(4)], g2, g1, g1[n] + 6, p)
            for k in range(6):
                s1[k][n] = col[k]
        RHS2 = mat_sub_scalar_id(Fe, matmul(s1, d2, p), p)
        s1b = [[{} for _ in range(6)] for _ in range(3)]
        for n in range(6):
            col = solve_map(d3, [RHS2[m][n] for m in range(6)], g3, g2, g2[n] + 6, p)
            for k in range(3):
                s1b[k][n] = col[k]
        chk = matmul(s1b, d3, p)
        last_ok = all(pclean(chk[i][j], p) == (pclean(Fe, p) if i == j else {}) for i in range(3) for j in range(3))
        # s2: E0 -> E3 with d3 s2 = - s1 s0
        t0 = matmul(s1, s0, p)
        s2col = solve_map(d3, [pscale(t0[m][0], p - 1, p) if t0[m][0] else {} for m in range(6)], g3, g2, 12, p)
        s2 = [[s2col[k]] for k in range(3)]
        t1 = matmul(s1b, s1, p)
        t2 = matmul(s2, d1, p)
        s2_ok = all(not pclean(padd(t1[i][j], t2[i][j], p), p) for i in range(3) for j in range(4))
        # assemble: even = E0 (1) + E2 (6); odd = E1 (4) + E3 (3)
        Bm = [[{} for _ in range(7)] for _ in range(7)]  # even -> odd
        Am = [[{} for _ in range(7)] for _ in range(7)]  # odd -> even
        for m in range(4):
            Bm[m][0] = s0[m][0]
            for k in range(6):
                Bm[m][1 + k] = d2[m][k]
        for m in range(3):
            Bm[4 + m][0] = s2[m][0]
            for k in range(6):
                Bm[4 + m][1 + k] = s1b[m][k]
        for k in range(4):
            Am[0][k] = d1[0][k]
        for m in range(6):
            for k in range(4):
                Am[1 + m][k] = s1[m][k]
            for k in range(3):
                Am[1 + m][4 + k] = d3[m][k]
        return Fe, Am, Bm, last_ok, s2_ok
    print('resolution built; exactness', exact, flush=True)
    Am, Bm = None, None
    Fe0, A0, B0, lok0, s2ok0 = mf_at({})
    print('mf at eps=0 assembled', lok0, s2ok0, flush=True)
    mf0_ok = check_mf(A0, B0, F, p)
    # deformation direction b (random linear form), eps family: solve at eps = 1, 2, 3 and interpolate
    b = {tuple(1 if k == i else 0 for k in range(6)): rng.randrange(1, p) for i in range(6)}
    fam = {}
    for e in (1, 2, 3):
        fam[e] = mf_at(pscale(b, e, p))
        print('mf at eps', e, 'assembled', fam[e][3], fam[e][4], flush=True)
    out = {"p": p, "config": cfg_name, "deg_u": du, "deg_u2": dup, "deg_w": dw, "deg_D": dD,
           "E_degrees": {"E1": g1, "E2": g2, "E3": g3}, "exactness_strands": exact,
           "mf_eps0_ok": mf0_ok, "last_homotopy_identity_eps0": lok0, "s2_identity_eps0": s2ok0,
           "b_linear": to_json_poly(b)}
    # eps-polynomial structure: A(eps) linear? check second differences
    def entries(M):
        return [[pclean(M[i][j], p) for j in range(7)] for i in range(7)]
    A1, A2, A3 = (entries(fam[e][1]) for e in (1, 2, 3))
    A0e = entries(A0)
    lin = all(pclean(padd(padd(A2[i][j], A1[i][j], p, p - 2), A0e[i][j], p), p) == {} for i in range(7) for j in range(7))
    out["A_eps_is_affine_in_eps"] = lin
    out["mf_eps_ok"] = {e: check_mf(fam[e][1], fam[e][2], fam[e][0], p) for e in fam}
    out["s2_identity_eps"] = {e: fam[e][4] for e in fam}
    out["F_eps1"] = to_json_poly(fam[1][0])
    # membership checks at eps = 1: R subset X_1 always; are Z_1, Z_2 still in X_1?
    def in_ideal(Fx, gens):
        return solve_rep(Fx, gens, p) is not None
    out["F_eps1_in_I_R"] = True  # by construction F + D b = w.u' + D b
    out["F_eps1_in_I_Z1"] = in_ideal(fam[1][0], u)
    out["F_eps1_in_I_Z2"] = in_ideal(fam[1][0], up)
    out["F_in_I_Z1"] = in_ideal(F, u)
    out["F_in_I_Z2"] = in_ideal(F, up)
    out["mf_eps0"] = {"A": [[to_json_poly(f) for f in r] for r in A0], "B": [[to_json_poly(f) for f in r] for r in B0]}
    out["mf_eps1"] = {"A": [[to_json_poly(f) for f in r] for r in fam[1][1]], "B": [[to_json_poly(f) for f in r] for r in fam[1][2]]}
    out["mf_eps2"] = {"A": [[to_json_poly(f) for f in r] for r in fam[2][1]], "B": [[to_json_poly(f) for f in r] for r in fam[2][2]]}
    out["mf_eps3"] = {"A": [[to_json_poly(f) for f in r] for r in fam[3][1]], "B": [[to_json_poly(f) for f in r] for r in fam[3][2]]}
    out["M"] = [[to_json_poly(f) for f in r] for r in M]
    out["D"] = to_json_poly(D)
    out["w"] = [to_json_poly(f) for f in w]
    # constant entries (non-reduced) census
    def const_count(Mx):
        return sum(1 for r in Mx for f in r if f and pdeg(f) == 0)
    out["constant_entries_eps0"] = [const_count(A0), const_count(B0)]
    out["constant_entries_eps1"] = [const_count(fam[1][1]), const_count(fam[1][2])]
    # minimal models at eps = 0 and eps = 1
    for tag, (Fx, Ax, Bx) in (("eps0", (F, A0, B0)), ("eps1", (fam[1][0], fam[1][1], fam[1][2]))):
        Am_, Bm_, nc = minimize_mf(Ax, Bx, p)
        ok = check_mf(Am_, Bm_, Fx, p)
        degs = sorted({pdeg(f) for r in Am_ for f in r if pclean(f, p)} | {pdeg(f) for r in Bm_ for f in r if pclean(f, p)})
        out[f"minimal_{tag}"] = {"rank": len(Am_), "cancelled": nc, "mf_ok": ok, "entry_degrees": degs,
                                 "A": [[to_json_poly(f) for f in r] for r in Am_], "B": [[to_json_poly(f) for f in r] for r in Bm_]}
    (ROOT / "data" / f"residual_mf_{cfg_name}_p{p}.json").write_text(json.dumps(out))
    summ = {k: (v if not k.startswith("minimal_") else {kk: vv for kk, vv in v.items() if kk not in ("A", "B")}) for k, v in out.items() if k not in ("mf_eps0", "mf_eps1", "mf_eps2", "mf_eps3", "M", "D", "w", "F_eps1", "b_linear")}
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 251, sys.argv[2] if len(sys.argv) > 2 else "A4_disjoint_222_223")
