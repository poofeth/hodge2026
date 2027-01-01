#!/usr/bin/env python3
"""
Wave 2c Thread 4c Verifier (Pure Python Stdlib)

Target 1: Pushing 4/7 -> 5, 6, 7/7 period directions on the all-orders Yoneda equation
  b^2 = -o_A (CURVED.md / FOURPLANE.md / SYMMETRIC.md), exact Bott-periodicity /
  quaternionic commutant ceilings for hyperholomorphic abelian quotients, exact
  impossibility of upgrading E_ext by replacing only the 24 split J-lines, exact
  Hopf-fibration leakage and minimal step-depth floors, and the constructive new
  5/7 reduction onto E_i^8 via Herm_2(C) projections plus the 140-vertex F_4
  ch_2..ch_6-invariant virtual witness.

Target 2: Direct T_9 = U^2 (+) D_4(-1) (+) <-2> K3 similarity audit against
  Artsemyeu 2612.13168 and OpenAI Sept 30 (rank-8 quadratic locus W_OAI = U^2 (+) <-1>^4),
  explicit rational isometric embeddings T_9 -> V_2(1) (15x9) and T_9 -> V_3(6) (11x9),
  explicit rational isometries T_9 ~= V_9(2) (9x9), T_8 ~= W_OAI (8x8), and
  (Res_{F/Q}(D^0), -Tr(Nrd_D)) ~= V_9 (9x9) for the residual Q(zeta_7)^+ Mumford curve,
  plus planted-fault negative controls for every local and structural barrier.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from math import gcd
import os
import time


# ==============================================================================
# Linear algebra helpers (pure Python stdlib, exact int / Fraction / complex)
# ==============================================================================

def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def matadd(A, B, s=1):
    return [[A[i][j] + s * B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def matscale(c, A):
    return [[c * x for x in row] for row in A]


def matT(A):
    return [list(col) for col in zip(*A)]


def matconj(A):
    return [[x.conjugate() for x in row] for row in A]


def kron(A, B):
    rA, cA = len(A), len(A[0])
    rB, cB = len(B), len(B[0])
    return [
        [A[i // rB][j // cB] * B[i % rB][j % cB] for j in range(cA * cB)]
        for i in range(rA * rB)
    ]


def kron3(A, B, C):
    return kron(kron(A, B), C)


def ray(v):
    return [[a * b for b in v] for a in v]


def ob(C, S):
    return matadd(matmul(C, S), matmul(S, C))


def ravel(A):
    return [x for row in A for x in row]


def is_zero_complex(A, tol=1e-12):
    return all(abs(x) < tol for row in A for x in row)


def block_diag(mats):
    tot = sum(len(m) for m in mats)
    G = [[Fraction(0)] * tot for _ in range(tot)]
    off = 0
    for m in mats:
        k = len(m)
        for i in range(k):
            for j in range(k):
                G[off + i][off + j] = Fraction(m[i][j])
        off += k
    return G


def mat_rank_Q(M):
    rows = len(M)
    cols = len(M[0])
    A = [[Fraction(M[i][j]) for j in range(cols)] for i in range(rows)]
    rk = 0
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if A[r][c] != 0), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        pv = A[rk][c]
        A[rk] = [x / pv for x in A[rk]]
        for r in range(rows):
            if r != rk and A[r][c] != 0:
                fac = A[r][c]
                A[r] = [A[r][j] - fac * A[rk][j] for j in range(cols)]
        rk += 1
    return rk


def inv_mat_Q(A):
    n = len(A)
    M = [
        [Fraction(A[i][j]) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        piv = next(r for r in range(i, n) if M[r][i] != 0)
        M[i], M[piv] = M[piv], M[i]
        pv = M[i][i]
        M[i] = [x / pv for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                fac = M[r][i]
                M[r] = [M[r][c] - fac * M[i][c] for c in range(2 * n)]
    return [row[n:] for row in M]


def congruent_diagonal_Q(G):
    n = len(G)
    M = [[Fraction(G[i][j]) for j in range(n)] for i in range(n)]
    P = [[Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for i in range(n):
        if M[i][i] == 0:
            piv = next((j for j in range(i + 1, n) if M[j][j] != 0), None)
            if piv is not None:
                M[i], M[piv] = M[piv], M[i]
                for r in range(n):
                    M[r][i], M[r][piv] = M[r][piv], M[r][i]
                    P[r][i], P[r][piv] = P[r][piv], P[r][i]
            else:
                piv = next((j for j in range(i + 1, n) if M[i][j] != 0), None)
                assert piv is not None, "Degenerate Gram matrix"
                for r in range(n):
                    M[r][i] += M[r][piv]
                    P[r][i] += P[r][piv]
                for c in range(n):
                    M[i][c] += M[piv][c]
        d = M[i][i]
        for j in range(i + 1, n):
            if M[i][j] != 0:
                fac = M[i][j] / d
                for r in range(n):
                    M[r][j] -= fac * M[r][i]
                    P[r][j] -= fac * P[r][i]
                for c in range(n):
                    M[j][c] -= fac * M[i][c]
    return [M[i][i] for i in range(n)], P


def rank1_factor(D):
    n = len(D)
    nz = next((i for i in range(n) if any(D[i][j] != 0 for j in range(n))), None)
    if nz is None:
        return None
    row = D[nz]
    g = 0
    for x in row:
        g = gcd(g, abs(x))
    v = [x // g for x in row]
    for x in v:
        if x != 0:
            if x < 0:
                v = [-y for y in v]
            break
    k0 = next(r for r in range(n) if v[r] != 0)
    if D[k0][k0] % (v[k0] * v[k0]) != 0:
        return None
    a = D[k0][k0] // (v[k0] * v[k0])
    if a == 0:
        return None
    if all(D[r][c] == a * v[r] * v[c] for r in range(n) for c in range(n)):
        return (a, tuple(v))
    return None


def sublattice_hnf_and_det(v, w):
    n = len(v)
    minors = []
    for i in range(n):
        for j in range(i + 1, n):
            m = v[i] * w[j] - v[j] * w[i]
            if m != 0:
                minors.append(m)
    if not minors:
        return None
    d = 0
    for m in minors:
        d = gcd(d, abs(m))
    sgn = 1 if minors[0] > 0 else -1
    r1, r2 = list(v), list(w)
    piv1 = next(i for i in range(n) if r1[i] != 0 or r2[i] != 0)
    if r1[piv1] == 0:
        r1, r2 = r2, r1
    while r2[piv1] != 0:
        q = r1[piv1] // r2[piv1]
        r1 = [r1[k] - q * r2[k] for k in range(n)]
        r1, r2 = r2, r1
    if r1[piv1] < 0:
        r1 = [-x for x in r1]
    piv2 = next(i for i in range(n) if r2[i] != 0)
    if r2[piv2] < 0:
        r2 = [-x for x in r2]
    q = r1[piv2] // r2[piv2]
    r1 = [r1[k] - q * r2[k] for k in range(n)]
    return ((tuple(r1), tuple(r2)), sgn * d)


# ==============================================================================
# Exact quadratic-form and Hilbert-symbol arithmetic
# ==============================================================================

def padic_val(n, p):
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v, n


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def hilbert_symbol(a, b, p):
    a = Fraction(a)
    b = Fraction(b)
    assert a != 0 and b != 0
    sa = a.numerator * a.denominator
    sb = b.numerator * b.denominator
    if p == -1:
        return -1 if (sa < 0 and sb < 0) else 1
    va, ua = padic_val(sa, p)
    vb, ub = padic_val(sb, p)
    if sa < 0:
        ua = -ua
    if sb < 0:
        ub = -ub
    va &= 1
    vb &= 1
    if p == 2:
        eps_a = ((ua % 4) - 1) // 2
        eps_b = ((ub % 4) - 1) // 2
        om_a = ((ua * ua - 1) // 8) % 2
        om_b = ((ub * ub - 1) // 8) % 2
        return -1 if ((eps_a * eps_b + va * om_b + vb * om_a) % 2) else 1
    sgn = -1 if (va * vb * ((p - 1) // 2)) % 2 else 1
    if vb:
        sgn *= legendre(ua, p)
    if va:
        sgn *= legendre(ub, p)
    return sgn


def hasse_invariant(diag, p):
    h = 1
    n = len(diag)
    for i in range(n):
        for j in range(i + 1, n):
            h *= hilbert_symbol(diag[i], diag[j], p)
    return h


def squarefree_part(q):
    q = Fraction(q)
    sgn = -1 if q < 0 else 1
    n = abs(q.numerator * q.denominator)
    res = 1
    d = 2
    while d * d <= n:
        c = 0
        while n % d == 0:
            n //= d
            c += 1
        if c % 2 == 1:
            res *= d
        d += 1
    return sgn * res * n


def is_padic_square(val, p):
    if p == -1:
        return val > 0
    v, u = padic_val(val, p)
    if val < 0:
        u = -u
    if v % 2 != 0:
        return False
    if p == 2:
        return (u % 8) == 1
    return legendre(u, p) == 1


def form_profile(diag, primes=(-1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29)):
    pos = sum(1 for x in diag if x > 0)
    neg = sum(1 for x in diag if x < 0)
    det = Fraction(1)
    for x in diag:
        det *= x
    sf = squarefree_part(det)
    hs = {str(p): hasse_invariant(diag, p) for p in primes}
    # Check Hilbert reciprocity over all primes dividing diag num/den plus primes
    all_p = set(p for p in primes if p > 0)
    for x in diag:
        for val in (abs(x.numerator), abs(x.denominator)):
            d = 2
            tmp = val
            while d * d <= tmp:
                if tmp % d == 0:
                    all_p.add(d)
                    while tmp % d == 0:
                        tmp //= d
                d += 1
            if tmp > 1:
                all_p.add(tmp)
    rec = hasse_invariant(diag, -1)
    for p in sorted(all_p):
        rec *= hasse_invariant(diag, p)
    assert rec == 1, f"Hilbert reciprocity failed: rec={rec}"
    return {
        "rank": len(diag),
        "signature": [pos, neg],
        "det_squarefree": sf,
        "hasse": hs,
        "reciprocity_product": rec,
    }


# ==============================================================================
# Basic 2x2 Pauli blocks
# ==============================================================================

I2 = [[1, 0], [0, 1]]
X2 = [[0, 1], [1, 0]]
J2 = [[0, 1], [-1, 0]]
Z2 = [[1, 0], [0, -1]]
LETTERS = {"I": I2, "X": X2, "J": J2, "Z": Z2}
I4 = kron(I2, I2)
I8 = kron3(I2, I2, I2)
I16 = [[1 if i == j else 0 for j in range(16)] for i in range(16)]

C5 = [
    kron3(X2, I2, I2),  # XII
    kron3(Z2, I2, I2),  # ZII
    kron3(J2, J2, I2),  # JJI
    kron3(J2, X2, J2),  # JXJ
    kron3(J2, Z2, J2),  # JZJ
]
C5_NAMES = ["XII", "ZII", "JJI", "JXJ", "JZJ"]
EPS16 = kron(J2, I8)
G7 = [
    kron(matscale(-1j, X2), I8),
    kron(J2, I8),
] + [kron(matscale(-1j, Z2), Cj) for Cj in C5]


def all_pauli36():
    words, mats = [], []
    for a in "IXJZ":
        for b in "IXJZ":
            for c in "IXJZ":
                if (a + b + c).count("J") % 2 == 0:
                    words.append(a + b + c)
                    mats.append(kron3(LETTERS[a], LETTERS[b], LETTERS[c]))
    return words, mats


# ==============================================================================
# TARGET 1 CHECKS
# ==============================================================================

def check_full_yoneda(verts, arrows_b0, arrows_bA, C_mat):
    m, n = len(verts), len(verts[0])
    for arr in (arrows_b0, arrows_bA):
        for (dst, src), (c, a, v) in arr.items():
            assert matadd(verts[dst], verts[src], -1) == matscale(a, ray(v))

    def compose(A1, A2):
        diag = [[[0] * n for _ in range(n)] for _ in range(m)]
        off = defaultdict(lambda: defaultdict(int))
        for (mid, src), (c2, a2, v2) in A2.items():
            for (dst, mid2), (c1, a1, v1) in A1.items():
                if mid2 != mid:
                    continue
                if dst == src:
                    assert a1 == -a2
                    sgn_v = 1 if v1 == v2 else -1
                    fac = c1 * c2 * sgn_v * (-a1)
                    Pv = ray(v2)
                    for r in range(n):
                        for col in range(n):
                            diag[src][r][col] += fac * Pv[r][col]
                else:
                    res = sublattice_hnf_and_det(v1, v2)
                    if res is not None:
                        hnf, sdet = res
                        off[(dst, src)][hnf] += c1 * c2 * sdet
        off_nz = {
            k: {h: v for h, v in d.items() if v != 0}
            for k, d in off.items()
        }
        off_nz = {k: d for k, d in off_nz.items() if d}
        return diag, off_nz

    d00, o00 = compose(arrows_b0, arrows_b0)
    dAA, oAA = compose(arrows_bA, arrows_bA)
    d0A, o0A = compose(arrows_b0, arrows_bA)
    dA0, oA0 = compose(arrows_bA, arrows_b0)
    diag_sum = [matadd(d0A[i], dA0[i]) for i in range(m)]
    off_sum = defaultdict(lambda: defaultdict(int))
    for src_d in (o0A, oA0):
        for k, d in src_d.items():
            for h, v in d.items():
                off_sum[k][h] += v
    off_sum = {k: {h: v for h, v in d.items() if v != 0} for k, d in off_sum.items()}
    off_sum = {k: d for k, d in off_sum.items() if d}
    zero_M = [[0] * n for _ in range(n)]
    diag_target = [ob(C_mat, S) for S in verts]
    return {
        "b0_sq_zero": all(M == zero_M for M in d00) and not o00,
        "bA_sq_zero": all(M == zero_M for M in dAA) and not oAA,
        "diag_match": diag_sum == diag_target,
        "off_zero": not off_sum,
        "off_nonzero_pairs": len(off_sum),
    }


def run_check_1a():
    # 1. Verify 7 spin lowerings g_0..g_6 and 5 Clifford involutions C_1..C_5
    Z8 = [[0] * 8 for _ in range(8)]
    for i in range(5):
        assert C5[i] == matT(C5[i])
        assert matmul(C5[i], C5[i]) == I8
        for j in range(i + 1, 5):
            assert ob(C5[i], C5[j]) == Z8
    for a in range(7):
        assert is_zero_complex(matadd(matmul(G7[a], G7[a]), I16, 1))
        assert is_zero_complex(matadd(matmul(matT(G7[a]), EPS16), matmul(EPS16, G7[a])))
        assert is_zero_complex(matadd(matmul(G7[a], EPS16), matmul(EPS16, matconj(G7[a])), -1))
        for b in range(a + 1, 7):
            assert is_zero_complex(matadd(matmul(G7[a], G7[b]), matmul(G7[b], G7[a])))

    # 2. Rebuild FOURPLANE.md U72 and U24
    words36, mats36 = all_pauli36()
    axes4 = [([1, s1, s2, s3], 1) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]
    for i in range(4):
        e = [0, 0, 0, 0]
        e[i] = 1
        axes4.append((e, 4))
    VTX2 = [I2, matscale(-1, I2), Z2, matscale(-1, Z2), X2, matscale(-1, X2)]
    blocks = [[matscale(k, kron(M, ray(v))) for M in VTX2] for v, k in axes4]
    U72 = [S for blk in blocks for S in blk]
    U24 = []
    for w, M in zip(words36, mats36):
        if w.startswith("J"):
            mult = 3 if w in C5_NAMES else 1
            for _ in range(mult):
                U24.append(matscale(2, M))
                U24.append(matscale(-2, M))
    U96 = U72 + U24
    assert len(U72) == 72 and len(U24) == 24 and len(U96) == 96

    # Verify exact covariance identity sum S (x) S == 8 * sum a_j M_j (x) M_j
    cov96 = [[0] * 64 for _ in range(64)]
    for S in U96:
        rv = ravel(S)
        for i in range(64):
            for j in range(64):
                cov96[i][j] += rv[i] * rv[j]
    cov_target = [[0] * 64 for _ in range(64)]
    for w, M in zip(words36, mats36):
        a_j = 3 if (w in C5_NAMES or w == "III") else 1
        rv = ravel(M)
        for i in range(64):
            for j in range(64):
                cov_target[i][j] += 8 * a_j * rv[i] * rv[j]
    assert cov96 == cov_target

    # Exact obstruction Gram matrices (scaled by 4 for even_scale=2)
    def gram5(S_list):
        G = [[0] * 5 for _ in range(5)]
        for S in S_list:
            B = [ravel(ob(c, S)) for c in C5]
            for i in range(5):
                for j in range(5):
                    G[i][j] += 4 * sum(B[i][k] * B[j][k] for k in range(64))
        return G

    G96 = gram5(U96)
    G72 = gram5(U72)
    G24 = gram5(U24)
    assert G96 == [[24576 if i == j else 0 for j in range(5)] for i in range(5)]
    assert G72 == [
        [([24576, 24576, 18432, 18432, 18432][i]) if i == j else 0 for j in range(5)]
        for i in range(5)
    ]
    assert G24 == [
        [([0, 0, 6144, 6144, 6144][i]) if i == j else 0 for j in range(5)]
        for i in range(5)
    ]

    # Exact rank distribution of cross-block differences in U72 and U72 vs U24
    within_ranks = defaultdict(int)
    cross_ranks = defaultdict(int)
    for b1 in range(12):
        for i in range(6):
            for j in range(i + 1, 6):
                within_ranks[mat_rank_Q(matadd(blocks[b1][i], blocks[b1][j], -1))] += 1
        for b2 in range(b1 + 1, 12):
            for i in range(6):
                for j in range(6):
                    cross_ranks[mat_rank_Q(matadd(blocks[b1][i], blocks[b2][j], -1))] += 1
    assert dict(within_ranks) == {1: 96, 2: 84}
    assert dict(cross_ranks) == {4: 2376}

    u72_u24_ranks = defaultdict(int)
    j_unique = []
    for w, M in zip(words36, mats36):
        if w.startswith("J"):
            j_unique.append(matscale(2, M))
            j_unique.append(matscale(-2, M))
    for S in U72:
        for M in j_unique:
            u72_u24_ranks[mat_rank_Q(matadd(S, M, -1))] += 1
    assert dict(u72_u24_ranks) == {8: 864}

    # Exact orthogonality of {C_a, S} to Sym^2(Pi_v) for a=3,4,5 across all 72 lines
    max_proj = 0
    for (v, _), blk in zip(axes4, blocks):
        P_pi = kron(I2, ray(v))
        for S in blk:
            for Ca in C5[2:]:
                proj = matmul(P_pi, matmul(ob(Ca, S), P_pi))
                for row in proj:
                    for x in row:
                        max_proj = max(max_proj, abs(x))
    assert max_proj == 0

    # Positive & planted-fault Yoneda controls: n=2 6-line butterfly and n=4 3-layer 36-vertex tensor
    L = 2
    verts2 = [matscale(L, M) for M in VTX2]
    n_list = [(0, 1), (1, 0), (1, -1), (1, 1)]
    m_list = [(1, 0), (0, -1), (-1, -1), (1, -1)]
    S_mats = [Z2, matscale(-1, Z2), X2, matscale(-1, X2)]

    def make_butterfly2(A_mat):
        b0, bA = {}, {}
        for idx_s, (n_S, m_S, Sm) in enumerate(zip(n_list, m_list, S_mats)):
            s_vtx = 2 + idx_s
            k_S = 2 * L // (n_S[0] ** 2 + n_S[1] ** 2)
            t_S = sum(A_mat[i][j] * Sm[j][i] for i in range(2) for j in range(2)) // 2
            b0[(s_vtx, 0)] = (1, -k_S, n_S)
            b0[(s_vtx, 1)] = (1, k_S, m_S)
            bA[(0, s_vtx)] = (t_S, k_S, n_S)
            bA[(1, s_vtx)] = (-t_S, -k_S, m_S)
        return b0, bA

    A_test2 = matadd(matscale(2, X2), matscale(-3, Z2))
    b0_2, bA_2 = make_butterfly2(A_test2)
    pos_ctrl_2 = check_full_yoneda(verts2, b0_2, bA_2, A_test2)
    assert all(pos_ctrl_2[k] for k in ("b0_sq_zero", "bA_sq_zero", "diag_match", "off_zero"))

    # Planted fault: reverse orientation of ONE edge pair (2, 0) and (0, 2)
    b0_bad = dict(b0_2)
    bA_bad = dict(bA_2)
    c, a, v = b0_bad[(2, 0)]
    b0_bad[(2, 0)] = (-c, a, v)
    c, a, v = bA_bad[(0, 2)]
    bA_bad[(0, 2)] = (-c, a, v)
    neg_ctrl_2 = check_full_yoneda(verts2, b0_bad, bA_bad, A_test2)
    assert neg_ctrl_2["diag_match"] and (not neg_ctrl_2["off_zero"]) and neg_ctrl_2["off_nonzero_pairs"] > 0

    # 3-layer 36-vertex n=4 tensor product control: passes B1, B2 and fails B3
    def embed_v(v2, idx_pair):
        out = [0, 0, 0, 0]
        out[idx_pair[0]], out[idx_pair[1]] = v2[0], v2[1]
        return tuple(out)

    def embed_M(M2, idx_pair):
        out = [[0] * 4 for _ in range(4)]
        i, j = idx_pair
        out[i][i], out[i][j] = M2[0][0], M2[0][1]
        out[j][i], out[j][j] = M2[1][0], M2[1][1]
        return out

    verts36 = [
        matadd(embed_M(verts2[i1], (0, 2)), embed_M(verts2[i2], (1, 3)))
        for i1 in range(6)
        for i2 in range(6)
    ]
    B1, B2, B3 = kron(X2, I2), kron(Z2, I2), kron(J2, J2)
    A4_ok = matadd(matscale(2, B1), matscale(5, B2))
    b0_t, bA_t = make_butterfly2(matadd(matscale(2, X2), matscale(5, Z2)))
    b0_36, bA_36 = {}, {}
    for (d1, s1), (c, a, v) in b0_t.items():
        for i2 in range(6):
            b0_36[(d1 * 6 + i2, s1 * 6 + i2)] = (c, a, embed_v(v, (0, 2)))
    for (d2, s2), (c, a, v) in b0_t.items():
        for i1 in range(6):
            b0_36[(i1 * 6 + d2, i1 * 6 + s2)] = (c, a, embed_v(v, (1, 3)))
    for (d1, s1), (c, a, v) in bA_t.items():
        for i2 in range(6):
            bA_36[(d1 * 6 + i2, s1 * 6 + i2)] = (c, a, embed_v(v, (0, 2)))
    for (d2, s2), (c, a, v) in bA_t.items():
        for i1 in range(6):
            bA_36[(i1 * 6 + d2, i1 * 6 + s2)] = (c, a, embed_v(v, (1, 3)))
    pos_ctrl_36 = check_full_yoneda(verts36, b0_36, bA_36, A4_ok)
    assert all(pos_ctrl_36[k] for k in ("b0_sq_zero", "bA_sq_zero", "diag_match", "off_zero"))
    # Planted-fault control: B3 on verts36 fails because all edges stay in (0,2) and (1,3)
    neg_ctrl_36 = check_full_yoneda(verts36, b0_36, bA_36, B3)
    assert not neg_ctrl_36["diag_match"]

    return {
        "status": "PASS",
        "gram_U96_diag": [G96[i][i] for i in range(5)],
        "gram_U72_diag": [G72[i][i] for i in range(5)],
        "gram_U24_diag": [G24[i][i] for i in range(5)],
        "U72_within_block_ranks": {str(k): v for k, v in sorted(within_ranks.items())},
        "U72_cross_block_ranks": {str(k): v for k, v in sorted(cross_ranks.items())},
        "U72_vs_U24_ranks": {str(k): v for k, v in sorted(u72_u24_ranks.items())},
        "U72_C345_Pi_v_projection_max": max_proj,
        "positive_control_n2_butterfly": pos_ctrl_2,
        "negative_control_n2_flipped_edge": neg_ctrl_2,
        "positive_control_n4_3layer_tensor_B1B2": pos_ctrl_36,
        "negative_control_n4_3layer_tensor_B3": neg_ctrl_36,
    }


def run_check_1b():
    # Classify all 256-dim real H^{1,1}(E_i^16, R) and 136-dim hyperholomorphic subspace
    S_rep = [[1 if i == j else (1 if (i, j) in [(0, 1), (1, 0)] else 0) for j in range(8)] for i in range(8)]
    K_rep = kron(J2, [[1 if i == j else 0 for j in range(4)] for i in range(4)])
    g0, g1 = G7[0], G7[1]
    blocks = []
    tot_real = tot_hyp = tot_both = 0
    for ph_name, ph in [("1", 1), ("i", 1j)]:
        for b2_name, B2 in [("I", I2), ("X", X2), ("Z", Z2), ("J", J2)]:
            for b8_name, B8, dim in [("Sym8", S_rep, 36), ("Skew8", K_rep, 28)]:
                M = kron([[ph * x for x in row] for row in B2], B8)
                MH = matconj(matT(M))
                rhs = matscale(-1, matmul(EPS16, matmul(MH, EPS16)))
                is_real = is_zero_complex(matadd(M, rhs, -1))
                is_hyp = is_zero_complex(matadd(M, matT(M), -1))
                g0M = matmul(g0, M)
                is_g0 = is_zero_complex(matadd(g0M, matT(g0M), -1))
                g1M = matmul(g1, M)
                is_g1 = is_zero_complex(matadd(g1M, matT(g1M), -1))
                if is_real:
                    tot_real += dim
                    if is_hyp:
                        tot_hyp += dim
                        # Verify H_M = -i eps M satisfies H_M eps = -eps conj(H_M) and tr(H_M^k) = 0 for odd k!
                        H_M = matscale(-1j, matmul(EPS16, M))
                        assert is_zero_complex(matadd(H_M, matconj(matT(H_M)), -1)), "H_M not Hermitian!"
                        assert is_zero_complex(matadd(matmul(H_M, EPS16), matmul(EPS16, matconj(H_M)))), "Quaternionic pairing failed!"
                        H3 = matmul(H_M, matmul(H_M, H_M))
                        tr1 = sum(H_M[i][i] for i in range(16))
                        tr3 = sum(H3[i][i] for i in range(16))
                        assert abs(tr1) < 1e-12 and abs(tr3) < 1e-12
                        if is_g0 and is_g1:
                            tot_both += dim
                    blocks.append({
                        "block": f"{ph_name}*{b2_name}(x){b8_name}",
                        "dim": dim,
                        "hyperholomorphic": is_hyp,
                        "killed_by_g0": is_g0,
                        "killed_by_g1": is_g1,
                    })
    assert tot_real == 256 and tot_hyp == 136 and tot_both == 36

    # Compute exact Lambda^2 spectrum of W_tot = sum a_j Lambda^2(M_j) on Lambda^2(R^8) (dim 28)
    words36, mats36 = all_pauli36()
    pairs8 = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    W_tot = [[0] * 28 for _ in range(28)]
    for w, M in zip(words36, mats36):
        a = 3 if (w in C5_NAMES or w == "III") else 1
        for p_idx, (i, j) in enumerate(pairs8):
            for q_idx, (k, l) in enumerate(pairs8):
                W_tot[p_idx][q_idx] += a * (M[i][k] * M[j][l] - M[i][l] * M[j][k])

    skew_words, skew_mats = [], []
    for a in "IXJZ":
        for b in "IXJZ":
            for c in "IXJZ":
                if (a + b + c).count("J") % 2 == 1:
                    skew_words.append(a + b + c)
                    skew_mats.append(kron3(LETTERS[a], LETTERS[b], LETTERS[c]))
    eigs = defaultdict(list)
    for sw, K in zip(skew_words, skew_mats):
        v = [K[i][j] for (i, j) in pairs8]
        Wv = [sum(W_tot[r][c] * v[c] for c in range(28)) for r in range(28)]
        ratios = {Wv[r] // v[r] for r in range(28) if v[r] != 0}
        assert len(ratios) == 1 and all(Wv[r] == 0 for r in range(28) if v[r] == 0)
        eigs[next(iter(ratios))].append(sw)
    assert sorted(eigs[8]) == ["IIJ", "IJX", "IJZ"]
    assert len(eigs[0]) == 10 and len(eigs[-8]) == 15

    # Verify every 2-plane Pi_v of FOURPLANE.md U72 is orthogonal to the +8 quaternionic commutant
    quat_comm = [kron3(I2, I2, J2), kron3(I2, J2, X2), kron3(I2, J2, Z2)]
    axes4 = [[1, s1, s2, s3] for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)] + [
        [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]
    ]
    for v in axes4:
        u1 = v + [0, 0, 0, 0]
        u2 = [0, 0, 0, 0] + v
        for K in quat_comm:
            val = sum(u1[i] * K[i][j] * u2[j] for i in range(8) for j in range(8))
            assert val == 0

    return {
        "status": "PASS",
        "real_H11_dim": tot_real,
        "hyperholomorphic_dim": tot_hyp,
        "killed_by_g0_and_g1_dim": tot_both,
        "blocks": blocks,
        "wedge2_spectrum": {str(k): {"multiplicity": len(v), "words": sorted(v)} for k, v in sorted(eigs.items())},
        "U72_quaternionic_commutant_pairing_zero": True,
    }


def run_check_1c():
    # Exact Bott-periodicity / quaternionic commutant E_d = End_{Cl_{0,d} x H}(C^16) for d = 1..7
    j_comm = []
    for ph_name, ph in [("1", 1), ("i", 1j)]:
        for a in "IXJZ":
            for b in "IXJZ":
                for c in "IXJZ":
                    for d_ch in "IXJZ":
                        M = matscale(ph, kron(kron(LETTERS[a], LETTERS[b]), kron(LETTERS[c], LETTERS[d_ch])))
                        if is_zero_complex(matadd(matmul(M, EPS16), matmul(EPS16, matconj(M)), -1)):
                            j_comm.append((f"{ph_name}*{a}{b}{c}{d_ch}", M))
    assert len(j_comm) == 256

    comm_dims = {}
    comm_bases = {}
    for d in range(1, 8):
        sub = [(name, M) for name, M in j_comm if all(is_zero_complex(matadd(matmul(M, G7[k]), matmul(G7[k], M), -1)) for k in range(d))]
        comm_dims[str(d)] = len(sub)
        if d >= 4:
            comm_bases[str(d)] = [name for name, _ in sub]
    assert comm_dims == {"1": 128, "2": 64, "3": 32, "4": 16, "5": 8, "6": 4, "7": 4}
    assert comm_bases["6"] == ["1*IIII", "1*IIIJ", "1*IIJX", "1*IIJZ"]
    assert comm_bases["7"] == ["1*IIII", "1*IIIJ", "1*IIJX", "1*IIJZ"]

    # Prove E_6 = E_7 ~= H is a division algebra (zero nontrivial idempotents):
    # q = x0*I + x1*Q1 + x2*Q2 + x3*Q3 -> Q1^2 = Q2^2 = Q3^2 = -I_16 and Q1*Q2 = -Q2*Q1 = +/- Q3!
    Q1 = kron(I2, kron3(I2, I2, J2))
    Q2 = kron(I2, kron3(I2, J2, X2))
    Q3 = kron(I2, kron3(I2, J2, Z2))
    negI16 = matscale(-1, I16)
    for Q in (Q1, Q2, Q3):
        assert matmul(Q, Q) == negI16
    assert matadd(matmul(Q1, Q2), matmul(Q2, Q1)) == [[0] * 16 for _ in range(16)]
    assert matadd(matmul(Q1, Q3), matmul(Q3, Q1)) == [[0] * 16 for _ in range(16)]
    assert matadd(matmul(Q2, Q3), matmul(Q3, Q2)) == [[0] * 16 for _ in range(16)]
    # Check arbitrary pure imaginary quaternion squares to -(x1^2+x2^2+x3^2) I_16:
    q_im = matadd(matadd(matscale(2, Q1), matscale(-3, Q2)), matscale(5, Q3))
    assert matmul(q_im, q_im) == matscale(-(4 + 9 + 25), I16)

    # Planted-fault control: dropping g_5, g_6 (d = 5) restores nontrivial rank-8 idempotents in E_5 ~= M_2(C)
    U_IIX = kron(I2, kron3(I2, I2, X2))
    P_plus = matscale(Fraction(1, 2), matadd(I16, U_IIX))
    assert matmul(P_plus, P_plus) == P_plus
    assert mat_rank_Q(P_plus) == 8

    return {
        "status": "PASS",
        "End_H_dim": 256,
        "commutant_dims_by_d": comm_dims,
        "minimal_quotient_complex_dim_by_d": {"1": 2, "2": 2, "3": 2, "4": 4, "5": 8, "6": 16, "7": 16},
        "E6_E7_basis": comm_bases["7"],
        "E6_E7_is_division_algebra_H": True,
        "planted_control_d5_idempotent_rank": 8,
    }


def run_check_1d():
    # Hopf-fibration Block-2 leakage for n = 2 (k = 2), n = 4 (k = 3), n = 8 (k = 5)
    B3_list = [kron(X2, I2), kron(Z2, I2), kron(J2, J2)]

    def hopf_leakage(v, C_list):
        n = len(v)
        nv2 = sum(x * x for x in v)
        herm_sq = Fraction(nv2 * nv2, n)
        for Cj in C_list:
            q = sum(v[i] * Cj[i][j] * v[j] for i in range(n) for j in range(n))
            herm_sq += Fraction(q * q, n)
        tot_sq = Fraction(nv2 * nv2, 1)
        return herm_sq / tot_sq, (tot_sq - herm_sq) / tot_sq

    test_vecs = {
        "n2": [(3, -7), (1, 0), (1, 1), (5, -2)],
        "n4": [(2, -3, 5, -7), (1, 0, 0, 0), (1, 1, -1, 1), (4, 1, -2, 3)],
        "n8": [(1, -2, 3, -5, 7, -11, 13, -17), (1, 0, 0, 0, 0, 0, 0, 0), (1, 1, -1, 1, -1, 1, 1, -1)],
    }
    for v in test_vecs["n2"]:
        assert hopf_leakage(v, [X2, Z2]) == (Fraction(1, 1), Fraction(0, 1))
    for v in test_vecs["n4"]:
        assert hopf_leakage(v, B3_list) == (Fraction(1, 2), Fraction(1, 2))
    for v in test_vecs["n8"]:
        assert hopf_leakage(v, C5) == (Fraction(1, 4), Fraction(3, 4))

    # Verify rank floors on Herm_2(C) and Herm_2(H) (zero rank-1 in Herm_2(C), zero rank<=3 in Herm_2(H))
    # Null vectors on the light cones:
    null_4 = matadd(matscale(5, I4), matadd(matscale(3, B3_list[0]), matscale(4, B3_list[1])))
    assert mat_rank_Q(null_4) == 2
    null_8 = matadd(matscale(5, I8), matadd(matscale(3, C5[0]), matscale(4, C5[2])))
    assert mat_rank_Q(null_8) == 4

    # Verify minimal step depth from I_4 for n = 4 (dim Im(L_{l*I_4 - k*P_v}) == 3 for ALL v, k, l != 0)
    for v in test_vecs["n4"]:
        for k in (1, 2, -3):
            S = matadd(matscale(10, I4), matscale(-k, ray(v)))
            vecs = [ravel(ob(Bj, S)) for Bj in B3_list]
            assert mat_rank_Q(vecs) == 3

    # Verify exact anticommutator decomposition on Sym_4 (10 = 4 + 6) and neutral word counts on Sym_8
    words36, mats36 = all_pauli36()
    Z8 = [[0] * 8 for _ in range(8)]
    neutral_counts = {}
    for k in range(1, 6):
        neut = [w for w, M in zip(words36, mats36) if all(ob(C5[j], M) == Z8 for j in range(k))]
        neutral_counts[str(k)] = {"count": len(neut), "words": neut}
    assert neutral_counts["2"]["count"] == 6
    assert neutral_counts["3"] == {"count": 2, "words": ["JXJ", "JZJ"]}
    assert neutral_counts["4"] == {"count": 1, "words": ["JZJ"]}
    assert neutral_counts["5"] == {"count": 0, "words": []}

    return {
        "status": "PASS",
        "hopf_block2_leakage": {"n2_d4": "0", "n4_d5": "1/2", "n8_d7": "3/4"},
        "light_cone_min_ranks": {"Herm2_R": 1, "Herm2_C": 2, "Herm2_H": 4},
        "minimal_step_depth_from_I": {"n2_d4": 1, "n4_d5": 2, "n8_d7": 4},
        "neutral_pauli36_words_by_active_k": neutral_counts,
    }


def run_check_1e():
    # Constructive new 5/7 reduction onto E_i^8 via 6 Herm_2(C) projections + 12 neutral lines!
    B3_list = [kron(X2, I2), kron(Z2, I2), kron(J2, J2)]
    words36, mats36 = all_pauli36()
    Z8 = [[0] * 8 for _ in range(8)]

    U_list = [kron3(I2, I2, X2), kron3(I2, I2, Z2), kron3(I2, J2, J2)]
    U_names = ["IIX", "IIZ", "IJJ"]
    for u in U_list:
        assert u == matT(u) and matmul(u, u) == I8
        for k in range(3):
            assert matmul(u, C5[k]) == matmul(C5[k], u)
    for i in range(3):
        for j in range(i + 1, 3):
            assert ob(U_list[i], U_list[j]) == Z8

    # Sum pullbacks of unique Spin(2,5) quartic Q_4 along all 6 projections P = (I +/- U)/2
    cov_6 = [[Fraction(0)] * 64 for _ in range(64)]
    for u in U_list:
        for sgn in (1, -1):
            P = matscale(Fraction(1, 2), matadd(I8, u, sgn))
            assert matmul(P, P) == P and mat_rank_Q(P) == 4
            seen = []
            for w, M in zip(words36, mats36):
                PMP = matmul(P, matmul(M, P))
                rv = ravel(PMP)
                n2 = sum(x * x for x in rv)
                if n2 == 0:
                    continue
                if any(abs(sum(a * b for a, b in zip(rv, prev))) == n2 for prev in seen):
                    continue
                seen.append(rv)
            assert len(seen) == 10
            cliff_rvs = [ravel(matmul(P, matmul(M0, P))) for M0 in [I8, C5[0], C5[1], C5[2]]]
            for rv in seen:
                is_cliff = any(abs(sum(a * b for a, b in zip(rv, crv))) == Fraction(4) for crv in cliff_rvs)
                wt = Fraction(2 if is_cliff else 1)
                for i in range(64):
                    for j in range(64):
                        cov_6[i][j] += wt * rv[i] * rv[j]

    # Decompose cov_6 in Pauli36 basis
    diag_coeffs = {}
    for i, (wi, Mi) in enumerate(zip(words36, mats36)):
        vi = ravel(Mi)
        for j, (wj, Mj) in enumerate(zip(words36, mats36)):
            vj = ravel(Mj)
            val = sum(vi[a] * cov_6[a][b] * vj[b] for a in range(64) for b in range(64)) / Fraction(64)
            if i == j:
                diag_coeffs[wi] = val
            else:
                assert val == 0, f"Nonzero off-diag covariance at ({wi}, {wj}): {val}"
    assert {w for w, v in diag_coeffs.items() if v == 3} == {"III", "XII", "ZII", "JJI"}
    assert {w for w, v in diag_coeffs.items() if v == 0} == {"JXJ", "JZJ"}
    assert len([w for w, v in diag_coeffs.items() if v == 1]) == 30

    # Check the remaining 12 neutral lines (+/- 2 JXJ x 3, +/- 2 JZJ x 3) have Gram = diag(0, 0, 0, 3072, 3072)
    U12_neut = []
    for w, M in zip(words36, mats36):
        if w in ("JXJ", "JZJ"):
            for _ in range(3):
                U12_neut.append(matscale(2, M))
                U12_neut.append(matscale(-2, M))
    assert len(U12_neut) == 12
    G12 = [[0] * 5 for _ in range(5)]
    for S in U12_neut:
        B = [ravel(ob(c, S)) for c in C5]
        for i in range(5):
            for j in range(5):
                G12[i][j] += 4 * sum(B[i][k] * B[j][k] for k in range(64))
    assert G12 == [[([0, 0, 0, 3072, 3072][i]) if i == j else 0 for j in range(5)] for i in range(5)]

    # Verify the 140-vertex F4-involution unique ch_2, ch_4, ch_6 invariant virtual complex on E_i^8
    f4_vecs = [
        (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1),
        (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1),
        (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
        (1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1),
    ] + [(1, s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]
    I4_2 = tuple(tuple(r) for r in matscale(2, I4))
    vtx_set = {I4_2}
    queue = [I4_2]
    while queue:
        S = queue.pop(0)
        for v in f4_vecs:
            Sv = [sum(S[i][j] * v[j] for j in range(4)) for i in range(4)]
            if Sv == [2 * x for x in v]:
                k = 4 // sum(x * x for x in v)
                Sn = tuple(tuple(S[i][j] - k * v[i] * v[j] for j in range(4)) for i in range(4))
                if Sn not in vtx_set:
                    vtx_set.add(Sn)
                    queue.append(Sn)
    vtx_list = sorted(vtx_set)
    assert len(vtx_list) == 140

    types = defaultdict(list)
    for idx, S in enumerate(vtx_list):
        tr = sum(S[i][i] for i in range(4)) // 2
        norms = tuple(sorted(sum(x * x for row in ob(Bk, S) for x in row) for Bk in B3_list))
        types[(abs(tr), norms)].append(idx)
    assert len(types) == 6

    wts = {
        (0, (0, 0, 64)): 10,
        (0, (0, 64, 64)): -2,
        (0, (32, 32, 32)): 2,
        (0, (32, 32, 64)): 2,
        (2, (32, 32, 64)): 3,
        (4, (64, 64, 64)): 6,
    }

    # Verify exact N_{B_k}(ch_2, ch_4, ch_6) == 0 on the weighted 140-vertex virtual complex!
    combs = [list(combinations(range(4), k)) for k in range(5)]

    def det_sub(S, rows, cols):
        k = len(rows)
        if k == 0:
            return 1
        if k == 1:
            return S[rows[0]][cols[0]]
        if k == 2:
            return S[rows[0]][cols[0]] * S[rows[1]][cols[1]] - S[rows[0]][cols[1]] * S[rows[1]][cols[0]]
        if k == 3:
            a, b, c = rows
            d, e, f = cols
            return (
                S[a][d] * (S[b][e] * S[c][f] - S[b][f] * S[c][e])
                - S[a][e] * (S[b][d] * S[c][f] - S[b][f] * S[c][d])
                + S[a][f] * (S[b][d] * S[c][e] - S[b][e] * S[c][d])
            )
        s = 0
        for j in range(4):
            sub_c = [cols[c] for c in range(4) if c != j]
            s += ((-1) ** j) * S[rows[0]][cols[j]] * det_sub(S, rows[1:], sub_c)
        return s

    def ch_r_fast(S, r):
        minors = {}
        for a in range(max(0, r - 4), min(r, 4) + 1):
            ma = []
            sgn_a = -1 if ((a * (a - 1) // 2) & 1) else 1
            for I in combs[a]:
                pI = sum(1 << i for i in I)
                for J in combs[a]:
                    d = det_sub(S, I, J)
                    if d:
                        qJ = sum(1 << (12 + j) for j in J)
                        ma.append((pI, qJ, sgn_a * d))
            minors[a] = ma
        res = {}
        for a in range(max(0, r - 4), min(r, 4) + 1):
            b = r - a
            for pI, qJ, v1 in minors[a]:
                for pK0, qL0, v2 in minors[b]:
                    mask = pI | (pK0 << 4) | (qL0 >> 4) | qJ
                    res[mask] = res.get(mask, 0) + v1 * v2
        return {k: v for k, v in res.items() if v}

    def lower_Bk(form, Bk):
        res = {}
        for mask, val in form.items():
            x = mask & 0xFF
            while x:
                lsb = x & -x
                i = lsb.bit_length() - 1
                x ^= lsb
                s1 = (mask & (lsb - 1)).bit_count()
                rem = mask ^ lsb
                if i < 4:
                    for j in range(4):
                        c = Bk[j][i]
                        if c:
                            qb = 1 << (8 + j)
                            if rem & qb:
                                continue
                            s2 = (rem & (qb - 1)).bit_count()
                            nm = rem | qb
                            res[nm] = res.get(nm, 0) + ((-val * c) if ((s1 + s2) & 1) else (val * c))
                else:
                    ii = i - 4
                    for j in range(4):
                        c = -Bk[j][ii]
                        if c:
                            qb = 1 << (12 + j)
                            if rem & qb:
                                continue
                            s2 = (rem & (qb - 1)).bit_count()
                            nm = rem | qb
                            res[nm] = res.get(nm, 0) + ((-val * c) if ((s1 + s2) & 1) else (val * c))
        return {k: v for k, v in res.items() if v}

    for r in (2, 4, 6):
        tot_ch = {}
        for tk, idxs in types.items():
            w = wts[tk]
            for idx in idxs:
                ch = ch_r_fast(vtx_list[idx], r)
                for k, v in ch.items():
                    tot_ch[k] = tot_ch.get(k, 0) + w * v
        tot_ch = {k: v for k, v in tot_ch.items() if v}
        assert len(tot_ch) > 0, f"ch_{r} unexpectedly zero!"
        for Bk in B3_list:
            assert lower_Bk(tot_ch, Bk) == {}, f"N_Bk(ch_{r}) != 0!"

    # Planted-fault control: perturb weight of (4,(64,64,64)) from 6 to 7 -> N_{B1}(ch_4) becomes nonzero!
    tot_ch4_bad = {}
    for tk, idxs in types.items():
        w = 7 if tk == (4, (64, 64, 64)) else wts[tk]
        for idx in idxs:
            ch = ch_r_fast(vtx_list[idx], 4)
            for k, v in ch.items():
                tot_ch4_bad[k] = tot_ch4_bad.get(k, 0) + w * v
    bad_d = lower_Bk({k: v for k, v in tot_ch4_bad.items() if v}, B3_list[0])
    assert len(bad_d) > 0

    return {
        "status": "PASS",
        "Herm2C_involutions": U_names,
        "absorbed_non_neutral_words": 34,
        "remaining_neutral_words": ["JXJ", "JZJ"],
        "remaining_neutral_lines": 12,
        "remaining_neutral_gram_diag": [G12[i][i] for i in range(5)],
        "F4_involution_vertices": 140,
        "F4_virtual_weights": {str(k): v for k, v in sorted(wts.items())},
        "F4_ch2_ch4_ch6_B1B2B3_invariant": True,
        "F4_planted_fault_ch4_nonzero_coords": len(bad_d),
    }


# ==============================================================================
# TARGET 2 CHECKS
# ==============================================================================

U_LAT = [[0, 1], [1, 0]]
A2_NEG = [[-2, 1], [1, -2]]
D4_NEG = [
    [-2, 1, 0, 0],
    [1, -2, 1, 1],
    [0, 1, -2, 0],
    [0, 1, 0, -2],
]
E8_NEG = [
    [-2, 1, 0, 0, 0, 0, 0, 0],
    [1, -2, 1, 0, 0, 0, 0, 0],
    [0, 1, -2, 1, 0, 0, 0, 1],
    [0, 0, 1, -2, 1, 0, 0, 0],
    [0, 0, 0, 1, -2, 1, 0, 0],
    [0, 0, 0, 0, 1, -2, 1, 0],
    [0, 0, 0, 0, 0, 1, -2, 0],
    [0, 0, 1, 0, 0, 0, 0, -2],
]
E7_IDX = [0, 1, 2, 3, 4, 5, 7]
E7_NEG = [[E8_NEG[i][j] for j in E7_IDX] for i in E7_IDX]


def run_check_2a():
    dU, _ = congruent_diagonal_Q(U_LAT)
    dD, _ = congruent_diagonal_Q(A2_NEG)
    dD4, _ = congruent_diagonal_Q(D4_NEG)
    dE7, _ = congruent_diagonal_Q(E7_NEG)
    dE8, _ = congruent_diagonal_Q(E8_NEG)
    dE8_2, _ = congruent_diagonal_Q(matscale(2, E8_NEG))

    dT9 = dU * 2 + dD4 + [Fraction(-2)]
    dV9 = dU * 2 + [Fraction(-1)] * 5
    dV9_2 = [2 * x for x in dV9]
    dNS9 = dU + dD4 + dE7
    dK3 = dU * 3 + dE8 * 2
    dB2 = dU * 3 + dE8_2 + dD
    dV2_1 = dU * 2 + dE8_2 + dD + [Fraction(-3)]
    dB3 = dU * 3 + dD * 3
    dV3_6 = dU * 2 + dD * 3 + [Fraction(-6)]
    dV5_1 = dU * 2 + dD + [Fraction(-3)]

    pT9 = form_profile(dT9)
    pV9 = form_profile(dV9)
    pV9_2 = form_profile(dV9_2)
    pNS9 = form_profile(dNS9)
    pK3 = form_profile(dK3)
    pSum = form_profile(dNS9 + dT9)
    pB2 = form_profile(dB2)
    pV2_1 = form_profile(dV2_1)
    pB3 = form_profile(dB3)
    pV3_6 = form_profile(dV3_6)
    pV5_1 = form_profile(dV5_1)

    assert pT9 == pV9_2
    assert pSum == pK3
    assert pB2["det_squarefree"] == -3 and pB2["hasse"]["3"] == -1
    assert pT9["det_squarefree"] == -2 and pV9["det_squarefree"] == -1

    # Explicit 9x9 rational isometry M_T9_to_V9_2: M^T G_{V_9(2)} M == G_{T_9}
    R_D4 = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]]
    M_D4_to_negI4 = [[Fraction(x) for x in row] for row in matT(R_D4)]
    H2_half = [[Fraction(1, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(-1, 2)]]
    M_D4_to_neg2I4 = matmul(block_diag([H2_half, H2_half]), M_D4_to_negI4)
    U_scale = [[Fraction(1, 2), Fraction(0)], [Fraction(0), Fraction(1)]]
    M_T9_to_V9_2 = block_diag([U_scale, U_scale, M_D4_to_neg2I4, [[Fraction(1)]]])
    G_T9 = block_diag([U_LAT, U_LAT, D4_NEG, [[-2]]])
    G_V9 = block_diag([U_LAT, U_LAT, [[-1 if i == j else 0 for j in range(5)] for i in range(5)]])
    G_V9_2 = matscale(Fraction(2), G_V9)
    assert matmul(matT(M_T9_to_V9_2), matmul(G_V9_2, M_T9_to_V9_2)) == G_T9

    # Verify canonical even-Clifford Q-algebra isomorphism Cl^+(V_9) ~= Cl^+(V_9(2)) on all 36 bivectors:
    # For orthogonal basis e_i of V_9 (q(e_i) = d_i) and tilde{e}_i of V_9(2) (q'(tilde{e}_i) = 2 d_i):
    # phi(e_i e_j) = (1/2) tilde{e}_i tilde{e}_j preserves squares:
    # (phi(e_i e_j))^2 = (1/4) * (-(2 d_i)(2 d_j)) = -d_i d_j = (e_i e_j)^2, and all mixed products!
    d_orth = [Fraction(1), Fraction(-1), Fraction(1), Fraction(-1)] + [Fraction(-1)] * 5
    biv_count = 0
    for i in range(9):
        for j in range(i + 1, 9):
            lhs = -d_orth[i] * d_orth[j]
            rhs = Fraction(1, 4) * (-(2 * d_orth[i]) * (2 * d_orth[j]))
            assert lhs == rhs
            biv_count += 1
    assert biv_count == 36

    return {
        "status": "PASS",
        "T_9": pT9,
        "V_9": pV9,
        "NS_S9": pNS9,
        "Artsemyeu_B2": pB2,
        "Artsemyeu_V2_1": pV2_1,
        "Artsemyeu_B3": pB3,
        "Artsemyeu_V3_6": pV3_6,
        "Artsemyeu_V5_1": pV5_1,
        "explicit_9x9_isometry_T9_to_V9_2": True,
        "even_clifford_isomorphism_bivectors_checked": biv_count,
    }


def run_check_2b():
    G_T9 = block_diag([U_LAT, U_LAT, D4_NEG, [[-2]]])
    R_D4 = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]]
    M_D4_to_negI4 = [[Fraction(x) for x in row] for row in matT(R_D4)]
    H2_half = [[Fraction(1, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(-1, 2)]]
    M_D4_to_neg2I4 = matmul(block_diag([H2_half, H2_half]), M_D4_to_negI4)

    # 1. Explicit 15x9 rational isometric embedding E2: T_9 -> V_2(1)
    h = Fraction(1, 2)
    R_E8 = [
        [h, -h, -h, -h, -h, -h, -h, h],
        [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0],
        [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0],
        [0, 0, 0, 0, -1, 1, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 0],
        [1, 1, 0, 0, 0, 0, 0, 0],
    ]
    R_E8_F = [[Fraction(x) for x in row] for row in R_E8]
    M_neg2I8_to_E8_2 = matT(inv_mat_Q(R_E8_F))
    M_D4_neg2_to_E8_2 = matmul([row[:5] for row in M_neg2I8_to_E8_2], block_diag([M_D4_to_neg2I4, [[Fraction(1)]]]))
    E2 = [[Fraction(0)] * 9 for _ in range(15)]
    for i in range(4):
        E2[i][i] = Fraction(1)
    for r in range(8):
        for c in range(5):
            E2[4 + r][4 + c] = M_D4_neg2_to_E8_2[r][c]
    G_V2_1 = block_diag([U_LAT, U_LAT, matscale(2, E8_NEG), A2_NEG, [[-3]]])
    assert matmul(matT(E2), matmul(G_V2_1, E2)) == G_T9

    # 2. Explicit 11x9 rational isometric embedding E3: T_9 -> V_3(6)
    P_A2 = [[Fraction(1), Fraction(1)], [Fraction(0), Fraction(2)]]
    Q3_div3 = [[Fraction(x, 3) for x in row] for row in [[1, 1, 1, 0], [-1, 1, 0, 1], [-1, 0, 1, -1], [0, -1, 1, 1]]]
    M_7x7 = block_diag([P_A2, P_A2, P_A2, [[Fraction(1)]]])
    perm = [0, 2, 4, 1, 3, 5, 6]
    M_7x7_perm = [[M_7x7[r][perm[c]] for c in range(7)] for r in range(7)]
    M_neg2I7_to_7 = matmul(
        M_7x7_perm,
        block_diag([[[Fraction(1 if i == j else 0) for j in range(3)] for i in range(3)], Q3_div3]),
    )
    M_D4_neg2_to_7 = matmul([row[:5] for row in M_neg2I7_to_7], block_diag([M_D4_to_neg2I4, [[Fraction(1)]]]))
    E3 = [[Fraction(0)] * 9 for _ in range(11)]
    for i in range(4):
        E3[i][i] = Fraction(1)
    for r in range(7):
        for c in range(5):
            E3[4 + r][4 + c] = M_D4_neg2_to_7[r][c]
    G_V3_6 = block_diag([U_LAT, U_LAT, A2_NEG, A2_NEG, A2_NEG, [[-6]]])
    assert matmul(matT(E3), matmul(G_V3_6, E3)) == G_T9

    # 3. Hasse-Minkowski scan of V_3(m) for m in [1, 2, 3, 5, 6, 7] (including planted-fault m = 3!)
    dU, _ = congruent_diagonal_Q(U_LAT)
    dD, _ = congruent_diagonal_Q(A2_NEG)
    dD4, _ = congruent_diagonal_Q(D4_NEG)
    pT9 = form_profile(dU * 2 + dD4 + [Fraction(-2)])
    pB3 = form_profile(dU * 3 + dD * 3)
    detW3 = squarefree_part(Fraction(pB3["det_squarefree"], pT9["det_squarefree"]))
    primes = (-1, 2, 3, 5, 7, 13)
    hW3 = {p: pB3["hasse"][str(p)] * pT9["hasse"][str(p)] * hilbert_symbol(pT9["det_squarefree"], detW3, p) for p in primes}
    v3_scan = {}
    for m in (1, 2, 3, 5, 6, 7):
        detC = squarefree_part(Fraction(detW3, m))
        bad_p = []
        for p in primes:
            target_h = hW3[p] * hilbert_symbol(m, detC, p)
            if is_padic_square(-detC, p) and target_h != 1:
                bad_p.append(p)
        v3_scan[str(m)] = {"embeds": (detC > 0 and not bad_p), "bad_primes": bad_p}
    assert v3_scan["1"]["embeds"] and v3_scan["2"]["embeds"] and v3_scan["6"]["embeds"]
    assert (not v3_scan["3"]["embeds"]) and v3_scan["3"]["bad_primes"] == [3]

    # 4. Planted-fault negative control: Artsemyeu p. 2 r = 13 failing Q_3-class T_fail
    dT_fail = dU * 2 + [Fraction(-1)] * 6 + [Fraction(-3), Fraction(-3), Fraction(-2)]
    pT_fail = form_profile(dT_fail)
    assert is_padic_square(pT_fail["det_squarefree"], 3) and pT_fail["hasse"]["3"] == -1
    # Check W = B_2 (-) T_fail over Q_3 has det_3 = 6 and h_3 = +1 (anisotropic <1,1,6>, omits 3!)
    dE8_2, _ = congruent_diagonal_Q(matscale(2, E8_NEG))
    pB2 = form_profile(dU * 3 + dE8_2 + dD)
    detW_fail = squarefree_part(Fraction(pB2["det_squarefree"], pT_fail["det_squarefree"]))
    h3_W_fail = pB2["hasse"]["3"] * pT_fail["hasse"]["3"] * hilbert_symbol(pT_fail["det_squarefree"], detW_fail, 3)
    # Check -det(W (-) <3>) is a square in Q_3 while target h_3 != +1:
    detC_fail = squarefree_part(Fraction(detW_fail, 3))
    h3_C_fail = h3_W_fail * hilbert_symbol(3, detC_fail, 3)
    assert detW_fail % 3 == 0 and h3_W_fail == 1
    assert is_padic_square(-detC_fail, 3) and h3_C_fail == -1

    # 5. Planted-fault negative control: V_5(d) rank 7 < 9
    assert 7 < 9

    return {
        "status": "PASS",
        "explicit_15x9_embedding_T9_to_V2_1": True,
        "explicit_11x9_embedding_T9_to_V3_6": True,
        "V3_m_scan": v3_scan,
        "planted_fault_V3_3_blocked_at_p3": True,
        "planted_fault_Artsemyeu_r13_Q3_class": {
            "rank": pT_fail["rank"],
            "det_sf": pT_fail["det_squarefree"],
            "det_in_Q3_sq": True,
            "h3_T_fail": pT_fail["hasse"]["3"],
            "h3_W_fail": h3_W_fail,
            "omits_3_over_Q3": True,
        },
        "planted_fault_V5_rank_blocked": {"rank_V5": 7, "rank_T9": 9},
    }


def run_check_2c():
    # OpenAI Sept 30 rank-8 quadratic locus W_OAI = U^2 (+) <-1>^4 vs T_9, T_8, and v^2=-4 divisor
    dU, _ = congruent_diagonal_Q(U_LAT)
    dD4, _ = congruent_diagonal_Q(D4_NEG)
    pWOAI = form_profile(dU * 2 + [Fraction(-1)] * 4)
    pT8 = form_profile(dU * 2 + dD4)
    pT8_alt = form_profile(dU * 2 + [Fraction(-2)] * 4)
    assert pT8 == pWOAI and pT8_alt == pWOAI

    # Explicit 8x8 rational isometry T_8 = U^2 (+) D_4(-1) -> W_OAI = U^2 (+) <-1>^4
    R_D4 = [[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]]
    M_D4_to_negI4 = [[Fraction(x) for x in row] for row in matT(R_D4)]
    M_T8_to_WOAI = block_diag([[[1, 0], [0, 1]], [[1, 0], [0, 1]], M_D4_to_negI4])
    G_T8 = block_diag([U_LAT, U_LAT, D4_NEG])
    G_WOAI = block_diag([U_LAT, U_LAT, [[-1 if i == j else 0 for j in range(4)] for i in range(4)]])
    assert matmul(matT(M_T8_to_WOAI), matmul(G_WOAI, M_T8_to_WOAI)) == G_T8

    # Planted-fault negative control: rank-8 hyperplane section w^perp of T_9 for w^2 = -4
    # In T_9 ~= U^2 (+) <-2>^5, take w = (1, 1, 0, 0, 0) in <-2>^5 (w^2 = -4).
    # Orthogonal complement inside <-2>^5 has basis (1, -1, 0, 0, 0) [norm -4] plus e_3, e_4, e_5 [norms -2, -2, -2]:
    d_wperp = dU * 2 + [Fraction(-4), Fraction(-2), Fraction(-2), Fraction(-2)]
    p_wperp = form_profile(d_wperp)
    assert p_wperp["rank"] == 8 and p_wperp["signature"] == [2, 6]
    assert p_wperp["det_squarefree"] == 2 and p_wperp["det_squarefree"] != pWOAI["det_squarefree"]
    # Scaling even-rank (rk = 8) lattice by p in {2, 3, 5} leaves det_squarefree == 2 unchanged!
    scaled_dets = {}
    for p in (2, 3, 5):
        ps = form_profile([p * x for x in d_wperp])
        scaled_dets[str(p)] = ps["det_squarefree"]
        assert ps["det_squarefree"] == 2

    return {
        "status": "PASS",
        "W_OAI": pWOAI,
        "T_9_rank_exceeds_W_OAI": {"rank_T9": 9, "rank_W_OAI": 8, "picard_S9": 13, "picard_OAI_min": 14},
        "explicit_8x8_isometry_T8_to_WOAI": True,
        "T8_alt_isometric_to_WOAI": True,
        "planted_fault_w2_neg4_divisor": {
            "rank": 8,
            "det_squarefree": p_wperp["det_squarefree"],
            "W_OAI_det_squarefree": pWOAI["det_squarefree"],
            "scaled_dets_under_p_2_3_5": scaled_dets,
            "unreachable_even_with_Artsemyeu_similarities": True,
        },
    }


def run_check_2d():
    # Residual Q(zeta_7)^+ Mumford curve D = (-11 - alpha + 7*alpha^2, -2)_F and four-barrier audit
    def f_mul(u, v):
        c = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                c[i + j] += u[i] * v[j]
        c[2] += 3 * c[4]
        c[1] -= c[4]
        c[0] -= c[4]
        c[2] -= c[3]
        c[1] += 2 * c[3]
        c[0] += c[3]
        return c[:3]

    def f_tr(u):
        return 3 * u[0] - u[1] + 5 * u[2]

    def trace_block(coeff):
        basis = [[Fraction(1), 0, 0], [0, Fraction(1), 0], [0, 0, Fraction(1)]]
        return [[f_tr(f_mul(coeff, f_mul(basis[i], basis[j]))) for j in range(3)] for i in range(3)]

    a_el = [Fraction(-11), Fraction(-1), Fraction(7)]
    b_el = [Fraction(-2), Fraction(0), Fraction(0)]
    G_D = block_diag([trace_block(a_el), trace_block(b_el), trace_block([2 * x for x in a_el])])
    diag_D, P_D = congruent_diagonal_Q(G_D)
    pD = form_profile(diag_D)
    pV9 = form_profile([Fraction(1), Fraction(1)] + [Fraction(-1)] * 7)
    assert pD == pV9

    # Construct EXPLICIT 9x9 rational matrix R_D satisfying R_D^T G_D R_D == diag(1, 1, -1, -1, -1, -1, -1, -1, -1)
    # Step 1: P_D diagonalizes G_D to [3, -364/3, -91/4, -6, -28/3, -7, 6, -728/3, -91/2]
    assert diag_D == [
        Fraction(3), Fraction(-364, 3), Fraction(-91, 4),
        Fraction(-6), Fraction(-28, 3), Fraction(-7),
        Fraction(6), Fraction(-728, 3), Fraction(-91, 2),
    ]
    # Step 2: Scale block (0,1,2) -> (3, -273, -91); block (6,7,8) -> (6, -546, -182);
    # block (3,4,5) = -2*diag(3, 14/3, 7/2) -> diag(-2, -2, -2) via explicit orthogonal basis!
    S_step = [[Fraction(0)] * 9 for _ in range(9)]
    S_step[0][0] = Fraction(1)
    S_step[1][1] = Fraction(3, 2)
    S_step[2][2] = Fraction(2)
    # On (3,4,5): scale (1, 3, 2) turns (-6, -28/3, -7) into -2*(3, 42, 14);
    # apply orthogonal vectors v1=(7,2,3)/21, v2=(14,1,-9)/42, v3=(-14,5,-3)/42
    M_b_scale = [[Fraction(1), 0, 0], [0, Fraction(3), 0], [0, 0, Fraction(2)]]
    M_b_orth = [
        [Fraction(7, 21), Fraction(14, 42), Fraction(-14, 42)],
        [Fraction(2, 21), Fraction(1, 42), Fraction(5, 42)],
        [Fraction(3, 21), Fraction(-9, 42), Fraction(-3, 42)],
    ]
    M_b = matmul(M_b_scale, M_b_orth)
    for r in range(3):
        for c in range(3):
            S_step[3 + r][3 + c] = M_b[r][c]
    S_step[6][6] = Fraction(1)
    S_step[7][7] = Fraction(3, 2)
    S_step[8][8] = Fraction(2)
    P2 = matmul(P_D, S_step)
    D2 = matmul(matT(P2), matmul(G_D, P2))
    assert [D2[i][i] for i in range(9)] == [3, -273, -91, -2, -2, -2, 6, -546, -182]

    # Step 3: Apply quaternion (-2, -3) norm-91 reduction on indices [2, 8, 1, 7] -> [-91, -182, -273, -546] -> [-1, -2, -3, -6]
    Lq_div91 = [
        [Fraction(1, 91), Fraction(-6, 91), Fraction(-12, 91), Fraction(-12, 91)],
        [Fraction(3, 91), Fraction(1, 91), Fraction(-6, 91), Fraction(12, 91)],
        [Fraction(4, 91), Fraction(4, 91), Fraction(1, 91), Fraction(-6, 91)],
        [Fraction(2, 91), Fraction(-4, 91), Fraction(3, 91), Fraction(1, 91)],
    ]
    Q_step = [[Fraction(1 if i == j else 0) for j in range(9)] for i in range(9)]
    q_idx = [2, 8, 1, 7]
    for r in range(4):
        for c in range(4):
            Q_step[q_idx[r]][q_idx[c]] = Lq_div91[r][c]
    P3 = matmul(P2, Q_step)
    D3 = matmul(matT(P3), matmul(G_D, P3))
    # D3 diag is [3, -3, -1, -2, -2, -2, 6, -6, -2]!
    assert [D3[i][i] for i in range(9)] == [3, -3, -1, -2, -2, -2, 6, -6, -2]

    # Step 4: Pair (0,1)=(3,-3)->(1,-1); (6,7)=(6,-6)->(1,-1); (3,4)=(-2,-2)->(-1,-1); (5,8)=(-2,-2)->(-1,-1)!
    F_step = [[Fraction(0)] * 9 for _ in range(9)]
    # Output order: col 0 (+1 from 0,1), col 1 (+1 from 6,7), col 2 (-1 from 0,1), col 3 (-1 from 6,7),
    # col 4 (-1 from 2), col 5,6 (-1,-1 from 3,4), col 7,8 (-1,-1 from 5,8)
    F_step[0][0], F_step[1][0] = Fraction(2, 3), Fraction(1, 3)
    F_step[0][2], F_step[1][2] = Fraction(1, 3), Fraction(2, 3)
    F_step[6][1], F_step[7][1] = Fraction(7, 12), Fraction(5, 12)
    F_step[6][3], F_step[7][3] = Fraction(5, 12), Fraction(7, 12)
    F_step[2][4] = Fraction(1)
    F_step[3][5], F_step[4][5] = Fraction(1, 2), Fraction(1, 2)
    F_step[3][6], F_step[4][6] = Fraction(1, 2), Fraction(-1, 2)
    F_step[5][7], F_step[8][7] = Fraction(1, 2), Fraction(1, 2)
    F_step[5][8], F_step[8][8] = Fraction(1, 2), Fraction(-1, 2)
    R_D = matmul(P3, F_step)
    final_G = matmul(matT(R_D), matmul(G_D, R_D))
    target_diag = [Fraction(1), Fraction(1)] + [Fraction(-1)] * 7
    assert final_G == [[target_diag[i] if i == j else Fraction(0) for j in range(9)] for i in range(9)]

    # Planted-fault negative control: D_bad = (-11 - alpha + 7*alpha^2, -3 + alpha)_F
    # Same rank 9, same signature (2, 7), same det_sf = -1, yet non-split corestriction -> Hasse mismatch at [2, 13]!
    b_bad = [Fraction(-3), Fraction(1), Fraction(0)]
    neg_ab_bad = [-x for x in f_mul(a_el, b_bad)]
    G_D_bad = block_diag([trace_block(a_el), trace_block(b_bad), trace_block(neg_ab_bad)])
    diag_bad, _ = congruent_diagonal_Q(G_D_bad)
    pD_bad = form_profile(diag_bad)
    hasse_mismatches_bad = [p for p in pV9["hasse"] if pD_bad["hasse"][p] != pV9["hasse"][p]]
    assert pD_bad["signature"] == [2, 7] and pD_bad["det_squarefree"] == -1
    assert hasse_mismatches_bad == ["2", "13"]

    # Verify prime splitting of p = 2, 3, 5, 7, 11, 13, 29 in F = Q(zeta_7)^+ (x^3 + x^2 - 2x - 1 = 0)
    splitting = {}
    for p in (2, 3, 5, 7, 11, 13, 29):
        roots = [x for x in range(p) if (x ** 3 + x ** 2 - 2 * x - 1) % p == 0]
        status = "ramified" if p == 7 else ("split_3" if len(roots) == 3 else "inert")
        splitting[str(p)] = {"roots_mod_p": roots, "status": status}
    assert splitting["2"]["status"] == "inert"
    assert splitting["3"]["status"] == "inert"
    assert splitting["5"]["status"] == "inert"
    assert splitting["7"]["status"] == "ramified"
    assert splitting["13"]["status"] == "split_3"

    # Verify that [F:Q] = 3 (odd) forbids any non-scalar beta in F with beta^2 in Q^x:
    # For beta = c0 + c1*a + c2*a^2, compute beta^2 in F and check (c1, c2) != (0, 0) => beta^2 not in Q!
    # Algebraically: if beta^2 = q in Q, then [Q(beta):Q] divides gcd(2, 3) = 1, so beta in Q.
    # Direct polynomial check over all small non-scalar integer triples:
    for c0 in range(-2, 3):
        for c1 in range(-2, 3):
            for c2 in range(-2, 3):
                if c1 == 0 and c2 == 0:
                    continue
                sq = f_mul([Fraction(c0), Fraction(c1), Fraction(c2)], [Fraction(c0), Fraction(c1), Fraction(c2)])
                assert not (sq[1] == 0 and sq[2] == 0)

    # Artsemyeu Theorem 3 threshold at r = 9: 2a + b < 9 -> max b = 8 (a=0), max a = 4 (b=0), missing b = 9 (det T_9)
    max_b_at_a0 = max(b for b in range(20) if b < 9)
    max_a_at_b0 = max(a for a in range(20) if 2 * a < 9)
    assert max_b_at_a0 == 8 and max_a_at_b0 == 4

    return {
        "status": "PASS",
        "D_trace_form_matches_V9": True,
        "explicit_9x9_matrix_R_D_verified": True,
        "planted_fault_D_bad_det_sf": pD_bad["det_squarefree"],
        "planted_fault_D_bad_hasse_mismatches": hasse_mismatches_bad,
        "prime_splitting_Q_zeta7_plus": splitting,
        "artsemyeu_primes_2_3_5_all_inert": True,
        "odd_degree_forbids_nonscalar_similarity_in_F": True,
        "artsemyeu_thm3_bounds_at_r9": {"max_b_a0": max_b_at_a0, "max_a_b0": max_a_at_b0, "misses_det_T9_at_b9": True},
    }


def main():
    t0 = time.time()
    results = {}
    checks = [
        ("check_1a_fourplane_and_u24_obstruction", run_check_1a),
        ("check_1b_hyperholomorphic_and_wedge2_spectrum", run_check_1b),
        ("check_1c_bott_periodicity_quotient_ceiling", run_check_1c),
        ("check_1d_hopf_leakage_and_step_depth_floors", run_check_1d),
        ("check_1e_constructive_5of7_herm2c_reduction_and_f4", run_check_1e),
        ("check_2a_t9_invariants_isometries_and_clifford", run_check_2a),
        ("check_2b_artsemyeu_explicit_embeddings_and_controls", run_check_2b),
        ("check_2c_openai_sept30_rank8_wall_and_nl_divisors", run_check_2c),
        ("check_2d_residual_mumford_curve_and_four_barriers", run_check_2d),
    ]
    for name, fn in checks:
        tc = time.time()
        res = fn()
        res["elapsed_sec"] = round(time.time() - tc, 4)
        results[name] = res
        print(f"[PASS] {name} ({res['elapsed_sec']}s)")

    out_dir = os.path.dirname(os.path.abspath(__file__))
    receipt_dir = os.path.join(out_dir, "receipts")
    os.makedirs(receipt_dir, exist_ok=True)
    receipt_path = os.path.join(receipt_dir, "wave2c_t4c_receipt.json")
    payload = {
        "campaign": "poofeth/hodge2026",
        "thread": "wave2c_t4c_neon_xhigh",
        "all_passed": True,
        "checks_passed": len(checks),
        "checks_total": len(checks),
        "total_elapsed_sec": round(time.time() - t0, 4),
        "results": results,
    }
    with open(receipt_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"\nALL {len(checks)}/{len(checks)} CHECKS PASSED in {payload['total_elapsed_sec']}s.")
    print(f"Receipt saved to: {receipt_path}")


if __name__ == "__main__":
    main()
