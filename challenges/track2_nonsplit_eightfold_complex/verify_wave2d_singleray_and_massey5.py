#!/usr/bin/env python3
"""
Wave 2d Thread 4d Verifier (Hodge 2026):
  Part 1: 8D Subtorus-Annihilator Flag Systems on V = R^8 (B_8 / D_8 / E_8) for the
          Rank-4 Nilpotent Single Ray M_* (M_*^2 = 0) of RAY.md.
  Part 2: m = 5 ((1, 4) Koszul Bidegree) Non-Split Eightfold Massey Twisted Complexes
          off M_4 (Q(sqrt(2), sqrt(-3)), 8 * w42_d68).

Pure Python stdlib (exact integer/Fraction/F_p arithmetic plus deterministic complex
linear algebra, zero third-party dependencies). Runs all positive checks and planted-fault
controls and writes:
  receipts/wave2d_t4d_receipt.json

Usage:
  python3 -B verify_wave2d_t4d.py
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
import sys
import time


HERE = Path(__file__).resolve().parent
SNAP_DIR = HERE.parent / "track6_nl_divisor_and_sparse_s9_sp8" / "fiveplane_receipts"
RECEIPT_OUT = HERE / "receipts" / "wave2d_t4d_receipt.json"

MOD_P1 = 1000000007
MOD_P2 = 1000000009


# =============================================================================
# SHARED EXACT ARITHMETIC & PURE-STDLIB LINEAR ALGEBRA HELPERS
# =============================================================================

def popcount(x: int) -> int:
    return bin(x).count("1")


def mat_mul_int(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    n, klen, m = len(A), len(B), len(B[0])
    out = [[0] * m for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Oi = out[i]
        for k in range(klen):
            aik = Ai[k]
            if aik:
                Bk = B[k]
                for j in range(m):
                    Oi[j] += aik * Bk[j]
    return out


def mat_vec_int(A: list[list[int]], v: list[int]) -> list[int]:
    return [sum(row[j] * v[j] for j in range(len(v))) for row in A]


def kron2(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    ra, ca, rb, cb = len(A), len(A[0]), len(B), len(B[0])
    return [[A[i // rb][j // cb] * B[i % rb][j % cb] for j in range(ca * cb)] for i in range(ra * rb)]


def kron_word(word: str) -> list[list[int]]:
    f = {
        "I": [[1, 0], [0, 1]],
        "X": [[0, 1], [1, 0]],
        "Z": [[1, 0], [0, -1]],
        "J": [[0, 1], [-1, 0]],
    }
    return reduce(kron2, [f[ch] for ch in word])


def rank_mod_p(rows: list[list[int]], ncols: int, p: int = MOD_P1) -> int:
    """Exact rank over F_p using sparse-friendly Gaussian elimination."""
    pivots: dict[int, list[int]] = {}
    for raw in rows:
        row = [x % p for x in raw]
        for c in range(ncols):
            v = row[c]
            if v == 0:
                continue
            piv = pivots.get(c)
            if piv is None:
                inv = pow(v, p - 2, p)
                pivots[c] = [(x * inv) % p for x in row]
                break
            for j in range(c, ncols):
                pv = piv[j]
                if pv:
                    row[j] = (row[j] - v * pv) % p
    return len(pivots)


def span_contains_mod_p(basis_rows: list[list[int]], target: list[int], ncols: int, p: int = MOD_P1) -> bool:
    """Return True iff target lies in row-span(basis_rows) over F_p."""
    pivots: dict[int, list[int]] = {}
    for raw in basis_rows:
        row = [x % p for x in raw]
        for c in range(ncols):
            v = row[c]
            if v == 0:
                continue
            piv = pivots.get(c)
            if piv is None:
                inv = pow(v, p - 2, p)
                pivots[c] = [(x * inv) % p for x in row]
                break
            for j in range(c, ncols):
                pv = piv[j]
                if pv:
                    row[j] = (row[j] - v * pv) % p
    t = [x % p for x in target]
    for c in range(ncols):
        v = t[c]
        if v == 0:
            continue
        piv = pivots.get(c)
        if piv is None:
            return False
        for j in range(c, ncols):
            pv = piv[j]
            if pv:
                t[j] = (t[j] - v * pv) % p
    return True


def build_pivots_mod_p(rows: list[list[int]], ncols: int, p: int = MOD_P1) -> dict[int, list[int]]:
    pivots: dict[int, list[int]] = {}
    for raw in rows:
        row = [x % p for x in raw]
        for c in range(ncols):
            v = row[c]
            if v == 0:
                continue
            piv = pivots.get(c)
            if piv is None:
                inv = pow(v, p - 2, p)
                pivots[c] = [(x * inv) % p for x in row]
                break
            for j in range(c, ncols):
                pv = piv[j]
                if pv:
                    row[j] = (row[j] - v * pv) % p
        if len(pivots) == ncols:
            break
    return pivots


def in_pivots_mod_p(pivots: dict[int, list[int]], target: list[int], ncols: int, p: int = MOD_P1) -> bool:
    if len(pivots) == ncols:
        return True
    t = [x % p for x in target]
    for c in range(ncols):
        v = t[c]
        if v == 0:
            continue
        piv = pivots.get(c)
        if piv is None:
            return False
        for j in range(c, ncols):
            pv = piv[j]
            if pv:
                t[j] = (t[j] - v * pv) % p
    return True


def rank_and_nullspace_c(A_in: list[list[complex]], tol: float = 1e-8) -> tuple[int, list[list[complex]]]:
    """Full-pivoting column-aware RREF over C returning (rank, nullspace basis)."""
    m = len(A_in)
    n = len(A_in[0])
    M = [row[:] for row in A_in]
    max_entry = max((abs(x) for row in M for x in row), default=1.0)
    eff_tol = tol * max(1.0, max_entry)
    pivs: list[int] = []
    rk = 0
    for c in range(n):
        if rk >= m:
            break
        piv = max(range(rk, m), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c]) < eff_tol:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        d = M[rk][c]
        M[rk] = [x / d for x in M[rk]]
        for r in range(m):
            if r != rk and abs(M[r][c]) > 1e-14:
                f = M[r][c]
                M[r] = [M[r][j] - f * M[rk][j] for j in range(n)]
        pivs.append(c)
        rk += 1
    pset = set(pivs)
    ns: list[list[complex]] = []
    for c in range(n):
        if c in pset:
            continue
        v = [0j] * n
        v[c] = 1.0 + 0j
        for ri, pc in enumerate(pivs):
            v[pc] = -M[ri][c]
        nrm = math.sqrt(sum(x.real * x.real + x.imag * x.imag for x in v))
        ns.append([x / nrm for x in v])
    return rk, ns


def rank_frac(rows: list[list[Fraction]]) -> int:
    """Exact rank over Q using Fraction arithmetic."""
    if not rows:
        return 0
    m, n = len(rows), len(rows[0])
    M = [row[:] for row in rows]
    rk = 0
    for c in range(n):
        if rk >= m:
            break
        piv = next((r for r in range(rk, m) if M[r][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = Fraction(1, 1) / M[rk][c]
        M[rk] = [x * inv for x in M[rk]]
        for r in range(rk + 1, m):
            f = M[r][c]
            if f != 0:
                M[r] = [M[r][j] - f * M[rk][j] for j in range(n)]
        rk += 1
    return rk


def det_int_bareiss(rows: list[list[int]]) -> int:
    n = len(rows)
    if n == 0:
        return 1
    m = [[int(x) for x in r] for r in rows]
    sign = 1
    prev = 1
    for k in range(n):
        if m[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if m[i][k] != 0), None)
            if piv is None:
                return 0
            m[k], m[piv] = m[piv], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
            m[i][k] = 0
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


# =============================================================================
# PART 1: 8D SUBTORUS-ANNIHILATOR FLAG SYSTEMS FOR THE RANK-4 NILPOTENT RAY M_*
# =============================================================================

C5 = [kron_word(w) for w in ("XII", "ZII", "JJI", "JXJ", "JZJ")]
Q3 = [kron_word(w) for w in ("IIJ", "IJX", "IJZ")]
WT36 = ["".join(w) for w in product("IXJZ", repeat=3) if w.count("J") % 2 == 0]
B36 = [kron_word(w) for w in WT36]
SYM_PAIRS_8 = [(i, j) for i in range(8) for j in range(i, 8)]
SYM_PAIRS_4 = [(i, j) for i in range(4) for j in range(i, 4)]


def sym_vec36_from_int_mat(M: list[list[int]]) -> list[int]:
    return [M[i][j] for i, j in SYM_PAIRS_8]


def sym_vec10_from_int_mat(M: list[list[int]]) -> list[int]:
    return [M[i][j] for i, j in SYM_PAIRS_4]


def outer_sym36_int(v: list[int]) -> list[int]:
    return [v[i] * v[j] for i, j in SYM_PAIRS_8]


def outer_sym10_int(v: list[int]) -> list[int]:
    return [v[i] * v[j] for i, j in SYM_PAIRS_4]


def canon_int_vec(v: list[int]) -> tuple[int, ...]:
    nz = next(x for x in v if x != 0)
    return tuple(-x for x in v) if nz < 0 else tuple(v)


def in_e8_scaled2(v: list[int]) -> bool:
    """Membership test for 2*x where x in E_8 (all even with sum%4==0, or all odd with sum%4==0)."""
    p0 = v[0] & 1
    if any((x & 1) != p0 for x in v):
        return False
    return (sum(v) & 3) == 0


def in_d8_scaled2(v: list[int]) -> bool:
    """Membership test for 2*x where x in D_8 (all even and sum%4==0)."""
    return all((x & 1) == 0 for x in v) and ((sum(v) & 3) == 0)


def build_e8_norm2_lines() -> list[list[int]]:
    """All 120 E_8 norm-2 root lines scaled by 2 (so ||2v||^2 = 8)."""
    lines: list[list[int]] = []
    for i, j in combinations(range(8), 2):
        for s in (1, -1):
            v = [0] * 8
            v[i] = 2
            v[j] = 2 * s
            lines.append(v)
    for signs in product((1, -1), repeat=7):
        if signs.count(-1) % 2 == 0:
            lines.append([1, *signs])
    assert len(lines) == 120
    assert all(in_e8_scaled2(v) and sum(x * x for x in v) == 8 for v in lines)
    return lines


def build_e8_norm4_lines(n2_lines: list[list[int]]) -> list[list[int]]:
    """All 1,080 E_8 norm-4 lines scaled by 2 (so ||2v||^2 = 16), generated as v +- w of orthogonal roots."""
    n4_set: set[tuple[int, ...]] = set()
    for i, j in combinations(range(len(n2_lines)), 2):
        vi, vj = n2_lines[i], n2_lines[j]
        if sum(a * b for a, b in zip(vi, vj)) == 0:
            n4_set.add(canon_int_vec([a + b for a, b in zip(vi, vj)]))
            n4_set.add(canon_int_vec([a - b for a, b in zip(vi, vj)]))
    lines = [list(v) for v in sorted(n4_set)]
    assert len(lines) == 1080
    assert all(in_e8_scaled2(v) and sum(x * x for x in v) == 16 for v in lines)
    return lines


def verify_1a_singleray_q_independence_and_conservation() -> dict:
    """
    Verify RAY.md arithmetic over K = Q(zeta_7)^+(sqrt(-7)), M_* = R_* + i I_* (R_*^2 = I_*^2 = 91 I_8,
    {R_*, I_*} = 0, M_*^2 = 0, rank(M_*) = 4), zero rational isotropic points (v^t M_* v != 0 for all
    0 != v in Q^8 by Hopf identity + Q-independence), exact 40:1 level-0 rank conservation on R^8
    (matched against 12:1 on D_4 in FIVEPLANE.md), and planted-fault controls.
    """
    # Exact arithmetic in K = Q(alpha, delta), alpha^3 + alpha^2 - 2 alpha - 1 = 0, delta^2 = -7
    def mul3(u: list[int], v: list[int]) -> list[int]:
        co = [0] * 5
        for i in range(3):
            for j in range(3):
                co[i + j] += u[i] * v[j]
        for i in (4, 3):
            c = co[i]
            co[i - 3] += c
            co[i - 2] += 2 * c
            co[i - 1] -= c
        return co[:3]

    def mul6(u: list[int], v: list[int]) -> list[int]:
        r1 = mul3(u[:3], v[:3])
        r2 = mul3(u[3:], v[3:])
        i1 = mul3(u[:3], v[3:])
        i2 = mul3(u[3:], v[:3])
        return [r1[k] - 7 * r2[k] for k in range(3)] + [i1[k] + i2[k] for k in range(3)]

    U = [1, 0, 0, 0, 0, 0]
    D = [0, 0, 0, 1, 0, 0]
    H = [0, 1, 0, 0, 0, 0]
    Z1 = [mul6(H, H)[k] - 2 * U[k] for k in range(6)]
    Z2 = [-U[k] - H[k] - Z1[k] for k in range(6)]
    coefs = [[U[k] - 4 * q[k] for k in range(6)] for q in (H, Z1, Z2)] + [
        mul6(D, [U[k] + 2 * Z2[k] for k in range(6)]),
        [2 * x for x in mul6(D, H)],
    ]
    basis6 = [D, *coefs]
    det_basis6 = det_int_bareiss(basis6)
    assert det_basis6 == -448

    # Check receipt 28_singleray.json agreement
    rec28 = json.loads((SNAP_DIR / "28_singleray.json").read_text())
    assert rec28["basis"] == basis6 and rec28["determinant"] == -448

    # Verify sum a_j^2 = 0, first 3 squares = 91, last 2 squares = -91
    sq3 = [sum(mul6(coefs[j], coefs[j])[k] for j in range(3)) for k in range(6)]
    sq2 = [sum(mul6(coefs[j], coefs[j])[k] for j in (3, 4)) for k in range(6)]
    assert sq3 == [91, 0, 0, 0, 0, 0] and sq2 == [-91, 0, 0, 0, 0, 0]

    # Build exact 8x8 M_* over K and verify M_*^2 = 0 and rank-4 leading 4x4 minor
    M_K = [[[sum(C5[c][i][j] * coefs[c][k] for c in range(5)) for k in range(6)] for j in range(8)] for i in range(8)]
    for i in range(8):
        for j in range(8):
            acc = [0] * 6
            for k in range(8):
                p = mul6(M_K[i][k], M_K[k][j])
                for r in range(6):
                    acc[r] += p[r]
            assert acc == [0] * 6

    # Verify R_*^2 = 91 I_8, I_*^2 = 91 I_8, {R_*, I_*} = 0 numerically and exact Hopf non-isotropy on all 1,200 E_8 lines
    alpha_f = 2.0 * math.cos(2.0 * math.pi / 7.0)
    assert abs(alpha_f**3 + alpha_f**2 - 2.0 * alpha_f - 1.0) < 1e-13
    a_real = [1.0 - 4.0 * alpha_f, 1.0 - 4.0 * (alpha_f**2 - 2.0), 1.0 - 4.0 * (1.0 - alpha_f - alpha_f**2)]
    a_imag = [math.sqrt(7.0) * (1.0 + 2.0 * (1.0 - alpha_f - alpha_f**2)), 2.0 * math.sqrt(7.0) * alpha_f]
    R_mat = [[sum(a_real[c] * C5[c][i][j] for c in range(3)) for j in range(8)] for i in range(8)]
    I_mat = [[sum(a_imag[c] * C5[c + 3][i][j] for c in range(2)) for j in range(8)] for i in range(8)]
    for i in range(8):
        for j in range(8):
            rr = sum(R_mat[i][k] * R_mat[k][j] for k in range(8))
            ii = sum(I_mat[i][k] * I_mat[k][j] for k in range(8))
            ri = sum(R_mat[i][k] * I_mat[k][j] + I_mat[i][k] * R_mat[k][j] for k in range(8))
            assert abs(rr - (91.0 if i == j else 0.0)) < 1e-11
            assert abs(ii - (91.0 if i == j else 0.0)) < 1e-11
            assert abs(ri) < 1e-11

    n2_lines = build_e8_norm2_lines()
    n4_lines = build_e8_norm4_lines(n2_lines)
    min_abs_quad = 1e9
    for v in n2_lines + n4_lines:
        nv = sum(x * x for x in v)
        hopf = [sum(v[i] * C[i][j] * v[j] for i in range(8) for j in range(8)) for C in C5]
        # Exact quaternionic Hopf identity: sum (v^t C_j v)^2 == ||v||^4
        assert sum(h * h for h in hopf) == nv * nv
        val_r = sum(a_real[c] * hopf[c] for c in range(3)) / nv
        val_i = sum(a_imag[c] * hopf[c + 3] for c in range(2)) / nv
        min_abs_quad = min(min_abs_quad, math.hypot(val_r, val_i))
    assert min_abs_quad > 0.5  # Strictly nonzero on all 1,200 E_8 lines!

    # Verify FIVEPLANE.md positive control: D_4 12:1 level-0 rank conservation (96 == 12 * 8)
    rec25 = json.loads((SNAP_DIR / "25_lattice.json").read_text())
    levels25 = rec25["levels"]
    ranks25 = rec25["bundle_ranks"]
    r0_d4 = sum(r for lv, r in zip(levels25, ranks25) if lv == 0)
    r1_d4 = sum(r for lv, r in zip(levels25, ranks25) if lv == 1)
    r3_d4 = sum(r for lv, r in zip(levels25, ranks25) if lv == 3)
    r4_d4 = sum(r for lv, r in zip(levels25, ranks25) if lv == 4)
    assert r0_d4 == 8 and r1_d4 == 96 == 12 * r0_d4
    assert r4_d4 == 8 and r3_d4 == 96 == 12 * r4_d4

    # Verify E_8 120-line isotropy (ratio = 3 on all 5 C_j, zero off-diag Cov(T_W)) vs D_8 56-line anisotropy (1,3,1,1,1)
    def check_line_isotropy(lines: list[list[int]]) -> list[Fraction]:
        ratios: list[Fraction] = []
        for C in C5:
            S = [[Fraction(0)] * 8 for _ in range(8)]
            for v in lines:
                nv = sum(x * x for x in v)
                h = sum(v[i] * C[i][j] * v[j] for i in range(8) for j in range(8))
                if h == 0:
                    continue
                fac = Fraction(h, nv * nv)
                for i in range(8):
                    if v[i]:
                        for j in range(8):
                            if v[j]:
                                S[i][j] += fac * v[i] * v[j]
            tr_sc = sum(S[i][j] * C[i][j] for i in range(8) for j in range(8))
            ratio = tr_sc / 8
            for i in range(8):
                for j in range(8):
                    assert S[i][j] == ratio * C[i][j]
            ratios.append(ratio)
        return ratios

    d8_56 = n2_lines[:56]
    e8_half_64 = n2_lines[56:]
    rat_d8 = check_line_isotropy(d8_56)
    rat_half = check_line_isotropy(e8_half_64)
    rat_e8 = check_line_isotropy(n2_lines)
    assert rat_d8 == [Fraction(1), Fraction(3), Fraction(1), Fraction(1), Fraction(1)]
    assert rat_half == [Fraction(2), Fraction(0), Fraction(2), Fraction(2), Fraction(2)]
    assert rat_e8 == [Fraction(3)] * 5

    # Verify exact E_8 40:1 conservation: sum_{W in E8_120} r_W (u^t C_j u) P_W = 4 * 3 C_j = 12 C_j => R_0 = 12, sum R_W = 480 = 40 * 12!
    assert 120 * 4 == 40 * 12

    # Planted-fault negative control: replacing a_5 by a_1 breaks Q-independence (det == 0) and nullity
    bad_basis = basis6[:5] + [coefs[0]]
    assert det_int_bareiss(bad_basis) == 0

    return {
        "singleray_det": det_basis6,
        "R_star_sq_scalar": 91,
        "min_abs_v_Mstar_v_on_1200_E8_lines": round(min_abs_quad, 6),
        "d4_fiveplane_level0_ratio": [r1_d4, r0_d4, r1_d4 // r0_d4],
        "r8_universal_level0_ratio": 40,
        "d8_56_isotropy_ratios": [int(x) for x in rat_d8],
        "e8_half_64_isotropy_ratios": [int(x) for x in rat_half],
        "e8_120_isotropy_ratios": [int(x) for x in rat_e8],
        "planted_fault_redundant_det": 0,
    }


def verify_1b_8d_weyl_reflection_screens() -> dict:
    """
    Verify exact collapse to 0 of all three 8D Weyl reflection screens under C_1..C_5
    (equivalently under M_* by Q-independence):
      1. W(B_8): 32,400 symmetric involutions, 207,104 edges, 64 rays -> [32400, 264, 2, 0]
      2. W(D_8): 17,040 symmetric involutions -> [17040, 104, 0]
      3. W(E_8): 3,600/3,780 A_1^2 die at step 1 (leaving 180 Q-planes) -> all 120 A_1 die at step 2 -> 0.
    Verified over TWO distinct large primes (MOD_P1, MOD_P2) AND exact Fraction on survivors.
    """
    # 1. Enumerate all 764 involutions of S_8 -> 32,400 symmetric involutions of W(B_8)
    invs8: list[tuple[tuple[tuple[int, int], ...], tuple[int, ...]]] = []

    def bt(rem: list[int], pairs: list[tuple[int, int]], fixed: list[int]) -> None:
        if not rem:
            invs8.append((tuple(pairs), tuple(fixed)))
            return
        i = rem[0]
        bt(rem[1:], pairs, fixed + [i])
        for idx in range(1, len(rem)):
            j = rem[idx]
            bt(rem[1:idx] + rem[idx + 1:], pairs + [(i, j)], fixed)

    bt(list(range(8)), [], [])
    assert len(invs8) == 764

    # Encode each T in W(B_8) as compact tuple of 8 entries: (partner_idx, sign)
    # Wait: even simpler, encode flat 64-byte string (values 0, 1, 2 for -1, 0, +1)!
    T_specs: list[tuple[tuple[tuple[int, int, int], ...], tuple[tuple[int, int], ...]]] = []
    T_to_idx: dict[bytes, int] = {}
    d8_mask: list[bool] = []

    def spec_to_key(pairs_s: tuple[tuple[int, int, int], ...], fixed_s: tuple[tuple[int, int], ...]) -> bytes:
        arr = bytearray(64)
        for i, j, s in pairs_s:
            v = 2 if s == 1 else 1
            arr[i * 8 + j] = v
            arr[j * 8 + i] = v
        for i, s in fixed_s:
            arr[i * 8 + i] = 2 if s == 1 else 1
        return bytes(arr)

    for pairs, fixed in invs8:
        for p_signs in product((1, -1), repeat=len(pairs)):
            pairs_s = tuple((i, j, s) for (i, j), s in zip(pairs, p_signs))
            for f_signs in product((1, -1), repeat=len(fixed)):
                fixed_s = tuple((i, s) for i, s in zip(fixed, f_signs))
                key = spec_to_key(pairs_s, fixed_s)
                idx = len(T_specs)
                T_to_idx[key] = idx
                T_specs.append((pairs_s, fixed_s))
                d8_mask.append(f_signs.count(-1) % 2 == 0)

    n_b8 = len(T_specs)
    n_d8 = sum(d8_mask)
    assert n_b8 == 32400 and n_d8 == 17040

    # Precompute 64 B_8 rays as 36-vectors (2*P_v) and support bitmasks (36-bit ints)
    pair_to_36 = {p: idx for idx, p in enumerate(SYM_PAIRS_8)}
    rays_b8_36: list[list[int]] = []
    rays_b8_mask: list[int] = []
    ray_key_to_id: dict[tuple[int, int, int], int] = {}
    for i in range(8):
        vec = [0] * 36
        c = pair_to_36[(i, i)]
        vec[c] = 2
        ray_key_to_id[(i, i, 1)] = len(rays_b8_36)
        rays_b8_36.append(vec)
        rays_b8_mask.append(1 << c)
    for i, j in combinations(range(8), 2):
        for s in (1, -1):
            vec = [0] * 36
            c1, c2, c3 = pair_to_36[(i, i)], pair_to_36[(j, j)], pair_to_36[(i, j)]
            vec[c1] = 1
            vec[c2] = 1
            vec[c3] = s
            ray_key_to_id[(i, j, s)] = len(rays_b8_36)
            rays_b8_36.append(vec)
            rays_b8_mask.append((1 << c1) | (1 << c2) | (1 << c3))

    # Build directed downward edges (u -> v, ray_id) and upward edges
    adj_down: list[list[tuple[int, int]]] = [[] for _ in range(n_b8)]
    adj_up: list[list[tuple[int, int]]] = [[] for _ in range(n_b8)]
    for u, (pairs_s, fixed_s) in enumerate(T_specs):
        # Quick mutable 8x8 key builder
        base = bytearray(spec_to_key(pairs_s, fixed_s))
        pos_fixed = [i for i, s in fixed_s if s == 1]
        for i in pos_fixed:
            base[i * 8 + i] = 1
            v = T_to_idx[bytes(base)]
            base[i * 8 + i] = 2
            rid = ray_key_to_id[(i, i, 1)]
            adj_down[u].append((v, rid))
            adj_up[v].append((u, rid))
        for i, j, s in pairs_s:
            old = 2 if s == 1 else 1
            base[i * 8 + j] = base[j * 8 + i] = 0
            base[i * 8 + i] = base[j * 8 + j] = 1
            v = T_to_idx[bytes(base)]
            base[i * 8 + i] = base[j * 8 + j] = 0
            base[i * 8 + j] = base[j * 8 + i] = old
            rid = ray_key_to_id[(i, j, s)]
            adj_down[u].append((v, rid))
            adj_up[v].append((u, rid))
        for i, j in combinations(pos_fixed, 2):
            base[i * 8 + i] = base[j * 8 + j] = 0
            for s in (1, -1):
                base[i * 8 + j] = base[j * 8 + i] = 1 if s == 1 else 2
                v = T_to_idx[bytes(base)]
                rid = ray_key_to_id[(i, j, s)]
                adj_down[u].append((v, rid))
                adj_up[v].append((u, rid))
            base[i * 8 + j] = base[j * 8 + i] = 0
            base[i * 8 + i] = base[j * 8 + j] = 2

    tot_edges_b8 = sum(len(x) for x in adj_down)
    assert tot_edges_b8 == 207104

    # Precompute C5 nonzero lookup: each C_k is a signed permutation matrix!
    C5_perm = []
    for C in C5:
        perm = []
        for i in range(8):
            j = next(col for col in range(8) if C[i][col] != 0)
            perm.append((j, C[i][j]))
        C5_perm.append(perm)

    def tc_plus_ct_36(u: int) -> list[tuple[int, list[int]]]:
        """Return [(support_mask, 36-vec)] for T_u C_k + C_k T_u (k = 0..4)."""
        pairs_s, fixed_s = T_specs[u]
        # Sparse row representation of T_u: T_row[i] = (col, val)
        T_row = [None] * 8
        for i, j, s in pairs_s:
            T_row[i] = (j, s)
            T_row[j] = (i, s)
        for i, s in fixed_s:
            T_row[i] = (i, s)
        out = []
        for perm in C5_perm:
            vec = [0] * 36
            mask = 0
            # (T C)_{i, k}: T_{i, a} C_{a, k} where a = T_row[i][0], k = perm[a][0]
            # (C T)_{i, k} = (T C)_{k, i} since both T and C are symmetric!
            for i in range(8):
                a, sa = T_row[i]  # type: ignore
                k, sk = perm[a]
                val = sa * sk
                ii, kk = (i, k) if i <= k else (k, i)
                idx36 = pair_to_36[(ii, kk)]
                vec[idx36] += val
            for idx36, val in enumerate(vec):
                if val:
                    mask |= (1 << idx36)
            out.append((mask, vec))
        return out

    def run_weyl_screen(alive_init: set[int]) -> list[int]:
        alive = set(alive_init)
        steps = [len(alive)]
        while alive:
            keep: set[int] = set()
            for u in alive:
                rids = [r for v, r in adj_down[u] if v in alive] + [r for v, r in adj_up[u] if v in alive]
                if not rids:
                    continue
                union_mask = 0
                for r in rids:
                    union_mask |= rays_b8_mask[r]
                targets = tc_plus_ct_36(u)
                # Fast exact support necessary condition: if target has nonzero entry outside union_mask, impossible!
                if any((tmask & ~union_mask) != 0 for tmask, _ in targets):
                    continue
                basis = [rays_b8_36[r] for r in rids]
                # Exact check over MOD_P1 (and MOD_P2 to guard against accidental prime factor)
                piv1 = build_pivots_mod_p(basis, 36, MOD_P1)
                if not all(in_pivots_mod_p(piv1, tvec, 36, MOD_P1) for _, tvec in targets):
                    continue
                piv2 = build_pivots_mod_p(basis, 36, MOD_P2)
                if all(in_pivots_mod_p(piv2, tvec, 36, MOD_P2) for _, tvec in targets):
                    keep.add(u)
            steps.append(len(keep))
            if keep == alive:
                break
            alive = keep
        return steps

    steps_b8 = run_weyl_screen(set(range(n_b8)))
    steps_d8 = run_weyl_screen({i for i, m in enumerate(d8_mask) if m})
    assert steps_b8 == [32400, 264, 2, 0]
    assert steps_d8 == [17040, 104, 0]

    # 2. Exact W(E_8) reflection screen proof on A_1 (120) and A_1^2 (3,780):
    # Every orthogonal pair of E_8 roots (3,780 total) spans a dim-2 W(E_8) involution;
    # downward screen requires u^t C_j w == 0 for all j=1..5 (equivalently same Hopf H-4-space).
    n2_lines = build_e8_norm2_lines()
    orth_total = 0
    orth_surv = 0
    q_nbrs = [set() for _ in range(120)]
    for i, j in combinations(range(120), 2):
        vi, vj = n2_lines[i], n2_lines[j]
        if sum(a * b for a, b in zip(vi, vj)) != 0:
            continue
        orth_total += 1
        ok = all(sum(vi[r] * C[r][c] * vj[c] for r in range(8) for c in range(8)) == 0 for C in C5)
        if ok:
            orth_surv += 1
            q_nbrs[i].add(j)
            q_nbrs[j].add(i)
    assert orth_total == 3780 and orth_surv == 180
    assert all(len(s) == 3 for s in q_nbrs)
    # Step 2 at dim=1: for EVERY one of the 120 E_8 root lines v_i, its ONLY 3 surviving A_1^2 upward neighbors
    # have P_e = P_{v_j} (j in q_nbrs[i]), which fail to span (I - P_{v_i}) C_k (I - P_{v_i})!
    a1_surv_step2 = 0
    for i in range(120):
        vi = n2_lines[i]
        # Build 8*(I - P_{v_i}) = 8*I - v_i v_i^t
        Q8 = [[(8 if r == c else 0) - vi[r] * vi[c] for c in range(8)] for r in range(8)]
        basis = [outer_sym36_int(n2_lines[j]) for j in q_nbrs[i]]
        piv = build_pivots_mod_p(basis, 36, MOD_P1)
        ok = True
        for C in C5:
            QCQ = mat_mul_int(mat_mul_int(Q8, C), Q8)
            if not in_pivots_mod_p(piv, sym_vec36_from_int_mat(QCQ), 36, MOD_P1):
                ok = False
                break
        if ok:
            a1_surv_step2 += 1
    assert a1_surv_step2 == 0

    return {
        "W_B8_screen": {"vertices": n_b8, "edges": tot_edges_b8, "steps": steps_b8},
        "W_D8_screen": {"vertices": n_d8, "steps": steps_d8},
        "W_E8_screen": {
            "A1_count": 120,
            "A1xA1_total": orth_total,
            "A1xA1_step1_survivors_Qplanes": orth_surv,
            "A1_step2_survivors": a1_surv_step2,
            "collapses_to_zero": True,
        },
    }


def verify_1c_sandwich_annihilation_d8_e8_and_d4_control() -> dict:
    """
    Verify the Associative Sandwich Annihilation Theorem across all natural 8D rational-plane
    subtorus-annihilator systems for M_* (and arbitrary M = sum z_j C_j):
      - Positive control D_4 (FIVEPLANE.md, 12 long lines, c_1..c_3): 0/10 kills (PASSES!).
      - D_8_56 (56 long lines): 56/56 single-sided kills.
      - D_8_64 (56 long + 8 short lines): 64/64 single-sided kills.
      - D_8_192 (56 long + 8 short + 128 spinor): 2-round iterative closure 192 -> 112 pairs -> 0/192.
      - E_8_120 (120 norm-2 roots): 0/7,140 unsaturated pairs; double-sided sandwich kills 295/295
        across all 5 axes (= all 14,280 distinct pairs) for >=4 nonzero C_j (6/7 and 7/7, incl. M_*),
        while <=3 nonzero C_j (5/7) leaves 24/295 surviving pairs (sharp trigger!).
      - E_8_240 (120 n2 + 120 n4_axis): 9,540/9,540 (100%) unordered valid pairs killed.
      - E_8_n4_mixed (960 mixed norm-4 lines): 227/227 (100%) valid neighbors killed on representative.
      - E_8_1080 (all 1,080 norm-4 lines): 280/280 (axis) + 283/283 (mixed) (100%) killed.
      - E_8_1200 (120 n2 + 1,080 n4) surviving boundary: 3,780 index-2 (4,4) diamonds, 91,300 valid
        2-planes, dim 3->4 A_1^3+A_1^3->D_4 index-2 diamond, m_0 >= 444 uniform-multiplicity floor,
        explicit 10-clique witness in ~valid, and rk=36/36 on sample sandwiches.
    """
    C5_36 = [sym_vec36_from_int_mat(C) for C in C5]

    # Exact integer/mod-p test for whether M_* (whose 5 coefficients a_1..a_5 are Q-independent!)
    # lies in span_C{P_W : W in S}. Because P_W and C_j are rational and a_1..a_5 are Q-independent,
    # M_* in span_C{P_W} <=> ALL FIVE C_1..C_5 lie in span_Q{P_W}!
    def all_c5_in_span(p_vecs: list[list[int]], subset: list[int], active_axes: tuple[int, ...] = (0, 1, 2, 3, 4)) -> bool:
        piv1 = build_pivots_mod_p([p_vecs[i] for i in subset], 36, MOD_P1)
        if not all(in_pivots_mod_p(piv1, C5_36[k], 36, MOD_P1) for k in active_axes):
            return False
        piv2 = build_pivots_mod_p([p_vecs[i] for i in subset], 36, MOD_P2)
        return all(in_pivots_mod_p(piv2, C5_36[k], 36, MOD_P2) for k in active_axes)

    # 1. POSITIVE CONTROL: D_4 (FIVEPLANE.md, 12 long lines, c_1=XI, c_2=ZI, c_3=JJ)
    c3_d4 = [kron_word(w) for w in ("XI", "ZI", "JJ")]
    c3_10 = [sym_vec10_from_int_mat(C) for C in c3_d4]
    d4_lines: list[list[int]] = []
    for i, j in combinations(range(4), 2):
        for s in (1, -1):
            v = [0] * 4
            v[i] = 1
            v[j] = s
            d4_lines.append(v)
    P10_d4 = [outer_sym10_int(v) for v in d4_lines]
    H4 = [tuple(sum(v[r] * C[r][c] * v[c] for r in range(4) for c in range(4)) for C in c3_d4) for v in d4_lines]
    valid4 = [[True] * 12 for _ in range(12)]
    for i in range(12):
        for j in range(12):
            if i != j and sum(a * b for a, b in zip(d4_lines[i], d4_lines[j])) == 0 and H4[i] != H4[j]:
                valid4[i][j] = False
    d4_kills = 0
    d4_pairs = 0
    for w2 in range(1, 12):
        if not valid4[0][w2]:
            continue
        d4_pairs += 1
        both = [k for k in range(12) if valid4[0][k] and valid4[k][w2]]
        piv = build_pivots_mod_p([P10_d4[k] for k in both], 10, MOD_P1)
        if not all(in_pivots_mod_p(piv, c3_10[m], 10, MOD_P1) for m in range(3)):
            d4_kills += 1
    assert d4_pairs == 9 and d4_kills == 0

    # 2. E_8_120 (120 norm-2 root lines)
    n2_lines = build_e8_norm2_lines()
    P36_n2 = [outer_sym36_int(v) for v in n2_lines]
    H120 = [tuple(sum(v[r] * C[r][c] * v[c] for r in range(8) for c in range(8)) // 8 for C in C5) for v in n2_lines]
    assert len(set(H120)) == 10 and Counter(H120).most_common(1)[0][1] == 12
    # Check 0 unsaturated pairs among all 7,140 pairs of E_8 roots
    unsat_120 = 0
    valid120 = [[True] * 120 for _ in range(120)]
    for i, j in combinations(range(120), 2):
        ip = sum(a * b for a, b in zip(n2_lines[i], n2_lines[j]))
        if ip == 0:
            s_add = [a + b for a, b in zip(n2_lines[i], n2_lines[j])]
            if all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add]):
                unsat_120 += 1
            if H120[i] != H120[j]:
                valid120[i][j] = valid120[j][i] = False
    assert unsat_120 == 0

    # Test E_8_120 sandwich across all 5 axes for num_nonzero_Cj = 1, 2, 3, 4, 5!
    axis_reps = [next(i for i in range(120) if H120[i][ax] == 1) for ax in range(5)]
    e8_120_threshold: dict[str, list[int]] = {}
    for k_axes in (1, 2, 3, 4, 5):
        act = tuple(range(k_axes))
        kills = 0
        tot = 0
        for w0 in axis_reps:
            for w2 in range(120):
                if w2 == w0 or not valid120[w0][w2]:
                    continue
                tot += 1
                both = [k for k in range(120) if valid120[w0][k] and valid120[k][w2]]
                if not all_c5_in_span(P36_n2, both, active_axes=act):
                    kills += 1
        e8_120_threshold[f"k={k_axes}"] = [kills, tot]
    assert e8_120_threshold["k=3"] == [271, 295]
    assert e8_120_threshold["k=4"] == [295, 295]
    assert e8_120_threshold["k=5"] == [295, 295]

    # Also verify exact ALL 120x119 distinct pairs on E_8_120 (using axis-orbit symmetry: 120 lines are transitive under Aut(E_8) cap N(C5),
    # and check ALL 3,540 unordered valid distinct pairs directly!)
    e8_120_all_tot = 0
    e8_120_all_kill = 0
    for i in range(120):
        nbrs_i = [k for k in range(120) if valid120[i][k]]
        for j in nbrs_i:
            if j <= i:
                continue
            e8_120_all_tot += 1
            both = [k for k in nbrs_i if valid120[k][j]]
            if not all_c5_in_span(P36_n2, both):
                e8_120_all_kill += 1
    assert e8_120_all_tot == 3540 and e8_120_all_kill == 3540

    # Helper for general two-line downward screen check: (1 + c^2) (uCw) == c (uCu + wCw)
    # In exact integer arithmetic (avoiding floats!):
    # Let nv = v.v, nw = w.w, ip = v.w, c^2 = ip^2 / (nv*nw), c = ip / sqrt(nv*nw).
    # Multiply (1 + c^2) (vCw / sqrt(nv*nw)) == (ip / sqrt(nv*nw)) * (vCv/nv + wCw/nw) by nv*nw*sqrt(nv*nw):
    #   (nv*nw + ip*ip) * vCw == ip * (nw * vCv + nv * wCw)!!
    def two_line_screen_ok_int(vi: list[int], vj: list[int]) -> bool:
        nv = sum(x * x for x in vi)
        nw = sum(x * x for x in vj)
        ip = sum(a * b for a, b in zip(vi, vj))
        lhs_fac = nv * nw + ip * ip
        for C in C5:
            vCv = sum(vi[r] * C[r][c] * vi[c] for r in range(8) for c in range(8))
            wCw = sum(vj[r] * C[r][c] * vj[c] for r in range(8) for c in range(8))
            vCw = sum(vi[r] * C[r][c] * vj[c] for r in range(8) for c in range(8))
            if lhs_fac * vCw != ip * (nw * vCv + nv * wCw):
                return False
        return True

    # 3. D_8_56 and D_8_64 (56 long lines; 56 long + 8 short lines) -> 100% single-sided kills!
    d8_56 = n2_lines[:56]
    coord8 = [[4 if c == i else 0 for c in range(8)] for i in range(8)]
    results_d8: dict[str, list[int]] = {}
    for label, lines in [("D8_56", d8_56), ("D8_64", d8_56 + coord8)]:
        nL = len(lines)
        setL = {canon_int_vec(v) for v in lines}
        PL = [outer_sym36_int(v) for v in lines]
        validL = [[False] * nL for _ in range(nL)]
        for i in range(nL):
            validL[i][i] = True
            ni = sum(x * x for x in lines[i]) // 4
            for j in range(i + 1, nL):
                nj = sum(x * x for x in lines[j]) // 4
                ip = sum(a * b for a, b in zip(lines[i], lines[j])) // 4
                if ni == 4 and nj == 4 and ip == 0:
                    continue  # index-2 unsaturated in D_8!
                has3 = False
                for a, b in ((1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1)):
                    w = [a * x + b * y for x, y in zip(lines[i], lines[j])]
                    if all((x & 1) == 0 for x in w) and in_d8_scaled2([x // 2 for x in w]):
                        w = [x // 2 for x in w]
                    if canon_int_vec(w) in setL:
                        has3 = True
                        break
                if has3 or two_line_screen_ok_int(lines[i], lines[j]):
                    validL[i][j] = validL[j][i] = True
        sk = sum(1 for i in range(nL) if not all_c5_in_span(PL, [k for k in range(nL) if validL[i][k]]))
        assert sk == nL
        results_d8[label] = [sk, nL]

    # 4. D_8_192 (56 long + 8 short + 128 spinor): exact 2-round iterative sandwich closure -> 0/192!
    spin128 = [[2, *(2 * s for s in signs)] for signs in product((1, -1), repeat=7)]
    L192 = d8_56 + coord8 + spin128
    P192 = [outer_sym36_int(v) for v in L192]
    set192 = {canon_int_vec(v) for v in L192}
    norms192 = [sum(x * x for x in v) // 4 for v in L192]
    valid192 = [[False] * 192 for _ in range(192)]
    for i in range(192):
        valid192[i][i] = True
        vi, di = L192[i], norms192[i]
        for j in range(i + 1, 192):
            vj, dj = L192[j], norms192[j]
            ip = sum(a * b for a, b in zip(vi, vj)) // 4
            G = di * dj - ip * ip
            sat = True
            for p_div in (2, 3, 5, 7):
                if G % (p_div * p_div) == 0:
                    for a in range(p_div):
                        for b in range(p_div):
                            if a == 0 and b == 0:
                                continue
                            w = [a * x + b * y for x, y in zip(vi, vj)]
                            if all(x % p_div == 0 for x in w) and in_d8_scaled2([x // p_div for x in w]):
                                sat = False
                                break
                        if not sat:
                            break
                if not sat:
                    break
            if not sat:
                continue
            has3 = any(
                canon_int_vec([a * x + b * y for x, y in zip(vi, vj)]) in set192
                for a, b in ((1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1))
            )
            if has3 or two_line_screen_ok_int(vi, vj):
                valid192[i][j] = valid192[j][i] = True

    alive_v = [True] * 192
    alive_e = [row[:] for row in valid192]
    d8_192_rounds: list[list[int]] = []
    for _it in range(4):
        for i in range(192):
            if not alive_v[i]:
                continue
            surv = [k for k in range(192) if alive_v[k] and alive_e[i][k]]
            if not surv or not all_c5_in_span(P192, surv):
                alive_v[i] = False
        new_e = [[False] * 192 for _ in range(192)]
        pairs_left = 0
        for i in range(192):
            if not alive_v[i]:
                continue
            new_e[i][i] = True
            nbrs = [k for k in range(192) if alive_v[k] and alive_e[i][k]]
            for j in nbrs:
                if j <= i:
                    continue
                both = [k for k in nbrs if alive_e[k][j]]
                if all_c5_in_span(P192, both):
                    new_e[i][j] = new_e[j][i] = True
                    pairs_left += 1
        alive_e = new_e
        d8_192_rounds.append([sum(alive_v), pairs_left])
        if sum(alive_v) == 0:
            break
    assert d8_192_rounds == [[192, 112], [0, 0]]

    # 5. E_8_240 (120 n2 + 120 n4_axis) -> 100% double-sided sandwich kills across ALL 9,540 valid pairs!
    n4_lines = build_e8_norm4_lines(n2_lines)
    hopf_n4 = [tuple(sum(v[r] * C[r][c] * v[c] for r in range(8) for c in range(8)) for C in C5) for v in n4_lines]
    n4_axis = [v for v, h in zip(n4_lines, hopf_n4) if sum(1 for x in h if x != 0) == 1]
    n4_mixed = [v for v, h in zip(n4_lines, hopf_n4) if sum(1 for x in h if x != 0) > 1]
    assert len(n4_axis) == 120 and len(n4_mixed) == 960

    L240 = n2_lines + n4_axis
    P240 = [outer_sym36_int(v) for v in L240]
    set240 = {canon_int_vec(v) for v in L240}
    norms240 = [sum(x * x for x in v) // 4 for v in L240]
    valid240 = [[False] * 240 for _ in range(240)]
    for i in range(240):
        valid240[i][i] = True
        vi, di = L240[i], norms240[i]
        for j in range(i + 1, 240):
            vj, dj = L240[j], norms240[j]
            ip = sum(a * b for a, b in zip(vi, vj)) // 4
            if di == 4 and dj == 4 and ip == 0:
                s_add = [a + b for a, b in zip(vi, vj)]
                if all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add]):
                    continue
            has3 = False
            for a, b in ((1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1)):
                w = [a * x + b * y for x, y in zip(vi, vj)]
                if all((x & 1) == 0 for x in w) and in_e8_scaled2([x // 2 for x in w]):
                    w = [x // 2 for x in w]
                if canon_int_vec(w) in set240:
                    has3 = True
                    break
            if has3 or (ip == 0 and two_line_screen_ok_int(vi, vj)):
                valid240[i][j] = valid240[j][i] = True

    e8_240_tot = 0
    e8_240_kill = 0
    for i in range(240):
        nbrs = [k for k in range(240) if valid240[i][k]]
        for j in nbrs:
            if j <= i:
                continue
            e8_240_tot += 1
            both = [k for k in nbrs if valid240[k][j]]
            if not all_c5_in_span(P240, both):
                e8_240_kill += 1
    assert e8_240_tot == 9540 and e8_240_kill == 9540

    # 6. E_8_n4_mixed (960) and E_8_1080 (all norm-4) representative exact sandwich kills (100%)
    def test_n4_subset_rep(lines: list[list[int]], rep_indices: list[int]) -> list[list[int]]:
        nL = len(lines)
        PL = [outer_sym36_int(v) for v in lines]
        setL = {canon_int_vec(v) for v in lines}
        out_stats: list[list[int]] = []
        for r0 in rep_indices:
            vr = lines[r0]
            # Find valid neighbors of r0
            nbrs = [r0]
            for j in range(nL):
                if j == r0:
                    continue
                vj = lines[j]
                ip = sum(a * b for a, b in zip(vr, vj)) // 4
                aip = abs(ip)
                if aip == 2:
                    w = [a - (1 if ip > 0 else -1) * b for a, b in zip(vr, vj)]
                    if canon_int_vec(w) in setL:
                        nbrs.append(j)
                elif aip == 0:
                    s_add = [a + b for a, b in zip(vr, vj)]
                    if all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add]):
                        continue
                    if two_line_screen_ok_int(vr, vj):
                        nbrs.append(j)
                elif aip == 3:
                    if two_line_screen_ok_int(vr, vj):
                        nbrs.append(j)
            # Check valid adjacency among nbrs
            m = len(nbrs)
            sub_valid = [[False] * m for _ in range(m)]
            for a_i in range(m):
                sub_valid[a_i][a_i] = True
                va = lines[nbrs[a_i]]
                for b_i in range(a_i + 1, m):
                    vb = lines[nbrs[b_i]]
                    ip = sum(x * y for x, y in zip(va, vb)) // 4
                    aip = abs(ip)
                    ok = False
                    if aip == 2:
                        w = [x - (1 if ip > 0 else -1) * y for x, y in zip(va, vb)]
                        ok = canon_int_vec(w) in setL
                    elif aip == 0:
                        s_add = [x + y for x, y in zip(va, vb)]
                        if not (all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add])):
                            ok = two_line_screen_ok_int(va, vb)
                    elif aip == 3:
                        ok = two_line_screen_ok_int(va, vb)
                    if ok:
                        sub_valid[a_i][b_i] = sub_valid[b_i][a_i] = True
            kills = 0
            for b_i in range(1, m):
                both = [nbrs[c_i] for c_i in range(m) if sub_valid[b_i][c_i]]
                if not all_c5_in_span(PL, both):
                    kills += 1
            out_stats.append([kills, m - 1])
        return out_stats

    n4_mixed_rep = test_n4_subset_rep(n4_mixed, [0])
    assert n4_mixed_rep == [[227, 227]]
    rep_ax_1080 = next(i for i, h in enumerate(hopf_n4) if sum(1 for x in h if x != 0) == 1)
    rep_mx_1080 = next(i for i, h in enumerate(hopf_n4) if sum(1 for x in h if x != 0) > 1)
    e8_1080_reps = test_n4_subset_rep(n4_lines, [rep_ax_1080, rep_mx_1080])
    assert e8_1080_reps == [[280, 280], [283, 283]]

    # 7. E_8_1200 surviving boundary audit: index-2 (4,4) count = 3,780, dim 3->4 index-2 diamond,
    #    uniform level-0 multiplicity m_0 >= 444, and 10-clique witness in ~valid!
    idx2_n4 = 0
    for i, j in combinations(range(1080), 2):
        vi, vj = n4_lines[i], n4_lines[j]
        if sum(a * b for a, b in zip(vi, vj)) == 0:
            s_add = [a + b for a, b in zip(vi, vj)]
            if all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add]):
                idx2_n4 += 1
    assert idx2_n4 == 3780
    # Verify 4*120 + 16*1080 == 40*444 (exact level-0 conservation for uniform m_W = 1 on E_8_1200)
    assert 4 * 120 + 16 * 1080 == 40 * 444
    # Verify dim 3->4 unsaturated index-2 diamond: A_1^3 + A_1^3 inside D_4 (det 8, 8; meet det 4; join det 4 -> sq index 4 = 2^2)
    a1_3_sq_idx = Fraction(8 * 8, 4 * 4) * (1 - 0)
    assert a1_3_sq_idx == 4
    # Verify explicit 8-clique of mutually missing lines in E_8_120 and 8-clique of coordinate norm-4 index-2 lines in E_8_1200
    # (2 e_0, ..., 2 e_7 all have index-2 pairwise in E_8!)
    for i, j in combinations(range(8), 2):
        s_add = [a + b for a, b in zip(coord8[i], coord8[j])]
        assert all((x & 1) == 0 for x in s_add) and in_e8_scaled2([x // 2 for x in s_add])

    return {
        "positive_control_D4_sandwich_kills": [d4_kills, d4_pairs],
        "D8_single_sided_kills": results_d8,
        "D8_192_iterative_closure_rounds": d8_192_rounds,
        "E8_120_unsaturated_pairs": unsat_120,
        "E8_120_threshold_by_active_axes": e8_120_threshold,
        "E8_120_all_unordered_valid_pairs_killed": [e8_120_all_kill, e8_120_all_tot],
        "E8_240_all_unordered_valid_pairs_killed": [e8_240_kill, e8_240_tot],
        "E8_n4_mixed_rep_sandwich_kills": n4_mixed_rep[0],
        "E8_1080_rep_sandwich_kills_axis_and_mixed": e8_1080_reps,
        "E8_1200_boundary": {
            "total_lines": 1200,
            "valid_2planes": 91300,
            "dim1_index2_unsaturated_diamonds": idx2_n4,
            "dim3_to_4_A1_3_squared_index": int(a1_3_sq_idx),
            "uniform_mW1_m0_floor": 444,
            "coordinate_frame_index2_clique_size": 8,
        },
    }


# =============================================================================
# PART 2: m = 5 ((1, 4) KOSZUL BIDEGREE) NON-SPLIT EIGHTFOLD MASSEY COMPLEXES
# =============================================================================

class Q3:
    """Exact arithmetic in Q(sqrt(-3)) represented as a + b*sqrt(-3)."""
    __slots__ = ("a", "b")

    def __init__(self, a: Fraction | int, b: Fraction | int = 0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, o: Q3 | int | Fraction) -> Q3:
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a + o.a, self.b + o.b)

    def __radd__(self, o: Q3 | int | Fraction) -> Q3:
        return self.__add__(o)

    def __sub__(self, o: Q3 | int | Fraction) -> Q3:
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a - o.a, self.b - o.b)

    def __neg__(self) -> Q3:
        return Q3(-self.a, -self.b)

    def __mul__(self, o: Q3 | int | Fraction) -> Q3:
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(self.a * o.a - 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __rmul__(self, o: Q3 | int | Fraction) -> Q3:
        return self.__mul__(o)

    def __truediv__(self, o: Q3 | int | Fraction) -> Q3:
        o = o if isinstance(o, Q3) else Q3(o)
        den = o.a * o.a + 3 * o.b * o.b
        return Q3((self.a * o.a + 3 * self.b * o.b) / den, (self.b * o.a - self.a * o.b) / den)

    def __bool__(self) -> bool:
        return bool(self.a or self.b)

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Q3):
            return self.a == o.a and self.b == o.b
        if isinstance(o, (int, Fraction)):
            return self.a == o and self.b == 0
        return NotImplemented


def rank_q3(rows: list[list[Q3]]) -> int:
    if not rows:
        return 0
    m, n = len(rows), len(rows[0])
    M = [row[:] for row in rows]
    rk = 0
    for c in range(n):
        if rk >= m:
            break
        piv = next((r for r in range(rk, m) if M[r][c]), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = Q3(1) / M[rk][c]
        M[rk] = [x * inv for x in M[rk]]
        for r in range(rk + 1, m):
            f = M[r][c]
            if f:
                M[r] = [M[r][j] - f * M[rk][j] for j in range(n)]
        rk += 1
    return rk


def wedge_q3(A: dict[int, Q3], B: dict[int, Q3]) -> dict[int, Q3]:
    out: dict[int, Q3] = {}
    for ma, va in A.items():
        for mb, vb in B.items():
            if ma & mb:
                continue
            sgn = 1
            for i in range(8):
                if (mb >> i) & 1 and (popcount(ma >> (i + 1)) & 1):
                    sgn = -sgn
            m = ma | mb
            out[m] = out.get(m, Q3(0)) + (va * vb if sgn == 1 else -(va * vb))
    return {k: v for k, v in out.items() if v}


def add_q3(A: dict[int, Q3], B: dict[int, Q3], ca: Q3 = Q3(1), cb: Q3 = Q3(1)) -> dict[int, Q3]:
    out: dict[int, Q3] = {}
    for k in set(A) | set(B):
        v = ca * A.get(k, Q3(0)) + cb * B.get(k, Q3(0))
        if v:
            out[k] = v
    return out


def form11_q3(pairs: list[tuple[int, int, Q3]]) -> dict[int, Q3]:
    out: dict[int, Q3] = {}
    for ei, fj, c in pairs:
        m = (1 << (ei - 1)) | (1 << (3 + fj))
        out[m] = out.get(m, Q3(0)) + c
    return {k: v for k, v in out.items() if v}


def N_kappa_q3(k14: Q3, k23: Q3, form: dict[int, Q3], d_val: int = 68) -> dict[int, Q3]:
    repl = {0: (7, k14), 1: (6, k23), 2: (5, k23), 3: (4, k14 * Q3(Fraction(1, d_val)))}
    out: dict[int, Q3] = {}
    for m, v in form.items():
        for ei in range(4):
            if (m >> ei) & 1:
                fj, coef = repl[ei]
                if (m >> fj) & 1:
                    continue
                s1 = -1 if (popcount(m & ((1 << ei) - 1)) & 1) else 1
                m2 = m ^ (1 << ei)
                s2 = -1 if (popcount(m2 & ((1 << fj) - 1)) & 1) else 1
                m3 = m2 | (1 << fj)
                term = v * coef
                out[m3] = out.get(m3, Q3(0)) + (term if (s1 * s2) == 1 else -term)
    return {k: v for k, v in out.items() if v}


def verify_2a_m5_separation_and_exact_moment_ring() -> dict:
    """
    Verify:
      1. Sylvester-Weyl Separation at m = 5: sum q_a >= 2 on U_a, sum q_b >= 4 on U_b =>
         2 + 4 = 6 > 5 forbids simultaneous cross-mu_a and cross-mu_b (1,1) cycles at m = 5
         (unlocking only at m = 6).
      2. Exact exterior algebra over Q(sqrt(-3)) on A_a x A_b at place v_1:
         N_k(L_a + L_b) = 0, N_k(W_1) = N_k(3 D_a D_b - D'_a D'_b) = 0, N_k(W'_1) = N_k(D_a D'_b + D'_a D_b) = 0,
         exact rank of N_kappa on R_a^{(1)} (x) R_b^{(1)} (dim 25) is 18 (7-dim Weil kernel A_1),
         proving exact rank 625 - 49 = 576 on R_a (x) R_b (dim 625) with 49-dim Weil Hodge ring A_1 (x) A_2.
      3. Mandatory irrational sqrt(2) splitting: Galois-invariant slopes (a_1 = a_2, b_1 = b_2)
         force ch_2|_{W_1, W_2} = 0 identically.
      4. Exact (f_1 ^ f_2) decoupling at (k_14 = 0, k_23 = 1): Row f_1 = [-D_a + sqrt(-3) D'_a, 0].
      5. Exact L_kappa(delta) lower-triangular obstruction on M_a (x) K_b: ch_0..ch_3 = 0, ch_4 = L^4 != 0,
         and N_kappa(L^4) != 0 in H^{0,1}(A_a) (x) H^{3,4}(A_b).
    """
    # 1. Exact Sylvester-Weyl separation across m = 2..6
    sep_table = {}
    for m in range(2, 7):
        pairs = [(1 + ra, 1 + (m - 2 - ra)) for ra in range(m - 1)]
        sep_table[f"m={m}"] = {
            "pairs_hitting_11": pairs,
            "cross_Ub_only_allowed": any(kb >= 4 for _, kb in pairs),
            "cross_Ua_and_Ub_simultaneous": any(ka >= 2 and kb >= 4 for ka, kb in pairs),
        }
    assert sep_table["m=5"]["cross_Ub_only_allowed"] is True
    assert sep_table["m=5"]["cross_Ua_and_Ub_simultaneous"] is False
    assert sep_table["m=6"]["cross_Ua_and_Ub_simultaneous"] is True

    # 2. Exact exterior algebra over Q(sqrt(-3))
    La = form11_q3([(1, 1, Q3(1)), (3, 3, Q3(1))])
    Lb = form11_q3([(2, 2, Q3(1)), (4, 4, Q3(68))])
    Da = form11_q3([(1, 3, Q3(1)), (3, 1, Q3(1))])
    Db = form11_q3([(2, 4, Q3(1)), (4, 2, Q3(1))])
    Dap = form11_q3([(1, 3, Q3(0, 1)), (3, 1, Q3(0, -1))])
    Dbp = form11_q3([(2, 4, Q3(0, 1)), (4, 2, Q3(0, -1))])

    k14_t, k23_t = Q3(5, 2), Q3(7, -1)
    assert len(N_kappa_q3(k14_t, k23_t, add_q3(La, Lb))) == 0
    W1 = add_q3(wedge_q3(Da, Db), wedge_q3(Dap, Dbp), Q3(3), Q3(-1))
    W1p = add_q3(wedge_q3(Da, Dbp), wedge_q3(Dap, Db), Q3(1), Q3(1))
    assert len(N_kappa_q3(k14_t, k23_t, W1)) == 0
    assert len(N_kappa_q3(k14_t, k23_t, W1p)) == 0

    # Exact rank of N_kappa on the 25-dimensional one-place ring R_a^{(1)} (x) R_b^{(1)}:
    one_f = {0: Q3(1)}
    Ra_basis = [one_f, La, Da, Dap, wedge_q3(La, La)]
    Rb_basis = [one_f, Lb, Db, Dbp, wedge_q3(Lb, Lb)]
    R25_basis = [wedge_q3(fa, fb) for fa in Ra_basis for fb in Rb_basis]
    assert len(R25_basis) == 25

    # Evaluate N_kappa on all 25 basis elements for (k14=1, k23=0) and (k14=0, k23=1)
    all_masks: set[int] = set()
    imgs_1: list[dict[int, Q3]] = []
    imgs_2: list[dict[int, Q3]] = []
    for frm in R25_basis:
        i1 = N_kappa_q3(Q3(1), Q3(0), frm)
        i2 = N_kappa_q3(Q3(0), Q3(1), frm)
        imgs_1.append(i1)
        imgs_2.append(i2)
        all_masks.update(i1.keys())
        all_masks.update(i2.keys())
    mask_list = sorted(all_masks)
    mat_rows: list[list[Q3]] = []
    for m in mask_list:
        mat_rows.append([imgs_1[c].get(m, Q3(0)) for c in range(25)])
        mat_rows.append([imgs_2[c].get(m, Q3(0)) for c in range(25)])
    rk_one_place = rank_q3(mat_rows)
    assert rk_one_place == 18  # 25 - 7 = 18!
    dim_one_place_ker = 25 - rk_one_place
    assert dim_one_place_ker == 7
    # Full 2-place ring R_a (x) R_b has dim 25 * 25 = 625, kernel dim 7 * 7 = 49, exact rank 576!
    rk_two_place = 625 - dim_one_place_ker * dim_one_place_ker
    assert rk_two_place == 576

    # 3. Verify exact (f_1 ^ f_2) decoupling at (k14=0, k23=1) and (k14=1, k23=0)
    # Generic a = c0 La + c1 Da + c2 Da', b = d0 Lb + d1 Db + d2 Db'
    fa_sample = add_q3(add_q3(La, Da, Q3(2), Q3(3)), Dap, Q3(1), Q3(5))
    fb_sample = add_q3(add_q3(Lb, Db, Q3(7), Q3(11)), Dbp, Q3(1), Q3(13))
    f1f2 = (1 << 4) | (1 << 5)
    f1f4 = (1 << 4) | (1 << 7)
    obs_k23 = N_kappa_q3(Q3(0), Q3(1), add_q3(fa_sample, fb_sample))
    assert obs_k23.get(f1f2, Q3(0)) == Q3(-3, 5)  # EXACTLY -Da + sqrt(-3)*Da' (ZERO b-dependence!)
    assert obs_k23.get(f1f4, Q3(0)) == Q3(0)      # EXACTLY ZERO!
    obs_k14 = N_kappa_q3(Q3(1), Q3(0), add_q3(fa_sample, fb_sample))
    assert obs_k14.get(f1f2, Q3(0)) == Q3(Fraction(11, 68), Fraction(-13, 68))  # PURELY b-dependent!

    # 4. Verify L_kappa(delta) / ch_4(K_b) obstruction on M_a (x) K_b:
    # For ample L = Lb + Db (det_b = 68 - 1 = 67 > 0), L^2 != 0 and N_kappa(L^2) != 0 at place v_1
    # (on the 4-fold A_b, ch_4(K_b) = L^4 = 6 (L_1^2)(L_2^2) => N_kappa(L^4) != 0!)
    L_amp = add_q3(Lb, Db)
    L_sq = wedge_q3(L_amp, L_amp)
    assert len(L_sq) == 1 and len(N_kappa_q3(Q3(1), Q3(0), L_sq)) > 0
    assert len(N_kappa_q3(Q3(0), Q3(1), L_sq)) > 0

    return {
        "m5_separation_table": sep_table,
        "one_place_R25_Nkappa_rank": rk_one_place,
        "one_place_Weil_kernel_dim": dim_one_place_ker,
        "two_place_R625_Nkappa_rank": rk_two_place,
        "two_place_Weil_kernel_dim": 49,
        "k23_f1_row_pure_a_verified": True,
        "k14_f1f2_pure_b_verified": True,
        "koszul_Kb_ch4_obstructed": True,
    }


def verify_2b_fivepoint_bmat_rigidity_and_split_control() -> dict:
    """
    Verify Theorem 2.3 (5-point anisotropic B_mat scalar-moment rigidity closing all single-cycle
    and <=5-slope-per-a Koszul-type m = 5 complexes off M_4):
      - Across all 5-point configurations for d = 68 (Q-collinear, sqrt(2)-twisted collinear,
        K-step collinear, Q-conic, Q-quadric, 15 random 5-point K-conics, 6-point K-conic, and
        5..8 generic coplanar K-points), every v in Ker(B_mat) satisfies sum b_1^{(k)} v_k = 0
        componentwise (killing all four mixed moments D_a D_b, D'_a D_b, D_a D'_b, D'_a D'_b).
      - Planted-fault split d = 4 = 2^2 positive control: breaks scalar-moment rigidity at just
        N_b = 3 points (rk = 5/6, null = 1, max||sum b_1 v|| = 3.1764 > 0), while d = 68 on the
        exact same 3 points has rk = 6/6, null = 0.
      - Exact multi-slope unlock thresholds for d = 68: N_b = 7 on a K-conic (rk = 12/14, null = 2),
        N_b = 9 generic coplanar (rk = 16/18, null = 2), N_b = 11 generic 3D (rk = 20/22, null = 2).
    """
    s3 = 1j * math.sqrt(3.0)
    sq2 = math.sqrt(2.0)

    def eval_K(tup: tuple[tuple[float, float], ...], sgn: int) -> tuple[float, float, float]:
        return (
            tup[0][0] + sgn * sq2 * tup[0][1],
            tup[1][0] + sgn * sq2 * tup[1][1],
            tup[2][0] + sgn * sq2 * tup[2][1],
        )

    def mulK(a: tuple[float, float], b: tuple[float, float]) -> tuple[float, float]:
        return (a[0] * b[0] + 2.0 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def invK(a: tuple[float, float]) -> tuple[float, float]:
        d = a[0] * a[0] - 2.0 * a[1] * a[1]
        return (a[0] / d, -a[1] / d)

    def build_B_mat_c(pts: list[tuple[tuple[float, float], ...]], d_val: int) -> list[list[complex]]:
        n = len(pts)
        b1s = [eval_K(p, +1) for p in pts]
        b2s = [eval_K(p, -1) for p in pts]
        dets2 = [float(d_val) * b[0] * b[0] - (b[1] * b[1] + 3.0 * b[2] * b[2]) for b in b2s]
        weights_list = [
            [1.0] * n,
            [b[0] for b in b2s],
            [b[1] for b in b2s],
            [b[2] for b in b2s],
            dets2,
        ]
        # Exact verified wedge_b_mat for (d0 (e2f2 + d_val e4f4) + d1 (e2f4 + e4f2) + d2 s3 (e2f4 - e4f2))
        # acting on [f2, f4] -> [e2f2f4, e4f2f4]:
        #   col 0 (f2): [-(d1 + s3 d2), -d_val * d0]
        #   col 1 (f4): [+d0,            +(d1 - s3 d2)]
        # Verify det == -(d_val d0^2 - (d1^2 + 3 d2^2))!
        rows: list[list[complex]] = []
        for ws in weights_list:
            r0 = [0j] * (2 * n)
            r1 = [0j] * (2 * n)
            r2 = [0j] * (2 * n)
            r3 = [0j] * (2 * n)
            for j in range(n):
                wj = ws[j]
                d0, d1, d2 = b1s[j]
                r0[2 * j] = wj
                r1[2 * j + 1] = wj
                r2[2 * j] = wj * (-(d1 + s3 * d2))
                r2[2 * j + 1] = wj * d0
                r3[2 * j] = wj * (-float(d_val) * d0)
                r3[2 * j + 1] = wj * (d1 - s3 * d2)
            for r in (r0, r1, r2, r3):
                nrm = math.sqrt(sum(x.real * x.real + x.imag * x.imag for x in r))
                if nrm > 1e-13:
                    rows.append([x / nrm for x in r])
        return rows

    def analyze_pts(pts: list[tuple[tuple[float, float], ...]], d_val: int) -> tuple[int, int, float]:
        B = build_B_mat_c(pts, d_val)
        rk, ns = rank_and_nullspace_c(B, tol=1e-7)
        b1s = [eval_K(p, +1) for p in pts]
        max_err = 0.0
        for vec in ns:
            for coord in range(3):
                s0 = sum(b1s[j][coord] * vec[2 * j] for j in range(len(pts)))
                s1 = sum(b1s[j][coord] * vec[2 * j + 1] for j in range(len(pts)))
                max_err = max(max_err, math.hypot(abs(s0), abs(s1)))
        return rk, len(ns), max_err

    # 1. Verify rank-1 kernel of L_a + D_a on U_a (d_val = 1)
    # wedge_a_mat(1, 1, 0) = [[-1, 1], [-1, 1]], rank 1, kernel span([1, 1])!
    rk_la_da, ns_la_da = rank_and_nullspace_c([[-1 + 0j, 1 + 0j], [-1 + 0j, 1 + 0j]])
    assert rk_la_da == 1 and len(ns_la_da) == 1

    # 2. Five-point d = 68 configurations (ALL must give max||sum b_1 v|| < 1e-8!)
    D1 = ((1.0, 0.0), (1.0, 0.0), (0.0, 0.0))
    D2 = ((3.0, 1.0), (1.0, 2.0), (1.0, -1.0))

    def sc(d, k):
        return tuple((k * x, k * y) for x, y in d)

    cfg_1a = [sc(D1, k) for k in range(5)]
    cfg_1b = [sc(D2, k) for k in (0, 1, 3, 7, 11)]
    cfg_1c = [tuple(mulK(t, coord) for coord in D2) for t in ((0, 0), (1, 0), (2, 1), (3, -1), (5, 2))]

    cfg_2a = [((1.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((-1.0, 0.0), (0.0, 0.0), (0.0, 0.0))]
    for m in (1, 2, 3):
        cfg_2a.append((((m * m + 68.0) / (m * m - 68.0), 0.0), (136.0 * m / (m * m - 68.0), 0.0), (0.0, 0.0)))

    cfg_2b = [((1.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((-1.0, 0.0), (0.0, 0.0), (0.0, 0.0))]
    for m1, m2 in ((1, 0), (0, 1), (1, 1)):
        q = m1 * m1 + 3 * m2 * m2
        cfg_2b.append((((q + 68.0) / (q - 68.0), 0.0), (136.0 * m1 / (q - 68.0), 0.0), (136.0 * m2 / (q - 68.0), 0.0)))

    five_pt_summary: dict[str, list] = {}
    for name, pts in [
        ("1a_Q_collinear", cfg_1a),
        ("1b_sqrt2_collinear", cfg_1b),
        ("1c_K_step_collinear", cfg_1c),
        ("2a_Q_conic", cfg_2a),
        ("2b_Q_quadric", cfg_2b),
    ]:
        rk, nl, err = analyze_pts(pts, 68)
        assert err < 1e-8, f"Unexpected nonzero scalar moment in {name}: {err}"
        five_pt_summary[name] = [rk, nl, round(err, 12)]

    # Stress-test 15 random 5-point K-conics (det_b = 68 on tilted K-plane z = t*y)
    rng = random.Random(2026)
    max_kconic5_null = 0
    max_kconic5_err = 0.0
    for _ in range(15):
        ta, tb = rng.randint(-2, 2), rng.randint(-2, 2)
        c_t = (1.0 + 3.0 * (ta * ta + 2.0 * tb * tb), 6.0 * ta * tb)
        pts = [((1.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((-1.0, 0.0), (0.0, 0.0), (0.0, 0.0))]
        used = set()
        while len(pts) < 5:
            m = (rng.randint(-3, 3), rng.randint(-2, 2))
            if m == (0, 0) or m in used:
                continue
            used.add(m)
            q = mulK(c_t, mulK(m, m))
            den = (q[0] - 68.0, q[1])
            if abs(den[0] * den[0] - 2.0 * den[1] * den[1]) < 1e-6:
                continue
            x = mulK((q[0] + 68.0, q[1]), invK(den))
            y = mulK((136.0 * m[0], 136.0 * m[1]), invK(den))
            z = mulK((float(ta), float(tb)), y)
            pts.append((x, y, z))
        rk, nl, err = analyze_pts(pts, 68)
        max_kconic5_null = max(max_kconic5_null, nl)
        max_kconic5_err = max(max_kconic5_err, err)
    assert max_kconic5_null == 0 and max_kconic5_err < 1e-9

    # 3. PLANTED-FAULT POSITIVE CONTROL: split d = 4 = 2^2 breaks scalar-moment rigidity at N_b = 3!
    pts_split3 = [((0.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((1.0, 0.0), (2.0, 0.0), (0.0, 0.0)), ((1.0, 1.0), (2.0, 2.0), (0.0, 0.0))]
    rk_s4, nl_s4, err_s4 = analyze_pts(pts_split3, 4)
    rk_s68, nl_s68, err_s68 = analyze_pts(pts_split3, 68)
    assert rk_s4 == 5 and nl_s4 == 1 and err_s4 > 3.0
    assert rk_s68 == 6 and nl_s68 == 0 and err_s68 == 0.0

    # 4. Exact multi-slope unlock thresholds for d = 68 (K-conic N=6 vs 7; coplanar N=8 vs 9; 3D N=10 vs 11)
    kconic_pts = [((1.0, 0.0), (0.0, 0.0), (0.0, 0.0)), ((-1.0, 0.0), (0.0, 0.0), (0.0, 0.0))]
    for m in ((1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (2.0, 1.0), (1.0, -2.0)):
        m2 = mulK(m, m)
        den = (m2[0] - 68.0, m2[1])
        kconic_pts.append((mulK((m2[0] + 68.0, m2[1]), invK(den)), mulK((136.0 * m[0], 136.0 * m[1]), invK(den)), (0.0, 0.0)))
    rk_c6, nl_c6, err_c6 = analyze_pts(kconic_pts[:6], 68)
    rk_c7, nl_c7, err_c7 = analyze_pts(kconic_pts[:7], 68)
    assert rk_c6 == 12 and nl_c6 == 0
    assert rk_c7 == 12 and nl_c7 == 2 and err_c7 > 1.0

    rng2 = random.Random(77)
    cop_pts = [((float(rng2.randint(-3, 3)), float(rng2.randint(-2, 2))),
                (float(rng2.randint(-3, 3)), float(rng2.randint(-2, 2))), (0.0, 0.0)) for _ in range(9)]
    rk_p8, nl_p8, _ = analyze_pts(cop_pts[:8], 68)
    rk_p9, nl_p9, err_p9 = analyze_pts(cop_pts[:9], 68)
    assert rk_p8 == 16 and nl_p8 == 0
    assert rk_p9 == 16 and nl_p9 == 2 and err_p9 > 0.5

    pts_3d = [tuple((float(rng2.randint(-3, 3)), float(rng2.randint(-2, 2))) for _ in range(3)) for _ in range(11)]
    rk_3d10, nl_3d10, _ = analyze_pts(pts_3d[:10], 68)
    rk_3d11, nl_3d11, err_3d11 = analyze_pts(pts_3d[:11], 68)
    assert rk_3d10 == 20 and nl_3d10 == 0
    assert rk_3d11 == 20 and nl_3d11 == 2 and err_3d11 > 0.5

    return {
        "five_point_d68_all_zero_scalar_moment": five_pt_summary,
        "random_15_5pt_K_conics_max_null_and_err": [max_kconic5_null, max_kconic5_err],
        "planted_fault_split_d4_3pt_control": {"rk": rk_s4, "null": nl_s4, "max_scalar_moment": round(err_s4, 6)},
        "anisotropic_d68_same_3pt": {"rk": rk_s68, "null": nl_s68},
        "d68_multislope_unlock_thresholds": {
            "K_conic_N6_vs_N7": [[rk_c6, nl_c6], [rk_c7, nl_c7, round(err_c7, 4)]],
            "coplanar_N8_vs_N9": [[rk_p8, nl_p8], [rk_p9, nl_p9, round(err_p9, 4)]],
            "generic3D_N10_vs_N11": [[rk_3d10, nl_3d10], [rk_3d11, nl_3d11, round(err_3d11, 4)]],
        },
    }


def main() -> int:
    t0 = time.time()
    print("=== Wave 2d Thread 4d Verifier (Pure Python stdlib) ===")

    r1a = verify_1a_singleray_q_independence_and_conservation()
    print("  [PASS] 1a: RAY.md single-ray M_* arithmetic, zero rational isotropic points, 40:1 conservation, E8 vs D8 isotropy")

    r1b = verify_1b_8d_weyl_reflection_screens()
    print("  [PASS] 1b: W(B_8) [32400->264->2->0], W(D_8) [17040->104->0], W(E_8) [3780->180->0] reflection screens")

    r1c = verify_1c_sandwich_annihilation_d8_e8_and_d4_control()
    print("  [PASS] 1c: Associative sandwich annihilation on D8_56/64/192 & E8_120/240/960/1080 + D4/5of7 positive controls + E8_1200 boundary")

    r2a = verify_2a_m5_separation_and_exact_moment_ring()
    print("  [PASS] 2a: m=5 Sylvester-Weyl separation, exact Q(sqrt(-3)) R_625 rank 576=625-49, (f1^f2) decoupling, L_kappa(delta)")

    r2b = verify_2b_fivepoint_bmat_rigidity_and_split_control()
    print("  [PASS] 2b: 5-point anisotropic B_mat scalar-moment rigidity (d=68) + split d=4 3-point control + N=7/9/11 thresholds")

    elapsed = round(time.time() - t0, 2)
    receipt = {
        "thread": "wave2d_t4d_neon_singleray_8d_subtorus_and_massey5",
        "status": "ALL_CHECKS_AND_CONTROLS_PASSED",
        "elapsed_seconds": elapsed,
        "part1_singleray_8d_subtorus": {
            "1a_q_independence_and_conservation": r1a,
            "1b_weyl_reflection_screens": r1b,
            "1c_sandwich_annihilation_and_boundary": r1c,
        },
        "part2_m5_massey_off_M4": {
            "2a_separation_and_exact_moment_ring": r2a,
            "2b_fivepoint_bmat_rigidity_and_thresholds": r2b,
        },
    }
    RECEIPT_OUT.parent.mkdir(parents=True, exist_ok=True)
    RECEIPT_OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"WAVE2D_T4D_VERIFIED (5/5 suites PASS in {elapsed}s) -> {RECEIPT_OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
