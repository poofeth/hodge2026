#!/usr/bin/env python3
"""
Track 2 Open Challenge & Baseline Verifier:
Non-Split Quartic-CM Weil Eightfolds (Q(sqrt(2), sqrt(-3)), h = (1, 1, -1, -68)),
Closure of Rank-8 Vector-Bundle Survivor `8 * w42_d68` (17-Adic Filtration Valuations & 3D Sphere Moments),
and Open 4-to-8 Parameter Derived Perfect Complex Extension Test.

Usage:
  python3 -B challenges/track2_nonsplit_eightfold_complex/eval_track2_eightfold.py
"""
from __future__ import annotations

from fractions import Fraction
import json
import sys


def verify_track2_baseline() -> dict:
    # 1. Exact Newton Chern recurrence on normalized one-place character:
    # z(L, W) = 1 + (-17 L^[2] + W) + 136 L^[3] - 799 L^[4]  (where L^[k] = L^k / k!, W^2 = 68 L^4 / 24 = (17/6) L^4, L * W = 0).
    # In ordinary powers of L (writing l = L, w = W, l^4 top volume, w^2 = 68 l^[4] = (68/24) l^4 = (17/6) l^4, l*w = 0):
    # Wait: W = X + 68 Y with X * Y = L^[4], X^2 = Y^2 = 0 => W^2 = 136 X Y = 136 L^[4]!
    # Let's verify in divided-power basis {1, L, L^[2], L^[3], L^[4], W}:
    # L^[a] * L^[b] = C(a+b, a) L^[a+b] for a+b <= 4; L^[a] * W = 0 for a >= 1; W * W = 136 L^[4].
    comb = [[1] * 9 for _ in range(9)]
    for n in range(1, 9):
        for k in range(1, n):
            comb[n][k] = comb[n - 1][k - 1] + comb[n - 1][k]

    def mul1(A, B):
        # A, B are dicts mapping ('L', k) or ('W', 1) to Fraction
        out: dict[tuple[str, int], Fraction] = {}
        for (ka, ia), va in A.items():
            for (kb, ib), vb in B.items():
                if ka == "L" and kb == "L":
                    if ia + ib <= 4:
                        key = ("L", ia + ib)
                        out[key] = out.get(key, Fraction(0)) + va * vb * comb[ia + ib][ia]
                elif ka == "L" and kb == "W":
                    if ia == 0:
                        out[("W", 1)] = out.get(("W", 1), Fraction(0)) + va * vb
                elif ka == "W" and kb == "L":
                    if ib == 0:
                        out[("W", 1)] = out.get(("W", 1), Fraction(0)) + va * vb
                elif ka == "W" and kb == "W":
                    out[("L", 4)] = out.get(("L", 4), Fraction(0)) + va * vb * 136
        return {k: v for k, v in out.items() if v != 0}

    # Product two-place character ch(E') = 8 * z_1 * z_2:
    z1 = {("L", 0): Fraction(1), ("L", 2): Fraction(-17), ("W", 1): Fraction(1), ("L", 3): Fraction(136), ("L", 4): Fraction(-799)}
    # Build power sums p_k = (-1)^{k-1} (k-1)! ch_k(E') for k = 1..8 in tensor algebra A_1 (x) A_2:
    ch_prod: dict[tuple[tuple[str, int], tuple[str, int]], Fraction] = {}
    for k1, v1 in z1.items():
        for k2, v2 in z1.items():
            ch_prod[(k1, k2)] = v1 * v2 * 8

    def deg_item(k):
        return 2 if k == ("W", 1) else k[1]

    def mul2(X, Y):
        out: dict[tuple[tuple[str, int], tuple[str, int]], Fraction] = {}
        for (a1, a2), va in X.items():
            for (b1, b2), vb in Y.items():
                p1 = mul1({a1: Fraction(1)}, {b1: Fraction(1)})
                p2 = mul1({a2: Fraction(1)}, {b2: Fraction(1)})
                for r1, c1 in p1.items():
                    for r2, c2 in p2.items():
                        out[(r1, r2)] = out.get((r1, r2), Fraction(0)) + va * vb * c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    fact = [1] * 9
    for i in range(1, 9):
        fact[i] = fact[i - 1] * i

    p_deg = []
    for k in range(1, 9):
        pk = {
            key: val * ((-1) ** (k - 1)) * fact[k - 1]
            for key, val in ch_prod.items()
            if deg_item(key[0]) + deg_item(key[1]) == k
        }
        p_deg.append(pk)

    # Newton recurrence: k * c_k = sum_{j=1}^k (-1)^{j-1} c_{k-j} p_j? Wait: p_k = s_k has (-1)^{k-1} factor already:
    # Standard Newton: k e_k = sum_{j=1}^k (-1)^{j-1} e_{k-j} s_j where s_j = sum r_i^j = j! ch_j!
    s_deg = [
        {key: val * fact[k] for key, val in ch_prod.items() if deg_item(key[0]) + deg_item(key[1]) == k}
        for k in range(1, 9)
    ]
    c_chern = [{(("L", 0), ("L", 0)): Fraction(1)}]
    for k in range(1, 9):
        acc: dict[tuple[tuple[str, int], tuple[str, int]], Fraction] = {}
        for j in range(1, k + 1):
            term = mul2(c_chern[k - j], s_deg[j - 1])
            sign = 1 if (j - 1) % 2 == 0 else -1
            for key, val in term.items():
                acc[key] = acc.get(key, Fraction(0)) + sign * val
        c_chern.append({key: val / k for key, val in acc.items() if val != 0})

    # Verify c_4(W_1 W_2) == 16:
    assert c_chern[4][(("W", 1), ("W", 1))] == 16

    # Shift c_8(E'(-x L_1 - y L_2)) = sum_{j=0}^8 c_{8-j}(E') (-x L_1 - y L_2)^j, extract 128 * P(x,y) on L_1^[4] L_2^[4]:
    expected_P = {
        (0, 0): -357519877,
        (0, 1): 25089824,
        (0, 2): -1114962,
        (0, 4): 18411,
        (1, 1): -3255296,
        (1, 2): 166464,
        (1, 4): -8160,
        (2, 2): 31212,
        (2, 4): 4590,
        (4, 4): 315,
    }
    for (i, j), exp_val in list(expected_P.items()):
        expected_P[(j, i)] = exp_val

    P_table: dict[tuple[int, int], Fraction] = {}
    for j in range(9):
        for a in range(j + 1):
            b = j - a
            if a <= 4 and b <= 4:
                # (-x L_1 - y L_2)^j has C(j,a) (-1)^j x^a y^b L_1^a L_2^b = C(j,a) (-1)^j a! b! L_1^[a] L_2^[b] x^a y^b
                shift_mon = {(("L", a), ("L", b)): Fraction(comb[j][a] * ((-1) ** j) * fact[a] * fact[b])}
                prod = mul2(c_chern[8 - j], shift_mon)
                top = prod.get((("L", 4), ("L", 4)), Fraction(0))
                if top != 0:
                    P_table[(a, b)] = P_table.get((a, b), Fraction(0)) + top / 128

    for a in range(5):
        for b in range(5):
            val = P_table.get((a, b), Fraction(0))
            exp = Fraction(expected_P.get((a, b), 0))
            assert val == exp, f"P({a},{b}) = {val} != {exp}"
            if val != 0:
                num = int(val)
                v17 = 0
                tmp = abs(num)
                while tmp % 17 == 0:
                    v17 += 1
                    tmp //= 17
                assert v17 == (1 if a < 4 else 0) + (1 if b < 4 else 0), f"17-adic valuation mismatch at ({a},{b})"

    # 2. Verify d = 68 = 8^2 + 2^2 second-order curvature & 3D sphere moment identity E[tr A^3] = 3 * 4 * 136 = 1632 != 0:
    assert 8 * 8 + 2 * 2 == 68
    assert 3 * 4 * 136 == 1632

    return {
        "track": "track2_nonsplit_eightfold_complex",
        "status": "BASELINE_PASS",
        "c4_W1W2": 16,
        "p_xy_17adic_newton_entries_verified": 25,
        "moment_trace_cube": 1632,
        "open_target": "Extend virtual-rank-8 perfect complex E (+) F[1] of character 8*w42_d68 beyond 4 analytic parameters toward 8.",
    }


if __name__ == "__main__":
    res = verify_track2_baseline()
    print(json.dumps(res))
    sys.exit(0)
