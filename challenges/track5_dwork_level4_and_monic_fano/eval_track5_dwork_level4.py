#!/usr/bin/env python3
"""
Track 5 Open Challenge & Baseline Verifier:
Characteristic-0 Hodge-Level-4 Dwork Sextic Fourfold Persistent Classes (1,170 across 750 blocks,
360 explicit size-1 G_D-character blocks), Length c >= 4 Koszul Supertrace Vanishing,
Degree 7..10 Gorenstein Colon-Ideal Escape, and 55-Parameter Monic Fano Double-Cover Exhaustion.

Usage:
  python3 -B challenges/track5_dwork_level4_and_monic_fano/eval_track5_dwork_level4.py
"""
from __future__ import annotations

from collections import Counter
from itertools import product
import json
from math import comb
import sys


def verify_dwork_persistent_blocks() -> dict:
    """Partition all 2,605 primitive Fermat sextic characters under the Dwork symmetry group."""
    prim_chars = [a for a in product(range(1, 6), repeat=6) if sum(a) % 6 == 0]
    assert len(prim_chars) == 2605
    h22_chars = [a for a in prim_chars if sum(a) == 18]
    assert len(h22_chars) == 1751

    # Dwork pencil F_psi = sum x_i^6 - 6 psi x_0...x_5 preserves a mod (1,1,1,1,1,1):
    # Two characters a, b in {1..5}^6 lie in the same Dwork G_D-diagonal block iff b - a is constant mod 6.
    visited = set()
    block_sizes = Counter()
    pure_22_blocks = 0
    pure_22_dims = 0
    size1_chars = []
    for a in prim_chars:
        if a in visited:
            continue
        orbit = []
        for shift in range(6):
            b = tuple((x + shift) % 6 for x in a)
            if all(1 <= y <= 5 for y in b):
                orbit.append(b)
        orbit_t = tuple(sorted(set(orbit)))
        for b in orbit_t:
            visited.add(b)
        sz = len(orbit_t)
        block_sizes[sz] += 1
        if all(sum(b) == 18 for b in orbit_t):
            pure_22_blocks += 1
            pure_22_dims += sz
            if sz == 1:
                size1_chars.append(orbit_t[0])

    assert dict(sorted(block_sizes.items())) == {1: 360, 2: 600, 3: 300, 4: 35, 5: 1}
    assert pure_22_blocks == 750
    assert pure_22_dims == 1170
    assert len(size1_chars) == 360
    # Every size-1 block is a permutation of (1, 2, 3, 3, 4, 5):
    assert all( tuple(sorted(c)) == (1, 2, 3, 3, 4, 5) for c in size1_chars )
    return {
        "primitive_fermat_chars": len(prim_chars),
        "h22_fermat_chars": len(h22_chars),
        "dwork_block_size_counts": dict(sorted(block_sizes.items())),
        "pure_22_persistent_blocks": pure_22_blocks,
        "pure_22_persistent_lower_bound": pure_22_dims,
        "explicit_size1_blocks": len(size1_chars),
    }


def verify_koszul_c4_vanishing_and_colon_escape() -> dict:
    """Verify STr((dQ)^6) == 0 for length c = 4 Koszul MFs and degree 7..10 Hilbert escape slacks."""
    # Build 16x16 Cl_8 gamma matrices + Z/2 grading chi and verify STr(chi * g_{i1} ... g_{i6}) == 0 for all 6-tuples!
    I2 = [[1, 0], [0, 1]]
    X = [[0, 1], [1, 0]]
    Y = [[0, -1], [1, 0]]  # real skew representation: (iY)^2 = I, here we only need anticommuting generators + grading
    Z = [[1, 0], [0, -1]]

    def kron(A, B):
        ra, ca, rb, cb = len(A), len(A[0]), len(B), len(B[0])
        out = [[0] * (ca * cb) for _ in range(ra * rb)]
        for i in range(ra):
            for j in range(ca):
                if A[i][j]:
                    for r in range(rb):
                        for c in range(cb):
                            out[i * rb + r][j * cb + c] = A[i][j] * B[r][c]
        return out

    def kron4(A, B, C, D):
        return kron(kron(A, B), kron(C, D))

    def mul(A, B):
        n = len(A)
        out = [[0] * n for _ in range(n)]
        for i in range(n):
            for k in range(n):
                if A[i][k]:
                    for j in range(n):
                        out[i][j] += A[i][k] * B[k][j]
        return out

    # 8 mutually anticommuting real matrices squaring to +-I_16, with grading chi = Z (x) Z (x) Z (x) Z:
    gens = [
        kron4(X, I2, I2, I2),
        kron4(Y, I2, I2, I2),
        kron4(Z, X, I2, I2),
        kron4(Z, Y, I2, I2),
        kron4(Z, Z, X, I2),
        kron4(Z, Z, Y, I2),
        kron4(Z, Z, Z, X),
        kron4(Z, Z, Z, Y),
    ]
    chi = kron4(Z, Z, Z, Z)
    for idx, g in enumerate(gens):
        # Verify chi * g == - g * chi:
        cg = mul(chi, g)
        gc = mul(g, chi)
        assert all(cg[r][c] == -gc[r][c] for r in range(16) for c in range(16)), f"chi anticomm failed at {idx}"
        for idx2 in range(idx + 1, 8):
            ab = mul(g, gens[idx2])
            ba = mul(gens[idx2], g)
            assert all(ab[r][c] == -ba[r][c] for r in range(16) for c in range(16))

    # Every product of 6 generators out of 8 misses at least 2 generators, so STr(chi * g_{i1}...g_{i6}) == 0 identically!
    for i1 in range(8):
        for i2 in range(8):
            m12 = mul(gens[i1], gens[i2])
            for i3 in range(8):
                for i4 in range(8):
                    m14 = mul(m12, mul(gens[i3], gens[i4]))
                    for i5 in range(8):
                        for i6 in range(8):
                            prod6 = mul(chi, mul(m14, mul(gens[i5], gens[i6])))
                            tr = sum(prod6[d][d] for d in range(16))
                            assert tr == 0

    # Verify Jacobian ring R(F)_k dimensions and 9-quadric escape slacks in degrees 6..10:
    # Hilbert series of R(F) for smooth sextic in P^5 is (1 + t + t^2 + t^3 + t^4)^6.
    poly = [1]
    for _ in range(6):
        nxt = [0] * (len(poly) + 4)
        for i, v in enumerate(poly):
            for j in range(5):
                nxt[i + j] += v
        poly = nxt
    assert (poly[0], poly[6], poly[12], poly[18], poly[24]) == (1, 426, 1751, 426, 1)

    # For a smooth (1, 1, 2) quadric surface Q ~= P^1 x P^1 subset P^3, h^0(Q, O(k)) = (k + 1)^2:
    slacks = {k: poly[k] - 9 * (k + 1) ** 2 for k in range(6, 11)}
    assert slacks == {6: -15, 7: 90, 8: 222, 9: 346, 10: 417}

    # Verify non-Koszul balanced degree splits 3(d_A - 1) + 3(d_B - 1) == 12:
    for d_a, d_b in [(1, 5), (2, 4), (3, 3)]:
        assert d_a + d_b == 6 and 3 * (d_a - 1) + 3 * (d_b - 1) == 12

    return {
        "koszul_c4_supertrace_all_6tuples_zero": True,
        "nine_quadric_sextic_linear_system_dim": comb(11, 5) - 9 * 49,
        "degree_6_to_10_escape_slacks": slacks,
    }


def verify_monic_fano_weighted_hodge() -> dict:
    """Verify weighted Griffiths residue decompositions for d = 2 (20-param) and d = 3 (55-param) monic Fano covers."""
    # Expand (1 + s + s^2 + s^3 + s^4)^5:
    base5 = [1]
    for _ in range(5):
        nxt = [0] * (len(base5) + 4)
        for i, v in enumerate(base5):
            for j in range(5):
                nxt[i + j] += v
        base5 = nxt

    out = {}
    sextic = [1, 426, 1751, 426, 1]
    for d in (2, 3):
        m = 6 // d
        # Multiply base5 by sum_{i=0}^{m-2} s^{d*i}:
        wpoly = [0] * (len(base5) + d * (m - 2))
        for i, v in enumerate(base5):
            for j in range(m - 1):
                wpoly[i + d * j] += v
        h_w = [wpoly[6 * (k + 1) - 5 - d] if 0 <= 6 * (k + 1) - 5 - d < len(wpoly) else 0 for k in range(5)]
        comp = [sextic[k] - h_w[k] for k in range(5)]
        monic_params = sum(comb(4 + j, 4) for j in range(1, d + 1))
        out[str(d)] = {"fano_W_primitive": h_w, "level4_complement_V": comp, "monic_parameters": monic_params}

    assert out["3"] == {
        "fano_W_primitive": [0, 70, 381, 70, 0],
        "level4_complement_V": [1, 356, 1370, 356, 1],
        "monic_parameters": 55,
    }
    assert out["2"] == {
        "fano_W_primitive": [0, 156, 730, 156, 0],
        "level4_complement_V": [1, 270, 1021, 270, 1],
        "monic_parameters": 20,
    }
    return out


def main() -> int:
    dwork = verify_dwork_persistent_blocks()
    colon = verify_koszul_c4_vanishing_and_colon_escape()
    fano = verify_monic_fano_weighted_hodge()
    res = {
        "track": "track5_dwork_level4_and_monic_fano",
        "status": "BASELINE_PASS",
        "dwork": dwork,
        "colon_and_nonkoszul": colon,
        "monic_fano_covers": fano,
    }
    print(json.dumps(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
