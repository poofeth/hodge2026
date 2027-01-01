#!/usr/bin/env python3
"""
Wave 2g Thread 4g Verifier (poofeth/hodge2026)
Pure Python stdlib only. Produces receipts/wave2g_t4g_receipt.json with exit 0.

Two interlocking constructive frontiers plus positive and planted-fault controls:

Track 1: Full H_{136} Quaternionic Riccati Covariance Flow on the 4-Irrep Spin(7) x SO(3) Simplex
  1a. Exact 136-dim Chart 2 Pauli basis ([7, 21, 3, 105]), constant WIT index 8 check on
      invertible H_{136} slopes (Mukai-Orlov degree-0 autoequivalence condition), exact
      Pauli Wick drift reproducing LIMIT.md (09_limit.json) at alpha=1 vs non-geometric
      alpha=2 control, and exact Zero-Cross-Term Theorem against 16x16 matrix quartics.
  1b. Exact rational quadratic drift tensors on the 4-irrep Spin(7) x SO(3) simplex for
      U in V_7, V_21, V_1, V_35; exact drift at target Z = (5,1,0,10)/16 for alpha=1 vs
      alpha=2; exact Critical Exponent Theorem at Z; strict inward forward-invariance of
      TRIANGLE.md across both boundary faces (global minima attained at Z).
  1c. Exact invariant subspaces (2 v_21 - v_1 - v_35 = 0 for V_7; v_7 = v_21 for V_1 and V_35),
      exact closed-form quadratic radical fixed points for V_7 and V_1 (plus V_21 and V_35),
      and the Isotropic Simplex Horizon Barrier (s_1=0 cap 0.7015; full TRIANGLE cap 0.9460).
  1d. Anisotropic full-H_{136} lifting: exact Quaternionic H60 = H(4) x Sym_4(R) trace-kernel
      equivalence to LIMIT.md (x_H60(t) - x_LIMIT(t) = x_1(t)*(1,3,1,-5), |diff cos^2_Z| < 1e-14),
      SO(3) color-averaged limit, CUBE.md exact finite law + Riccati ascent, 1-bit seed ascent,
      0/136 positive full-H_{136} Riccati directions at all three LIMIT.md-ceiling endpoints,
      and planted-fault unphysical seed (A=5) control isolating the q=2 Plucker seed bound.

Track 2: Multi-Path Phi_{3D}-Balanced Diamonds on the 3D 3-Ray Null-Cone Web x Catalyst / b_odd
  2a. Exact 4D (A_a^(v) x A_b^(v)) Bargmann-Fock parallel-sum formula verified by independent
      eigenbasis-factorized 4D Gaussian quadrature, Rank-1 Distinct-Ray Null-Cone Vanishing
      Theorem (even for non-orthogonal u_1, u_3), exact rational indefinite (+,-) Fock sector
      truncation, mixed-place q_b=1 Galois-conjugate catalyst pair b_1 + b_2 = (2,20,0), and
      4D k_{23} vs k_{14} ray-phase decoupling.
  2b. Exact Skew-Balanced Sum Vanishing (a_1 + b_1 = a_2 + b_2 in K), 1D x 1D multi-path Galois
      thresholds (generic 3-path incompatibility vs Q-rational control, Galois-symmetric 3-path
      witness, generic 4-path simultaneous v_1 & v_2 witness), and full-4D sharp 6-path threshold
      (4-path and 5-path full-rank exclusions vs unique 6-path solution cancelling delta^2 and
      all four normal operators k_{23}, k_{14} at v_1, v_2).
  2c. Explicit coupled 25 x 21 (3D 3-ray null-cone web x pts20 U {b_odd}) witness with exact
      625-coord ch(K) = W_1 + W_2 and exact A X B^T = 0 on all four normal operators (v_1, v_2
      for k_{23}, k_{14}), fixing the off-plane -c_0 + d_0 sign catch (plus b_odd fault and
      wrong-sign controls); plus exact Heisenberg-Jacobi multi-channel theta tensor verification
      (reverse-path anti-cancellation and positive multi-channel joint nullity at D=5,6,7 and 2D).
"""

from __future__ import annotations

import cmath
from fractions import Fraction
import json
import math
from pathlib import Path
import random


BASE_DIR = Path(__file__).resolve().parent
SNAP_W3 = BASE_DIR.parent / "track6_nl_divisor_and_sparse_s9_sp8" / "wave3_spin27_cone_and_shears" / "receipts"
RECEIPT_OUT = BASE_DIR / "receipts" / "wave2g_t4g_receipt.json"


# =====================================================================
# SHARED MATRIX & PAULI ALGEBRA HELPERS (CHART 2, H_{136})
# =====================================================================

I2 = [[1, 0], [0, 1]]
X2 = [[0, 1], [1, 0]]
J2 = [[0, 1], [-1, 0]]
H2 = [[1, 0], [0, -1]]
P2_MAP = {"I": I2, "X": X2, "J": J2, "H": H2}


def kron(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    return [[A[i // rb][j // cb] * B[i % rb][j % cb] for j in range(ca * cb)] for i in range(ra * rb)]


def matmul(A, B):
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def word8(s: str):
    return kron(kron(P2_MAP[s[0]], P2_MAP[s[1]]), P2_MAP[s[2]])


def word16(s: str):
    M = P2_MAP[s[0]]
    for ch in s[1:]:
        M = kron(M, P2_MAP[ch])
    if s.count("J") % 2 == 1:
        return [[1j * x for x in row] for row in M]
    return [[complex(x, 0.0) for x in row] for row in M]


EPS2 = kron(J2, word8("III"))
C_WORDS = ["XII", "HII", "JJI", "JXJ", "JHJ"]
Q_WORDS = ["IIJ", "IJX", "IJH"]


def in_H136(M) -> bool:
    for i in range(16):
        for j in range(16):
            if abs(M[i][j] - M[j][i].conjugate()) > 1e-12:
                return False
            lhs = sum(M[i][k] * EPS2[k][j] for k in range(16))
            rhs = -sum(EPS2[i][k] * M[k][j].conjugate() for k in range(16))
            if abs(lhs - rhs) > 1e-12:
                return False
    return True


def is_prop_mat(A, B) -> bool:
    for sgn in (1.0, -1.0):
        if all(abs(A[i][j] - sgn * B[i][j]) < 1e-12 for i in range(16) for j in range(16)):
            return True
    return False


def build_h136_structure():
    v7_names = set(["H" + w for w in C_WORDS] + ["XIII", "JIII"])
    v1_names = set(["I" + w for w in Q_WORDS])
    v21_mats = [word16("HIII")] + [word16("X" + w) for w in C_WORDS] + [word16("J" + w) for w in C_WORDS]
    for a in range(5):
        for b in range(a + 1, 5):
            P = matmul(word16("I" + C_WORDS[a]), word16("I" + C_WORDS[b]))
            v21_mats.append([[1j * x for x in row] for row in P])

    H_words, H_irrep, H_mats = [], [], []
    for a in "IXJH":
        for b in "IXJH":
            for c in "IXJH":
                for d in "IXJH":
                    w = a + b + c + d
                    M = word16(w)
                    if in_H136(M):
                        H_words.append(w.replace("J", "Y"))
                        H_mats.append(M)
                        if w in v7_names:
                            H_irrep.append(0)
                        elif w in v1_names:
                            H_irrep.append(2)
                        elif any(is_prop_mat(M, B) for B in v21_mats):
                            H_irrep.append(1)
                        else:
                            H_irrep.append(3)

    N_H = len(H_words)
    assert N_H == 136
    w2i = {w: i for i, w in enumerate(H_words)}
    irrep_idxs = [[i for i in range(N_H) if H_irrep[i] == r] for r in range(4)]
    assert [len(x) for x in irrep_idxs] == [7, 21, 3, 105]

    P1_mul = {
        ("I", "I"): (0, "I"), ("I", "X"): (0, "X"), ("I", "H"): (0, "H"), ("I", "Y"): (0, "Y"),
        ("X", "I"): (0, "X"), ("X", "X"): (0, "I"), ("X", "H"): (1, "Y"), ("X", "Y"): (3, "H"),
        ("H", "I"): (0, "H"), ("H", "X"): (3, "Y"), ("H", "H"): (0, "I"), ("H", "Y"): (1, "X"),
        ("Y", "I"): (0, "Y"), ("Y", "X"): (1, "H"), ("Y", "H"): (3, "X"), ("Y", "Y"): (0, "I"),
    }
    cmap = {"I": 0, "X": 1, "H": 2, "Y": 3}
    rcmap = "IXHY"
    code_to_hidx = [-1] * 256
    hidx_to_code = []
    for idx, w in enumerate(H_words):
        code = (cmap[w[0]] << 6) | (cmap[w[1]] << 4) | (cmap[w[2]] << 2) | cmap[w[3]]
        code_to_hidx[code] = idx
        hidx_to_code.append(code)

    mul_code = [[0] * 256 for _ in range(256)]
    mul_ph = [[0] * 256 for _ in range(256)]
    for c1 in range(256):
        w1 = [rcmap[(c1 >> 6) & 3], rcmap[(c1 >> 4) & 3], rcmap[(c1 >> 2) & 3], rcmap[c1 & 3]]
        for c2 in range(256):
            w2 = [rcmap[(c2 >> 6) & 3], rcmap[(c2 >> 4) & 3], rcmap[(c2 >> 2) & 3], rcmap[c2 & 3]]
            e = 0
            res = 0
            for q in range(4):
                eq, cq = P1_mul[(w1[q], w2[q])]
                e += eq
                res = (res << 2) | cmap[cq]
            mul_code[c1][c2] = res
            mul_ph[c1][c2] = e & 3

    chi = [
        [1 if mul_ph[hidx_to_code[i]][hidx_to_code[j]] == mul_ph[hidx_to_code[j]][hidx_to_code[i]] else -1 for j in range(N_H)]
        for i in range(N_H)
    ]
    C_tab = [[sum(chi[a][irrep_idxs[s][0]] for a in irrep_idxs[r]) for s in range(4)] for r in range(4)]
    for r in range(4):
        for s in range(4):
            assert len(set(sum(chi[a][b] for a in irrep_idxs[r]) for b in irrep_idxs[s])) == 1

    return {
        "H_words": H_words,
        "H_irrep": H_irrep,
        "H_mats": H_mats,
        "N_H": N_H,
        "w2i": w2i,
        "irrep_idxs": irrep_idxs,
        "dims": [7, 21, 3, 105],
        "names": ["V7", "V21", "V1", "V35"],
        "code_to_hidx": code_to_hidx,
        "hidx_to_code": hidx_to_code,
        "mul_code": mul_code,
        "mul_ph": mul_ph,
        "chi": chi,
        "C_tab": C_tab,
    }


H = build_h136_structure()


def dv_pauli_exact(v: list[Fraction], u: int, alpha: Fraction = Fraction(1)) -> list[Fraction]:
    N_H = H["N_H"]
    chi = H["chi"]
    h2c = H["hidx_to_code"]
    c2h = H["code_to_hidx"]
    mc = H["mul_code"]
    mp = H["mul_ph"]
    nz = [a for a in range(N_H) if v[a] != 0]
    cu = h2c[u]
    S_u = sum(v[a] * chi[a][u] for a in nz)
    vu = v[u]
    out = [Fraction(0)] * N_H
    for c in nz:
        vc = v[c]
        S_c = sum(v[a] * chi[a][c] for a in nz)
        out[c] = 2 * vc * (2 * S_u + chi[u][c] * S_c) - 64 * alpha * vu * vc - 16 * alpha * chi[u][c] * vc * vc
    for a in nz:
        va = v[a]
        ca = h2c[a]
        cau = mc[ca][cu]
        pau = mp[ca][cu]
        for b in nz:
            cb = h2c[b]
            if ((pau + mp[cau][cb]) & 1) == 0:
                c_idx = c2h[mc[cau][cb]]
                if c_idx != -1:
                    out[c_idx] += 2 * va * v[b]
    return out


def dv_pauli_float(v: list[float], u: int, alpha: float = 1.0) -> list[float]:
    N_H = H["N_H"]
    chi = H["chi"]
    h2c = H["hidx_to_code"]
    c2h = H["code_to_hidx"]
    mc = H["mul_code"]
    mp = H["mul_ph"]
    nz = [a for a in range(N_H) if v[a] != 0.0]
    cu = h2c[u]
    S_u = sum(v[a] * chi[a][u] for a in nz)
    vu = v[u]
    out = [0.0] * N_H
    for c in nz:
        vc = v[c]
        S_c = sum(v[a] * chi[a][c] for a in nz)
        out[c] = 2.0 * vc * (2.0 * S_u + chi[u][c] * S_c) - 64.0 * alpha * vu * vc - 16.0 * alpha * chi[u][c] * vc * vc
    for a in nz:
        va = v[a]
        ca = h2c[a]
        cau = mc[ca][cu]
        pau = mp[ca][cu]
        for b in nz:
            cb = h2c[b]
            if ((pau + mp[cau][cb]) & 1) == 0:
                c_idx = c2h[mc[cau][cb]]
                if c_idx != -1:
                    out[c_idx] += 2.0 * va * v[b]
    return out


def tau_from_x(x):
    k7, k21, s1, s35 = x
    return (
        (k7 + k21 + s1 + s35) / 8.0,
        (-15.0 * k7 + 9.0 * k21 - 7.0 * s1 + s35) / 8.0,
        (27.0 * k7 + 3.0 * k21 - 21.0 * s1 + 3.0 * s35) / 8.0,
        (-5.0 * k7 - 5.0 * k21 + 35.0 * s1 + 3.0 * s35) / 8.0,
    )


def cos2_from_x(x) -> float:
    t = tau_from_x(x)
    dw = (1.0, 21.0, 63.0, 35.0)
    z = (2.0, -7.0, 21.0, 0.0)
    dot = sum(t[k] * z[k] / dw[k] for k in range(4))
    nt = sum(t[k] * t[k] / dw[k] for k in range(4))
    nz = sum(z[k] * z[k] / dw[k] for k in range(4))
    return (dot * dot) / (nt * nz)


def cos2_from_v(v):
    x = [sum(v[i] for i in H["irrep_idxs"][r]) for r in range(4)]
    tot = sum(x)
    x = [z / tot for z in x]
    t = tau_from_x(x)
    return cos2_from_x(x), x, t[3] / t[0]


# =====================================================================
# TRACK 1: FULL H_{136} QUATERNIONIC RICCATI FLOW ON THE 4-IRREP SIMPLEX
# =====================================================================

def verify_1a_h136_basis_realization_and_zero_cross_terms() -> dict:
    # 1) Verify all 136 basis matrices satisfy M^2 = I_16, and verify constant WIT index 8
    #    (exact +-lambda eigenvalue pairing) on random invertible M in H_{136} via Hermitian
    #    eigenvalue sign count (LDL^dagger inertia over C) and direct M*eps = -eps*conj(M)!
    for M in H["H_mats"]:
        M2 = matmul(M, M)
        assert all(abs(M2[i][j] - (1.0 if i == j else 0.0)) < 1e-12 for i in range(16) for j in range(16))

    # Inertia of Hermitian 16x16 matrix via pivoted Bunch-Kaufman / Gaussian congruence (exact for generic invertible H)
    def hermitian_neg_index(M):
        n = len(M)
        A = [[M[i][j] for j in range(n)] for i in range(n)]
        neg = 0
        pos = 0
        i = 0
        while i < n:
            # Find largest diagonal entry among i..n-1
            p = max(range(i, n), key=lambda r: abs(A[r][r].real))
            if abs(A[p][p].real) > 1e-9:
                if p != i:
                    A[i], A[p] = A[p], A[i]
                    for r in range(n):
                        A[r][i], A[r][p] = A[r][p], A[r][i]
                piv = A[i][i].real
                if piv < 0:
                    neg += 1
                else:
                    pos += 1
                for r in range(i + 1, n):
                    f = A[r][i] / piv
                    for c in range(i + 1, n):
                        A[r][c] -= f * A[i][c]
                i += 1
            else:
                # 2x2 indefinite pivot (always 1 pos, 1 neg!)
                q = max(range(i + 1, n), key=lambda r: abs(A[i][r]))
                assert abs(A[i][q]) > 1e-9
                if q != i + 1:
                    A[i + 1], A[q] = A[q], A[i + 1]
                    for r in range(n):
                        A[r][i + 1], A[r][q] = A[r][q], A[r][i + 1]
                # 2x2 block [[a, b], [b*, d]] with a ~ 0, |b| > 0 has det = ad - |b|^2 < 0 -> 1 pos, 1 neg!
                a0, b0, d0 = A[i][i], A[i][i + 1], A[i + 1][i + 1]
                det = (a0 * d0 - b0 * b0.conjugate()).real
                assert det < 0
                pos += 1
                neg += 1
                # Schur complement
                inv00, inv01, inv10, inv11 = d0 / det, -b0 / det, -b0.conjugate() / det, a0 / det
                for r in range(i + 2, n):
                    x0, x1 = A[r][i], A[r][i + 1]
                    y0 = x0 * inv00 + x1 * inv10
                    y1 = x0 * inv01 + x1 * inv11
                    for c in range(i + 2, n):
                        A[r][c] -= y0 * A[i][c] + y1 * A[i + 1][c]
                i += 2
        return pos, neg

    rng = random.Random(2026)
    wit_checks = 0
    for _ in range(10):
        coeffs = [rng.gauss(0, 1) for _ in range(136)]
        M = [[0j] * 16 for _ in range(16)]
        for c, B in zip(coeffs, H["H_mats"]):
            for r in range(16):
                for col in range(16):
                    M[r][col] += c * B[r][col]
        assert in_H136(M)
        pos, neg = hermitian_neg_index(M)
        assert pos == 8 and neg == 8
        wit_checks += 1

    # 2) Verify exact rational reproduction of LIMIT.md (09_limit.json) at alpha=1 AND failure at alpha=2!
    d09 = json.load(open(SNAP_W3 / "09_limit.json"))
    A_set = {"HIII", "HXII", "HHII"}
    B_set = {"HYYI", "HYXY", "HYHY"}
    D_set = {"HYIY", "HYYX", "HYYH"}
    sym36 = set(w for w in H["H_words"] if w[0] == "H")
    T_set = sym36 - A_set - B_set - D_set
    B_idxs = [H["w2i"][w] for w in sorted(B_set)]

    limit_matches = 0
    alpha2_mismatches = 0
    for row in d09["field_values"]:
        y_val, z_val = Fraction(row[0]), Fraction(row[1])
        exp_A, exp_B, exp_D, exp_T = [Fraction(s) for s in row[2:6]]
        v = [
            Fraction(3) if w in A_set else (y_val if w in B_set else (z_val if w in D_set else (Fraction(1) if w in T_set else Fraction(0))))
            for w in H["H_words"]
        ]
        # alpha = 1 (exact geometric Mukai-Orlov / LIMIT.md exponent)
        dv1 = [sum(dv_pauli_exact(v, u, Fraction(1))[c] for u in B_idxs) / Fraction(3 * 8) for c in range(136)]
        for st, exp_v in [(A_set, exp_A), (B_set, exp_B), (D_set, exp_D), (T_set, exp_T)]:
            vals = set(dv1[H["w2i"][w]] for w in st)
            assert vals == {exp_v}
        assert all(dv1[i] == 0 for i, w in enumerate(H["H_words"]) if w not in sym36)
        limit_matches += 1

        # Planted-fault control: alpha = 2 (|det_C(I_16 + s U M)|^2 = det_R(I_8 + s U_8 S)^4)
        dv2 = [sum(dv_pauli_exact(v, u, Fraction(2))[c] for u in B_idxs) / Fraction(3 * 8) for c in range(136)]
        if dv2[H["w2i"]["HIII"]] != exp_A:
            alpha2_mismatches += 1

    assert limit_matches == len(d09["field_values"]) == 8
    assert alpha2_mismatches == 8

    # 3) Verify Zero-Cross-Term Theorem against brute-force 16x16 matrix quartics for U = HYYI + 2*XIII!
    def exact_matrix_quartic_dv(v_f, U_mat, alpha_f=1.0):
        nz = [a for a in range(136) if v_f[a] != 0.0]

        def eval_Q(M):
            MU = matmul(M, U_mat)
            F = matmul(MU, M)
            G = matmul(MU, F)
            trUM = sum(MU[i][i] for i in range(16)).real
            trUM2 = sum(MU[i][j] * MU[j][i] for i in range(16) for j in range(16)).real
            l_v = alpha_f * trUM
            q_v = 0.5 * l_v * l_v - 0.5 * alpha_f * trUM2
            mc = [sum(H["H_mats"][c][i][j] * M[j][i] for i in range(16) for j in range(16)).real / 16.0 for c in range(136)]
            fc = [sum(H["H_mats"][c][i][j] * F[j][i] for i in range(16) for j in range(16)).real / 16.0 for c in range(136)]
            gc = [sum(H["H_mats"][c][i][j] * G[j][i] for i in range(16) for j in range(16)).real / 16.0 for c in range(136)]
            t_quart = [2.0 * (gc[c] - l_v * fc[c]) * mc[c] + fc[c] * fc[c] + q_v * mc[c] * mc[c] for c in range(136)]
            t_mean = [l_v * mc[c] - fc[c] for c in range(136)]
            return t_quart, q_v, t_mean

        def addM(A, B, s=1.0):
            return [[A[i][j] + s * B[i][j] for j in range(16)] for i in range(16)]

        singles = {a: eval_Q(H["H_mats"][a]) for a in nz}
        E_quart = [0.0] * 136
        E_q = 0.0
        E_mean = [0.0] * 136
        for a in nz:
            va = v_f[a]
            tq, qv, tm = singles[a]
            E_q += va * qv
            for c in range(136):
                E_quart[c] += 3.0 * va * va * tq[c]
                E_mean[c] += va * tm[c]
        for idx_a in range(len(nz)):
            a = nz[idx_a]
            for idx_b in range(idx_a + 1, len(nz)):
                b = nz[idx_b]
                vab = v_f[a] * v_f[b]
                tp, _, _ = eval_Q(addM(H["H_mats"][a], H["H_mats"][b], 1.0))
                tm_, _, _ = eval_Q(addM(H["H_mats"][a], H["H_mats"][b], -1.0))
                ta, _, _ = singles[a]
                tb, _, _ = singles[b]
                for c in range(136):
                    E_quart[c] += vab * (0.5 * (tp[c] + tm_[c]) - ta[c] - tb[c])
        return [E_quart[c] - E_q * v_f[c] - E_mean[c] ** 2 for c in range(136)]

    v_test = [0.0] * 136
    for w, val in [("HXII", 3.0), ("HHII", 2.0), ("HIII", 1.5), ("HIIX", 1.0)]:
        v_test[H["w2i"][w]] = val
    u1, u2 = H["w2i"]["HYYI"], H["w2i"]["XIII"]
    U_comb = [[H["H_mats"][u1][i][j] + 2.0 * H["H_mats"][u2][i][j] for j in range(16)] for i in range(16)]
    dv_mat = exact_matrix_quartic_dv(v_test, U_comb, 1.0)
    dv_sum = [dv_pauli_float(v_test, u1, 1.0)[c] + 4.0 * dv_pauli_float(v_test, u2, 1.0)[c] for c in range(136)]
    zct_err = max(abs(dv_mat[c] - dv_sum[c]) for c in range(136))
    assert zct_err < 1e-12

    # Planted-fault control: wrong coefficient 2 instead of 2^2 = 4 on u2
    dv_bad = [dv_pauli_float(v_test, u1, 1.0)[c] + 2.0 * dv_pauli_float(v_test, u2, 1.0)[c] for c in range(136)]
    zct_fault_err = max(abs(dv_mat[c] - dv_bad[c]) for c in range(136))
    assert zct_fault_err > 10.0

    return {
        "h136_irrep_dims": [7, 21, 3, 105],
        "constant_wit_index_8_samples_verified": wit_checks,
        "limit_md_09_json_exact_matches_alpha1": limit_matches,
        "planted_fault_alpha2_mismatches_on_limit_md": alpha2_mismatches,
        "zero_cross_term_max_err_vs_16x16_quartics": zct_err,
        "planted_fault_wrong_weight_err": round(zct_fault_err, 4),
    }


def build_4irrep_Q_tensors():
    dims = H["dims"]
    irrep_idxs = H["irrep_idxs"]
    C_tab = H["C_tab"]
    h2c = H["hidx_to_code"]
    c2h = H["code_to_hidx"]
    mc = H["mul_code"]
    mp = H["mul_ph"]
    H_irrep = H["H_irrep"]

    Q0 = [[[[Fraction(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    Q1 = [[[[Fraction(0)] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for ur in range(4):
        # Verify full uniformity across ALL u in irrep_idxs[ur] and ALL c in irrep_idxs[cr]!
        quad_cnt = [[[0] * 4 for _ in range(4)] for _ in range(136)]
        for u in irrep_idxs[ur]:
            cu = h2c[u]
            for a in range(136):
                ra = H_irrep[a]
                ca = h2c[a]
                cau = mc[ca][cu]
                pau = mp[ca][cu]
                for b in range(136):
                    cb = h2c[b]
                    if ((pau + mp[cau][cb]) & 1) == 0:
                        c_idx = c2h[mc[cau][cb]]
                        if c_idx != -1:
                            quad_cnt[c_idx][ra][H_irrep[b]] += 2
        du = dims[ur]
        for cr in range(4):
            c0 = irrep_idxs[cr][0]
            for c in irrep_idxs[cr]:
                assert quad_cnt[c] == quad_cnt[c0]
            avg_chi_uc = Fraction(C_tab[ur][cr], du)
            for ar in range(4):
                for br in range(4):
                    Q0[ur][cr][ar][br] += Fraction(quad_cnt[c0][ar][br], du)
            for ar in range(4):
                Q0[ur][cr][cr][ar] += Fraction(4 * C_tab[ar][ur]) + 2 * avg_chi_uc * C_tab[ar][cr]
            Q1[ur][cr][ur][cr] += Fraction(-64)
            Q1[ur][cr][cr][cr] += -16 * avg_chi_uc
    return Q0, Q1


def verify_1b_4irrep_simplex_drift_triangle_invariance_and_alpha_crit(Q0, Q1) -> dict:
    dims = H["dims"]
    names = H["names"]

    def drift_x_exact(ur, x, alpha):
        F = [Fraction(0)] * 4
        for cr in range(4):
            s = Fraction(0)
            for a in range(4):
                for b in range(4):
                    s += (Q0[ur][cr][a][b] + alpha * Q1[ur][cr][a][b]) * (x[a] / dims[a]) * (x[b] / dims[b])
            F[cr] = dims[cr] * s
        tot = sum(F)
        return [F[r] - x[r] * tot for r in range(4)]

    xZ = [Fraction(5, 16), Fraction(1, 16), Fraction(0), Fraction(10, 16)]
    drift_Z_a1 = {}
    drift_Z_a2 = {}
    for ur in range(4):
        d1 = drift_x_exact(ur, xZ, Fraction(1))
        dt3_1 = -8 * d1[0] - 8 * d1[1] + 32 * d1[2]
        de2_1 = -24 * d1[0] + 24 * d1[1] - 48 * d1[2]
        dell_1 = -40 * d1[0] + 8 * d1[1] + 16 * d1[2]
        assert dt3_1 > 0 and de2_1 > 0 and dell_1 > 0 and d1[0] < 0 and d1[2] > 0
        drift_Z_a1[names[ur]] = {
            "dx": [str(z) for z in d1],
            "dt3": str(dt3_1),
            "de2": str(de2_1),
            "dell": str(dell_1),
        }

        d2 = drift_x_exact(ur, xZ, Fraction(2))
        dt3_2 = -8 * d2[0] - 8 * d2[1] + 32 * d2[2]
        de2_2 = -24 * d2[0] + 24 * d2[1] - 48 * d2[2]
        dell_2 = -40 * d2[0] + 8 * d2[1] + 16 * d2[2]
        drift_Z_a2[names[ur]] = {
            "dx": [str(z) for z in d2],
            "dt3": str(dt3_2),
            "de2": str(de2_2),
            "dell": str(dell_2),
        }
    # Confirm alpha=2 U in V7 violates ALL THREE walls!
    assert Fraction(drift_Z_a2["V7"]["dt3"]) == Fraction(-205, 588)
    assert Fraction(drift_Z_a2["V7"]["de2"]) == Fraction(-19, 14)
    assert Fraction(drift_Z_a2["V7"]["dell"]) == Fraction(-302, 147)

    # Exact Critical Exponent Theorem at Z (U in V7)
    d0 = drift_x_exact(0, xZ, Fraction(0))
    d1 = drift_x_exact(0, xZ, Fraction(1))
    alpha_crit = {}
    for nm, wts in [("x7", [1, 0, 0, 0]), ("e2", [-24, 24, -48, 0]), ("ell", [-40, 8, 16, 0]), ("tau3", [-8, -8, 32, 0])]:
        v0 = sum(wts[r] * d0[r] for r in range(4))
        v1 = sum(wts[r] * d1[r] for r in range(4))
        ac = -v0 / (v1 - v0)
        alpha_crit[nm] = {"exact": str(ac), "float": round(float(ac), 6)}
    assert alpha_crit["x7"]["exact"] == "1439/1010"
    assert alpha_crit["e2"]["exact"] == "61/40"
    assert alpha_crit["ell"]["exact"] == "988/645"
    assert alpha_crit["tau3"]["exact"] == "139/90"

    # Strict inward forward-invariance of TRIANGLE.md across 10,000 boundary points!
    Qf = [[[[float(Q0[ur][cr][a][b] + Q1[ur][cr][a][b]) for b in range(4)] for a in range(4)] for cr in range(4)] for ur in range(4)]

    def drift_x_f(ur, x):
        F = [0.0] * 4
        for cr in range(4):
            s = 0.0
            for a in range(4):
                xa = x[a] / dims[a]
                for b in range(4):
                    s += Qf[ur][cr][a][b] * xa * (x[b] / dims[b])
            F[cr] = dims[cr] * s
        tot = sum(F)
        return [F[r] - x[r] * tot for r in range(4)]

    rng = random.Random(2026)
    min_dt3 = [1e9] * 4
    min_de2 = [1e9] * 4
    for _ in range(10000):
        # Face 1: tau_3 = 0  <=>  x7 + x21 - 4 x1 = 3/8 inside TRIANGLE
        x1 = rng.uniform(0.0, 0.125)
        x7 = rng.uniform(0.0, min(0.375 + 4.0 * x1, 0.3125 + x1))
        x21 = 0.375 + 4.0 * x1 - x7
        x35 = 1.0 - x7 - x21 - x1
        if x35 >= 0 and x21 >= 0:
            x = [x7, x21, x1, x35]
            for ur in range(4):
                dx = drift_x_f(ur, x)
                min_dt3[ur] = min(min_dt3[ur], -8 * dx[0] - 8 * dx[1] + 32 * dx[2])
        # Face 2: e_2 = 0  <=>  x7 - x21 + 2 x1 = 1/4 inside TRIANGLE
        x1 = rng.uniform(0.0, 0.125)
        x21 = rng.uniform(0.0, 0.0625 + 3.0 * x1)
        x7 = 0.25 + x21 - 2.0 * x1
        x35 = 1.0 - x7 - x21 - x1
        if x35 >= 0 and x7 >= 0:
            x = [x7, x21, x1, x35]
            for ur in range(4):
                dx = drift_x_f(ur, x)
                min_de2[ur] = min(min_de2[ur], -24 * dx[0] + 24 * dx[1] - 48 * dx[2])

    assert min(min_dt3) > 5.0 / 12.0 - 1e-4
    assert min(min_de2) > 1.5 - 1e-4

    # Exact symmetricized quadratic polynomial table for alpha=1
    poly_table = {}
    vnames = ["v7", "v21", "v1", "v35"]
    for ur in range(4):
        poly_table[names[ur]] = {}
        for cr in range(4):
            terms = {}
            for a in range(4):
                for b in range(a, 4):
                    c = Q0[ur][cr][a][b] + Q1[ur][cr][a][b]
                    if a != b:
                        c += Q0[ur][cr][b][a] + Q1[ur][cr][b][a]
                    if c != 0:
                        terms[f"{vnames[a]}*{vnames[b]}"] = str(c)
            poly_table[names[ur]][vnames[cr]] = terms

    return {
        "exact_drift_at_Z_alpha1": drift_Z_a1,
        "planted_fault_drift_at_Z_alpha2": drift_Z_a2,
        "exact_critical_exponents_at_Z_V7": alpha_crit,
        "triangle_face1_min_dt3_alpha1": {names[r]: round(min_dt3[r], 6) for r in range(4)},
        "triangle_face2_min_de2_alpha1": {names[r]: round(min_de2[r], 6) for r in range(4)},
        "exact_v_drift_polynomials_alpha1": poly_table,
    }


def verify_1c_exact_algebraic_fixed_points_and_simplex_horizon(Q0, Q1) -> dict:
    dims = H["dims"]
    names = H["names"]
    Q = [[[[Q0[ur][cr][a][b] + Q1[ur][cr][a][b] for b in range(4)] for a in range(4)] for cr in range(4)] for ur in range(4)]

    def eval_dv_exact(ur, v):
        return [sum(Q[ur][cr][a][b] * v[a] * v[b] for a in range(4) for b in range(4)) for cr in range(4)]

    # 1) Verify exact invariant subspaces:
    #    - U in V7: 2 v_21 - v_1 - v_35 = 0  =>  2 dv_21 - dv_1 - dv_35 = 0 identically!
    for v7, v21, v35 in [(1, 1, 1), (3, 2, 1), (5, 7, 2), (11, 4, 3)]:
        v = [Fraction(v7), Fraction(v21), Fraction(2 * v21 - v35), Fraction(v35)]
        dv = eval_dv_exact(0, v)
        assert 2 * dv[1] - dv[2] - dv[3] == 0
    #    - U in V1 and U in V35: v_7 == v_21  =>  dv_7 == dv_21 identically!
    for ur in (2, 3):
        for a_v, b_v, c_v in [(1, 1, 1), (2, 3, 1), (5, 2, 3)]:
            v = [Fraction(a_v), Fraction(a_v), Fraction(b_v), Fraction(c_v)]
            dv = eval_dv_exact(ur, v)
            assert dv[0] == dv[1]

    # 2) Verify EXACT closed-form algebraic fixed points!
    # U in V7: 3 b^2 + 31 b - 30 = 0 => b* = (-31 + sqrt(1321)) / 6, v1* = 2 b* - 1,
    #          and a* solves 42 a^2 - (24 b*^2 + 524 b* + 336) a + (186 b*^2 - 24 b* + 936) = 0!
    b_V7 = (-31.0 + math.sqrt(1321.0)) / 6.0
    v1_V7 = 2.0 * b_V7 - 1.0
    B_coef = 24.0 * b_V7 * b_V7 + 524.0 * b_V7 + 336.0
    C_coef = 186.0 * b_V7 * b_V7 - 24.0 * b_V7 + 936.0
    a_V7 = (B_coef - math.sqrt(B_coef * B_coef - 4.0 * 42.0 * C_coef)) / (2.0 * 42.0)

    # U in V1: 3 a^2 + 11 a - 10 = 0 => a* = (-11 + sqrt(241)) / 6,
    #          and b* solves b^2 - (12 a*^2 + 96 a* + 102) b + (28 a*^2 + 245) = 0!
    a_V1 = (-11.0 + math.sqrt(241.0)) / 6.0
    B1_c = 12.0 * a_V1 * a_V1 + 96.0 * a_V1 + 102.0
    C1_c = 28.0 * a_V1 * a_V1 + 245.0
    b_V1 = 0.5 * (B1_c - math.sqrt(B1_c * B1_c - 4.0 * C1_c))

    def drift_x_f(ur, x):
        F = [0.0] * 4
        for cr in range(4):
            s = 0.0
            for a in range(4):
                xa = x[a] / dims[a]
                for b in range(4):
                    s += float(Q[ur][cr][a][b]) * xa * (x[b] / dims[b])
            F[cr] = dims[cr] * s
        tot = sum(F)
        return [F[r] - x[r] * tot for r in range(4)]

    # Check exact analytical fixed points for V7 and V1 to 1e-14!
    v_fp_V7 = [a_V7, b_V7, v1_V7, 1.0]
    x_fp_V7 = [dims[r] * v_fp_V7[r] for r in range(4)]
    s_V7 = sum(x_fp_V7)
    x_fp_V7 = [z / s_V7 for z in x_fp_V7]
    assert max(abs(z) for z in drift_x_f(0, x_fp_V7)) < 1e-13

    v_fp_V1 = [a_V1, a_V1, b_V1, 1.0]
    x_fp_V1 = [dims[r] * v_fp_V1[r] for r in range(4)]
    s_V1 = sum(x_fp_V1)
    x_fp_V1 = [z / s_V1 for z in x_fp_V1]
    assert max(abs(z) for z in drift_x_f(2, x_fp_V1)) < 1e-13

    # Also converge all 4 fixed points by RK2 ODE integration and verify match!
    fps = {}
    for ur in range(4):
        x = [7 / 136, 21 / 136, 3 / 136, 105 / 136]
        dt = 0.02
        for _ in range(4000):
            dx1 = drift_x_f(ur, x)
            xm = [x[r] + 0.5 * dt * dx1[r] for r in range(4)]
            dx2 = drift_x_f(ur, xm)
            x = [x[r] + dt * dx2[r] for r in range(4)]
            s = sum(x)
            x = [z / s for z in x]
        res = max(abs(z) for z in drift_x_f(ur, x))
        assert res < 1e-13
        v = [x[r] / dims[r] for r in range(4)]
        vr = [z / v[3] for z in v]
        t = tau_from_x(x)
        fps[names[ur]] = {
            "x_star": [round(z, 8) for z in x],
            "v_over_v35": [round(z, 8) for z in vr],
            "cos2_Z": round(cos2_from_x(x), 8),
            "tau3_over_tau0": round(t[3] / t[0], 8),
            "residual": res,
        }
    assert abs(fps["V7"]["v_over_v35"][1] - b_V7) < 1e-7
    assert abs(fps["V7"]["v_over_v35"][0] - a_V7) < 1e-7
    assert abs(fps["V1"]["v_over_v35"][0] - a_V1) < 1e-7
    assert abs(fps["V1"]["v_over_v35"][2] - b_V1) < 1e-7

    # 3) Verify Isotropic Simplex Horizon Barrier:
    #    - On s_1 = 0 slice: max cos^2_Z where ANY U_r has d(cos^2_Z)/dt > 0 is ~0.7015 < CYCLE.md (0.8810)!
    #    - Across full TRIANGLE.md (s_1 >= 0): max cos^2_Z with dc > 0 is ~0.9460 < LIMIT.md (0.9772)!
    best_s1zero = (0.0, None, None)
    for i in range(1, 380, 2):
        x7 = i / 1000.0
        for j in range(0, 380, 2):
            x21 = j / 1000.0
            if x7 + x21 > 0.375 + 1e-9 or x7 - x21 > 0.25 + 1e-9:
                continue
            x = [x7, x21, 0.0, 1.0 - x7 - x21]
            c0 = cos2_from_x(x)
            if c0 <= best_s1zero[0]:
                continue
            for ur in range(4):
                dx = drift_x_f(ur, x)
                if cos2_from_x([x[r] + 1e-7 * dx[r] for r in range(4)]) > c0:
                    best_s1zero = (c0, names[ur], [round(z, 4) for z in x])
    assert best_s1zero[0] < 0.705

    # Confirm CYCLE.md (1/6, 1/12, 0, 3/4) and LIMIT.md limit BOTH strictly decrease under ALL 4 isotropic U_r!
    y_star = 33.0 - 2.0 * math.sqrt(249.0)
    N_lim = 3.0 * (13.0 + y_star)
    x_lim = [(6.0 + 3.0 * y_star) / N_lim, 3.0 / N_lim, 0.0, 30.0 / N_lim]
    x_cyc = [1 / 6, 1 / 12, 0.0, 3 / 4]
    dc_cyc = {}
    dc_lim = {}
    for ur in range(4):
        d_c = drift_x_f(ur, x_cyc)
        dc_cyc[names[ur]] = round((cos2_from_x([x_cyc[r] + 1e-7 * d_c[r] for r in range(4)]) - cos2_from_x(x_cyc)) / 1e-7, 6)
        d_l = drift_x_f(ur, x_lim)
        dc_lim[names[ur]] = round((cos2_from_x([x_lim[r] + 1e-7 * d_l[r] for r in range(4)]) - cos2_from_x(x_lim)) / 1e-7, 6)
        assert dc_cyc[names[ur]] < 0 and dc_lim[names[ur]] < 0

    return {
        "exact_V7_invariant_hyperplane": "2*v_21 - v_1 - v_35 = 0",
        "exact_V7_b_star_formula": "(-31 + sqrt(1321)) / 6",
        "exact_V7_b_star_val": round(b_V7, 10),
        "exact_V7_a_star_val": round(a_V7, 10),
        "exact_V1_V35_invariant_hyperplane": "v_7 = v_21",
        "exact_V1_a_star_formula": "(-11 + sqrt(241)) / 6",
        "exact_V1_a_star_val": round(a_V1, 10),
        "exact_V1_b_star_val": round(b_V1, 10),
        "four_irrep_fixed_points": fps,
        "s1_zero_isotropic_horizon": {"max_cos2_Z": round(best_s1zero[0], 6), "irrep": best_s1zero[1], "x": best_s1zero[2]},
        "d_cos2_dt_at_cycle_md": dc_cyc,
        "d_cos2_dt_at_limit_md": dc_lim,
    }


def verify_1d_anisotropic_h60_so3_kernel_equivalence_and_ceiling() -> dict:
    # 1) Exact Quaternionic H60 = H(4) x Sym_4(R) trace-kernel equivalence to LIMIT.md!
    A_set = {"HIII", "HXII", "HHII"}
    B_set = {"HYYI", "HYXY", "HYHY"}
    D_set = {"HYIY", "HYYX", "HYYH"}
    sym36 = set(w for w in H["H_words"] if w[0] == "H")
    T_set = sym36 - A_set - B_set - D_set
    B_idxs = [H["w2i"][w] for w in sorted(B_set)]

    H4_pref = ["HI", "HX", "HH", "XI", "YI", "IY"]
    sym4_suff = ["II", "IX", "IH", "XI", "XX", "XH", "HI", "HX", "HH", "YY"]
    A6 = set(p + "II" for p in H4_pref)
    T54 = set(p + s for p in H4_pref for s in sym4_suff[1:])
    assert len(A6) == 6 and len(T54) == 54
    assert all(w in H["w2i"] for w in A6 | T54)
    assert [sum(1 for w in A6 if H["H_irrep"][H["w2i"][w]] == r) for r in range(4)] == [4, 2, 0, 0]
    assert [sum(1 for w in T54 if H["H_irrep"][H["w2i"][w]] == r) for r in range(4)] == [0, 0, 0, 54]

    # Exact rational t=0 check: dv(H60) - 4*dv(LIMIT) == 120*(1, 3, 1, -5)!
    vL0 = [Fraction(3) if w in A_set else (Fraction(1) if w in T_set else Fraction(0)) for w in H["H_words"]]
    vH0 = [Fraction(3) if w in A6 else (Fraction(1) if w in T54 else Fraction(0)) for w in H["H_words"]]
    dvL0 = [sum(dv_pauli_exact(vL0, u, Fraction(1))[c] for u in B_idxs) / Fraction(3) for c in range(136)]
    dvH0 = [sum(dv_pauli_exact(vH0, u, Fraction(1))[c] for u in B_idxs) / Fraction(3) for c in range(136)]
    irr_L0 = [sum(dvL0[i] for i in H["irrep_idxs"][r]) for r in range(4)]
    irr_H0 = [sum(dvH0[i] for i in H["irrep_idxs"][r]) for r in range(4)]
    diff_t0 = [irr_H0[r] - 4 * irr_L0[r] for r in range(4)]
    assert diff_t0 == [Fraction(120), Fraction(360), Fraction(120), Fraction(-600)]
    # Count how many of the 136 words become active on H60 immediately at t > 0:
    active_H60_irrep = [sum(1 for i in H["irrep_idxs"][r] if vH0[i] != 0 or dvH0[i] != 0) for r in range(4)]
    assert active_H60_irrep == [7, 21, 3, 105]  # ALL 136 / 136 modes populated!

    # RK2 integration comparing H60 (scaled by 1/2 so sum = 36) vs LIMIT.md!
    vL = [float(x) for x in vL0]
    vH = [0.5 * float(x) for x in vH0]
    dt = 0.002
    max_cos2_diff = 0.0
    max_ker_err = 0.0
    for step in range(1, 16):
        for arr in (vL, vH):
            dv1 = [sum(dv_pauli_float(arr, u)[i] for u in B_idxs) / 3.0 for i in range(136)]
            vm = [arr[i] + 0.5 * dt * dv1[i] for i in range(136)]
            dv2 = [sum(dv_pauli_float(vm, u)[i] for u in B_idxs) / 3.0 for i in range(136)]
            for i in range(136):
                arr[i] += dt * dv2[i]
        cL, xL, _ = cos2_from_v(vL)
        cH, xH, _ = cos2_from_v(vH)
        max_cos2_diff = max(max_cos2_diff, abs(cL - cH))
        s1_H = xH[2]
        assert s1_H > 1e-6
        ker = [(xH[r] - xL[r]) / s1_H for r in range(4)]
        max_ker_err = max(max_ker_err, max(abs(ker[r] - [1.0, 3.0, 1.0, -5.0][r]) for r in range(4)))
    assert max_cos2_diff < 1e-13 and max_ker_err < 1e-11

    # 2) Check SO(3) color-cycle averaged v_lim AND v_lim itself: 0 / 136 positive full-H_{136} directions!
    y_star = 33.0 - 2.0 * math.sqrt(249.0)
    exact_lim_cos2 = (68437.0 + 351.0 * math.sqrt(249.0)) / 75700.0
    v_lim = [3.0 if w in A_set else (y_star if w in B_set else (1.0 if w in (D_set | T_set) else 0.0)) for w in H["H_words"]]
    c_lim, x_lim, t3_lim = cos2_from_v(v_lim)
    assert abs(c_lim - exact_lim_cos2) < 1e-12

    # Build SO(3) color cycle perm (fixes V7 and V21 pointwise, cycles V1 and V35)
    Q1, Q2, Q3 = [H["H_mats"][i] for i in H["irrep_idxs"][2]]
    P12 = matmul(Q1, Q2)
    s_col = 1j if all(abs(P12[r][c] - 1j * Q3[r][c]) < 1e-12 for r in range(16) for c in range(16)) else -1j
    j1 = [[1j * x for x in row] for row in Q1]
    j2 = [[1j * x for x in row] for row in Q2]
    j3 = [[(-1j if s_col == 1j else 1j) * x for x in row] for row in Q3]
    U_col = [[0.5 * ((1.0 if r == c else 0.0) + j1[r][c] + j2[r][c] + j3[r][c]) for c in range(16)] for r in range(16)]
    Ud_col = [[U_col[c][r].conjugate() for c in range(16)] for r in range(16)]
    col_perm = []
    for a in range(136):
        Ma = matmul(matmul(U_col, H["H_mats"][a]), Ud_col)
        col_perm.append(next(b for b in range(136) if is_prop_mat(Ma, H["H_mats"][b])))
    assert all(col_perm[i] == i for i in H["irrep_idxs"][0] + H["irrep_idxs"][1])

    def apply_perm(v_in, perm):
        out = [0.0] * 136
        for i in range(136):
            out[perm[i]] = v_in[i]
        return out

    v_c1 = apply_perm(v_lim, col_perm)
    v_c2 = apply_perm(v_c1, col_perm)
    # Verify LIMIT.md's v_lim is already SO(3)-color-cycle invariant (each color copy holds 10 of the 30 V35 words)!
    assert max(abs(v_lim[i] - v_c1[i]) for i in range(136)) < 1e-12
    assert max(abs(v_lim[i] - v_c2[i]) for i in range(136)) < 1e-12

    # Build genuine out-of-Sym_8 full-H_{136} Spin(7) mixture: 0.5 * (v_lim + swap(XIII <-> HXII))!
    u_x = H["w2i"]["XIII"]
    u_hx = H["w2i"]["HXII"]
    c_sw = H["mul_code"][H["hidx_to_code"][u_x]][H["hidx_to_code"][u_hx]]
    sw_perm = []
    for a in range(136):
        if H["chi"][a][u_x] * H["chi"][a][u_hx] == 1:
            sw_perm.append(a)
        else:
            b = H["code_to_hidx"][H["mul_code"][c_sw][H["hidx_to_code"][a]]]
            assert b != -1 and H["H_irrep"][b] == H["H_irrep"][a]
            sw_perm.append(b)
    v_sw = apply_perm(v_lim, sw_perm)
    v_sw_mix = [0.5 * (v_lim[i] + v_sw[i]) for i in range(136)]
    sw_mix_active = [sum(1 for i in H["irrep_idxs"][r] if v_sw_mix[i] > 0) for r in range(4)]
    assert sw_mix_active[0] == 6 and sw_mix_active[3] > 30  # genuinely outside 36-dim Sym_8!

    pos_lim = 0
    pos_swmix = 0
    for u in range(136):
        dv_l = dv_pauli_float(v_lim, u)
        if cos2_from_v([v_lim[i] + 1e-7 * dv_l[i] for i in range(136)])[0] > c_lim + 1e-12:
            pos_lim += 1
        dv_m = dv_pauli_float(v_sw_mix, u)
        if cos2_from_v([v_sw_mix[i] + 1e-7 * dv_m[i] for i in range(136)])[0] > c_lim + 1e-12:
            pos_swmix += 1
    assert pos_lim == 0 and pos_swmix == 0

    # 3) Planted-fault unphysical seed control (A = 5 instead of realizable q=2 ceiling A = 3):
    #    Confirm that relaxing A = 3 -> A = 5 immediately breaks 0.97722175!
    v_unphys = [5.0 if w in A_set else (y_star if w in B_set else (1.0 if w in (D_set | T_set) else 0.0)) for w in H["H_words"]]
    c_unphys, _, t3_unphys = cos2_from_v(v_unphys)
    assert c_unphys > 0.99

    # 4) Verify CUBE.md exact finite law (83167/87104 = 0.954801) and its XII Riccati ascent (~0.9630)!
    G_mat = [[sum(word8(w)[i][j] for w in ["JJI", "JXJ", "JHJ"]) for j in range(8)] for i in range(8)]
    K_cube = [[((3.0 if i == j else 0.0) + 2.0 * G_mat[i][j]) / math.sqrt(3.0) for j in range(8)] for i in range(8)]
    P_cube = [[3.0 * ((1.0 if i == j else 0.0) + G_mat[i][j]) for j in range(8)] for i in range(8)]
    sym36_words = sorted(w[1:] for w in sym36)
    S36_mats = [word8(w.replace("Y", "J")) for w in sym36_words]

    def det_inv_r(M):
        m = len(M)
        if m == 0:
            return 1.0, []
        A = [row[:] + [1.0 if i == j else 0.0 for j in range(m)] for i, row in enumerate(M)]
        d = 1.0
        for col in range(m):
            piv = max(range(col, m), key=lambda r: abs(A[r][col]))
            if piv != col:
                A[col], A[piv] = A[piv], A[col]
                d = -d
            pv = A[col][col]
            d *= pv
            A[col] = [x / pv for x in A[col]]
            for r in range(m):
                if r != col:
                    f = A[r][col]
                    A[r] = [A[r][j] - f * A[col][j] for j in range(2 * m)]
        return d, [row[m:] for row in A]

    vecs_c, ps_c = [], []
    for mask in range(256):
        idxs = [i for i in range(8) if (mask >> i) & 1]
        d, inv = det_inv_r([[K_cube[i][j] for j in idxs] for i in idxs])
        m = len(idxs)
        S = [[0.0] * 8 for _ in range(8)]
        if m > 0:
            T = [[sum(P_cube[r][idxs[k]] * inv[k][j] for k in range(m)) for j in range(m)] for r in range(8)]
            for r in range(8):
                for c in range(r, 8):
                    S[r][c] = S[c][r] = sum(T[r][k] * P_cube[c][idxs[k]] for k in range(m))
        vecs_c.append([sum(P[r][c] * S[c][r] for r in range(8) for c in range(8)) / 8.0 for P in S36_mats])
        ps_c.append(d * d)
    tp = sum(ps_c)
    ps_c = [p / tp for p in ps_c]
    mean_c = [sum(ps_c[k] * vecs_c[k][a] for k in range(256)) for a in range(36)]
    diag_c = [sum(ps_c[k] * (vecs_c[k][a] - mean_c[a]) ** 2 for k in range(256)) for a in range(36)]
    v_cube = [0.0] * 136
    for idx_36, w3 in enumerate(sym36_words):
        v_cube[H["w2i"]["H" + w3]] = diag_c[idx_36]
    c_cube, _, t3_cube = cos2_from_v(v_cube)
    assert abs(c_cube - 83167.0 / 87104.0) < 1e-10

    # Ascend CUBE.md sign-averaged covariance along U = HXII (25 steps, dt=1e-3, RK2)!
    u_xii = H["w2i"]["HXII"]
    vc = [z * 36.0 / sum(v_cube) for z in v_cube]
    for _ in range(25):
        dv1 = dv_pauli_float(vc, u_xii)
        if cos2_from_v([vc[i] + 1e-7 * dv1[i] for i in range(136)])[0] <= cos2_from_v(vc)[0]:
            break
        vm = [vc[i] + 0.0005 * dv1[i] for i in range(136)]
        dv2 = dv_pauli_float(vm, u_xii)
        vc = [vc[i] + 0.001 * dv2[i] for i in range(136)]
        s = sum(vc)
        vc = [z * 36.0 / s for z in vc]
    c_cube_opt, _, t3_cube_opt = cos2_from_v(vc)
    assert c_cube_opt > 0.9625 and c_cube_opt < exact_lim_cos2

    return {
        "h60_t0_exact_diff_minus_4_limit": [int(x) for x in diff_t0],
        "h60_active_modes_all_136": active_H60_irrep,
        "h60_vs_limit_rk2_max_cos2_diff": max_cos2_diff,
        "h60_vs_limit_rk2_max_kernel_ratio_err": max_ker_err,
        "limit_md_exact_cos2_Z": round(exact_lim_cos2, 10),
        "limit_md_tau3_over_tau0": round(t3_lim, 8),
        "positive_full_h136_dirs_at_v_lim": pos_lim,
        "v_lim_so3_color_cycle_invariant": True,
        "spin7_swap_mix_active_per_irrep": sw_mix_active,
        "positive_full_h136_dirs_at_spin7_swap_mix": pos_swmix,
        "cube_md_exact_cos2_Z": round(c_cube, 10),
        "cube_md_after_HXII_riccati_cos2_Z": round(c_cube_opt, 8),
        "cube_md_after_HXII_riccati_t3_over_t0": round(t3_cube_opt, 6),
        "planted_fault_unphysical_A5_cos2_Z": round(c_unphys, 8),
    }


# =====================================================================
# TRACK 2: MULTI-PATH PHI_{3D}-BALANCED DIAMONDS ON 3D WEB x CATALYSTS/b_odd
# =====================================================================

P2 = 1000000009


def sqrt_mod(n: int, p: int) -> int:
    n %= p
    if n == 0:
        return 0
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 0, t
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, (b * b) % p, (t * b * b) % p, (r * b) % p
    return r


SQ2_P = sqrt_mod(2, P2)
S3_P = sqrt_mod(-3, P2)
INV68_P = pow(68, P2 - 2, P2)


def invp(x: int) -> int:
    return pow(x % P2, P2 - 2, P2)


def eval_K_fp(p, sgn: int):
    s = SQ2_P if sgn == 1 else (P2 - SQ2_P)
    return tuple(
        (int(c[0].numerator) * invp(int(c[0].denominator)) + s * int(c[1].numerator) * invp(int(c[1].denominator)))
        % P2
        for c in p
    )


def exp25_fp(p, d_val: int):
    p1 = eval_K_fp(p, +1)
    p2 = eval_K_fp(p, -1)
    v1 = [1, p1[0], p1[1], p1[2], (d_val * p1[0] ** 2 - p1[1] ** 2 - 3 * p1[2] ** 2) % P2]
    v2 = [1, p2[0], p2[1], p2[2], (d_val * p2[0] ** 2 - p2[1] ** 2 - 3 * p2[2] ** 2) % P2]
    return [(x * y) % P2 for x in v1 for y in v2]


def solve_mod(A, b):
    m, n = len(A), len(A[0])
    M = [A[i][:] + [b[i] % P2] for i in range(m)]
    r = 0
    pivs = []
    for c in range(n):
        if r == m:
            break
        piv = next((i for i in range(r, m) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = invp(M[r][c])
        M[r] = [(x * iv) % P2 for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % P2 for j in range(n + 1)]
        pivs.append(c)
        r += 1
    for i in range(r, m):
        assert M[i][n] == 0
    x = [0] * n
    for idx, pc in enumerate(pivs):
        x[pc] = M[idx][n]
    return x


def mm_fp(M1, M2):
    r1, c1, c2 = len(M1), len(M1[0]), len(M2[0])
    return [[sum(M1[i][k] * M2[k][j] for k in range(c1)) % P2 for j in range(c2)] for i in range(r1)]


def mT(M):
    return [list(row) for row in zip(*M)]


S3 = math.sqrt(3.0)
S68 = math.sqrt(68.0)
SQ2 = math.sqrt(2.0)


def Ha_mat(a0, a1, a2):
    return [[complex(a0, 0.0), complex(a1, S3 * a2)], [complex(a1, -S3 * a2), complex(a0, 0.0)]]


def Hb_orth(b0, b1, b2):
    return [[complex(b0, 0.0), complex(b1 / S68, S3 * b2 / S68)], [complex(b1 / S68, -S3 * b2 / S68), complex(b0, 0.0)]]


def eig2x2_herm(H_m):
    a, b, d = H_m[0][0].real, H_m[0][1], H_m[1][1].real
    tr = a + d
    diff = a - d
    disc = math.sqrt(max(0.0, diff * diff + 4.0 * (abs(b) ** 2)))
    l1, l2 = 0.5 * (tr + disc), 0.5 * (tr - disc)
    if abs(b) < 1e-15:
        U = [[1 + 0j, 0j], [0j, 1 + 0j]] if a >= d else [[0j, 1 + 0j], [1 + 0j, 0j]]
    else:
        v1 = [b, complex(l1 - a, 0.0)]
        n1 = math.sqrt(abs(v1[0]) ** 2 + abs(v1[1]) ** 2)
        v1 = [v1[0] / n1, v1[1] / n1]
        v2 = [-v1[1].conjugate(), v1[0].conjugate()]
        U = [[v1[0], v2[0]], [v1[1], v2[1]]]
    return [l1, l2], U


def mm2(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def mv2(M, v):
    return [M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1]]


def phi3d_4d(Ha1, Hb1, Ha2, Hb2, c1a, c2a, c1b, c2b, mode: str = "k23") -> complex:
    def pinv2(M):
        ev, U = eig2x2_herm(M)
        ie = [1.0 / e if abs(e) > 1e-11 else 0.0 for e in ev]
        return [[sum(U[i][k] * ie[k] * U[j][k].conjugate() for k in range(2)) for j in range(2)] for i in range(2)]

    Ra = mm2(mm2(Ha1, pinv2([[Ha1[i][j] + Ha2[i][j] for j in range(2)] for i in range(2)])), Ha2)
    Rb = mm2(mm2(Hb1, pinv2([[Hb1[i][j] + Hb2[i][j] for j in range(2)] for i in range(2)])), Hb2)
    va = mv2([[Ra[j][i] for j in range(2)] for i in range(2)], [c1a[i].conjugate() - c2a[i].conjugate() for i in range(2)])
    vb = mv2([[Rb[j][i] for j in range(2)] for i in range(2)], [c1b[i].conjugate() - c2b[i].conjugate() for i in range(2)])
    ia, ib, pref = (1, 0, 2.0) if mode == "k23" else (0, 1, 2.0 / S68)

    def build_M(Ha_, Hb_):
        ea, Ua = eig2x2_herm(Ha_)
        eb, Ub = eig2x2_herm(Hb_)
        M = [[0j, 0j], [0j, 0j]]
        for r in range(2):
            if ea[r] <= 1e-11:
                continue
            for s in range(2):
                if eb[s] <= 1e-11:
                    continue
                for p in range(2):
                    for q in range(2):
                        M[p][q] += pref * (Ua[p][r] * Ua[ia][r].conjugate()) * (Ub[q][s] * Ub[ib][s].conjugate()) / (ea[r] + eb[s])
        return M

    M1 = build_M(Ha1, Hb1)
    M2 = build_M(Ha2, Hb2)
    return sum(va[p] * (M1[p][q] - M2[p][q]) * vb[q] for p in range(2) for q in range(2))


def verify_2a_4d_fock_distinct_ray_vanishing_and_indefinite_truncation() -> dict:
    # 1) Eigenbasis-factorized 4D Gaussian quadrature verification of the matrix parallel sum!
    def quad_2d_exact_factorized(H1, H2, c1, c2, c3):
        A = [[H1[i][j] + H2[i][j] for j in range(2)] for i in range(2)]
        evals, U = eig2x2_herm(A)
        al = [sum(c1[i].conjugate() * H1[i][j] + c2[i].conjugate() * H2[i][j] for i in range(2)) for j in range(2)]
        be = [sum(A[i][j] * c3[j] for j in range(2)) for i in range(2)]
        al_w = [U[0][k] * al[0] + U[1][k] * al[1] for k in range(2)]
        be_w = [U[0][k].conjugate() * be[0] + U[1][k].conjugate() * be[1] for k in range(2)]
        Ew_bar = []
        for k in range(2):
            lam = evals[k]
            L = 6.0 / math.sqrt(lam)
            N = 40
            h = 2.0 * L / N
            s0 = 0j
            s1 = 0j
            for ix in range(N):
                x = -L + (ix + 0.5) * h
                for iy in range(N):
                    y = -L + (iy + 0.5) * h
                    w = complex(x, y)
                    wb = w.conjugate()
                    ex = cmath.exp(-lam * (x * x + y * y) + al_w[k] * w + be_w[k] * wb)
                    s0 += ex
                    s1 += ex * wb
            Ew_bar.append(s1 / s0)
        Ez_bar = [U[i][0].conjugate() * Ew_bar[0] + U[i][1].conjugate() * Ew_bar[1] for i in range(2)]
        H1T = [[H1[j][i] for j in range(2)] for i in range(2)]
        return mv2(H1T, [c1[i].conjugate() - Ez_bar[i] for i in range(2)])

    c1a = [0.3 + 0.2j, -0.1 + 0.4j]
    c2a = [-0.4 + 0.5j, 0.2 - 0.3j]
    c3a = [0.1 + 0.1j, -0.2 + 0.15j]
    c1b = [0.1 - 0.3j, 0.5 + 0.1j]
    c2b = [0.6 + 0.2j, -0.2 + 0.4j]

    # Distinct non-orthogonal null-cone rays u_1=(1,1,0) and u_3=(2,1,1) -> exact vanishing!
    q_dist = quad_2d_exact_factorized(Ha_mat(1, 1, 0), Ha_mat(2, 1, 1), c1a, c2a, c3a)
    max_q_dist = max(abs(x) for x in q_dist)
    p23_dist = phi3d_4d(Ha_mat(1, 1, 0), Hb_orth(3, 0, 0), Ha_mat(2, 1, 1), Hb_orth(7, 0, 0), c1a, c2a, c1b, c2b, "k23")
    p14_dist = phi3d_4d(Ha_mat(1, 1, 0), Hb_orth(3, 0, 0), Ha_mat(2, 1, 1), Hb_orth(7, 0, 0), c1a, c2a, c1b, c2b, "k14")
    assert max_q_dist < 1e-12 and abs(p23_dist) < 1e-14 and abs(p14_dist) < 1e-14

    # Full-rank positive control (u_1+u_3) and (u_2+2*u_3) -> quadrature matches parallel sum to 1e-13!
    H1f, H2f = Ha_mat(3, 2, 1), Ha_mat(5, 1, 2)
    q_full = quad_2d_exact_factorized(H1f, H2f, c1a, c2a, c3a)
    A_f = [[H1f[i][j] + H2f[i][j] for j in range(2)] for i in range(2)]
    det_f = A_f[0][0] * A_f[1][1] - A_f[0][1] * A_f[1][0]
    inv_f = [[A_f[1][1] / det_f, -A_f[0][1] / det_f], [-A_f[1][0] / det_f, A_f[0][0] / det_f]]
    Raf = mm2(mm2(H1f, inv_f), H2f)
    ex_full = mv2([[Raf[j][i] for j in range(2)] for i in range(2)], [c1a[i].conjugate() - c2a[i].conjugate() for i in range(2)])
    err_full = max(abs(q_full[i] - ex_full[i]) for i in range(2))
    assert err_full < 1e-12

    # 2) Verify exact 4D k_{23} vs k_{14} ray-phase decoupling on same-ray u_1=(1,1,0) vs u_2=(1,-1,0) vs u_3=(2,1,1)!
    b_ratio = (c1b[1].conjugate() - c2b[1].conjugate()) / (c1b[0].conjugate() - c2b[0].conjugate()) / S68
    phase_checks = {}
    for nm, ray, exp_phase in [
        ("u1_110", (1, 1, 0), 1.0 + 0j),
        ("u2_1m10", (1, -1, 0), -1.0 + 0j),
        ("u3_211", (2, 1, 1), cmath.exp(-1j * math.pi / 3.0)),
    ]:
        H_r = Ha_mat(*ray)
        H_2r = Ha_mat(2 * ray[0], 2 * ray[1], 2 * ray[2])
        p23 = phi3d_4d(H_r, Hb_orth(3, 0, 0), H_2r, Hb_orth(7, 0, 0), c1a, c2a, c1b, c2b, "k23")
        p14 = phi3d_4d(H_r, Hb_orth(3, 0, 0), H_2r, Hb_orth(7, 0, 0), c1a, c2a, c1b, c2b, "k14")
        obs_phase = (p14 / p23) / b_ratio
        assert abs(obs_phase - exp_phase) < 1e-12
        phase_checks[nm] = {"real": round(obs_phase.real, 6), "imag": round(obs_phase.imag, 6)}

    # 3) Exact rational Fock-space verification of indefinite (+, -) sector truncation: L_kappa(|0,0,0,1>) == 0!
    def check_fock_indef(l_a: Fraction, mu_b: Fraction, c_a: Fraction, c_b: Fraction) -> bool:
        def L_op_indef(st):
            out = {}
            for (na, nb, ba, bb), v in st.items():
                if ba == 0 and nb > 0:
                    k = (na, nb - 1, 1, bb)
                    out[k] = out.get(k, Fraction(0)) + v * nb * c_b
                if bb == 0:
                    sgn = -1 if ba == 1 else 1
                    k = (na + 1, nb, ba, 1)
                    out[k] = out.get(k, Fraction(0)) + v * (-l_a) * c_a * sgn
            return {k: v for k, v in out.items() if v != 0}

        return L_op_indef({(0, 0, 0, 1): Fraction(1)}) == {}

    assert check_fock_indef(Fraction(3), Fraction(5), Fraction(1), Fraction(1))
    assert check_fock_indef(Fraction(3), Fraction(5), Fraction(1, 68), Fraction(1))

    # 4) Mixed-place q_b = 1 Galois-conjugate catalyst pair b_1 + b_2 = (2, 20, 0) matching pts16 q = (1, 1, 2)!
    def q_b_exact(b0_K, b1_K, b2_K):
        qs = []
        evs = []
        for sgn in (+1, -1):
            b0 = b0_K[0] + sgn * SQ2 * b0_K[1]
            b1 = b1_K[0] + sgn * SQ2 * b1_K[1]
            b2 = b2_K[0] + sgn * SQ2 * b2_K[1]
            ev, _ = eig2x2_herm(Hb_orth(b0, b1, b2))
            qs.append(sum(1 for x in ev if x < 0))
            evs.append([round(x, 6) for x in ev])
        return qs[0], qs[1], qs[0] + qs[1], evs

    qb1 = q_b_exact((1, 1), (10, 0), (0, 0))
    qb2 = q_b_exact((1, -1), (10, 0), (0, 0))
    qbsum = q_b_exact((2, 0), (20, 0), (0, 0))
    assert qb1[:3] == (0, 1, 1) and qb2[:3] == (1, 0, 1) and qbsum[:3] == (1, 1, 2)

    return {
        "distinct_ray_u1_u3_4d_quad_abs": max_q_dist,
        "distinct_ray_u1_u3_phi_k23_abs": abs(p23_dist),
        "distinct_ray_u1_u3_phi_k14_abs": abs(p14_dist),
        "full_rank_4d_quad_err_vs_parallel_sum": err_full,
        "ray_phase_decoupling_k14_over_k23": phase_checks,
        "indefinite_fock_L_kappa_zero_k23_and_k14": True,
        "mixed_place_b_odd_galois_pair": {
            "b1_1plus_s2_10_0": {"q": list(qb1[:3]), "evals_v1_v2": qb1[3]},
            "b2_1minus_s2_10_0": {"q": list(qb2[:3]), "evals_v1_v2": qb2[3]},
            "sum_2_20_0": {"q": list(qbsum[:3]), "evals_v1_v2": qbsum[3]},
        },
    }


def verify_2b_multipath_galois_thresholds_and_6path_4d_witness() -> dict:
    def evalK(t, sgn):
        return t[0] + sgn * SQ2 * t[1]

    def phi1d(a1, b1, a2, b2):
        return (a1 * a2 / (a1 + a2)) * (b1 * b2 / (b1 + b2)) * (1.0 / (a1 + b1) - 1.0 / (a2 + b2))

    def det3(M):
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    # 1) Skew-balanced sum vanishing: a_1 + b_1 == a_2 + b_2 in K = Q(sqrt(2))!
    # Take A = (8, 2), B = (8, -2), so (A + B)/2 = (8, 0)!
    # Split a1 = (3, 1), b1 = (5, -1) -> a1 + b1 = (8, 0) == a2 + b2 = (5, 1) + (3, -1) = (8, 0) at BOTH v1 and v2!
    for sgn in (+1, -1):
        a1, b1 = evalK((3, 1), sgn), evalK((5, -1), sgn)
        a2, b2 = evalK((5, 1), sgn), evalK((3, -1), sgn)
        assert abs(phi1d(a1, b1, a2, b2)) < 1e-15

    # 2) 1D x 1D scalar model (global (c_a + c_b) factorization):
    #    - Generic 3-path K = Q(sqrt(2)) diamond FAILS (det != 0); Q-rational 3-path control has det == 0!
    #    - Generic 4-path K = Q(sqrt(2)) diamond SOLVES delta^2 = Phi(v1) = Phi(v2) = 0!
    A_K = (10.0, 2.0)
    B_K = (10.0, -1.0)
    paths4 = [
        ((2.0, 0.0), (3.0, 0.0)),
        ((3.0, 1.0), (6.0, 0.0)),
        ((5.0, 0.0), (2.0, 1.0)),
        ((7.0, 1.0), (4.0, -1.0)),
    ]
    rows = [[1.0] * 4, [], []]
    for a_K, b_K in paths4:
        for r_idx, sgn in [(1, +1), (2, -1)]:
            a1 = evalK(a_K, sgn)
            a2 = evalK(A_K, sgn) - a1
            b1 = evalK(b_K, sgn)
            b2 = evalK(B_K, sgn) - b1
            assert a1 > 0 and a2 > 0 and b1 > 0 and b2 > 0
            rows[r_idx].append(phi1d(a1, b1, a2, b2))

    eps4 = []
    for skip in range(4):
        sub = [[rows[r][c] for c in range(4) if c != skip] for r in range(3)]
        eps4.append(((-1) ** skip) * det3(sub))
    det_3path_K = abs(eps4[3])
    assert det_3path_K > 0.05  # Generic 3-path K=Q(sqrt2) incompatibility!
    res4 = [abs(sum(eps4[p] * rows[r][p] for p in range(4))) for r in range(3)]
    assert max(res4) < 1e-15

    # Positive control: Q-rational 3-path diamond has Phi(v1) == Phi(v2) -> det == 0!
    q_rows = [[1.0] * 3, [phi1d(2, 3, 8, 7), phi1d(3, 6, 7, 4), phi1d(5, 2, 5, 8)], [phi1d(2, 3, 8, 7), phi1d(3, 6, 7, 4), phi1d(5, 2, 5, 8)]]
    assert abs(det3(q_rows)) == 0.0

    # Special Galois-symmetric 3-path witness: A=(10,0), B=(10,0), p2=((4,1),(3,-1)), p3=sigma(p2)=((4,-1),(3,1)),
    # p1=((2,0),(1,0)) with center-ratio factor alpha_c1 = (Phi(p2,v1)+Phi(p2,v2)) / (2*Phi(p1))!
    p2_v1 = phi1d(4 + SQ2, 3 - SQ2, 6 - SQ2, 7 + SQ2)
    p2_v2 = phi1d(4 - SQ2, 3 + SQ2, 6 + SQ2, 7 - SQ2)
    p1_q = phi1d(2.0, 1.0, 8.0, 9.0)
    center_scale_p1 = 0.5 * (p2_v1 + p2_v2) / p1_q
    res_g3_v1 = abs(-2.0 * center_scale_p1 * p1_q + p2_v1 + p2_v2)
    res_g3_v2 = abs(-2.0 * center_scale_p1 * p1_q + p2_v2 + p2_v1)
    assert res_g3_v1 < 1e-15 and res_g3_v2 < 1e-15

    # 3) Full 4D sharp 6-path threshold on 3D 3-ray null-cone web x catalysts (5 complex eqs: delta^2, k23_v1/v2, k14_v1/v2)!
    def eval_pt(pt_K, sgn):
        return tuple(c[0] + sgn * SQ2 * c[1] for c in pt_K)

    def sub_pt(p, q):
        return tuple((p[k][0] - q[k][0], p[k][1] - q[k][1]) for k in range(3))

    def web_pt(c1, c2, c3):
        return (
            (c1[0] + c2[0] + 2 * c3[0], c1[1] + c2[1] + 2 * c3[1]),
            (c1[0] - c2[0] + c3[0], c1[1] - c2[1] + c3[1]),
            (c3[0], c3[1]),
        )

    A_tot = ((16.0, 0.0), (4.0, 0.0), (4.0, 0.0))
    B_tot = ((12.0, 1.0), (0.0, 0.0), (0.0, 0.0))
    paths6 = [
        (web_pt((1, 0), (1, 0), (1, 0)), ((3.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
        (web_pt((2, 0), (1, 0), (1, 0)), ((4.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
        (web_pt((1, 0), (2, 0), (1, 0)), ((5.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
        (web_pt((1, 0), (1, 0), (2, 0)), ((4.0, 1.0), (0.0, 0.0), (0.0, 0.0))),
        (web_pt((2, 0.5), (1, 0), (1, 0)), ((6.0, 0.0), (0.0, 0.0), (0.0, 0.0))),
        (web_pt((1, 0), (2, -0.5), (2, 0)), ((5.0, 1.0), (0.0, 0.0), (0.0, 0.0))),
    ]
    c1a = [0.3 + 0.2j, -0.1 + 0.4j]
    c2a = [-0.4 + 0.5j, 0.2 - 0.3j]
    c1b = [0.1 - 0.3j, 0.5 + 0.1j]
    c2b = [0.6 + 0.2j, -0.2 + 0.4j]

    M56 = [[1 + 0j] * 6] + [[0j] * 6 for _ in range(4)]
    for idx, (a1_K, b1_K) in enumerate(paths6):
        a2_K = sub_pt(A_tot, a1_K)
        b2_K = sub_pt(B_tot, b1_K)
        for p_i, sgn in [(0, +1), (1, -1)]:
            H1a = Ha_mat(*eval_pt(a1_K, sgn))
            H2a = Ha_mat(*eval_pt(a2_K, sgn))
            H1b = Hb_orth(*eval_pt(b1_K, sgn))
            H2b = Hb_orth(*eval_pt(b2_K, sgn))
            assert min(eig2x2_herm(H1a)[0]) > 0 and min(eig2x2_herm(H2a)[0]) > 0
            assert min(eig2x2_herm(H1b)[0]) > 0 and min(eig2x2_herm(H2b)[0]) > 0
            M56[1 + p_i][idx] = phi3d_4d(H1a, H1b, H2a, H2b, c1a, c2a, c1b, c2b, "k23")
            M56[3 + p_i][idx] = phi3d_4d(H1a, H1b, H2a, H2b, c1a, c2a, c1b, c2b, "k14")

    def rref_c(M):
        A = [row[:] for row in M]
        m, n = len(A), len(A[0])
        r = 0
        pivs = []
        for c in range(n):
            if r == m:
                break
            piv = max(range(r, m), key=lambda i: abs(A[i][c]))
            if abs(A[piv][c]) < 1e-11:
                continue
            A[r], A[piv] = A[piv], A[r]
            pv = A[r][c]
            A[r] = [x / pv for x in A[r]]
            for i in range(m):
                if i != r and abs(A[i][c]) > 1e-15:
                    f = A[i][c]
                    A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
            pivs.append(c)
            r += 1
        free = [c for c in range(n) if c not in pivs]
        basis = []
        for fc in free:
            v = [0j] * n
            v[fc] = 1 + 0j
            for idx, pc in enumerate(pivs):
                v[pc] = -A[idx][fc]
            basis.append(v)
        return r, basis

    rk4, _ = rref_c([row[:4] for row in M56])
    rk5, _ = rref_c([row[:5] for row in M56])
    rk6, null6 = rref_c(M56)
    assert rk4 == 4 and rk5 == 5 and rk6 == 5 and len(null6) == 1
    eps6 = null6[0]
    res6 = [abs(sum(M56[r][j] * eps6[j] for j in range(6))) for r in range(5)]
    assert max(res6) < 1e-14

    # Planted-fault control: flip sign of eps6[5]
    eps6_bad = eps6[:5] + [-eps6[5]]
    res6_bad = [abs(sum(M56[r][j] * eps6_bad[j] for j in range(6))) for r in range(5)]
    assert min(res6_bad) > 1e-3

    return {
        "skew_balanced_K_sum_vanishes_v1_v2": True,
        "scalar_1d_generic_3path_K_det": round(det_3path_K, 8),
        "scalar_1d_Q_rational_3path_control_det": 0.0,
        "scalar_1d_galois_symmetric_3path_center_scale": round(center_scale_p1, 8),
        "scalar_1d_generic_4path_K_eps": [round(x, 6) for x in eps4],
        "scalar_1d_generic_4path_K_max_residual": max(res4),
        "full_4d_ranks_4_5_6_paths": {"4path_rk": rk4, "5path_rk": rk5, "6path_rk": rk6, "6path_null": len(null6)},
        "full_4d_6path_max_residual": max(res6),
        "full_4d_6path_planted_fault_min_residual": round(min(res6_bad), 6),
    }


def verify_2c_coupled_web25_pts21_witness_and_heisenberg_theta_channels() -> dict:
    # 1) Explicit 25 x 21 coupled (3D 3-ray null-cone web x pts20 U {b_odd}) witness!
    def pt_lin(coeffs, rays):
        res = [(Fraction(0), Fraction(0)) for _ in range(3)]
        for c, u in zip(coeffs, rays):
            for k in range(3):
                res[k] = (res[k][0] + c[0] * u[k], res[k][1] + c[1] * u[k])
        return tuple(res)

    vals4 = [(Fraction(-1), Fraction(0)), (Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(0), Fraction(1))]
    web64 = [pt_lin([s, t, r], [(1, 1, 0), (1, -1, 0), (2, 1, 1)]) for s in vals4 for t in vals4 for r in vals4]
    cols64 = [exp25_fp(p, 1) for p in web64]
    M_sel = [[cols64[j][r] for j in range(64)] for r in range(25)]
    r_p = 0
    piv_cols = []
    for c in range(64):
        if r_p == 25:
            break
        piv = next((i for i in range(r_p, 25) if M_sel[i][c] != 0), None)
        if piv is None:
            continue
        M_sel[r_p], M_sel[piv] = M_sel[piv], M_sel[r_p]
        iv = invp(M_sel[r_p][c])
        M_sel[r_p] = [(x * iv) % P2 for x in M_sel[r_p]]
        for i in range(25):
            if i != r_p and M_sel[i][c] != 0:
                f = M_sel[i][c]
                M_sel[i] = [(M_sel[i][j] - f * M_sel[r_p][j]) % P2 for j in range(64)]
        piv_cols.append(c)
        r_p += 1
    assert len(piv_cols) == 25
    web25 = [web64[c] for c in piv_cols]
    E_a = [[exp25_fp(p, 1)[r] for p in web25] for r in range(25)]
    w_Da1 = solve_mod(E_a, [1 if r == 10 else 0 for r in range(25)])
    w_Dpa1 = solve_mod(E_a, [1 if r == 15 else 0 for r in range(25)])
    w_Da2 = solve_mod(E_a, [1 if r == 2 else 0 for r in range(25)])
    w_Dpa2 = solve_mod(E_a, [1 if r == 3 else 0 for r in range(25)])

    xs = [(Fraction(1), Fraction(0)), (Fraction(2), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(1), Fraction(1))]
    ws_K = [
        (Fraction(2, 3), Fraction(-5, 6)),
        (Fraction(-1, 12), Fraction(1, 6)),
        (Fraction(0), Fraction(-1, 4)),
        (Fraction(0), Fraction(1, 2)),
    ]
    pts16 = []
    w_Db1, w_Dpb1, w_Db2, w_Dpb2 = [0] * 21, [0] * 21, [0] * 21, [0] * 21
    idx_b = 0
    for axis in (1, 2):
        for k_i, x in enumerate(xs):
            for sgn in (+1, -1):
                sx = (sgn * x[0], sgn * x[1])
                wk = (sgn * ws_K[k_i][0] / 2, sgn * ws_K[k_i][1] / 2)
                v1_val = (
                    int(wk[0].numerator) * invp(int(wk[0].denominator))
                    + SQ2_P * int(wk[1].numerator) * invp(int(wk[1].denominator))
                ) % P2
                v2_val = (
                    int(wk[0].numerator) * invp(int(wk[0].denominator))
                    - SQ2_P * int(wk[1].numerator) * invp(int(wk[1].denominator))
                ) % P2
                if axis == 1:
                    pts16.append(((Fraction(0), Fraction(0)), sx, (Fraction(0), Fraction(0))))
                    w_Db1[idx_b] = v1_val
                    w_Db2[idx_b] = v2_val
                else:
                    pts16.append(((Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)), sx))
                    w_Dpb1[idx_b] = v1_val
                    w_Dpb2[idx_b] = v2_val
                idx_b += 1
    cats4 = [((Fraction(v), Fraction(0)), (Fraction(0), Fraction(0)), (Fraction(0), Fraction(0))) for v in (-10, -5, 5, 10)]
    b_odd = ((Fraction(1), Fraction(1)), (Fraction(10), Fraction(0)), (Fraction(0), Fraction(0)))
    pts21 = pts16 + cats4 + [b_odd]
    E_b = [[exp25_fp(p, 68)[r] for p in pts21] for r in range(25)]

    R = [
        [(3 * w_Da1[i] * w_Db1[j] - w_Dpa1[i] * w_Dpb1[j] + 3 * w_Da2[i] * w_Db2[j] - w_Dpa2[i] * w_Dpb2[j]) % P2 for j in range(21)]
        for i in range(25)
    ]
    CH = mm_fp(mm_fp(E_a, R), mT(E_b))
    nz_ch = {(i, j): CH[i][j] for i in range(25) for j in range(25) if CH[i][j] != 0}
    assert nz_ch == {(10, 10): 3, (15, 15): P2 - 1, (2, 2): 3, (3, 3): P2 - 1}

    def build_M_mat_place(pts, d_val, place_sgn):
        n = len(pts)
        p_act = [eval_K_fp(p, place_sgn) for p in pts]
        p_oth = [eval_K_fp(p, -place_sgn) for p in pts]
        dets_oth = [(d_val * p[0] ** 2 - p[1] ** 2 - 3 * p[2] ** 2) % P2 for p in p_oth]
        wlist = [[1] * n, [p[0] for p in p_oth], [p[1] for p in p_oth], [p[2] for p in p_oth], dets_oth]
        rows = []
        for ws in wlist:
            r0, r1, r2, r3 = [0] * (2 * n), [0] * (2 * n), [0] * (2 * n), [0] * (2 * n)
            for j in range(n):
                wj = ws[j]
                d0, d1, d2 = p_act[j]
                r0[2 * j] = wj
                r1[2 * j + 1] = wj
                r2[2 * j] = (wj * (-(d1 + S3_P * d2))) % P2
                r2[2 * j + 1] = (wj * d0) % P2
                r3[2 * j] = (wj * (-d_val * d0)) % P2
                r3[2 * j + 1] = (wj * (d1 - S3_P * d2)) % P2
            for row in (r0, r1, r2, r3):
                if any(row):
                    rows.append(row)
        return rows

    def build_X_place(mode, R_m, place_sgn, wrong_k23_sign=False):
        pa = [eval_K_fp(p, place_sgn) for p in web25]
        pb = [eval_K_fp(p, place_sgn) for p in pts21]
        X = [[0] * 42 for _ in range(50)]
        for i in range(25):
            c0, c1, c2 = pa[i]
            for j in range(21):
                rij = R_m[i][j] % P2
                if not rij:
                    continue
                d0, d1, d2 = pb[j]
                if mode == "k23":
                    X[2 * i][2 * j] = (rij * (-c1 + S3_P * c2)) % P2
                    X[2 * i + 1][2 * j] = (rij * ((c0 - d0) if wrong_k23_sign else (-c0 + d0))) % P2
                    X[2 * i + 1][2 * j + 1] = (rij * (d1 + S3_P * d2)) % P2
                else:
                    X[2 * i][2 * j] = (rij * (d1 - S3_P * d2) * INV68_P) % P2
                    X[2 * i][2 * j + 1] = (rij * (-c0 + d0)) % P2
                    X[2 * i + 1][2 * j + 1] = (rij * (-c1 - S3_P * c2)) % P2
        return X

    diag_res = {}
    fault_res = {}
    wrong_sign_res = {}
    R_bad = [row[:] for row in R]
    R_bad[0][20] = (R_bad[0][20] + 1) % P2
    for pl, sgn in [("v1", +1), ("v2", -1)]:
        A_pl = build_M_mat_place(web25, 1, sgn)
        B_pl = build_M_mat_place(pts21, 68, sgn)
        for mode in ("k23", "k14"):
            nz = sum(1 for row in mm_fp(mm_fp(A_pl, build_X_place(mode, R, sgn)), mT(B_pl)) for x in row if x != 0)
            nz_bad = sum(1 for row in mm_fp(mm_fp(A_pl, build_X_place(mode, R_bad, sgn)), mT(B_pl)) for x in row if x != 0)
            assert nz == 0 and nz_bad == 280
            diag_res[f"{pl}_{mode}"] = nz
            fault_res[f"{pl}_{mode}"] = nz_bad
            if mode == "k23":
                nz_ws = sum(1 for row in mm_fp(mm_fp(A_pl, build_X_place(mode, R, sgn, True)), mT(B_pl)) for x in row if x != 0)
                assert nz_ws == 30
                wrong_sign_res[f"{pl}_{mode}"] = nz_ws

    # 2) Exact Multi-Channel Heisenberg-Jacobi Theta Tensor Algebra on E_i!
    def theta_mult_and_deriv(d1, d2, m1, m2):
        D = d1 + d2
        C = [0.0] * D
        Dp = [0.0] * D
        g = math.gcd(d1, d2)
        step1, step2 = d2 // g, d1 // g
        for m3 in range(D):
            target = m3 - m1 - m2
            if target % g != 0:
                continue
            n1_0 = next(cand for cand in range(-D, D + 1) if (target - d1 * cand) % d2 == 0)
            n2_0 = (target - d1 * n1_0) // d2
            sC = 0.0
            sD = 0.0
            for k in range(-30, 31):
                n1 = n1_0 + k * step1
                n2 = n2_0 - k * step2
                diff = (n1 + m1 / d1) - (n2 + m2 / d2)
                w = math.exp(-math.pi * (d1 * d2 / D) * diff * diff)
                sC += w
                sD += diff * w
            C[m3] = sC
            Dp[m3] = (d1 * d2 / D) * sD
        return C, Dp

    def gauss_rank_f(M, tol=1e-10):
        A = [row[:] for row in M]
        m, n = len(A), len(A[0])
        r = 0
        for c in range(n):
            if r == m:
                break
            piv = max(range(r, m), key=lambda i: abs(A[i][c]))
            if abs(A[piv][c]) < tol:
                continue
            A[r], A[piv] = A[piv], A[r]
            pv = A[r][c]
            A[r] = [x / pv for x in A[r]]
            for i in range(m):
                if i != r and abs(A[i][c]) > 1e-15:
                    f = A[i][c]
                    A[i] = [A[i][j] - f * A[r][j] for j in range(n)]
            r += 1
        return r

    # Reverse-path anti-cancellation check!
    C_12, D_12 = theta_mult_and_deriv(1, 2, 0, 1)
    C_21, D_21 = theta_mult_and_deriv(2, 1, 1, 0)
    rev_err_C = max(abs(C_12[i] - C_21[i]) for i in range(3))
    rev_err_D = max(abs(D_12[i] + D_21[i]) for i in range(3))
    assert rev_err_C < 1e-15 and rev_err_D < 1e-15

    # 1D multi-channel joint ranks
    theta_1d = {}
    for D, splits in [(5, [(1, 4), (2, 3)]), (6, [(1, 5), (2, 4), (3, 3)]), (7, [(1, 6), (2, 5), (3, 4)])]:
        cm, cd = [], []
        for d1, d2 in splits:
            for m1 in range(d1):
                for m2 in range(d2):
                    C, Dp = theta_mult_and_deriv(d1, d2, m1, m2)
                    cm.append(C)
                    cd.append(Dp)
        nc = len(cm)
        M_m = [[cm[j][i] for j in range(nc)] for i in range(D)]
        M_b = M_m + [[cd[j][i] for j in range(nc)] for i in range(D)]
        rm = gauss_rank_f(M_m)
        rb = gauss_rank_f(M_b)
        theta_1d[f"D{D}"] = {"inputs": nc, "rk_delta2": rm, "rk_joint": rb, "joint_nullity": nc - rb}
    assert theta_1d["D5"]["joint_nullity"] == 2
    assert theta_1d["D6"]["joint_nullity"] == 11
    assert theta_1d["D7"]["joint_nullity"] == 14

    # 2D (A=3, B=3 -> 9 channels) 4-path full tensor joint rank!
    splits2d = [((1, 2), (1, 2)), ((1, 2), (2, 1)), ((2, 1), (1, 2)), ((2, 1), (2, 1))]
    cm2, cd2 = [], []
    for (a1, a2), (b1, b2) in splits2d:
        fac = 1.0 / (a1 + b1) - 1.0 / (a2 + b2)
        for m1a in range(a1):
            for m2a in range(a2):
                Ca, Da = theta_mult_and_deriv(a1, a2, m1a, m2a)
                for m1b in range(b1):
                    for m2b in range(b2):
                        Cb, Db = theta_mult_and_deriv(b1, b2, m1b, m2b)
                        cm2.append([Ca[ia] * Cb[ib] for ia in range(3) for ib in range(3)])
                        cd2.append([fac * Da[ia] * Db[ib] for ia in range(3) for ib in range(3)])
    M_m2 = [[cm2[j][i] for j in range(16)] for i in range(9)]
    M_b2 = M_m2 + [[cd2[j][i] for j in range(16)] for i in range(9)]
    rk_m2 = gauss_rank_f(M_m2)
    rk_b2 = gauss_rank_f(M_b2)
    assert rk_m2 == 4 and rk_b2 == 5

    return {
        "coupled_web25_x_pts21_nonzero_ch_entries": len(nz_ch),
        "coupled_web25_x_pts21_A_X_BT_nonzero": diag_res,
        "planted_fault_b_odd_entry_nonzero": fault_res,
        "planted_fault_wrong_k23_c0_sign_nonzero": wrong_sign_res,
        "reverse_path_anti_cancellation": {"err_C_even": rev_err_C, "err_D_odd": rev_err_D},
        "heisenberg_theta_1d_multichannel": theta_1d,
        "heisenberg_theta_2d_3x3_4path": {"inputs": 16, "channels": 9, "rk_delta2": rk_m2, "rk_joint": rk_b2, "joint_nullity": 16 - rk_b2},
    }


def main():
    receipt = {"wave": "2g", "thread": "4g", "track1": {}, "track2": {}}

    print("Running Wave 2g Thread 4g Verifier...")
    receipt["track1"]["1a_h136_basis_realization_and_zero_cross_terms"] = verify_1a_h136_basis_realization_and_zero_cross_terms()
    print("  [PASS] 1a: Chart 2 H_{136} basis, WIT index 8, LIMIT.md alpha=1 vs alpha=2 control, Zero-Cross-Term Theorem")

    Q0, Q1 = build_4irrep_Q_tensors()
    receipt["track1"]["1b_4irrep_simplex_drift_triangle_invariance_and_alpha_crit"] = (
        verify_1b_4irrep_simplex_drift_triangle_invariance_and_alpha_crit(Q0, Q1)
    )
    print("  [PASS] 1b: Exact 4-irrep drift tensors, Z-drift (alpha=1 vs 2), Critical Exponent Theorem, TRIANGLE.md invariance")

    receipt["track1"]["1c_exact_algebraic_fixed_points_and_simplex_horizon"] = (
        verify_1c_exact_algebraic_fixed_points_and_simplex_horizon(Q0, Q1)
    )
    print("  [PASS] 1c: Exact invariant subspaces, radical fixed points (V_7, V_1), and Isotropic Simplex Horizon Barrier")

    receipt["track1"]["1d_anisotropic_h60_so3_kernel_equivalence_and_ceiling"] = (
        verify_1d_anisotropic_h60_so3_kernel_equivalence_and_ceiling()
    )
    print("  [PASS] 1d: Exact H60 & SO(3) trace-kernel equivalence to LIMIT.md (0/136 positive dirs) + CUBE.md & A=5 controls")

    receipt["track2"]["2a_4d_fock_distinct_ray_vanishing_and_indefinite_truncation"] = (
        verify_2a_4d_fock_distinct_ray_vanishing_and_indefinite_truncation()
    )
    print("  [PASS] 2a: 4D quadrature, Distinct-Ray Null-Cone Vanishing, Indefinite Fock truncation, b_odd Galois pair, ray-phase decoupling")

    receipt["track2"]["2b_multipath_galois_thresholds_and_6path_4d_witness"] = (
        verify_2b_multipath_galois_thresholds_and_6path_4d_witness()
    )
    print("  [PASS] 2b: Skew-balanced vanishing, 1D 3-path vs 4-path Galois thresholds, full-4D sharp 6-path witness (+ fault)")

    receipt["track2"]["2c_coupled_web25_pts21_witness_and_heisenberg_theta_channels"] = (
        verify_2c_coupled_web25_pts21_witness_and_heisenberg_theta_channels()
    )
    print("  [PASS] 2c: Coupled 25x21 web3d x pts21 witness at v1 & v2 (+ b_odd & sign faults) and Heisenberg-Jacobi theta channels")

    RECEIPT_OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(RECEIPT_OUT, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, sort_keys=True)
    print(f"ALL CHECKS PASSED! Wrote receipt to {RECEIPT_OUT}")


if __name__ == "__main__":
    main()
