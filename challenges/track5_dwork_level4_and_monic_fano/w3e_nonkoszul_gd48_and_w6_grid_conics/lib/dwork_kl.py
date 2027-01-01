#!/usr/bin/env python3
"""
dwork_kl.py : exact Kapustin-Li supertrace and the G_D-invariant (V_0) projection functional for
graded matrix factorizations of the Dwork sextic fourfold  F_psi = sum x_i^6 - 6 psi x_0 ... x_5.

Polynomials are dicts {exponent 6-tuple: coefficient}; coefficients live in a field given by a small
"ring" object (prime field F_p via ints, or Q via Fraction).  Everything is self-contained (no sympy).

Key facts used
  * R(F)_12 ^{G_D} is one-dimensional, spanned by (x_0...x_5)^2, and the only G_D-invariant monomials of
    degree 12 are (2,2,2,2,2,2), x_i^7 prod_{j != i} x_j, x_i^12 and x_i^6 x_j^6.  With the Jacobian
    relations x_i^5 == psi prod_{j != i} x_j (mod Jac F) one gets
        x_i^7 prod_{j!=i} x_j == psi (x_0...x_5)^2,   x_i^12 == psi^2 (x_0...x_5)^2,   x_i^6 x_j^6 == psi^2 (x_0...x_5)^2.
    Hence the V_0 projection of P in S_12 is the linear functional
        lam_psi(P) = P[(2,...,2)] + psi * sum_i P[7 e_i + sum_{j != i} e_j] + psi^2 * ( sum_i P[12 e_i] + sum_{i<j} P[6 e_i + 6 e_j] ).
  * For a matrix factorization A B = B A = F I_r with homogeneous entries, the Kapustin-Li class is
        P_KL = -(2/6!) Tr( (dA ^ dB)^3 )  in S_12,
    and Tr((dA^dB)^3) = sum over ordered pair-partitions of {0..5}: sgn * Tr(C_{ij} C_{kl} C_{mn}) with
    C_{ij} = d_i A d_j B - d_j A d_i B.
"""
from fractions import Fraction
from itertools import permutations
import random


class Fp:
    def __init__(self, p):
        self.p = p
    def conv(self, a):
        if isinstance(a, Fraction):
            return a.numerator * pow(a.denominator, self.p - 2, self.p) % self.p
        return a % self.p
    def add(self, a, b):
        return (a + b) % self.p
    def sub(self, a, b):
        return (a - b) % self.p
    def mul(self, a, b):
        return (a * b) % self.p
    def neg(self, a):
        return (-a) % self.p
    def inv(self, a):
        return pow(a, self.p - 2, self.p)
    def zero(self):
        return 0
    def one(self):
        return 1
    def is_zero(self, a):
        return a % self.p == 0
    def sqrt(self, a):
        a %= self.p
        if a == 0:
            return 0
        if pow(a, (self.p - 1) // 2, self.p) != 1:
            return None
        # Tonelli-Shanks
        p = self.p
        q, s = p - 1, 0
        while q % 2 == 0:
            q //= 2; s += 1
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
        while t != 1:
            i, tt = 0, t
            while tt != 1:
                tt = tt * tt % p; i += 1
            b = pow(c, 1 << (m - i - 1), p)
            m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
        return r


class QQ:
    def conv(self, a):
        return Fraction(a)
    def add(self, a, b):
        return a + b
    def sub(self, a, b):
        return a - b
    def mul(self, a, b):
        return a * b
    def neg(self, a):
        return -a
    def inv(self, a):
        return 1 / a
    def zero(self):
        return Fraction(0)
    def one(self):
        return Fraction(1)
    def is_zero(self, a):
        return a == 0


def padd(R, a, b):
    out = dict(a)
    for m, c in b.items():
        v = R.add(out.get(m, R.zero()), c)
        if R.is_zero(v):
            out.pop(m, None)
        else:
            out[m] = v
    return out


def psub(R, a, b):
    out = dict(a)
    for m, c in b.items():
        v = R.sub(out.get(m, R.zero()), c)
        if R.is_zero(v):
            out.pop(m, None)
        else:
            out[m] = v
    return out


def pscale(R, a, s):
    if R.is_zero(s):
        return {}
    return {m: R.mul(c, s) for m, c in a.items()}


def pmul(R, a, b):
    out = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2], m1[3] + m2[3], m1[4] + m2[4], m1[5] + m2[5])
            v = R.add(out.get(m, R.zero()), R.mul(c1, c2))
            if R.is_zero(v):
                out.pop(m, None)
            else:
                out[m] = v
    return out


def pderiv(R, a, i):
    out = {}
    for m, c in a.items():
        if m[i] == 0:
            continue
        mm = list(m); mm[i] -= 1
        v = R.mul(c, R.conv(m[i]))
        if not R.is_zero(v):
            out[tuple(mm)] = v
    return out


def pconst(R, c):
    c = R.conv(c)
    return {} if R.is_zero(c) else {(0, 0, 0, 0, 0, 0): c}


def pvar(R, i, e=1, c=1):
    m = [0] * 6; m[i] = e
    return {tuple(m): R.conv(c)}


def pdeg(a):
    return max(sum(m) for m in a) if a else -1


def is_homog(a):
    if not a:
        return True
    d = sum(next(iter(a)))
    return all(sum(m) == d for m in a)


def dwork_F(R, psi):
    F = {}
    for i in range(6):
        F = padd(R, F, pvar(R, i, 6))
    F = padd(R, F, {(1, 1, 1, 1, 1, 1): R.conv(Fraction(-6) * psi)})
    return F


def lam_psi(R, P, psi):
    """V_0 projection functional on S_12"""
    psi = R.conv(psi)
    psi2 = R.mul(psi, psi)
    tot = P.get((2, 2, 2, 2, 2, 2), R.zero())
    for i in range(6):
        m = [1] * 6; m[i] = 7
        tot = R.add(tot, R.mul(psi, P.get(tuple(m), R.zero())))
        m = [0] * 6; m[i] = 12
        tot = R.add(tot, R.mul(psi2, P.get(tuple(m), R.zero())))
        for j in range(i + 1, 6):
            m = [0] * 6; m[i] = 6; m[j] = 6
            tot = R.add(tot, R.mul(psi2, P.get(tuple(m), R.zero())))
    return tot


# ---------- matrices of polynomials ----------

def mat_mul(R, A, B):
    r = len(A)
    out = [[{} for _ in range(r)] for _ in range(r)]
    for i in range(r):
        for k in range(r):
            if not A[i][k]:
                continue
            for j in range(r):
                if B[k][j]:
                    out[i][j] = padd(R, out[i][j], pmul(R, A[i][k], B[k][j]))
    return out


def mat_sub(R, A, B):
    r = len(A)
    return [[psub(R, A[i][j], B[i][j]) for j in range(r)] for i in range(r)]


def mat_deriv(R, A, i):
    r = len(A)
    return [[pderiv(R, A[a][b], i) for b in range(r)] for a in range(r)]


def mat_trace(R, A):
    t = {}
    for i in range(len(A)):
        t = padd(R, t, A[i][i])
    return t


def check_mf(R, A, B, F):
    """verify A B = B A = F I_r; return (ok, message)"""
    r = len(A)
    AB = mat_mul(R, A, B)
    BA = mat_mul(R, B, A)
    for i in range(r):
        for j in range(r):
            target = F if i == j else {}
            if psub(R, AB[i][j], target) or psub(R, BA[i][j], target):
                return False, f"entry ({i},{j}) of AB or BA differs from F*delta"
    return True, "AB = BA = F I"


def perm_sign(seq):
    s = 1
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def kl_supertrace(R, A, B):
    """Tr((dA ^ dB)^3) as a polynomial (degree 12 for sextic MFs)."""
    dA = [mat_deriv(R, A, i) for i in range(6)]
    dB = [mat_deriv(R, B, i) for i in range(6)]
    C = {}
    for i in range(6):
        for j in range(i + 1, 6):
            C[(i, j)] = mat_sub(R, mat_mul(R, dA[i], dB[j]), mat_mul(R, dA[j], dB[i]))
    total = {}
    idx = list(range(6))
    # ordered triples of disjoint sorted pairs covering {0..5}
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    for P1 in pairs:
        rest1 = [x for x in idx if x not in P1]
        for P2 in pairs:
            if P2[0] not in rest1 or P2[1] not in rest1:
                continue
            rest2 = [x for x in rest1 if x not in P2]
            P3 = (rest2[0], rest2[1])
            sgn = perm_sign(P1 + P2 + P3)
            M = mat_mul(R, mat_mul(R, C[P1], C[P2]), C[P3])
            t = mat_trace(R, M)
            total = padd(R, total, pscale(R, t, R.conv(sgn)))
    return total


def kl_class(R, A, B):
    """P_KL = -(2/720) Tr((dA^dB)^3)"""
    T = kl_supertrace(R, A, B)
    c = R.conv(Fraction(-2, 720))
    return pscale(R, T, c)


# ---------- standard constructions ----------

def koszul_mf(R, us, vs):
    """Koszul MF of rank 4 for F = u0 v0 + u1 v1 + u2 v2 (same convention as the repo's build_koszul_4x4)."""
    u0, u1, u2 = us
    v0, v1, v2 = vs
    neg = lambda q: pscale(R, q, R.conv(-1))
    A = [
        [v0, v1, v2, {}],
        [neg(u1), u0, {}, v2],
        [neg(u2), {}, u0, neg(v1)],
        [{}, neg(u2), u1, v0],
    ]
    B = [
        [u0, neg(v1), neg(v2), {}],
        [u1, v0, {}, neg(v2)],
        [u2, {}, v0, v1],
        [{}, u2, neg(u1), u0],
    ]
    return A, B


def det3(R, M):
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, i = M[2]
    t1 = pmul(R, a, psub(R, pmul(R, e, i), pmul(R, f, h)))
    t2 = pmul(R, b, psub(R, pmul(R, d, i), pmul(R, f, g)))
    t3 = pmul(R, c, psub(R, pmul(R, d, h), pmul(R, e, g)))
    return padd(R, psub(R, t1, t2), t3)


def adj3(R, M):
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, i = M[2]
    def m2(p, q, r, s):
        return psub(R, pmul(R, p, s), pmul(R, q, r))
    # adjugate = transpose of cofactor matrix
    adj = [
        [m2(e, f, h, i), psub(R, {}, m2(b, c, h, i)), m2(b, c, e, f)],
        [psub(R, {}, m2(d, f, g, i)), m2(a, c, g, i), psub(R, {}, m2(a, c, d, f))],
        [m2(d, e, g, h), psub(R, {}, m2(a, b, g, h)), m2(a, b, d, e)],
    ]
    return adj


def det_cramer_mf(R, M, lam, Q):
    """rank-6 MF for F = lam * Q + det(M) with M a 3x3 matrix, per the repo's Family 1/2 construction:
       A = [[M, lam I],[Q I, -adj M]], B = [[adj M, lam I],[Q I, -M]]"""
    adj = adj3(R, M)
    zero = {}
    def blk(TL, TR, BL, BR):
        out = [[zero for _ in range(6)] for _ in range(6)]
        for i in range(3):
            for j in range(3):
                out[i][j] = TL[i][j]
                out[i][j + 3] = TR[i][j]
                out[i + 3][j] = BL[i][j]
                out[i + 3][j + 3] = BR[i][j]
        return out
    lamI = [[lam if i == j else {} for j in range(3)] for i in range(3)]
    QI = [[Q if i == j else {} for j in range(3)] for i in range(3)]
    negadj = [[psub(R, {}, adj[i][j]) for j in range(3)] for i in range(3)]
    negM = [[psub(R, {}, M[i][j]) for j in range(3)] for i in range(3)]
    A = blk(M, lamI, QI, negadj)
    B = blk(adj, lamI, QI, negM)
    return A, B


def random_poly(R, deg, rng, p=None):
    """random homogeneous polynomial of given degree (dense)"""
    out = {}
    def rec(i, rem, cur):
        if i == 5:
            cur.append(rem)
            m = tuple(cur)
            c = rng.randrange(p) if p else Fraction(rng.randrange(-9, 10))
            c = R.conv(c)
            if not R.is_zero(c):
                out[m] = c
            cur.pop()
            return
        for e in range(rem, -1, -1):
            cur.append(e)
            rec(i + 1, rem - e, cur)
            cur.pop()
    rec(0, deg, [])
    return out


def to_kernel_json_poly(P, p):
    """convert to the repo kernel's raw poly format: list of [e0..e5, coeff]"""
    return [list(m) + [int(c) % p] for m, c in sorted(P.items())]
