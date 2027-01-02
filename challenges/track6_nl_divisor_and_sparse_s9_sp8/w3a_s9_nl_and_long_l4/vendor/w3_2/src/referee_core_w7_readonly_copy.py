#!/usr/bin/env python3
# READ-ONLY PROVENANCE COPY (w3_2): verbatim copy of wave1b_and_wave2_runs/w7_fable_wave2_falsify_stage3_sextic_off_fermat/src/referee_core.py,
# used only for the 864 Family I/II block residues at the Fermat point s = 1. New code for this run lives in src/eigen_gm.py.
"""
referee_core.py  (Wave 2 cold referee, independent re-implementation)

Zero-dependency exact library used to audit the Stage 3 claim that the parallel transport of
Long's rank-415 Fermat sextic flux G_b along the curve

    F_s(x) = x_0^6 + x_1^6 + x_5^6 + Q_s(x_2^3, x_3^3, x_4^3),
    Q_s(X,Y,Z) = X^2 + Y^2 + Z^2 + 2 a(s) X Y + 2 b(s) (Y Z + X Z),
    a(s) = (1 - s^2)/2,   b(s) = -i (1 - s^2) / (2 s),

is represented by 138 deformed complete-intersection surfaces (Family I planes, Family II cubic
surfaces).  Nothing here is imported from the audited run.  Two independent routes are
implemented:

  * cycle side: Villaflor residue  P(S) = det d(f1,g1,f2,g2,f3,g3)/d(x_0..x_5) / 6^3  reduced
    modulo the Jacobian ideal of F_s, where all objects are truncated power series in t = s - s0;
  * Gauss-Manin side: the flat-section ODE for a class in F^2 = (pole order <= 3) written in the
    Griffiths basis Res(x^beta Omega / F^3), Res(x^m Omega / F^2), derived from
        nabla_s [A Omega / F^k] = -k [A dF/ds Omega / F^(k+1)],
        [(sum_j A_j d_j F) Omega / F^(k+1)] = (1/k) [(sum_j d_j A_j) Omega / F^k].

Fields: F_p (ints) and F_{p^3} = F_p[w]/(w^3 - kappa) (3-tuples).  Also an exact ring Z[u],
u^4 = u^2 - 1 (zeta_12), used for exact identities at s = 1 (no division needed).
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product
import re

# ----------------------------------------------------------------------------------------------
# Coefficient domains
# ----------------------------------------------------------------------------------------------


class Fp:
    name = "Fp"

    def __init__(self, p: int):
        self.p = p
        self.zero = 0
        self.one = 1

    def add(self, a, b):
        return (a + b) % self.p

    def sub(self, a, b):
        return (a - b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def neg(self, a):
        return (-a) % self.p

    def inv(self, a):
        return pow(a, -1, self.p)

    def from_int(self, c):
        return c % self.p

    def from_frac(self, fr: Fraction):
        return (fr.numerator * pow(fr.denominator, -1, self.p)) % self.p

    def is_zero(self, a):
        return a == 0

    def in_prime_field(self, a):
        return True

    def pow(self, a, k):
        return pow(a, k, self.p)


class Fp3:
    """F_{p^3} = F_p[w]/(w^3 - kappa), kappa a cubic non-residue mod p (p = 1 mod 3)."""

    name = "Fp3"

    def __init__(self, p: int, kappa: int):
        assert p % 3 == 1 and pow(kappa, (p - 1) // 3, p) != 1
        self.p = p
        self.kappa = kappa % p
        self.zero = (0, 0, 0)
        self.one = (1, 0, 0)
        self.w = (0, 1, 0)

    def add(self, a, b):
        p = self.p
        return ((a[0] + b[0]) % p, (a[1] + b[1]) % p, (a[2] + b[2]) % p)

    def sub(self, a, b):
        p = self.p
        return ((a[0] - b[0]) % p, (a[1] - b[1]) % p, (a[2] - b[2]) % p)

    def neg(self, a):
        p = self.p
        return ((-a[0]) % p, (-a[1]) % p, (-a[2]) % p)

    def mul(self, a, b):
        p, k = self.p, self.kappa
        a0, a1, a2 = a
        b0, b1, b2 = b
        return (
            (a0 * b0 + k * (a1 * b2 + a2 * b1)) % p,
            (a0 * b1 + a1 * b0 + k * a2 * b2) % p,
            (a0 * b2 + a1 * b1 + a2 * b0) % p,
        )

    def from_int(self, c):
        return (c % self.p, 0, 0)

    def from_frac(self, fr: Fraction):
        return ((fr.numerator * pow(fr.denominator, -1, self.p)) % self.p, 0, 0)

    def is_zero(self, a):
        return a == (0, 0, 0)

    def in_prime_field(self, a):
        return a[1] == 0 and a[2] == 0

    def pow(self, a, k):
        res = self.one
        base = a
        while k > 0:
            if k & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            k >>= 1
        return res

    def inv(self, a):
        # a^(p^3 - 2)
        return self.pow(a, self.p ** 3 - 2)

    def cube_root_of_prime_elem(self, x: int):
        """A cube root in F_{p^3} of x in F_p^* (always exists for p = 1 mod 3)."""
        p = self.p
        x %= p
        if x == 0:
            return self.zero
        for k in range(3):
            # x / kappa^k must be a cube in F_p for exactly one k
            y = (x * pow(self.kappa, (p - 1 - k) % (p - 1), p)) % p if k else x
            if pow(y, (p - 1) // 3, p) == 1:
                c = next(c for c in range(1, p) if pow(c, 3, p) == y)
                return self.mul(self.from_int(c), self.pow(self.w, k))
        raise ValueError("no cube root")


class ZU:
    """Exact ring Z[u]/(u^4 - u^2 + 1) (u = zeta_12); elements are 4-tuples of ints."""

    name = "ZU"

    def __init__(self):
        self.zero = (0, 0, 0, 0)
        self.one = (1, 0, 0, 0)
        self.u = (0, 1, 0, 0)

    def add(self, a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def sub(self, a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

    def neg(self, a):
        return (-a[0], -a[1], -a[2], -a[3])

    def mul(self, a, b):
        t = [0] * 7
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        t[i + j] += x * y
        for k in (6, 5, 4):  # u^k = u^(k-2) - u^(k-4)
            if t[k]:
                t[k - 2] += t[k]
                t[k - 4] -= t[k]
                t[k] = 0
        return (t[0], t[1], t[2], t[3])

    def from_int(self, c):
        return (c, 0, 0, 0)

    def from_frac(self, fr: Fraction):
        assert fr.denominator == 1
        return (fr.numerator, 0, 0, 0)

    def is_zero(self, a):
        return a == (0, 0, 0, 0)

    def in_prime_field(self, a):
        return True

    def pow(self, a, k):
        res = self.one
        for _ in range(k):
            res = self.mul(res, a)
        return res

    def to_fp(self, a, p: int, u_val: int) -> int:
        return (a[0] + a[1] * u_val + a[2] * u_val * u_val + a[3] * u_val ** 3) % p


def zeta12_mod_p(p: int) -> int:
    return next(x for x in range(2, p) if (x ** 4 - x ** 2 + 1) % p == 0)


def cubic_nonresidue(p: int) -> int:
    return next(k for k in range(2, p) if pow(k, (p - 1) // 3, p) != 1)


def fp_cube_root(x: int, p: int):
    x %= p
    if x == 0:
        return 0
    if pow(x, (p - 1) // 3, p) != 1:
        return None
    return next(c for c in range(1, p) if pow(c, 3, p) == x)


# ----------------------------------------------------------------------------------------------
# Truncated power series in t (lists of length N+1 of field elements)
# ----------------------------------------------------------------------------------------------


def ser_const(K, c, N):
    out = [K.zero] * (N + 1)
    out[0] = c
    return out


def ser_is_const(K, a):
    return all(K.is_zero(x) for x in a[1:])


def ser_is_zero(K, a):
    return all(K.is_zero(x) for x in a)


def ser_add(K, a, b):
    return [K.add(x, y) for x, y in zip(a, b)]


def ser_sub(K, a, b):
    return [K.sub(x, y) for x, y in zip(a, b)]


def ser_neg(K, a):
    return [K.neg(x) for x in a]


def ser_scale(K, c, a):
    if K.is_zero(c):
        return [K.zero] * len(a)
    return [K.mul(c, x) for x in a]


def ser_mul(K, a, b):
    n = len(a)
    if ser_is_const(K, b):
        return ser_scale(K, b[0], a)
    if ser_is_const(K, a):
        return ser_scale(K, a[0], b)
    out = [K.zero] * n
    for i, x in enumerate(a):
        if K.is_zero(x):
            continue
        for j in range(n - i):
            y = b[j]
            if not K.is_zero(y):
                out[i + j] = K.add(out[i + j], K.mul(x, y))
    return out


def ser_inv(K, a):
    n = len(a)
    assert not K.is_zero(a[0])
    inv0 = K.inv(a[0])
    out = [K.zero] * n
    out[0] = inv0
    for k in range(1, n):
        acc = K.zero
        for j in range(1, k + 1):
            acc = K.add(acc, K.mul(a[j], out[k - j]))
        out[k] = K.neg(K.mul(acc, inv0))
    return out


def ser_binom_pow(K, a, num: int, den: int):
    """(a)^(num/den) for a series with a[0] == 1 (binomial series, char p > needed orders)."""
    n = len(a)
    assert a[0] == K.one
    u = list(a)
    u[0] = K.zero
    alpha = K.from_frac(Fraction(num, den))
    res = ser_const(K, K.one, n - 1)
    term = ser_const(K, K.one, n - 1)  # u^k
    coef = K.one  # binom(alpha, k)
    for k in range(1, n):
        term = ser_mul(K, term, u)
        coef = K.mul(coef, K.mul(K.sub(alpha, K.from_int(k - 1)), K.inv(K.from_int(k))))
        res = ser_add(K, res, ser_scale(K, coef, term))
    return res


def ser_shift_poly_in_t(K, coeffs_in_s, s0, N):
    """Series in t for a polynomial sum_k coeffs_in_s[k] * s^k with s = s0 + t."""
    s_ser = [K.zero] * (N + 1)
    s_ser[0] = s0
    if N >= 1:
        s_ser[1] = K.one
    res = [K.zero] * (N + 1)
    pw = ser_const(K, K.one, N)
    for k, ck in enumerate(coeffs_in_s):
        if k:
            pw = ser_mul(K, pw, s_ser)
        res = ser_add(K, res, ser_scale(K, ck, pw))
    return res


# ----------------------------------------------------------------------------------------------
# Polynomials in x_0..x_5 with series coefficients: dict exp6 -> series
# ----------------------------------------------------------------------------------------------


def poly_add(K, A, B):
    out = {e: c for e, c in A.items() if not ser_is_zero(K, c)}
    for e, c in B.items():
        if e in out:
            s = ser_add(K, out[e], c)
            if ser_is_zero(K, s):
                del out[e]
            else:
                out[e] = s
        elif not ser_is_zero(K, c):
            out[e] = c
    return out


def poly_neg(K, A):
    return {e: ser_neg(K, c) for e, c in A.items()}


def poly_scale(K, c_ser, A):
    out = {}
    for e, c in A.items():
        s = ser_mul(K, c_ser, c)
        if not ser_is_zero(K, s):
            out[e] = s
    return out


def poly_mul(K, A, B):
    out = {}
    for ea, ca in A.items():
        for eb, cb in B.items():
            e = (ea[0] + eb[0], ea[1] + eb[1], ea[2] + eb[2], ea[3] + eb[3], ea[4] + eb[4], ea[5] + eb[5])
            prod = ser_mul(K, ca, cb)
            if e in out:
                s = ser_add(K, out[e], prod)
                if ser_is_zero(K, s):
                    del out[e]
                else:
                    out[e] = s
            else:
                if not ser_is_zero(K, prod):
                    out[e] = prod
    return out


def poly_diff(K, A, j):
    out = {}
    for e, c in A.items():
        ej = e[j]
        if ej:
            ne = e[:j] + (ej - 1,) + e[j + 1 :]
            s = ser_scale(K, K.from_int(ej), c)
            if ne in out:
                s = ser_add(K, out[ne], s)
            if ser_is_zero(K, s):
                out.pop(ne, None)
            else:
                out[ne] = s
    return out


def mono(K, exps, N, c=None):
    return {tuple(exps): ser_const(K, K.one if c is None else c, N)}


def x_var(K, j, N):
    e = [0] * 6
    e[j] = 1
    return mono(K, e, N)


def x_pow(K, j, k, N):
    e = [0] * 6
    e[j] = k
    return mono(K, e, N)


def jacobian_det(K, polys, N):
    """det of the 6x6 Jacobian d(polys)/d(x_0..x_5), Laplace DP over column masks."""
    J = [[poly_diff(K, P, j) for j in range(6)] for P in polys]
    cur = {0: {(0, 0, 0, 0, 0, 0): ser_const(K, K.one, N)}}
    for r in range(6):
        nxt = {}
        for mask, minor in cur.items():
            for j in range(6):
                if mask & (1 << j) or not J[r][j]:
                    continue
                sign_neg = ((mask >> (j + 1)).bit_count() & 1) == 1
                prod = poly_mul(K, minor, J[r][j])
                if sign_neg:
                    prod = poly_neg(K, prod)
                nm = mask | (1 << j)
                nxt[nm] = poly_add(K, nxt[nm], prod) if nm in nxt else prod
        cur = nxt
    return cur.get(63, {})


# ----------------------------------------------------------------------------------------------
# Long's curve data as series in t = s - s0
# ----------------------------------------------------------------------------------------------


class CurveSeries:
    """All s-dependent scalars as truncated series in t = s - s0 over K (i = i_val in K)."""

    def __init__(self, K, s0, i_val, N, bmode: str = "hodge"):
        self.K, self.N = K, N
        self.s0 = s0
        self.i = i_val
        self.bmode = bmode
        one = K.one
        self.s = ser_shift_poly_in_t(K, [K.zero, one], s0, N)  # s
        self.s2 = ser_mul(K, self.s, self.s)
        self.s_inv = ser_inv(K, self.s)
        half = K.from_frac(Fraction(1, 2))
        self.one_minus_s2 = ser_sub(K, ser_const(K, one, N), self.s2)
        self.one_plus_s2 = ser_add(K, ser_const(K, one, N), self.s2)
        self.three_minus_s2 = ser_sub(K, ser_const(K, K.from_int(3), N), self.s2)
        self.a = ser_scale(K, half, self.one_minus_s2)  # (1 - s^2)/2
        self.da = ser_neg(K, self.s)  # a' = -s
        if bmode == "hodge":
            self.b = ser_scale(K, K.neg(K.mul(i_val, half)), ser_mul(K, self.one_minus_s2, self.s_inv))  # -i(1-s^2)/(2s)
            self.db = ser_scale(K, K.mul(i_val, half), ser_mul(K, self.one_plus_s2, ser_mul(K, self.s_inv, self.s_inv)))  # i(1+s^2)/(2 s^2)
        elif bmode == "plus_a":  # generic non-Hodge control b = +a
            self.b = list(self.a)
            self.db = list(self.da)
        elif bmode == "minus_ia":  # first-order tangent non-Hodge control b = -i a
            self.b = ser_scale(K, K.neg(i_val), self.a)
            self.db = ser_scale(K, K.neg(i_val), self.da)
        else:
            raise ValueError(bmode)
        # kappa(s) = -i (3 - s^2)(1 + s^2) / (4 s)
        q4 = K.from_frac(Fraction(1, 4))
        self.kappa = ser_scale(K, K.neg(K.mul(i_val, q4)), ser_mul(K, ser_mul(K, self.three_minus_s2, self.one_plus_s2), self.s_inv))
        # w(s)^3 = (1 + s^2) / (s (3 - s^2))
        self.w3 = ser_mul(K, self.one_plus_s2, ser_inv(K, ser_mul(K, self.s, self.three_minus_s2)))

    def partial_s_G(self):
        """dG/ds = 2 a' x2^3 x3^3 + 2 b' (x3^3 x4^3 + x2^3 x4^3) as poly (6-var exps)."""
        K, N = self.K, self.N
        two = K.from_int(2)
        P = {}
        P[(0, 0, 3, 3, 0, 0)] = ser_scale(K, two, self.da)
        P[(0, 0, 0, 3, 3, 0)] = ser_scale(K, two, self.db)
        P[(0, 0, 3, 0, 3, 0)] = ser_scale(K, two, self.db)
        return P

    def F_poly(self):
        K, N = self.K, self.N
        P = {}
        for j in range(6):
            P[tuple(6 if k == j else 0 for k in range(6))] = ser_const(K, K.one, N)
        two = K.from_int(2)
        P[(0, 0, 3, 3, 0, 0)] = ser_scale(K, two, self.a)
        P[(0, 0, 0, 3, 3, 0)] = ser_scale(K, two, self.b)
        P[(0, 0, 3, 0, 3, 0)] = ser_scale(K, two, self.b)
        return P

    def dG(self, j):
        """d_j G for j in {2,3,4} as 6-var poly with series coefficients."""
        K, N = self.K, self.N
        six = K.from_int(6)
        six_a = ser_scale(K, six, self.a)
        six_b = ser_scale(K, six, self.b)
        P = {}
        e5 = [0] * 6
        e5[j] = 5
        P[tuple(e5)] = ser_const(K, six, N)
        others = [k for k in (2, 3, 4) if k != j]
        for k in others:
            e = [0] * 6
            e[j] = 2
            e[k] = 3
            coef = six_a if (j, k) in ((2, 3), (3, 2)) else six_b
            P[tuple(e)] = list(coef)
        return P


# ----------------------------------------------------------------------------------------------
# Deformed Koszul blocks (6 polynomials f1,g1,f2,g2,f3,g3) for Families Ia, Ib, IIa, IIb
# ----------------------------------------------------------------------------------------------


def fermat_pair(K, ia, ib, h, u_val, N):
    """f = x_ia - w x_ib,  g = sum_j w^j x_ia^(5-j) x_ib^j,  w = u^(2h+1), f g = x_ia^6 + x_ib^6."""
    w = K.pow(u_val, 2 * h + 1)
    f = poly_add(K, x_var(K, ia, N), {tuple(1 if k == ib else 0 for k in range(6)): ser_const(K, K.neg(w), N)})
    g = {}
    wp = K.one
    for j in range(6):
        e = [0] * 6
        e[ia] += 5 - j
        e[ib] += j
        g[tuple(e)] = ser_const(K, wp, N)
        wp = K.mul(wp, w)
    return f, g


def block_polys(K, lbl, cs: CurveSeries, u_val, sigma_inv_ser, w_ser):
    """
    Return [f1,g1,f2,g2,f3,g3] for a labelled block at the curve point series cs.
    sigma_inv_ser : series for s^(-1/3) (branch chosen by caller)
    w_ser         : series for w(s) with w^3 = (1+s^2)/(s(3-s^2)) (branch chosen by caller)
    """
    fam, pi, h = lbl
    N, i_val = cs.N, cs.i
    one = ser_const(K, K.one, N)
    if fam in ("Fam_Ia", "Fam_Ib"):
        a0, a1, vxy, v4, c0, c1 = pi
        assert v4 == 4
        vo = 3 if vxy == 2 else 2
        h0, h1, h2 = h
        assert h1 in (0, 2, 4)
        f1, g1 = fermat_pair(K, a0, a1, h0, u_val, N)
        f3, g3 = fermat_pair(K, c0, c1, h2, u_val, N)
        eta = ser_scale(K, K.pow(u_val, 2 * h1 + 1), sigma_inv_ser)  # eta^3 = i/s
        f2 = poly_add(K, x_var(K, vxy, N), poly_scale(K, ser_neg(K, eta), x_var(K, 4, N)))
        quad = poly_add(
            K,
            poly_add(K, x_pow(K, vxy, 2, N), poly_scale(K, eta, poly_mul(K, x_var(K, vxy, N), x_var(K, 4, N)))),
            poly_scale(K, ser_mul(K, eta, eta), x_pow(K, 4, 2, N)),
        )
        # cub = x_vxy^3 + i s x_4^3 + (1 - s^2) x_vo^3
        cub = poly_add(
            K,
            poly_add(K, x_pow(K, vxy, 3, N), poly_scale(K, ser_scale(K, i_val, cs.s), x_pow(K, 4, 3, N))),
            poly_scale(K, cs.one_minus_s2, x_pow(K, vo, 3, N)),
        )
        g2 = poly_mul(K, quad, cub)
        return [f1, g1, f2, g2, f3, g3]
    else:
        p0, p1, vxy, v4, vo, p2 = pi
        assert v4 == 4
        h0, h1, par2 = h
        assert h1 in (1, 3, 5) and par2 in (0, 1)
        f1, g1 = fermat_pair(K, p0, p1, h0, u_val, N)
        i_sign = i_val if par2 == 0 else K.neg(i_val)
        U3 = poly_add(
            K,
            poly_add(K, x_pow(K, vo, 3, N), poly_scale(K, cs.a, x_pow(K, vxy, 3, N))),
            poly_scale(K, cs.b, x_pow(K, 4, 3, N)),
        )
        V3 = poly_scale(K, ser_const(K, i_sign, N), x_pow(K, p2, 3, N))
        f3 = poly_add(K, U3, poly_neg(K, V3))
        g3 = poly_add(K, U3, V3)
        eta_o = ser_scale(K, K.pow(u_val, 2 * h1 + 1), w_ser)  # eta_o^3 = -i w^3
        f2 = poly_add(K, x_var(K, vxy, N), poly_scale(K, ser_neg(K, eta_o), x_var(K, 4, N)))
        quad = poly_add(
            K,
            poly_add(K, x_pow(K, vxy, 2, N), poly_scale(K, eta_o, poly_mul(K, x_var(K, vxy, N), x_var(K, 4, N)))),
            poly_scale(K, ser_mul(K, eta_o, eta_o), x_pow(K, 4, 2, N)),
        )
        cub = poly_scale(
            K,
            cs.kappa,
            poly_add(K, x_pow(K, 4, 3, N), poly_scale(K, ser_scale(K, i_val, cs.s), x_pow(K, vxy, 3, N))),
        )
        g2 = poly_mul(K, quad, cub)
        return [f1, g1, f2, g2, f3, g3]


def long_block_polys(K, term, u_val, r_val, N):
    """Long's 38 Fermat blocks (C planes and T degree-12 surfaces) at s = 1 (constant series)."""
    sign, kind, perm, h = term
    y = list(perm)
    if kind == "C":
        polys = []
        for k, m in enumerate(h):
            f, g = fermat_pair(K, y[2 * k], y[2 * k + 1], m, u_val, N)
            polys += [f, g]
        return polys
    # T: z_j = y_j except z_2 = u^(2h0) y_2, z_5 = u^(2h1) y_5
    def zvar(j):
        sc = K.one
        if j == 2:
            sc = K.pow(u_val, 2 * h[0])
        if j == 5:
            sc = K.pow(u_val, 2 * h[1])
        return {tuple(1 if k == y[j] else 0 for k in range(6)): ser_const(K, sc, N)}

    z = [zvar(j) for j in range(6)]
    polys = []
    r_ser = ser_const(K, r_val, N)
    for k in range(2):
        a_, b_, c_ = z[3 * k], z[3 * k + 1], z[3 * k + 2]
        d_ = poly_scale(K, r_ser, poly_mul(K, b_, c_))
        a2 = poly_mul(K, a_, a_)
        f = poly_add(K, a2, poly_neg(K, d_))
        g = poly_add(K, poly_add(K, poly_mul(K, a2, a2), poly_mul(K, d_, a2)), poly_mul(K, d_, d_))
        polys += [f, g]
    cube = lambda P: poly_mul(K, P, poly_mul(K, P, P))
    left = poly_add(K, cube(z[1]), cube(z[2]))
    i_ser = ser_const(K, K.pow(u_val, 3), N)
    right = poly_scale(K, i_ser, poly_add(K, cube(z[4]), cube(z[5])))
    polys += [poly_add(K, left, right), poly_add(K, left, poly_neg(K, right))]
    return polys


def check_block_factorization(K, polys, F_poly):
    """f1 g1 + f2 g2 + f3 g3 == F (as series polys)."""
    acc = {}
    for k in range(3):
        acc = poly_add(K, acc, poly_mul(K, polys[2 * k], polys[2 * k + 1]))
    diff = poly_add(K, acc, poly_neg(K, F_poly))
    return all(ser_is_zero(K, c) for c in diff.values())


def parse_long_terms(tex_text: str):
    src = tex_text.split("G_b={}&", 1)[1].split(r"\end{align*}", 1)[0]
    src = re.sub(r"[\s&\\]", "", src)
    pat = re.compile(r"([-+])([CT])_\{([0-5]{6})\}\^\{([0-5]{2,3})\}")
    assert pat.sub("", "+" + src) == ""
    terms = [(1 if s == "+" else -1, k, tuple(map(int, p)), tuple(map(int, hh))) for s, k, p, hh in pat.findall("+" + src)]
    assert len(terms) == 38
    return terms


def perm_sign(p):
    inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return -1 if inv % 2 else 1


def candidate_pool_labels():
    labels = []
    for (a0, a1), (c0, c1) in [((0, 1), (3, 5)), ((0, 3), (1, 5)), ((0, 5), (1, 3))]:
        for h0 in range(6):
            for h1 in (0, 2, 4):
                for h2 in range(6):
                    labels.append(("Fam_Ia", (a0, a1, 2, 4, c0, c1), (h0, h1, h2)))
    for (a0, a1), (c0, c1) in [((0, 1), (2, 5)), ((0, 2), (1, 5)), ((0, 5), (1, 2))]:
        for h0 in range(6):
            for h1 in (0, 2, 4):
                for h2 in range(6):
                    labels.append(("Fam_Ib", (a0, a1, 3, 4, c0, c1), (h0, h1, h2)))
    for (p0, p1), p2 in [((0, 1), 5), ((0, 5), 1), ((1, 5), 0)]:
        for h0 in range(6):
            for h1 in (1, 3, 5):
                for par2 in (0, 1):
                    labels.append(("Fam_IIa", (p0, p1, 2, 4, 3, p2), (h0, h1, par2)))
    for (p0, p1), p2 in [((0, 1), 5), ((0, 5), 1), ((1, 5), 0)]:
        for h0 in range(6):
            for h1 in (1, 3, 5):
                for par2 in (0, 1):
                    labels.append(("Fam_IIb", (p0, p1, 3, 4, 2, p2), (h0, h1, par2)))
    assert len(labels) == 864
    return labels


# ----------------------------------------------------------------------------------------------
# Jacobian-ideal normal forms in the 3-variable ring R(G_s), as series, class by class
# ----------------------------------------------------------------------------------------------


def monos3(S, chi):
    return sorted(e for e in product(range(S + 1), repeat=3) if sum(e) == S and (e[0] % 3, e[1] % 3, e[2] % 3) == chi)


def std3(S, chi):
    return [e for e in monos3(S, chi) if max(e) <= 4]


class ClassReducer:
    """
    For a class (chi, S) of 3-variable monomials (indices 0,1,2 <-> x_2,x_3,x_4) build the linear
    map Phi(t): (std coefficients, H_j coefficients) -> S_S,
        Phi(nu, H) = sum nu_beta x^beta + sum_j H_j d_j G(t),
    with H_j running over monomials of degree S-5 and character chi + e_j.  Phi(t) is a series of
    matrices; at t = 0 (or at generic s0) a pivot set is chosen so that Phi_0|_P is invertible.
    solve(rhs_series) returns (nu(t), H(t)) with Phi(t)(nu,H) = rhs(t) and non-pivot columns zero.
    """

    def __init__(self, K, cs: CurveSeries, S: int, chi, fermat_pivot: bool):
        self.K, self.N, self.S, self.chi = K, cs.N, S, chi
        self.mons = monos3(S, chi)
        self.midx = {e: i for i, e in enumerate(self.mons)}
        self.std = [e for e in self.mons if max(e) <= 4]
        self.hcols = []  # (j, e') with j in 0..2
        if S >= 5:
            for j in range(3):
                req = list(chi)
                req[j] = (req[j] + 1) % 3
                for e in monos3(S - 5, tuple(req)):
                    self.hcols.append((j, e))
        ncol = len(self.std) + len(self.hcols)
        nrow = len(self.mons)
        N = self.N
        # dG coefficients (3-var exponents): 6 x_j^5 + 6a x_j^2 x_k^3 + 6b x_j^2 x_l^3
        six = K.from_int(6)
        six_a = ser_scale(K, six, cs.a)
        six_b = ser_scale(K, six, cs.b)
        dG = []
        for j in range(3):
            terms = {}
            e5 = [0, 0, 0]
            e5[j] = 5
            terms[tuple(e5)] = ser_const(K, six, N)
            for k in range(3):
                if k == j:
                    continue
                e = [0, 0, 0]
                e[j] = 2
                e[k] = 3
                terms[tuple(e)] = six_a if {j, k} == {0, 1} else six_b
            dG.append(terms)
        # Phi as list over orders of sparse column dicts: Phi[k][col] = {row: coef}
        self.Phi = [[dict() for _ in range(ncol)] for _ in range(N + 1)]
        for ci, e in enumerate(self.std):
            self.Phi[0][ci][self.midx[e]] = K.one
        for hi, (j, ep) in enumerate(self.hcols):
            ci = len(self.std) + hi
            for ed, cser in dG[j].items():
                row = self.midx[(ep[0] + ed[0], ep[1] + ed[1], ep[2] + ed[2])]
                for k in range(N + 1):
                    if not K.is_zero(cser[k]):
                        self.Phi[k][ci][row] = K.add(self.Phi[k][ci].get(row, K.zero), cser[k])
        # pivot selection on Phi_0
        self.ncol, self.nrow = ncol, nrow
        if fermat_pivot:
            # Fermat point: Phi_0 columns are (scaled) unit vectors; pick std cols + one H col per non-std monomial
            piv = list(range(len(self.std)))
            covered = set(self.midx[e] for e in self.std)
            for hi, (j, ep) in enumerate(self.hcols):
                col = self.Phi[0][len(self.std) + hi]
                assert len(col) == 1
                row = next(iter(col))
                if row not in covered:
                    covered.add(row)
                    piv.append(len(self.std) + hi)
            assert len(covered) == nrow, "Fermat pivot failed"
            self.piv = piv
            self.A0_inv_dense = None
            self.diag_inv = {}
            for ci in piv:
                col = self.Phi[0][ci]
                row = next(iter(col))
                self.diag_inv[ci] = (row, K.inv(col[row]))
        else:
            # generic point: Gaussian elimination on Phi_0 to pick pivot columns, prefer std columns first
            self.piv = self._select_pivots_generic()
            self.diag_inv = None
            self.A0_inv_dense = self._invert_pivot_block()
        assert len(self.piv) == nrow, f"class {(chi, S)}: rank {len(self.piv)} != {nrow}"

    def _dense_col(self, k, ci):
        v = [self.K.zero] * self.nrow
        for r, c in self.Phi[k][ci].items():
            v[r] = c
        return v

    def _select_pivots_generic(self):
        K = self.K
        order = list(range(len(self.std))) + list(range(len(self.std), self.ncol))
        rows_basis = []  # list of (reduced vector, pivot row)
        piv = []
        for ci in order:
            v = self._dense_col(0, ci)
            for vec, pr in rows_basis:
                if not K.is_zero(v[pr]):
                    f = v[pr]
                    v = [K.sub(x, K.mul(f, y)) for x, y in zip(v, vec)]
            pr = next((r for r in range(self.nrow) if not K.is_zero(v[r])), None)
            if pr is None:
                continue
            inv = K.inv(v[pr])
            v = [K.mul(inv, x) for x in v]
            # reduce existing
            new_basis = []
            for vec, pr2 in rows_basis:
                if not K.is_zero(vec[pr]):
                    f = vec[pr]
                    vec = [K.sub(x, K.mul(f, y)) for x, y in zip(vec, v)]
                new_basis.append((vec, pr2))
            rows_basis = new_basis + [(v, pr)]
            piv.append(ci)
            if len(piv) == self.nrow:
                break
        return piv

    def _invert_pivot_block(self):
        K = self.K
        n = self.nrow
        A = [[self.K.zero] * n for _ in range(n)]
        for cj, ci in enumerate(self.piv):
            for r, c in self.Phi[0][ci].items():
                A[r][cj] = c
        return mat_inv(K, A)

    def apply_A0_inv(self, vec):
        K = self.K
        out = [K.zero] * len(self.piv)
        if self.diag_inv is not None:
            for cj, ci in enumerate(self.piv):
                row, inv = self.diag_inv[ci]
                out[cj] = K.mul(inv, vec[row])
        else:
            Ainv = self.A0_inv_dense
            for r in range(len(self.piv)):
                acc = K.zero
                row = Ainv[r]
                for c in range(len(vec)):
                    if not K.is_zero(vec[c]):
                        acc = K.add(acc, K.mul(row[c], vec[c]))
                out[r] = acc
        return out

    def solve(self, rhs):
        """rhs: dict 3-exp -> series (all monomials of degree S, class chi). Returns (nu, H) where
        nu: dict std-exp -> series, H: list of 3 dicts (3-exp of degree S-5 -> series)."""
        K, N = self.K, self.N
        rhs_vec = [[K.zero] * self.nrow for _ in range(N + 1)]
        for e, cser in rhs.items():
            r = self.midx[e]
            for k in range(N + 1):
                rhs_vec[k][r] = cser[k]
        y = [[K.zero] * len(self.piv) for _ in range(N + 1)]
        for k in range(N + 1):
            vec = list(rhs_vec[k])
            for j in range(1, k + 1):
                for cj, ci in enumerate(self.piv):
                    col = self.Phi[j][ci]
                    if not col:
                        continue
                    yv = y[k - j][cj]
                    if K.is_zero(yv):
                        continue
                    for r, c in col.items():
                        vec[r] = K.sub(vec[r], K.mul(c, yv))
            y[k] = self.apply_A0_inv(vec)
        nu = {}
        H = [dict(), dict(), dict()]
        for cj, ci in enumerate(self.piv):
            ser = [y[k][cj] for k in range(N + 1)]
            if ser_is_zero(K, ser):
                continue
            if ci < len(self.std):
                nu[self.std[ci]] = ser
            else:
                j, ep = self.hcols[ci - len(self.std)]
                H[j][ep] = ser
        return nu, H


def mat_inv(K, A):
    n = len(A)
    M = [list(A[r]) + [K.one if r == c else K.zero for c in range(n)] for r in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if not K.is_zero(M[r][col])), None)
        assert piv is not None, "singular"
        M[col], M[piv] = M[piv], M[col]
        inv = K.inv(M[col][col])
        M[col] = [K.mul(inv, x) for x in M[col]]
        for r in range(n):
            if r != col and not K.is_zero(M[r][col]):
                f = M[r][col]
                M[r] = [K.sub(x, K.mul(f, y)) for x, y in zip(M[r], M[col])]
    return [row[n:] for row in M]


class Reducer:
    """Normal form of degree-12 polynomials in x_0..x_5 modulo J(F_s), as series, via the class reducers."""

    def __init__(self, K, cs: CurveSeries, fermat_pivot: bool):
        self.K, self.cs, self.fermat_pivot = K, cs, fermat_pivot
        self.cache = {}

    def cls(self, S, chi) -> ClassReducer:
        key = (S, chi)
        if key not in self.cache:
            self.cache[key] = ClassReducer(self.K, self.cs, S, chi, self.fermat_pivot)
        return self.cache[key]

    def normal_form(self, P):
        """P: dict exp6 -> series, homogeneous of degree 12. Returns dict std-exp6 -> series."""
        K = self.K
        groups = {}
        for e, c in P.items():
            if e[0] > 4 or e[1] > 4 or e[5] > 4:
                continue
            S = e[2] + e[3] + e[4]
            chi = (e[2] % 3, e[3] % 3, e[4] % 3)
            key = (e[0], e[1], e[5], S, chi)
            groups.setdefault(key, {})[(e[2], e[3], e[4])] = c
        out = {}
        for (b0, b1, b5, S, chi), rhs in groups.items():
            nu, _ = self.cls(S, chi).solve(rhs)
            for e3, ser in nu.items():
                out[(b0, b1, e3[0], e3[1], e3[2], b5)] = ser
        return out


# ----------------------------------------------------------------------------------------------
# Gauss-Manin flat-section ODE on F^2 = R_12 (+) R_6 per class (chi, S), as series matrices
# ----------------------------------------------------------------------------------------------


def _div3(K, H):
    """sum_j d_j H_j for 3-variable polys (list of 3 dicts)."""
    out = {}
    for j in range(3):
        for e, c in H[j].items():
            if e[j]:
                ne = list(e)
                ne[j] -= 1
                ne = tuple(ne)
                s = ser_scale(K, K.from_int(e[j]), c)
                if ne in out:
                    s = ser_add(K, out[ne], s)
                if ser_is_zero(K, s):
                    out.pop(ne, None)
                else:
                    out[ne] = s
    return out


def _mul_mono3(K, e, P3):
    out = {}
    for ep, c in P3.items():
        out[(e[0] + ep[0], e[1] + ep[1], e[2] + ep[2])] = c
    return out


class GMClass:
    """
    GM connection matrix series M(t) on the class (chi, S): coordinates (c_beta: beta in std_S^chi),
    (d_m: m in std_{S-6}^chi).  Flat section: y' = M(t) y with
        c' = e(c) + 2 g(d),   d' = f(c)/2 + h(d),
    plus IVHS residuals rho_beta(t) (std part of x^beta dG/ds in degree S+6) which must vanish on
    the actual solution for the class to stay in F^2.
    """

    def __init__(self, K, cs: CurveSeries, red: Reducer, S: int, chi):
        self.K, self.cs, self.S, self.chi = K, cs, S, chi
        N = cs.N
        self.N = N
        self.std12 = std3(S, chi)
        self.std6 = std3(S - 6, chi) if S >= 6 else []
        n12, n6 = len(self.std12), len(self.std6)
        self.n12, self.n6 = n12, n6
        dsG = {(3, 3, 0): ser_scale(K, K.from_int(2), cs.da), (0, 3, 3): ser_scale(K, K.from_int(2), cs.db), (3, 0, 3): ser_scale(K, K.from_int(2), cs.db)}
        dim = n12 + n6
        # M[k] : dense dim x dim matrices of field elems for order k
        self.M = [[[K.zero] * dim for _ in range(dim)] for _ in range(N + 1)]
        self.rho = {}  # beta -> dict std_(S+6) exp -> series (IVHS residual per basis monomial)
        half = K.from_frac(Fraction(1, 2))
        two = K.from_int(2)
        for bi, beta in enumerate(self.std12):
            rhs = _mul_mono3(K, beta, dsG)
            nu_res, H = red.cls(S + 6, chi).solve(rhs)
            if nu_res:
                self.rho[beta] = nu_res
            divH = _div3(K, H)
            e_nu, G = red.cls(S, chi).solve(divH)
            for b2, ser in e_nu.items():
                r = self.std12.index(b2)
                for k in range(N + 1):
                    self.M[k][r][bi] = ser[k]
            if n6:
                divG = _div3(K, G)
                for m, ser in divG.items():
                    assert max(m) <= 4
                    r = n12 + self.std6.index(m)
                    for k in range(N + 1):
                        self.M[k][r][bi] = K.mul(half, ser[k])
        for mi, m in enumerate(self.std6):
            rhs = _mul_mono3(K, m, dsG)
            g_nu, L = red.cls(S, chi).solve(rhs)
            for b2, ser in g_nu.items():
                r = self.std12.index(b2)
                for k in range(N + 1):
                    self.M[k][r][n12 + mi] = K.mul(two, ser[k])
            divL = _div3(K, L)
            for m2, ser in divL.items():
                assert max(m2) <= 4
                r = n12 + self.std6.index(m2)
                for k in range(N + 1):
                    self.M[k][r][n12 + mi] = ser[k]

    def transport(self, c0, d0=None):
        """Solve y' = M(t) y, y(0) = (c0, d0). Returns list of series per coordinate."""
        K, N = self.K, self.N
        dim = self.n12 + self.n6
        y = [[K.zero] * dim for _ in range(N + 1)]
        y[0] = list(c0) + (list(d0) if d0 is not None else [K.zero] * self.n6)
        for k in range(N):
            acc = [K.zero] * dim
            for j in range(k + 1):
                Mj = self.M[j]
                yv = y[k - j]
                for r in range(dim):
                    row = Mj[r]
                    s = acc[r]
                    for c in range(dim):
                        if not K.is_zero(row[c]) and not K.is_zero(yv[c]):
                            s = K.add(s, K.mul(row[c], yv[c]))
                    acc[r] = s
            inv = K.inv(K.from_int(k + 1))
            y[k + 1] = [K.mul(inv, v) for v in acc]
        return [[y[k][r] for k in range(N + 1)] for r in range(dim)]

    def fundamental(self):
        """Psi(t) with y(t) = Psi(t) y0: list over columns j of the transported unit vector series."""
        K = self.K
        dim = self.n12 + self.n6
        cols = []
        for j in range(dim):
            e = [K.zero] * dim
            e[j] = K.one
            cols.append(self.transport(e[: self.n12], e[self.n12 :]))
        return cols  # cols[j][r] = series of Psi_{r j}(t)

    def ivhs_residual(self, c_series):
        """sum_beta c_beta(t) rho_beta(t): dict std_(S+6) -> series."""
        K = self.K
        out = {}
        for bi, beta in enumerate(self.std12):
            if beta not in self.rho:
                continue
            for e, ser in self.rho[beta].items():
                prod = ser_mul(K, c_series[bi], ser)
                out[e] = ser_add(K, out[e], prod) if e in out else prod
        return {e: s for e, s in out.items() if not ser_is_zero(K, s)}


# ----------------------------------------------------------------------------------------------
# Rank over a field (dense)
# ----------------------------------------------------------------------------------------------


def rank_dense(K, rows):
    M = [list(r) for r in rows]
    if not M:
        return 0
    m, n = len(M), len(M[0])
    rk = 0
    for col in range(n):
        piv = next((r for r in range(rk, m) if not K.is_zero(M[r][col])), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = K.inv(M[rk][col])
        M[rk] = [K.mul(inv, x) for x in M[rk]]
        for r in range(m):
            if r != rk and not K.is_zero(M[r][col]):
                f = M[r][col]
                M[r] = [K.sub(x, K.mul(f, y)) for x, y in zip(M[r], M[rk])]
        rk += 1
        if rk == m:
            break
    return rk
