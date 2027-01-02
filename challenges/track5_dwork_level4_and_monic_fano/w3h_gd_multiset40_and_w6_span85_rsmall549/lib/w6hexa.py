#!/usr/bin/env python3
"""w6hexa.py: helpers for the hexahedral planting on the deg(D) = 3 determinantal W_6 family (Wave 3c, Task 2).

Family (Wave 3 / 3b): u = (2,3,3), deg M = [[2,2,1],[1,1,0],[1,1,0]], w = M^T u of degrees (4,4,3), D = det M of
degree 3, F = w . g + D h with deg g = (2,2,3), deg h = 3, everything even in x_5.  R = V(w_0, w_1, w_2, D) is the
non-Koszul determinantal residual surface (degree 30).

Splitting of D.  M_12 = c1 and M_22 = c2 are constants, so the row combination r2' = c2 r1 - c1 r2 = (L0, L1, 0)
has linear entries L0 = c2 M_10 - c1 M_20 and L1 = c2 M_11 - c1 M_21, and expanding det(r0, r1, r2') = -c1 det M
along r2' gives the exact identity
        c1 D = L1 Q_D - L0 A_D,       Q_D = c1 M_00 - M_02 M_10,   A_D = c1 M_01 - M_02 M_11.
Hence V(D) contains the linear P^3 V(L0, L1) and the quadric threefold V(L0, Q_D).  For linear forms lam_2, lam_3
and a constant kappa != 0 put
        l = L0,   lam_1 = L1,   Q_0 = Q_D + kappa lam_2 lam_3.
Then c1 D = -kappa lam_1 lam_2 lam_3 modulo (l, Q_0): on the quadric threefold T_0 = V(l, Q_0) the cubic D cuts the
three faces S_t = V(l, lam_t, Q_0), t = 1, 2, 3, so the 60 points of R cap T_0 lie on them, and for any further
linear forms lam_4, lam_5, lam_6 the sextic c1 D lam_4 lam_5 lam_6 restricts to T_0 as a multiple of
lam_1 ... lam_6.  The hexahedral planting asks for F = w . g + D h with
        F = c' lam_1 lam_2 lam_3 lam_4 lam_5 lam_6   modulo (l, Q_0),
which is 84 linear conditions on the 112 + 1 unknowns (g, h, c').

Polynomials are dicts {6-tuple exponent: coefficient}; `p = None` means exact integer / Fraction arithmetic and a
prime `p` means arithmetic in F_p.
"""
from __future__ import annotations

import itertools
from fractions import Fraction
from math import gcd

NV = 6


# ---------------------------------------------------------------------------------------------------------
# generic sparse polynomial arithmetic (p = None: exact; p prime: F_p)
# ---------------------------------------------------------------------------------------------------------
def gclean(f, p=None):
    if p is None:
        return {m: c for m, c in f.items() if c != 0}
    return {m: c % p for m, c in f.items() if c % p}


def gadd(f, g, p=None, cg=1):
    h = dict(f)
    for m, c in g.items():
        v = h.get(m, 0) + cg * c
        if p is not None:
            v %= p
        if v == 0:
            h.pop(m, None)
        else:
            h[m] = v
    return h


def gscale(f, c, p=None):
    if p is None:
        return {m: v * c for m, v in f.items() if v * c != 0}
    return {m: (v * c) % p for m, v in f.items() if (v * c) % p}


def gmul(f, g, p=None):
    h = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2], m1[3] + m2[3], m1[4] + m2[4], m1[5] + m2[5])
            h[m] = h.get(m, 0) + c1 * c2
    return gclean(h, p)


def gpow(f, k, p=None):
    out = {(0,) * NV: 1}
    for _ in range(k):
        out = gmul(out, f, p)
    return out


def gdeg(f):
    ds = {sum(m) for m in f}
    if not ds:
        return -1
    assert len(ds) == 1, "inhomogeneous polynomial"
    return ds.pop()


def gprod(fs, p=None):
    out = {(0,) * NV: 1}
    for f in fs:
        out = gmul(out, f, p)
    return out


def reduce_mod(f, p):
    out = {}
    for m, c in f.items():
        if isinstance(c, Fraction):
            v = c.numerator * pow(c.denominator, p - 2, p) % p
        else:
            v = c % p
        if v:
            out[m] = v
    return out


def from_json(lst):
    return {tuple(t[:6]): int(t[6]) for t in lst}


def to_json(f):
    return [list(m) + [int(c)] for m, c in sorted(f.items())]


def lin(coeffs):
    """linear form sum_i coeffs[i] x_i (exact integers)"""
    f = {}
    for i, c in enumerate(coeffs):
        if c:
            e = [0] * NV
            e[i] = 1
            f[tuple(e)] = c
    return f


def lin_coeffs(f):
    out = [0] * NV
    for m, c in f.items():
        assert sum(m) == 1
        out[m.index(1)] = c
    return out


def monomials_n(d, idxs):
    """exponent 6-tuples of degree d supported on the variable indices idxs (deterministic order)"""
    out = []
    for c in itertools.combinations_with_replacement(idxs, d):
        e = [0] * NV
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out


def even_monomials(d):
    """degree-d monomials in six variables that are even in x_5 (same order as hlib.monomials filtered)"""
    out = []
    cur = [0] * NV

    def rec(var, rem):
        if var == NV - 1:
            if rem % 2 == 0:
                cur[var] = rem
                out.append(tuple(cur))
            return
        for e in range(rem, -1, -1):
            cur[var] = e
            rec(var + 1, rem - e)

    rec(0, d)
    return out


def det3(N, p=None):
    t = {}
    for (i, j, k), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        t = gadd(t, gmul(gmul(N[0][i], N[1][j], p), N[2][k], p), p, s)
    return t


def w_of(u, M, p=None):
    w = [dict() for _ in range(3)]
    for j in range(3):
        for i in range(3):
            w[j] = gadd(w[j], gmul(M[i][j], u[i], p), p)
    return w


# ---------------------------------------------------------------------------------------------------------
# the splitting c1 D = L1 Q_D - L0 A_D
# ---------------------------------------------------------------------------------------------------------
def split_D(M, p=None):
    """returns dict with c1, c2, L0, L1, QD, AD for the matrix M (M[1][2], M[2][2] constants)"""
    z = (0,) * NV
    assert set(M[1][2]) == {z} and set(M[2][2]) == {z}, "M_12 and M_22 must be nonzero constants"
    c1, c2 = M[1][2][z], M[2][2][z]
    L0 = gadd(gscale(M[1][0], c2, p), gscale(M[2][0], c1, p), p, -1)
    L1 = gadd(gscale(M[1][1], c2, p), gscale(M[2][1], c1, p), p, -1)
    QD = gadd(gscale(M[0][0], c1, p), gmul(M[0][2], M[1][0], p), p, -1)
    AD = gadd(gscale(M[0][1], c1, p), gmul(M[0][2], M[1][1], p), p, -1)
    return {"c1": c1, "c2": c2, "L0": L0, "L1": L1, "QD": QD, "AD": AD}


def check_split(M, D, p=None):
    s = split_D(M, p)
    lhs = gscale(D, s["c1"], p)
    rhs = gadd(gmul(s["L1"], s["QD"], p), gmul(s["L0"], s["AD"], p), p, -1)
    return gclean(gadd(lhs, rhs, p, -1), p) == {}


# ---------------------------------------------------------------------------------------------------------
# restriction to the quadric threefold T_0 = V(l, Q_0), seen as P^3 through x_5^2 = -Q_rest / e5
# ---------------------------------------------------------------------------------------------------------
class T0:
    """l: linear form in x_0..x_4 with a coefficient +-1 at the eliminated variable; Q0 = e5 x_5^2 + Q_rest(x_0..x_4).
    restrict(f) returns e5^(deg f // 2) * f(x, x_5^2 -> -Q_rest / e5)|_{l = 0} as a polynomial in the four remaining
    variables (still stored with 6-tuple exponents).  With p given everything is reduced modulo p."""

    def __init__(self, l, Q0, p=None):
        self.p = p
        lc = lin_coeffs(l)
        assert lc[5] == 0, "l must not involve x_5"
        cand = [i for i in range(5) if (lc[i] in (1, -1) if p is None else lc[i] % p in (1, p - 1))]
        assert cand, "l needs a unit coefficient"
        self.e = e = cand[0]
        sgn = lc[e] if p is None else (1 if lc[e] % p == 1 else -1)
        # x_e = -sgn * sum_{i != e} lc[i] x_i
        self.sub = gclean(lin([(-sgn * lc[i] if i != e else 0) for i in range(NV)]), p)
        self.keep = [i for i in range(5) if i != e]
        z5 = (0, 0, 0, 0, 0, 2)
        self.e5 = Q0.get(z5, 0)
        assert (self.e5 != 0 if p is None else self.e5 % p != 0), "Q_0 must contain x_5^2"
        rest = {m: c for m, c in Q0.items() if m != z5}
        assert all(m[5] == 0 for m in rest), "Q_0 must be e5 x_5^2 + quadric in x_0..x_4"
        self.l, self.Q0 = l, Q0
        self._subpow = [gpow(self.sub, k, p) for k in range(13)]
        qr = self._elim(gscale(rest, -1, p))
        self._qpow = [gpow(qr, k, p) for k in range(7)]
        self.qr = qr                                           # = e5 x_5^2 on T_0
        self.mons = {d: monomials_n(d, self.keep) for d in range(0, 13)}
        self.index = {d: {m: i for i, m in enumerate(self.mons[d])} for d in range(0, 13)}

    def _elim(self, f):
        """substitute x_e -> sub in a polynomial without x_5"""
        p, e = self.p, self.e
        out = {}
        for m, c in f.items():
            mm = list(m)
            k = mm[e]
            mm[e] = 0
            out = gadd(out, gscale(gmul({tuple(mm): 1}, self._subpow[k], p), c, p), p)
        return out

    def restrict(self, f, half=None):
        p, e = self.p, self.e
        d = gdeg(f)
        if d < 0:
            return {}
        if half is None:
            half = d // 2
        out = {}
        for m, c in f.items():
            assert m[5] % 2 == 0, "form is not even in x_5"
            k = m[5] // 2
            mm = list(m)
            ke = mm[e]
            mm[e] = 0
            mm[5] = 0
            term = gmul(gmul({tuple(mm): 1}, self._subpow[ke], p), self._qpow[k], p)
            scale = c * (self.e5 ** (half - k))
            out = gadd(out, gscale(term, scale, p), p)
        return out

    def vec(self, f, d):
        idx = self.index[d]
        v = [0] * len(idx)
        for m, c in f.items():
            v[idx[m]] = c
        return v


# ---------------------------------------------------------------------------------------------------------
# the planting system
# ---------------------------------------------------------------------------------------------------------
def param_basis(w, D, p=None):
    """basis sextics of the (g, h) parameter space and their labels ('g', j, mon) / ('h', 0, mon)"""
    basis, labels = [], []
    for j in range(3):
        for m in even_monomials(6 - gdeg(w[j])):
            basis.append(gmul(w[j], {m: 1}, p))
            labels.append(("g", j, m))
    for m in even_monomials(6 - gdeg(D)):
        basis.append(gmul(D, {m: 1}, p))
        labels.append(("h", 0, m))
    return basis, labels


def hexa_system(w, D, t0: T0, lams, p=None):
    """rows = unknowns (the 112 parameters (g, h), then c'), columns = the 84 coefficients of
    e5^3 F|_{T_0} - c' prod lam as a sextic in the four variables of P^3 = V(l)."""
    basis, labels = param_basis(w, D, p)
    rows = []
    for f in basis:
        rows.append(t0.vec(t0.restrict(f, 3), 6))
    target = t0.restrict(gprod(lams, p), 0)
    rows.append([-c for c in t0.vec(target, 6)])
    return basis, labels, rows


def assemble(sol, labels, w, D, p=None):
    g = [dict(), dict(), dict()]
    h = dict()
    for val, lab in zip(sol, labels):
        if (val == 0) if p is None else (val % p == 0):
            continue
        if lab[0] == "g":
            g[lab[1]] = gadd(g[lab[1]], {lab[2]: val}, p)
        else:
            h = gadd(h, {lab[2]: val}, p)
    F = {}
    for j in range(3):
        F = gadd(F, gmul(w[j], g[j], p), p)
    F = gadd(F, gmul(D, h, p), p)
    return g, h, gclean(F, p)


# ---------------------------------------------------------------------------------------------------------
# exact linear algebra over Q (left kernel of an integer matrix given by rows)
# ---------------------------------------------------------------------------------------------------------
def left_kernel_Q(rows):
    """rows: list of integer vectors (n x m).  Returns (rank, integer primitive basis of {x : x . rows = 0})."""
    n, m = len(rows), len(rows[0])
    # column-oriented system: unknown x in Q^n, equations sum_k x_k rows[k][c] = 0 for every c
    Mt = [[Fraction(rows[k][c]) for k in range(n)] for c in range(m)]
    piv, r = [], 0
    for col in range(n):
        sel = next((i for i in range(r, m) if Mt[i][col] != 0), None)
        if sel is None:
            continue
        Mt[r], Mt[sel] = Mt[sel], Mt[r]
        inv = 1 / Mt[r][col]
        Mt[r] = [x * inv for x in Mt[r]]
        pr = Mt[r]
        for i in range(m):
            if i != r and Mt[i][col] != 0:
                f_ = Mt[i][col]
                Mt[i] = [a - f_ * b for a, b in zip(Mt[i], pr)]
        piv.append(col)
        r += 1
        if r == m:
            break
    pset = set(piv)
    free = [c for c in range(n) if c not in pset]
    K = []
    for fcol in free:
        vec = [Fraction(0)] * n
        vec[fcol] = Fraction(1)
        for i, c in enumerate(piv):
            vec[c] = -Mt[i][fcol]
        den = 1
        for x in vec:
            den = den * x.denominator // gcd(den, x.denominator)
        vi = [int(x * den) for x in vec]
        g_ = 0
        for x in vi:
            g_ = gcd(g_, abs(x))
        K.append([x // g_ for x in vi] if g_ else vi)
    return len(piv), K
