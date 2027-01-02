#!/usr/bin/env python3
"""
eigen_gm.py  (w3_2, Fable)  Full-eigenspace Gauss-Manin connection of Long's sextic fourfold curve
over the rational function field F_p(s), with exact computation of the maximal flat subbundle
inside F^2 (the Hodge sections along the curve) and of the local exponents at s = +-sqrt(3).

Geometry.  F_s = x_0^6 + x_1^6 + x_5^6 + G_s(x_2, x_3, x_4),  G_s = Q_s(x_2^3, x_3^3, x_4^3),
    Q_s(X,Y,Z) = X^2 + Y^2 + Z^2 + 2 a X Y + 2 b (Y Z + X Z),  a = (1 - s^2)/2,  b = -i (1 - s^2)/(2 s).
The Jacobian ring factors, R(F_s) = R(x_0^6) (x) R(x_1^6) (x) R(x_5^6) (x) R(G_s), and the group
mu_6^3 x mu_3^3 splits H^4_prim into eigenspaces labelled by b = (b_0, b_1, b_5) in {0..4}^3 and by
chi = (e_2, e_3, e_4) mod 3.  For fixed (b, chi) the eigenspace is
    V = (+)_{S' = S mod 6, 0 <= S' <= 12} R(G_s)_{S'}^chi,      S = 12 - |b|,
with Griffiths pole order k(S') = (S' + |b| + 6)/6 and Hodge filtration F^2 = (+)_{S' <= S} R_{S'}^chi.
The connection matrix depends only on (S mod 6, chi); the filtration only on S.

Everything below is exact over F_p(s) (polynomials in s with coefficients mod p, p = 1 mod 12 so that
i, zeta_12 and sqrt(3) lie in F_p).  No series truncation is used for the subbundle computation.
"""
from __future__ import annotations

from itertools import product
import numpy as np

# ------------------------------------------------------------------------------------------------
# F_p[s] polynomials (tuples of ints, low -> high, no trailing zeros) and F_p(s) rational functions
# ------------------------------------------------------------------------------------------------


class PolyRing:
    def __init__(self, p: int):
        self.p = p

    def norm(self, a):
        a = list(a)
        while a and a[-1] % self.p == 0:
            a.pop()
        return tuple(x % self.p for x in a)

    def const(self, c):
        return self.norm([c])

    def add(self, a, b):
        n = max(len(a), len(b))
        return self.norm([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])

    def sub(self, a, b):
        n = max(len(a), len(b))
        return self.norm([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])

    def neg(self, a):
        return tuple((-x) % self.p for x in a)

    def scale(self, c, a):
        c %= self.p
        if c == 0:
            return ()
        return tuple((c * x) % self.p for x in a)

    def mul(self, a, b):
        if not a or not b:
            return ()
        if len(a) == 1:
            return self.scale(a[0], b)
        if len(b) == 1:
            return self.scale(b[0], a)
        c = np.convolve(np.array(a, dtype=np.int64), np.array(b, dtype=np.int64)) % self.p
        return self.norm(c.tolist())

    def divmod(self, a, b):
        assert b, "division by zero polynomial"
        p = self.p
        a = list(a)
        db = len(b) - 1
        inv = pow(b[-1], -1, p)
        if len(a) - 1 < db:
            return (), tuple(a)
        q = [0] * (len(a) - db)
        for i in range(len(a) - 1, db - 1, -1):
            coef = (a[i] * inv) % p
            if coef:
                q[i - db] = coef
                for j in range(db + 1):
                    a[i - db + j] = (a[i - db + j] - coef * b[j]) % p
        return self.norm(q), self.norm(a[:db])

    def gcd(self, a, b):
        while b:
            _, r = self.divmod(a, b)
            a, b = b, r
        if not a:
            return ()
        inv = pow(a[-1], -1, self.p)
        return self.scale(inv, a)

    def eval(self, a, x):
        acc = 0
        for c in reversed(a):
            acc = (acc * x + c) % self.p
        return acc

    def deriv(self, a):
        return self.norm([(i * a[i]) % self.p for i in range(1, len(a))])

    def pow(self, a, k):
        r = (1,)
        for _ in range(k):
            r = self.mul(r, a)
        return r

    def monic(self, a):
        if not a:
            return ()
        return self.scale(pow(a[-1], -1, self.p), a)

    def roots_with_mult(self, a):
        """Roots in F_p with multiplicity, plus the root-free cofactor."""
        a = tuple(a)
        roots = {}
        for r in range(self.p):
            while len(a) > 1 and self.eval(a, r) == 0:
                a, rem = self.divmod(a, (-r % self.p, 1))
                assert not rem
                roots[r] = roots.get(r, 0) + 1
        return roots, a


class RF:
    """Rational function num/den over F_p, den monic, gcd(num, den) = 1."""

    __slots__ = ("R", "num", "den")

    def __init__(self, R: PolyRing, num, den=(1,), normalize=True):
        self.R = R
        if normalize:
            num = R.norm(num)
            den = R.norm(den)
            assert den, "zero denominator"
            if not num:
                den = (1,)
            else:
                g = R.gcd(num, den)
                if len(g) > 1:
                    num, _ = R.divmod(num, g)
                    den, _ = R.divmod(den, g)
                inv = pow(den[-1], -1, R.p)
                num = R.scale(inv, num)
                den = R.scale(inv, den)
        self.num = tuple(num)
        self.den = tuple(den)

    def is_zero(self):
        return not self.num

    def __add__(self, o):
        R = self.R
        if self.den == o.den:
            return RF(R, R.add(self.num, o.num), self.den)
        return RF(R, R.add(R.mul(self.num, o.den), R.mul(o.num, self.den)), R.mul(self.den, o.den))

    def __neg__(self):
        return RF(self.R, self.R.neg(self.num), self.den, normalize=False)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        R = self.R
        if not self.num or not o.num:
            return RF(R, (), (1,), normalize=False)
        return RF(R, R.mul(self.num, o.num), R.mul(self.den, o.den))

    def inv(self):
        assert self.num, "inverse of zero"
        return RF(self.R, self.den, self.num)

    def __truediv__(self, o):
        return self * o.inv()

    def deriv(self):
        R = self.R
        n, d = self.num, self.den
        return RF(R, R.sub(R.mul(R.deriv(n), d), R.mul(n, R.deriv(d))), R.mul(d, d))

    def eval(self, x):
        R = self.R
        dv = R.eval(self.den, x)
        if dv == 0:
            return None
        return (R.eval(self.num, x) * pow(dv, -1, R.p)) % R.p

    def pole_order(self, x):
        """Order of pole at x (>0), zero order as negative, 0 if regular nonvanishing."""
        R = self.R
        if not self.num:
            return 0
        k = 0
        d = self.den
        while R.eval(d, x) == 0:
            d, _ = R.divmod(d, (-x % R.p, 1))
            k += 1
        if k:
            return k
        n = self.num
        while n and R.eval(n, x) == 0:
            n, _ = R.divmod(n, (-x % R.p, 1))
            k -= 1
        return k

    def laurent_coeff(self, x, order):
        """Coefficient of (s - x)^order in the Laurent expansion at x (needs order >= -pole order)."""
        R = self.R
        # shift: t = s - x; expand num and den in t via Taylor shift
        def shift(a):
            # a(s) = a(x + t); Horner in (t + x)
            out = ()
            for c in reversed(a):
                out = R.add(R.mul(out, (x % R.p, 1)), (c,))
            return out
        n, d = shift(self.num), shift(self.den)
        # strip common t powers
        vn = 0
        while n and n[0] == 0:
            n = n[1:]
            vn += 1
        vd = 0
        while d and d[0] == 0:
            d = d[1:]
            vd += 1
        if not n:
            return 0
        lead = vn - vd
        k = order - lead
        if k < 0:
            return 0
        # series of n/d to order k
        inv0 = pow(d[0], -1, R.p)
        ser = []
        for m in range(k + 1):
            acc = n[m] if m < len(n) else 0
            for j in range(1, m + 1):
                if j < len(d):
                    acc -= d[j] * ser[m - j]
            ser.append((acc * inv0) % R.p)
        return ser[k]

    def __repr__(self):
        return f"RF({list(self.num)}/{list(self.den)})"


def rf_zero(R):
    return RF(R, (), (1,), normalize=False)


def rf_one(R):
    return RF(R, (1,), (1,), normalize=False)


def rf_const(R, c):
    return RF(R, (c % R.p,), (1,), normalize=False)


# ------------------------------------------------------------------------------------------------
# Fraction-free (Bareiss) inverse of a square polynomial matrix: returns (adjugate-like N, det) with
# A^{-1} = N / det exactly.
# ------------------------------------------------------------------------------------------------


def poly_matrix_solve_all(R: PolyRing, A, B):
    """Solve A X = B over F_p(s) for polynomial matrices A (r x r, invertible generically) and B (r x m).
    Returns X as a list of lists of RF.  Uses fraction-free Gauss-Jordan (Bareiss), exact division."""
    r = len(A)
    m = len(B[0]) if B else 0
    M = [list(A[i]) + list(B[i]) for i in range(r)]
    ncol = r + m
    prev = (1,)
    for k in range(r):
        piv = next((i for i in range(k, r) if M[i][k]), None)
        assert piv is not None, "singular pivot block over F_p(s)"
        if piv != k:
            M[k], M[piv] = M[piv], M[k]
        pk = M[k][k]
        for i in range(r):
            if i == k:
                continue
            pik = M[i][k]
            row_i = M[i]
            row_k = M[k]
            for j in range(ncol):
                if j == k:
                    continue
                t = R.sub(R.mul(pk, row_i[j]), R.mul(pik, row_k[j]))
                if t:
                    q, rem = R.divmod(t, prev)
                    assert not rem, "Bareiss exact division failed"
                    row_i[j] = q
                else:
                    row_i[j] = ()
            row_i[k] = ()
        prev = pk
    det = M[r - 1][r - 1]
    # after Gauss-Jordan Bareiss, diagonal entries all equal det (up to the final normalization)
    X = [[RF(R, M[i][r + j], det) for j in range(m)] for i in range(r)]
    return X, det


# ------------------------------------------------------------------------------------------------
# Jacobian ring of the plane sextic G_s over F_p(s): class-by-class reducers
# ------------------------------------------------------------------------------------------------


def monos3(S, chi):
    return [e for e in product(range(S + 1), repeat=3) if sum(e) == S and (e[0] % 3, e[1] % 3, e[2] % 3) == tuple(chi)]


def std3(S, chi):
    return [e for e in monos3(S, chi) if max(e) <= 4]


class CurveRF:
    """s-dependent scalars of Long's curve as RF: a, b, their derivatives, i."""

    def __init__(self, R: PolyRing, i_val: int):
        p = R.p
        self.R = R
        self.i = i_val % p
        half = pow(2, -1, p)
        s = (0, 1)
        one_minus_s2 = R.norm([1, 0, -1])
        one_plus_s2 = R.norm([1, 0, 1])
        self.a = RF(R, R.scale(half, one_minus_s2))                      # (1 - s^2)/2
        self.da = RF(R, R.norm([0, -1]))                                   # -s
        self.b = RF(R, R.scale((-self.i * half) % p, one_minus_s2), s)    # -i (1 - s^2)/(2 s)
        self.db = RF(R, R.scale((self.i * half) % p, one_plus_s2), R.mul(s, s))  # i (1 + s^2)/(2 s^2)
        self.six_a = rf_const(R, 6) * self.a
        self.six_b = rf_const(R, 6) * self.b


class ClassReducerRF:
    """Normal forms in R(G_s)_{S}^chi over F_p(s).  Columns: standard monomials (exps <= 4) and H-columns
    (j, e') for x^{e'} d_j G.  A Fermat-type pivot set (unique at s = 1) is used; the pivot block is
    inverted exactly by Bareiss, so results are exact rational functions in s."""

    def __init__(self, cr: CurveRF, S: int, chi):
        self.cr, self.S, self.chi = cr, S, tuple(chi)
        R = cr.R
        self.R = R
        self.mons = monos3(S, chi)
        self.midx = {e: i for i, e in enumerate(self.mons)}
        self.std = [e for e in self.mons if max(e) <= 4]
        self.hcols = []
        if S >= 5:
            for j in range(3):
                req = list(chi)
                req[j] = (req[j] + 1) % 3
                for e in monos3(S - 5, tuple(req)):
                    self.hcols.append((j, e))
        nrow = len(self.mons)
        self.nrow = nrow
        # polynomial matrix entries (common denominator s): s * Phi
        p = R.p
        # d_j G = 6 x_j^5 + 6a x_j^2 x_k^3 + 6b x_j^2 x_l^3 ; times s: 6 s, 3 s (1 - s^2), -3 i (1 - s^2)
        six_s = R.norm([0, 6])
        three_s_one_minus_s2 = R.norm([0, 3, 0, -3])
        neg3i_one_minus_s2 = R.scale((-3 * cr.i) % p, R.norm([1, 0, -1]))
        cols = {}
        for ci, e in enumerate(self.std):
            cols[("std", ci)] = {self.midx[e]: R.norm([0, 1])}  # s * 1
        for hi, (j, ep) in enumerate(self.hcols):
            col = {}
            e5 = list(ep)
            e5[j] += 5
            col[self.midx[tuple(e5)]] = six_s
            for k in range(3):
                if k == j:
                    continue
                e = list(ep)
                e[j] += 2
                e[k] += 3
                coef = three_s_one_minus_s2 if {j, k} == {0, 1} else neg3i_one_minus_s2
                row = self.midx[tuple(e)]
                col[row] = R.add(col.get(row, ()), coef)
            cols[("h", hi)] = col
        # pivot selection: std columns, then one H column per non-standard monomial (its x_j^5 row), Fermat style
        piv = [("std", ci) for ci in range(len(self.std))]
        covered = set(self.midx[e] for e in self.std)
        for hi, (j, ep) in enumerate(self.hcols):
            e5 = list(ep)
            e5[j] += 5
            row = self.midx[tuple(e5)]
            if row not in covered:
                covered.add(row)
                piv.append(("h", hi))
        assert len(covered) == nrow and len(piv) == nrow, f"Fermat pivot set incomplete for class {(S, chi)}"
        self.piv = piv
        A = [[() for _ in range(nrow)] for _ in range(nrow)]
        for cj, key in enumerate(piv):
            for row, poly in cols[key].items():
                A[row][cj] = poly
        self.A = A
        self._inv = None

    def _ensure_inverse(self):
        if self._inv is None:
            R = self.R
            I = [[((1,) if i == j else ()) for j in range(self.nrow)] for i in range(self.nrow)]
            X, det = poly_matrix_solve_all(R, self.A, I)
            self._inv = X  # X = (s Phi_P)^{-1}; so Phi_P^{-1} = s X
            self.det_sPhi = det

    def solve(self, rhs: dict):
        """rhs: dict 3-exp -> RF (degree S, class chi). Returns (nu: dict std-exp -> RF, H: [3 dicts e' -> RF])
        with sum nu_e x^e + sum_j H_j d_j G = rhs."""
        self._ensure_inverse()
        R = self.R
        s_rf = RF(R, (0, 1))
        vec = [rf_zero(R)] * self.nrow
        for e, v in rhs.items():
            vec[self.midx[e]] = v
        X = self._inv
        sol = []
        for i in range(self.nrow):
            acc = rf_zero(R)
            for j in range(self.nrow):
                if not vec[j].is_zero() and X[i][j].num:
                    acc = acc + X[i][j] * vec[j]
            sol.append(acc * s_rf)  # Phi_P^{-1} = s * (s Phi_P)^{-1}
        nu = {}
        H = [dict(), dict(), dict()]
        for cj, key in enumerate(self.piv):
            v = sol[cj]
            if v.is_zero():
                continue
            if key[0] == "std":
                nu[self.std[key[1]]] = v
            else:
                j, ep = self.hcols[key[1]]
                H[j][ep] = v
        return nu, H


def div3(R, H):
    out = {}
    for j in range(3):
        for e, c in H[j].items():
            if e[j]:
                ne = list(e)
                ne[j] -= 1
                ne = tuple(ne)
                t = rf_const(R, e[j]) * c
                out[ne] = (out[ne] + t) if ne in out else t
    return {e: v for e, v in out.items() if not v.is_zero()}


def mul_mono3(e, P):
    return {(e[0] + ep[0], e[1] + ep[1], e[2] + ep[2]): c for ep, c in P.items()}


# ------------------------------------------------------------------------------------------------
# Full eigenspace connection
# ------------------------------------------------------------------------------------------------


class EigenGM:
    """
    Eigenspace (S mod 6, chi).  Levels S' in {S0, S0+6, S0+12} intersect [0, 12] with S0 = S mod 6.
    Basis: standard monomials of each level, ordered by level.  Flat sections satisfy y' = M(s) y.
    """

    def __init__(self, cr: CurveRF, S_mod6: int, chi, reducers: dict):
        self.cr, self.R = cr, cr.R
        self.S0 = S_mod6 % 6
        self.chi = tuple(chi)
        self.levels = [S for S in range(self.S0, 13, 6)]
        self.basis = []  # (level, exp)
        for S in self.levels:
            for e in std3(S, self.chi):
                self.basis.append((S, e))
        self.n = len(self.basis)
        self.index = {be: i for i, be in enumerate(self.basis)}
        self.reducers = reducers
        self.M = None

    def red(self, S):
        key = (S, self.chi)
        if key not in self.reducers:
            self.reducers[key] = ClassReducerRF(self.cr, S, self.chi)
        return self.reducers[key]

    def pole_order_of_level(self, S, b_abs):
        """Griffiths pole order k for level S with |b| = b_abs: 6k - 6 = S + |b|."""
        assert (S + b_abs + 6) % 6 == 0
        return (S + b_abs + 6) // 6

    def build(self, b_abs: int):
        """Connection matrix for the eigenspace realized with |b| = b_abs (b_abs = 12 - S for S in levels,
        any S in the levels works and gives the same local system; the pole orders k differ by a shift,
        which changes the Griffiths constants 1/(k-1) in the cascade).  Returns M (n x n of RF)."""
        R, cr = self.R, self.cr
        n = self.n
        M = [[rf_zero(R) for _ in range(n)] for _ in range(n)]
        two = rf_const(R, 2)
        dsG = {(3, 3, 0): two * cr.da, (0, 3, 3): two * cr.db, (3, 0, 3): two * cr.db}
        for ci, (S, beta) in enumerate(self.basis):
            k = self.pole_order_of_level(S, b_abs)
            # nabla omega_beta = -k [x^beta dsG Omega/F^{k+1}]; reduce x^beta dsG in degree S + 6
            rhs = mul_mono3(beta, dsG)
            nu, H = self.red(S + 6).solve(rhs)
            # level S+6 contribution: coefficient -k nu  ->  in y' = M y, M[(S+6,e), ci] += k nu_e
            for e, v in nu.items():
                r = self.index.get((S + 6, e))
                if r is None:
                    assert S + 6 > 12, "normal form outside basis"
                    continue
                M[r][ci] = M[r][ci] + rf_const(R, k) * v
            # Griffiths reduction cascade: -k * (1/k) div H at level S (pole k), then (1/(k-1)) ...
            cur = div3(R, H)
            level = S
            kk = k
            coef = rf_const(R, -1)  # -k * (1/k)
            while cur:
                nu2, L = self.red(level).solve(cur)
                for e, v in nu2.items():
                    r = self.index[(level, e)]
                    # nabla omega has coefficient coef * nu2 ; M = -(that)
                    M[r][ci] = M[r][ci] - coef * v
                if level - 6 < 0:
                    # L has degree level - 5 <= 0: constants at level 5, nothing below; divergence vanishes
                    assert not div3(R, L), "cascade below level 0 should vanish"
                    break
                kk -= 1
                assert kk >= 1
                coef = coef * rf_const(R, pow(kk, -1, R.p))
                cur = div3(R, L)
                level -= 6
        self.M = M
        self.b_abs = b_abs
        return M

    # ---------------- flat subbundle inside a filtration step ----------------

    def f2_indices(self, S):
        """Indices of basis elements in F^2 for the realization with S (that is |b| = 12 - S): levels <= S."""
        return [i for i, (lev, e) in enumerate(self.basis) if lev <= S]

    def nabla(self, u):
        """nabla of a coordinate vector u (list of RF): u' - M u."""
        R = self.R
        n = self.n
        out = []
        for r in range(n):
            acc = u[r].deriv()
            for c in range(n):
                if not self.M[r][c].is_zero() and not u[c].is_zero():
                    acc = acc - self.M[r][c] * u[c]
            out.append(acc)
        return out

    def max_flat_subbundle(self, S):
        """Largest nabla-stable F_p(s)-subspace of F^2_(S) (+) O.  Returns list of basis vectors (lists of RF)."""
        R = self.R
        idx = self.f2_indices(S)
        U = []
        for i in idx:
            v = [rf_zero(R) for _ in range(self.n)]
            v[i] = rf_one(R)
            U.append(v)
        while U:
            # quotient test: project nabla(u_i) modulo span(U)
            nab = [self.nabla(u) for u in U]
            # build matrix with rows = U basis then solve: nabla(u_i) = sum_j c_ij u_j + remainder; we want
            # the subspace of combinations c with sum_i c_i nabla(u_i) in span(U).  Compute a basis of span(U)
            # in reduced echelon form, reduce each nabla(u_i), collect remainders, find kernel over F_p(s).
            ech = rf_echelon(R, U)
            rems = [rf_reduce(R, ech, w) for w in nab]
            # kernel of the map c -> sum c_i rems_i
            ker = rf_left_kernel(R, rems)
            if len(ker) == len(U):
                return U
            if not ker:
                return []
            U = [rf_lincomb(R, c, U) for c in ker]
        return U


def rf_echelon(R, vecs):
    """Row-reduce a list of RF vectors (over the field F_p(s)); returns list of (pivot_col, normalized row)."""
    rows = [list(v) for v in vecs]
    ech = []
    for row in rows:
        for pc, er in ech:
            if not row[pc].is_zero():
                f = row[pc]
                row = [x - f * y for x, y in zip(row, er)]
        pc = next((c for c in range(len(row)) if not row[c].is_zero()), None)
        if pc is None:
            continue
        inv = row[pc].inv()
        row = [x * inv for x in row]
        # back-reduce existing rows
        new = []
        for pc2, er in ech:
            if not er[pc].is_zero():
                f = er[pc]
                er = [x - f * y for x, y in zip(er, row)]
            new.append((pc2, er))
        ech = new + [(pc, row)]
    return ech


def rf_reduce(R, ech, w):
    w = list(w)
    for pc, er in ech:
        if not w[pc].is_zero():
            f = w[pc]
            w = [x - f * y for x, y in zip(w, er)]
    return w


def rf_left_kernel(R, rems):
    """Kernel of c -> sum_i c_i rems_i, rems_i vectors of RF.  Returns basis of kernel (list of coefficient lists)."""
    m = len(rems)
    n = len(rems[0]) if rems else 0
    # matrix with rows rems_i; kernel of the transpose action: find c with sum c_i rems_i = 0, i.e. c in left kernel.
    # Row reduce the m x n matrix augmented with identity to track combinations.
    rows = [list(rems[i]) + [rf_one(R) if j == i else rf_zero(R) for j in range(m)] for i in range(m)]
    ech = []
    kernel = []
    for row in rows:
        for pc, er in ech:
            if not row[pc].is_zero():
                f = row[pc]
                row = [x - f * y for x, y in zip(row, er)]
        pc = next((c for c in range(n) if not row[c].is_zero()), None)
        if pc is None:
            kernel.append(row[n:])
            continue
        inv = row[pc].inv()
        row = [x * inv for x in row]
        new = []
        for pc2, er in ech:
            if not er[pc].is_zero():
                f = er[pc]
                er = [x - f * y for x, y in zip(er, row)]
            new.append((pc2, er))
        ech = new + [(pc, row)]
    return kernel


def rf_lincomb(R, c, U):
    n = len(U[0])
    out = [rf_zero(R) for _ in range(n)]
    for ci, u in zip(c, U):
        if ci.is_zero():
            continue
        out = [o + ci * x for o, x in zip(out, u)]
    return out


# ------------------------------------------------------------------------------------------------
# Residues and exponents
# ------------------------------------------------------------------------------------------------


def matrix_pole_orders(M, x):
    return max(e.pole_order(x) for row in M for e in row)


def residue_matrix(R, M, x):
    """Residue of M at x assuming at most a simple pole; entries as F_p ints."""
    n = len(M)
    Res = [[0] * n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            e = M[r][c]
            if e.is_zero():
                continue
            po = e.pole_order(x)
            assert po <= 1, "pole of order >= 2"
            if po == 1:
                Res[r][c] = e.laurent_coeff(x, -1)
    return Res


def fp_charpoly(p, A):
    """Characteristic polynomial of an n x n matrix over F_p via Faddeev-LeVerrier is bad mod p; use
    interpolation of det(A - lam I) at n+1 points instead."""
    n = len(A)
    pts = list(range(n + 1))
    vals = []
    for lam in pts:
        B = [[(A[r][c] - (lam if r == c else 0)) % p for c in range(n)] for r in range(n)]
        vals.append(fp_det(p, B))
    # Vandermonde solve
    rows = [[pow(lam, j, p) for j in range(n + 1)] for lam in pts]
    return fp_solve(p, rows, vals)


def fp_det(p, A):
    n = len(A)
    A = [list(r) for r in A]
    d = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if A[r][col] % p), None)
        if piv is None:
            return 0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            d = -d
        d = (d * A[col][col]) % p
        inv = pow(A[col][col], -1, p)
        for r in range(col + 1, n):
            if A[r][col] % p:
                f = (A[r][col] * inv) % p
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[col])]
    return d % p


def fp_solve(p, A, b):
    n = len(A)
    M = [list(A[r]) + [b[r]] for r in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] % p), None)
        assert piv is not None
        M[col], M[piv] = M[piv], M[col]
        inv = pow(M[col][col], -1, p)
        M[col] = [(x * inv) % p for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] % p:
                f = M[r][col]
                M[r] = [(x - f * y) % p for x, y in zip(M[r], M[col])]
    return [M[r][n] for r in range(n)]


def fp_rank(p, rows):
    M = [list(r) for r in rows]
    if not M:
        return 0
    m, n = len(M), len(M[0])
    rk = 0
    for col in range(n):
        piv = next((r for r in range(rk, m) if M[r][col] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][col], -1, p)
        M[rk] = [(x * inv) % p for x in M[rk]]
        for r in range(m):
            if r != rk and M[r][col] % p:
                f = M[r][col]
                M[r] = [(x - f * y) % p for x, y in zip(M[r], M[rk])]
        rk += 1
        if rk == m:
            break
    return rk


def name_small_rational(p, lam, max_den=6, max_num=24):
    best = None
    for den in range(1, max_den + 1):
        num = (lam * den) % p
        if num > p // 2:
            num -= p
        if abs(num) <= max_num:
            from fractions import Fraction
            fr = Fraction(num, den)
            cand = (abs(fr.numerator) + fr.denominator, str(fr))
            if best is None or cand < best:
                best = cand
    return best[1] if best else f"?({lam})"


def residue_exponents(R, M, x):
    p = R.p
    po = matrix_pole_orders(M, x)
    if po >= 2:
        return {"pole_order": po, "note": "pole of order >= 2 in Griffiths basis"}
    Res = residue_matrix(R, M, x)
    cp = fp_charpoly(p, Res)
    roots, rest = R.roots_with_mult(tuple(cp))
    return {
        "pole_order": po,
        "exponents": {name_small_rational(p, lam): m for lam, m in sorted(roots.items())},
        "non_split_degree": max(len(rest) - 1, 0),
    }


def zeta12_mod_p(p):
    return next(x for x in range(2, p) if (x ** 4 - x ** 2 + 1) % p == 0)


def sqrt_mod_p(a, p):
    a %= p
    return next((x for x in range(p) if (x * x) % p == a), None)
