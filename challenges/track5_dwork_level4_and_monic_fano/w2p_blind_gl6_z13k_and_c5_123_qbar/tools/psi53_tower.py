#!/usr/bin/env python3
"""The 16-dimensional Q-algebra R = Q[s, g, h] / (quartic, g^2 - (4-s) g + 1, h^2 - (4 - 4/s) h + 1).

The quartic is 11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176, irreducible over Q, so L = Q[s] is a quartic
field and R is a product of at most four fields obtained by adjoining the two square roots that g and
h need. Linear algebra over R is done with pivots that are units of R, which is checked by inverting
them; a contradiction reached with a unit pivot chain is a contradiction in every residue field of R,
hence over Qbar, which is what makes the branch test conclusive rather than suggestive.

Basis: s^i g^j h^k with i < 4, j < 2, k < 2, flattened as i + 4 j + 8 k.
"""
from fractions import Fraction as Fr

QUARTIC = [176, -352, -636, -88, 11]      # ascending
DIM = 16


def _sred():
    """s^4 = (88 s^3 + 636 s^2 + 352 s - 176) / 11 as a length 4 coefficient list."""
    lead = Fr(QUARTIC[4])
    return [Fr(-QUARTIC[i]) / lead for i in range(4)]


S4 = _sred()


def _sinv():
    """1 / s = (-11 s^3 + 88 s^2 + 636 s + 352) / 176."""
    return [Fr(352, 176), Fr(636, 176), Fr(88, 176), Fr(-11, 176)]


SINV = _sinv()


def _mul_spoly(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                r[i + j] += x * y
    # reduce powers of s above 3
    for k in range(len(r) - 1, 3, -1):
        c = r[k]
        if not c:
            continue
        r[k] = Fr(0)
        for t in range(4):
            r[k - 4 + t] += c * S4[t]
    out = r[:4] + [Fr(0)] * max(0, 4 - len(r))
    return out[:4]


def _reduce_spoly(a):
    r = list(a) + [Fr(0)] * max(0, 4 - len(a))
    for k in range(len(r) - 1, 3, -1):
        c = r[k]
        if not c:
            continue
        r[k] = Fr(0)
        for t in range(4):
            r[k - 4 + t] += c * S4[t]
    return r[:4]


class Tower:
    """Elements are length 16 lists of Fractions over the basis s^i g^j h^k."""

    def __init__(self):
        self.table = None
        self._build()

    def _mono_reduce(self, i, j, k, coef):
        """Reduce s^i g^j h^k with i <= 6, j <= 2, k <= 2 into the basis."""
        out = {}

        def emit(sp, jj, kk, c):
            sp = _reduce_spoly(sp)
            for t in range(4):
                if sp[t]:
                    key = (t, jj, kk)
                    out[key] = out.get(key, Fr(0)) + c * sp[t]

        sp0 = [Fr(0)] * 7
        sp0[i] = Fr(1)
        terms = [(sp0, j, k, Fr(coef))]
        # h^2 = (4 - 4/s) h - 1
        nxt = []
        for sp, jj, kk, c in terms:
            if kk < 2:
                nxt.append((sp, jj, kk, c))
            else:
                hcoef = _mul_spoly([Fr(4)], [Fr(1)])
                hpoly = [Fr(4) - 4 * SINV[t] if t == 0 else -4 * SINV[t] for t in range(4)]
                nxt.append((_mul_spoly(sp, hpoly), jj, kk - 1, c))
                nxt.append((sp, jj, kk - 2, -c))
        terms = nxt
        # g^2 = (4 - s) g - 1
        nxt = []
        for sp, jj, kk, c in terms:
            if jj < 2:
                nxt.append((sp, jj, kk, c))
            else:
                nxt.append((_mul_spoly(sp, [Fr(4), Fr(-1)]), jj - 1, kk, c))
                nxt.append((sp, jj - 2, kk, -c))
        for sp, jj, kk, c in nxt:
            emit(sp, jj, kk, c)
        return out

    def _build(self):
        T = [[None] * DIM for _ in range(DIM)]
        for a in range(DIM):
            ia, ja, ka = a % 4, (a // 4) % 2, a // 8
            for b in range(DIM):
                ib, jb, kb = b % 4, (b // 4) % 2, b // 8
                red = self._mono_reduce(ia + ib, ja + jb, ka + kb, 1)
                vec = [Fr(0)] * DIM
                for (t, jj, kk), c in red.items():
                    vec[t + 4 * jj + 8 * kk] += c
                T[a][b] = vec
        self.table = T

    def zero(self):
        return [Fr(0)] * DIM

    def one(self):
        v = self.zero()
        v[0] = Fr(1)
        return v

    def scal(self, q):
        v = self.zero()
        v[0] = Fr(q)
        return v

    def basis(self, i, j, k):
        v = self.zero()
        v[i + 4 * j + 8 * k] = Fr(1)
        return v

    def add(self, a, b):
        return [x + y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x - y for x, y in zip(a, b)]

    def neg(self, a):
        return [-x for x in a]

    def mul(self, a, b):
        r = [Fr(0)] * DIM
        T = self.table
        for i, x in enumerate(a):
            if not x:
                continue
            Ti = T[i]
            for j, y in enumerate(b):
                if not y:
                    continue
                c = x * y
                row = Ti[j]
                for t in range(DIM):
                    if row[t]:
                        r[t] += c * row[t]
        return r

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def inv(self, a):
        """Invert a if it is a unit; raise ZeroDivisionError if it is a zero divisor."""
        cols = []
        for k in range(DIM):
            e = self.zero()
            e[k] = Fr(1)
            cols.append(self.mul(a, e))
        M = [[cols[k][i] for k in range(DIM)] + [Fr(1) if i == 0 else Fr(0)] for i in range(DIM)]
        sol = _solve_q(M, DIM)
        if sol is None:
            raise ZeroDivisionError("zero divisor in R")
        return sol

    def is_unit(self, a):
        try:
            self.inv(a)
            return True
        except ZeroDivisionError:
            return False


def _solve_q(M, n):
    A = [row[:] for row in M]
    m = len(A)
    r = 0
    piv = []
    for c in range(n):
        p = None
        for i in range(r, m):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = A[r][c]
        A[r] = [x / iv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    for i in range(r, m):
        if A[i][n] != 0:
            return None
    sol = [Fr(0)] * n
    for k, c in enumerate(piv):
        sol[c] = A[k][n]
    return sol


def solve_over_R(R, M, n):
    """Row reduce an augmented system over R using unit pivots only.

    Returns (status, info):
      "solved"        a particular solution exists,
      "unit_contra"   a row reduced to 0 = unit, so the system fails in every residue field,
      "stuck"         a nonzero pivot candidate was not a unit, so no conclusion is drawn.
    """
    A = [row[:] for row in M]
    m = len(A)
    r = 0
    piv = []
    for c in range(n):
        p = None
        for i in range(r, m):
            if not R.is_zero(A[i][c]) and R.is_unit(A[i][c]):
                p = i
                break
        if p is None:
            for i in range(r, m):
                if not R.is_zero(A[i][c]):
                    return ("stuck", {"column": c})
            continue
        A[r], A[p] = A[p], A[r]
        iv = R.inv(A[r][c])
        A[r] = [R.mul(x, iv) for x in A[r]]
        for i in range(m):
            if i != r and not R.is_zero(A[i][c]):
                f = A[i][c]
                A[i] = [R.sub(x, R.mul(f, y)) for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    for i in range(r, m):
        if not R.is_zero(A[i][n]):
            if R.is_unit(A[i][n]):
                return ("unit_contra", {"row": i})
            return ("stuck", {"row": i, "nonunit_residual": True})
    sol = [R.zero()] * n
    for k, c in enumerate(piv):
        sol[c] = A[k][n]
    return ("solved", {"solution": sol, "pivots": piv, "rank": r})


class QuotientAlgebra:
    """R / (c R) for a zero divisor c, with the induced multiplication.

    Used to cut the 16-dimensional algebra down to the factors in which condition five holds. The
    residue fields of the quotient are exactly the branch points, so a contradiction reached with unit
    pivots over the quotient is a contradiction at every branch point, hence over Qbar.
    """

    def __init__(self, R, c):
        self.R = R
        dim = len(R.one())
        cols = []
        for k in range(dim):
            e = [Fr(0)] * dim
            e[k] = Fr(1)
            cols.append(R.mul(c, e))
        M = [[cols[k][i] for k in range(dim)] for i in range(dim)]
        # row reduce the image spanned by the columns: work with the transpose rows
        rows = [list(col) for col in cols]
        self.piv, self.red = _rref_rows(rows, dim)
        self.free = [i for i in range(dim) if i not in self.piv]
        self.dim = len(self.free)
        self.parent_dim = dim
        T = [[None] * self.dim for _ in range(self.dim)]
        for a in range(self.dim):
            ea = [Fr(0)] * dim
            ea[self.free[a]] = Fr(1)
            for b in range(self.dim):
                eb = [Fr(0)] * dim
                eb[self.free[b]] = Fr(1)
                T[a][b] = self.project(R.mul(ea, eb))
        self.table = T

    def project(self, v):
        w = list(v)
        for k, c in enumerate(self.piv):
            if w[c] != 0:
                f = w[c]
                w = [x - f * y for x, y in zip(w, self.red[k])]
        return [w[i] for i in self.free]

    def lift(self, v):
        w = [Fr(0)] * self.parent_dim
        for i, c in zip(self.free, v):
            w[i] = c
        return w

    def zero(self):
        return [Fr(0)] * self.dim

    def one(self):
        return self.project(self.R.one())

    def scal(self, q):
        return self.project(self.R.scal(q))

    def add(self, a, b):
        return [x + y for x, y in zip(a, b)]

    def sub(self, a, b):
        return [x - y for x, y in zip(a, b)]

    def neg(self, a):
        return [-x for x in a]

    def mul(self, a, b):
        r = [Fr(0)] * self.dim
        for i, x in enumerate(a):
            if not x:
                continue
            Ti = self.table[i]
            for j, y in enumerate(b):
                if not y:
                    continue
                c = x * y
                row = Ti[j]
                for t in range(self.dim):
                    if row[t]:
                        r[t] += c * row[t]
        return r

    def is_zero(self, a):
        return all(x == 0 for x in a)

    def inv(self, a):
        cols = []
        for k in range(self.dim):
            e = self.zero()
            e[k] = Fr(1)
            cols.append(self.mul(a, e))
        one = self.one()
        M = [[cols[k][i] for k in range(self.dim)] + [one[i]] for i in range(self.dim)]
        sol = _solve_q(M, self.dim)
        if sol is None:
            raise ZeroDivisionError("zero divisor in the quotient")
        return sol

    def is_unit(self, a):
        try:
            self.inv(a)
            return True
        except ZeroDivisionError:
            return False


def _rref_rows(rows, n):
    A = [r[:] for r in rows]
    m = len(A)
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, m):
            if A[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = A[r][c]
        A[r] = [x / iv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    return piv, A[:r]


class SqrtField:
    """Q(sqrt d) with the same interface, used for the positive control at the symmetric point."""

    def __init__(self, d):
        self.d = Fr(d)

    def zero(self):
        return [Fr(0), Fr(0)]

    def one(self):
        return [Fr(1), Fr(0)]

    def scal(self, q):
        return [Fr(q), Fr(0)]

    def gen(self):
        return [Fr(0), Fr(1)]

    def add(self, a, b):
        return [a[0] + b[0], a[1] + b[1]]

    def sub(self, a, b):
        return [a[0] - b[0], a[1] - b[1]]

    def neg(self, a):
        return [-a[0], -a[1]]

    def mul(self, a, b):
        return [a[0] * b[0] + self.d * a[1] * b[1], a[0] * b[1] + a[1] * b[0]]

    def is_zero(self, a):
        return a[0] == 0 and a[1] == 0

    def inv(self, a):
        n = a[0] * a[0] - self.d * a[1] * a[1]
        if n == 0:
            raise ZeroDivisionError("zero divisor")
        return [a[0] / n, -a[1] / n]

    def is_unit(self, a):
        return not self.is_zero(a)
