#!/usr/bin/env python3
"""gdsolve.py: coefficient systems of graded G_D-equivariant matrix factorisations of the Dwork sextic on a GIVEN
type configuration, and the type-level psi-grading test.

A type configuration is a pair (rows, cols) of lists of types (degree, character) in Gamma = Z^6 / L_0 (see
gdtypes.py).  The cell (R_i, K_j) carries
    A_ij = sum_m a[i,j,m] x^m   over the monomials m of degree b_i - a_j in the isotypic component rho_i - kappa_j,
    B_ji = sum_m b[j,i,m] x^m   over the monomials of degree 6 - (b_i - a_j) in the inverse component,
and entries of degree <= 0 are zero (reduced factorisation; a degree-0 entry would be a unit).  The coefficient
equations of  A B = B A = F_psi I_r,  F_psi = sum x_v^6 - 6 psi x_0...x_5,  are the quadratic equations
    sum_{j, m1 + m2 = M} a[i,j,m1] b[j,k,m2] = delta_ik * [M = x_v^6] + delta_ik * (-6 psi) [M = x_0...x_5]
for every entry (i, k) and monomial M, and the analogous ones for B A.

psi-grading (type-level rigidity gate).  Suppose integers (or rationals) nu(var) for every coefficient variable and
N(eq) for every equation can be found with
    nu(x) + nu(y) = N(eq)            for every product x*y occurring in the equation eq,
    N(eq) = 0                        for the diagonal x_v^6 equations,
    N(eq) = 1                        for the diagonal x_0...x_5 equations
(both for A B and for B A).  Then for EVERY solution (A, B) at a parameter value psi the substitution
var -> t^nu(var) * var gives a solution at t * psi for all t in k^*: the factorisation lies in an algebraic
psi-family, is first-order deformable, and (Theorem 3 of REPORT_W3B) has lam_psi = 0.  A carrier of a Hodge class of
V_0 at an isolated value of psi therefore needs a type configuration whose nu-system is NOT solvable.  The test is
pure linear algebra over Q on the type configuration; `psi_grading` returns an explicit integer solution (a
certificate that can be re-verified term by term) or reports inconsistency.
"""
from __future__ import annotations

import sys
from fractions import Fraction
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gdtypes import NV, cneg, component, csub  # noqa: E402

PROD = (1,) * NV


def sixth(v):
    m = [0] * NV
    m[v] = 6
    return tuple(m)


SIXTH = [sixth(v) for v in range(NV)]


def madd(m1, m2):
    return tuple(a + b for a, b in zip(m1, m2))


class System:
    """variables: list of (side, i, j, monomial) with side 'A' (row i, col j) or 'B' (col i = j-index first, row).
    Stored uniformly as ('A', i, j, m) and ('B', j, i, m) where i is always the row index, j the column index in
    the tuple order (side, first, second): A: (row, col); B: (col, row)."""

    def __init__(self, rows, cols):
        self.rows = list(rows)
        self.cols = list(cols)
        r = len(self.rows)
        assert len(self.cols) == r
        self.r = r
        self.Amons = [[[] for _ in range(r)] for _ in range(r)]   # [row][col]
        self.Bmons = [[[] for _ in range(r)] for _ in range(r)]   # [col][row]
        self.vars = []
        self.vidx = {}
        for i, R in enumerate(self.rows):
            for j, K in enumerate(self.cols):
                e = R[0] - K[0]
                chi = csub(R[1], K[1])
                am = list(component(e, chi)) if e >= 1 else []
                bm = list(component(6 - e, cneg(chi))) if 6 - e >= 1 else []
                self.Amons[i][j] = am
                self.Bmons[j][i] = bm
                for m in am:
                    self.vidx[("A", i, j, m)] = len(self.vars)
                    self.vars.append(("A", i, j, m))
                for m in bm:
                    self.vidx[("B", j, i, m)] = len(self.vars)
                    self.vars.append(("B", j, i, m))
        self.nvars = len(self.vars)
        self.eqs = None

    # ------------------------------------------------------------------------------------------------
    def build_equations(self):
        """eqs: dict key -> list of (var_index_1, var_index_2); key = (tag, p, q, M) with tag 'AB' (rows p, q) or
        'BA' (cols p, q).  rhs_kind(key) in {None, 'one', 'psi'}."""
        r = self.r
        eqs = {}
        for i in range(r):
            for j in range(r):
                am = self.Amons[i][j]
                if not am:
                    continue
                for k in range(r):
                    bm = self.Bmons[j][k]
                    if not bm:
                        continue
                    for m1 in am:
                        v1 = self.vidx[("A", i, j, m1)]
                        for m2 in bm:
                            v2 = self.vidx[("B", j, k, m2)]
                            eqs.setdefault(("AB", i, k, madd(m1, m2)), []).append((v1, v2))
        for j in range(r):
            for i in range(r):
                bm = self.Bmons[j][i]
                if not bm:
                    continue
                for l in range(r):
                    am = self.Amons[i][l]
                    if not am:
                        continue
                    for m2 in bm:
                        v2 = self.vidx[("B", j, i, m2)]
                        for m1 in am:
                            v1 = self.vidx[("A", i, l, m1)]
                            eqs.setdefault(("BA", j, l, madd(m2, m1)), []).append((v2, v1))
        # diagonal targets that have no term at all are unsatisfiable equations 0 = 1 (or 0 = -6 psi)
        for tag in ("AB", "BA"):
            for i in range(r):
                for M in SIXTH + [PROD]:
                    eqs.setdefault((tag, i, i, M), [])
        self.eqs = eqs
        return eqs

    @staticmethod
    def rhs_kind(key):
        tag, p, q, M = key
        if p != q:
            return None
        if M in SIXTH:
            return "one"
        if M == PROD:
            return "psi"
        return None

    def unsatisfiable_diagonal(self, psi_nonzero=True):
        """diagonal equations without any term: immediate obstructions (missing power cell or missing prod x)."""
        out = []
        for key, terms in self.eqs.items():
            kind = self.rhs_kind(key)
            if not terms and (kind == "one" or (kind == "psi" and psi_nonzero)):
                out.append(key)
        return out

    # ------------------------------------------------------------------------------------------------
    def residuals(self, values, p, psi_num):
        """values: list of ints mod p (one per variable).  Returns the number of violated equations."""
        bad = 0
        for key, terms in self.eqs.items():
            s = 0
            for (a, b) in terms:
                s += values[a] * values[b]
            kind = self.rhs_kind(key)
            rhs = 1 if kind == "one" else ((-6 * psi_num) % p if kind == "psi" else 0)
            if (s - rhs) % p:
                bad += 1
        return bad

    def matrices(self, values, p):
        """(A, B) as matrices of sparse polynomials {monomial: coeff mod p}"""
        r = self.r
        A = [[{} for _ in range(r)] for _ in range(r)]
        B = [[{} for _ in range(r)] for _ in range(r)]
        for t, (side, a, b, m) in enumerate(self.vars):
            c = values[t] % p
            if not c:
                continue
            if side == "A":
                A[a][b][m] = c
            else:
                B[a][b][m] = c
        return A, B

    def values_from_matrices(self, A, B, p):
        vals = [0] * self.nvars
        for t, (side, a, b, m) in enumerate(self.vars):
            src = A if side == "A" else B
            vals[t] = src[a][b].get(m, 0) % p
        # entries outside the allowed components are an error
        for (M, side) in ((A, "A"), (B, "B")):
            for a in range(self.r):
                for b in range(self.r):
                    for m, c in M[a][b].items():
                        if c % p and (side, a, b, m) not in self.vidx:
                            raise ValueError(f"entry {side}[{a}][{b}] has monomial {m} outside its isotypic component")
        return vals


# ----------------------------------------------------------------------------------------------------------
# psi-grading: exact rational linear algebra with sparse rows
# ----------------------------------------------------------------------------------------------------------
def _solve_sparse(rows_in, ncols):
    """rows_in: list of (dict col -> Fraction, rhs Fraction).  Gaussian elimination.  Returns (consistent, solution
    list with free variables = 0, rank, witness) where witness is the index set of an inconsistent combination
    when not consistent (None otherwise)."""
    pivots = {}       # col -> (row dict, rhs)
    rank = 0
    for idx, (row, rhs) in enumerate(rows_in):
        row = dict(row)
        # reduce by existing pivots
        changed = True
        while changed:
            changed = False
            for c in list(row.keys()):
                if c in pivots and row.get(c, 0) != 0:
                    prow, prhs = pivots[c]
                    f = row[c]
                    for cc, vv in prow.items():
                        nv = row.get(cc, 0) - f * vv
                        if nv == 0:
                            row.pop(cc, None)
                        else:
                            row[cc] = nv
                    rhs -= f * prhs
                    changed = True
                    break
        row = {c: v for c, v in row.items() if v != 0}
        if not row:
            if rhs != 0:
                return False, None, rank, idx
            continue
        c0 = min(row)
        inv = 1 / row[c0]
        row = {c: v * inv for c, v in row.items()}
        rhs *= inv
        # eliminate c0 from existing pivots (keep reduced form)
        for c, (prow, prhs) in list(pivots.items()):
            if c0 in prow:
                f = prow[c0]
                for cc, vv in row.items():
                    nv = prow.get(cc, 0) - f * vv
                    if nv == 0:
                        prow.pop(cc, None)
                    else:
                        prow[cc] = nv
                pivots[c] = (prow, prhs - f * rhs)
        pivots[c0] = (row, rhs)
        rank += 1
    sol = [Fraction(0)] * ncols
    for c, (prow, prhs) in pivots.items():
        sol[c] = prhs       # free variables are 0, pivot rows are fully reduced
    return True, sol, rank, None


def psi_grading(S: System, active=None):
    """Solve the nu-system of the configuration.  `active`: optional set of variable indices to restrict to (terms
    containing a variable outside `active` are dropped: use it with the support of an actual solution).
    Returns dict: solvable, nu (list of ints, scaled), scale (common denominator: N(prod x) = scale), rank,
    n_constraints, and `verify` = number of violated constraints of the returned certificate (must be 0)."""
    if S.eqs is None:
        S.build_equations()
    nv = S.nvars
    rows = []
    for key, terms in S.eqs.items():
        if active is not None:
            terms = [t for t in terms if t[0] in active and t[1] in active]
        if not terms:
            continue
        kind = S.rhs_kind(key)
        if kind in ("one", "psi"):
            target = Fraction(0 if kind == "one" else 1)
            for (a, b) in terms:
                row = {}
                row[a] = row.get(a, 0) + Fraction(1)
                row[b] = row.get(b, 0) + Fraction(1)
                rows.append((row, target))
        else:
            a0, b0 = terms[0]
            for (a, b) in terms[1:]:
                row = {}
                for (c, s) in ((a, 1), (b, 1), (a0, -1), (b0, -1)):
                    row[c] = row.get(c, 0) + Fraction(s)
                row = {c: v for c, v in row.items() if v != 0}
                if row:
                    rows.append((row, Fraction(0)))
    ok, sol, rank, witness = _solve_sparse(rows, nv)
    out = {"solvable": bool(ok), "n_vars": nv, "n_constraints": len(rows), "rank": rank}
    if not ok:
        out["inconsistent_constraint_index"] = witness
        return out
    den = 1
    for x in sol:
        den = den * x.denominator // gcd(den, x.denominator)
    nu = [int(x * den) for x in sol]
    out["nu"] = nu
    out["scale"] = den
    out["verify_violations"] = verify_grading(S, nu, den, active)
    return out


def verify_grading(S: System, nu, scale, active=None):
    """exact re-verification of a grading certificate: every equation has all of its terms of the same total weight,
    equal to 0 on diagonal x_v^6 and to `scale` on diagonal prod x"""
    bad = 0
    for key, terms in S.eqs.items():
        if active is not None:
            terms = [t for t in terms if t[0] in active and t[1] in active]
        if not terms:
            continue
        tot = {nu[a] + nu[b] for (a, b) in terms}
        kind = S.rhs_kind(key)
        if len(tot) != 1:
            bad += 1
        elif kind == "one" and tot != {0}:
            bad += 1
        elif kind == "psi" and tot != {scale}:
            bad += 1
    return bad


def apply_grading(values, nu, scale, t, p):
    """var -> t^(nu/scale) var; requires scale == 1 or t a scale-th power handled by the caller (pass t = s and
    exponents nu with psi -> s^scale psi)."""
    return [(v * pow(t, e % (p - 1), p)) % p for v, e in zip(values, nu)]


# ----------------------------------------------------------------------------------------------------------
# forward propagation: exact solving by equations that are linear in a single unknown
# ----------------------------------------------------------------------------------------------------------
def propagate(S: System, known: dict, p: int, psi_num: int, max_rounds: int = 10000):
    """known: {variable index: value mod p}.  Repeatedly picks an equation in which every term has at most one
    unknown factor and all unknown factors are the SAME variable x, with nonzero total coefficient c, and sets
    x = (rhs - known part) / c.  Every assignment is forced (the divisor is a nonzero number), so the returned
    values are the UNIQUE completion of `known` to a solution, if one exists.
    Returns dict: status in {'solved', 'stuck', 'contradiction'}, values (list, None where undetermined),
    n_determined, n_undetermined, violated (equations violated after completion)."""
    if S.eqs is None:
        S.build_equations()
    vals = [None] * S.nvars
    for k, v in known.items():
        vals[k] = v % p
    keys = list(S.eqs.keys())
    terms = [S.eqs[k] for k in keys]
    rhs = []
    for k in keys:
        kind = S.rhs_kind(k)
        rhs.append(1 if kind == "one" else ((-6 * psi_num) % p if kind == "psi" else 0))
    by_var = {}
    for e, ts in enumerate(terms):
        for (a, b) in ts:
            by_var.setdefault(a, set()).add(e)
            by_var.setdefault(b, set()).add(e)
    pending = set(range(len(keys)))
    work = list(range(len(keys)))
    inwork = set(work)
    ndet = 0
    while work:
        e = work.pop()
        inwork.discard(e)
        if e not in pending:
            continue
        kn = 0
        unk = None
        coef = 0
        bad = False
        for (a, b) in terms[e]:
            va, vb = vals[a], vals[b]
            if va is not None and vb is not None:
                kn += va * vb
            elif va is not None:
                if va % p == 0:
                    continue
                if unk is None or unk == b:
                    unk = b
                    coef += va
                else:
                    bad = True
                    break
            elif vb is not None:
                if vb % p == 0:
                    continue
                if unk is None or unk == a:
                    unk = a
                    coef += vb
                else:
                    bad = True
                    break
            else:
                bad = True
                break
        if bad:
            continue
        if unk is None:
            if (kn - rhs[e]) % p:
                return {"status": "contradiction", "equation": keys[e], "values": vals, "n_determined": ndet}
            pending.discard(e)
            continue
        coef %= p
        if coef == 0:
            continue
        vals[unk] = ((rhs[e] - kn) * pow(coef, p - 2, p)) % p
        ndet += 1
        pending.discard(e)
        for e2 in by_var.get(unk, ()):
            if e2 in pending and e2 not in inwork:
                work.append(e2)
                inwork.add(e2)
    und = [t for t in range(S.nvars) if vals[t] is None]
    if und:
        return {"status": "stuck", "values": vals, "n_determined": ndet, "n_undetermined": len(und), "undetermined": und}
    viol = S.residuals(vals, p, psi_num)
    return {"status": "solved" if viol == 0 else "contradiction", "values": vals, "n_determined": ndet, "n_undetermined": 0,
            "violated": viol}
