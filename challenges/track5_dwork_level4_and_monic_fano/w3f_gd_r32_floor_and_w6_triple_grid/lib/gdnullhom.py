#!/usr/bin/env python3
"""gdnullhom.py: the boundary-bulk map of a matrix factorisation and the null-homotopy statement of Wave 3e,
Section 4.5, as exact computations over F_p (Wave 3f, Task 1, third item).

SETTING.  (A, B) is a matrix factorisation of a form F in n variables (n even), A B = B A = F I_r, and
    Q = [[0, A], [B, 0]]                    (an odd 2r x 2r matrix, Q^2 = F),
    D_i = dQ / dx_i,                        D_i Q + Q D_i = F_i  (F_i = dF / dx_i),
    Theta = sum over sigma in S_n of sgn(sigma) D_sigma(0) ... D_sigma(n-1)     (an even matrix),
    Psi_i = sum over arrangements pi of {0..n-1} - {i} of sgn(pi) D_pi(0) ... D_pi(n-2)     (an odd matrix),
    str(M) = Tr(M_00) - Tr(M_11)            (supertrace of a block matrix).
For n = 6 and the Dwork sextic the Kapustin-Li class of lib/dwork_kl.py is  ch(A, B) = -(2 / 720) Tr(Theta_00)
= -(1 / 720) str(Theta), so the BOUNDARY-BULK MAP
    tau(alpha) = -(1 / 720) str(alpha Theta)        (alpha an even matrix)
has tau(id) = ch(A, B).

LEMMA (exact, any commutative ring).  For every odd matrix h
    str((Q h + h Q) Theta) = str(h (Q Theta - Theta Q)) = n sum_i (-1)^i F_i str(h Psi_i),
so tau(Q h + h Q) lies in the Jacobian ideal J(F).  Proof: str(X Y) = -str(Y X) for odd X, Y gives the first
equality; moving Q through the n factors of a product with D_i Q = -Q D_i + F_i gives
Q D_a0 ... D_a(n-1) = sum_k (-1)^k F_ak prod_{j != k} D_aj + (-1)^n D_a0 ... D_a(n-1) Q, and for fixed i = sigma(k)
the sign sgn(sigma) (-1)^k equals (-1)^i sgn(pi) for the arrangement pi of the other indices, independently of k.

CONSEQUENCE.  If Q Q' + Q' Q = m id for an odd Q' (multiplication by m is null-homotopic; for a first-order
deformation along F + eps m this is A' B + A B' = m I, B' A + B A' = m I), then m ch = tau(m id) lies in J(F).

This module provides
  * polynomial and sparse polynomial-matrix arithmetic in any number of variables (dicts, exact mod p);
  * the symbolic Theta, Psi_i and the two sides of the Lemma (small or sparse objects);
  * a batch evaluation engine (numpy, exact mod p) that computes Theta, Psi_i, tau(alpha) at many points of F_p^n,
    and EXACT interpolation of a polynomial that is known to lie in one isotypic component of the diagonal group
    (the list of its possible monomials is short; the interpolation is overdetermined and checked);
  * exact membership in the Jacobian ideal of the Dwork form sum x_i^n - n psi x_0 ... x_(n-1), one isotypic
    component at a time (J is stable under the diagonal group);
  * a solver for the null-homotopy equation Q h + h Q = m id with prescribed monomial supports (equivariant
    tangent systems and small general systems), returning a particular solution or an inconsistency certificate;
  * the explicit objects used by verify_gd_nullhomotopy_w3f.py.
"""
from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))


# ----------------------------------------------------------------------------------------------------------
# polynomials: dict {exponent tuple: coefficient in [1, p - 1]}
# ----------------------------------------------------------------------------------------------------------
def pclean(f, p):
    return {m: c % p for m, c in f.items() if c % p}


def padd(f, g, p, c=1):
    out = dict(f)
    for m, x in g.items():
        v = (out.get(m, 0) + c * x) % p
        if v:
            out[m] = v
        else:
            out.pop(m, None)
    return out


def pmul(f, g, p):
    if not f or not g:
        return {}
    out = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = (out.get(m, 0) + c1 * c2) % p
    return {m: c for m, c in out.items() if c}


def pscale(f, c, p):
    c %= p
    return {m: (x * c) % p for m, x in f.items()} if c else {}


def pderiv(f, i, p):
    out = {}
    for m, c in f.items():
        if m[i]:
            mm = list(m)
            mm[i] -= 1
            v = (c * m[i]) % p
            if v:
                out[tuple(mm)] = v
    return out


def pmono(nv, i, e=1, c=1):
    m = [0] * nv
    m[i] = e
    return {tuple(m): c}


def pdeg(f):
    return max((sum(m) for m in f), default=-1)


def peval(f, x, p):
    tot = 0
    for m, c in f.items():
        v = c
        for a, e in zip(x, m):
            if e:
                v = v * pow(a, e, p) % p
        tot += v
    return tot % p


def rand_poly(monos, rng, p, density=1.0):
    out = {}
    for m in monos:
        if density >= 1.0 or rng.random() < density:
            c = rng.randrange(p)
            if c:
                out[m] = c
    return out


def all_monomials(d, nv):
    if d < 0:
        return []
    out = []
    for c in itertools.combinations_with_replacement(range(nv), d):
        e = [0] * nv
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out


# ----------------------------------------------------------------------------------------------------------
# sparse polynomial matrices: dict {(i, j): poly}
# ----------------------------------------------------------------------------------------------------------
def smat(M):
    """list of lists of polys -> sparse dict"""
    return {(i, j): dict(f) for i, row in enumerate(M) for j, f in enumerate(row) if f}


def sdense(X, nr, nc):
    return [[dict(X.get((i, j), {})) for j in range(nc)] for i in range(nr)]


def smul(X, Y, p):
    byrow = {}
    for (k, j), g in Y.items():
        byrow.setdefault(k, []).append((j, g))
    out = {}
    for (i, k), f in X.items():
        for j, g in byrow.get(k, ()):
            h = pmul(f, g, p)
            if h:
                key = (i, j)
                out[key] = padd(out[key], h, p) if key in out else h
    return {k: v for k, v in out.items() if v}


def sadd(X, Y, p, c=1):
    out = {k: dict(v) for k, v in X.items()}
    for k, g in Y.items():
        v = padd(out.get(k, {}), g, p, c)
        if v:
            out[k] = v
        else:
            out.pop(k, None)
    return out


def sscale_poly(X, f, p):
    out = {}
    for k, g in X.items():
        h = pmul(g, f, p)
        if h:
            out[k] = h
    return out


def sderiv(X, i, p):
    out = {}
    for k, g in X.items():
        h = pderiv(g, i, p)
        if h:
            out[k] = h
    return out


def sident(n, nv):
    z = (0,) * nv
    return {(i, i): {z: 1} for i in range(n)}


def strace(X, p, lo=0, hi=None):
    t = {}
    for (i, j), f in X.items():
        if i == j and i >= lo and (hi is None or i < hi):
            t = padd(t, f, p)
    return t


def sstr(X, r, p):
    """supertrace of a 2r x 2r block matrix"""
    return padd(strace(X, p, 0, r), strace(X, p, r, 2 * r), p, -1)


def big_Q(A, B):
    """Q = [[0, A], [B, 0]] as a sparse 2r x 2r matrix (A, B lists of lists of polys)"""
    r = len(A)
    Q = {}
    for i in range(r):
        for j in range(r):
            if A[i][j]:
                Q[(i, r + j)] = dict(A[i][j])
            if B[j][i]:
                Q[(r + j, i)] = dict(B[j][i])
    return Q


def odd_matrix(h0, h1):
    """[[0, h0], [h1, 0]] from two r x r lists of lists (h0 shaped like A, h1 like B)"""
    r = len(h0)
    H = {}
    for i in range(r):
        for j in range(r):
            if h0[i][j]:
                H[(i, r + j)] = dict(h0[i][j])
            if h1[j][i]:
                H[(r + j, i)] = dict(h1[j][i])
    return H


def check_mf(A, B, F, p):
    """A B = B A = F I exactly"""
    r = len(A)
    SA, SB = smat(A), smat(B)
    target = {(i, i): dict(F) for i in range(r)}
    return not sadd(smul(SA, SB, p), target, p, -1) and not sadd(smul(SB, SA, p), target, p, -1)


# ----------------------------------------------------------------------------------------------------------
# signs and the antisymmetrised products (symbolic)
# ----------------------------------------------------------------------------------------------------------
def perm_sign(seq):
    s = 1
    seq = list(seq)
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]:
                s = -s
    return s


def _antisym_products(D, n, mul, add, ident, signs=True):
    """M[S] = sum over arrangements of the even subset S of sgn * product of the D's, by the recursion
    M[S] = sum over pairs P = (a < b) in S of sgn(P + sorted(S - P)) (D_a D_b - D_b D_a) M[S - P].
    signs = False drops every sign (the symmetrised sum; used as a planted fault)."""
    E = {}
    for a in range(n):
        for b in range(a + 1, n):
            E[(a, b)] = add(mul(D[a], D[b]), mul(D[b], D[a]), -1 if signs else 1)
    M = {(): ident}
    for size in range(2, n + 1, 2):
        for S in itertools.combinations(range(n), size):
            if size == 2:
                M[S] = E[S]
                continue
            acc = None
            for P in itertools.combinations(S, 2):
                rest = tuple(x for x in S if x not in P)
                term = mul(E[P], M[rest])
                sg = perm_sign(P + rest) if signs else 1
                acc = add(acc, term, sg) if acc is not None else (term if sg == 1 else add(None, term, -1))
            M[S] = acc
    return E, M


def sym_theta_psi(Q, r, nv, p, with_psi=True, fault=None):
    """symbolic Theta and Psi_0..Psi_(nv-1) of the odd matrix Q (sparse 2r x 2r).  fault = 'single_product' replaces
    Theta by the single product D_0 ... D_(nv-1); fault = 'no_signs' by the symmetrised sum (no signs)."""
    D = [sderiv(Q, i, p) for i in range(nv)]

    def mul(X, Y):
        return smul(X, Y, p)

    def add(X, Y, c):
        return sadd(X if X is not None else {}, Y, p, c)
    if fault == "single_product":
        T = D[0]
        for i in range(1, nv):
            T = smul(T, D[i], p)
        return T, None, D
    E, M = _antisym_products(D, nv, mul, add, sident(2 * r, nv), signs=(fault != "no_signs"))
    if fault == "no_signs":
        return M[tuple(range(nv))], None, D
    full = tuple(range(nv))
    Theta = M[full]
    Psi = None
    if with_psi:
        Psi = []
        for i in range(nv):
            acc = {}
            for s in range(nv):
                if s == i:
                    continue
                S = tuple(x for x in full if x not in (i, s))
                acc = sadd(acc, smul(M[S], D[s], p), p, perm_sign(S + (s,)))
            Psi.append(acc)
    return Theta, Psi, D


def sym_lemma_sides(Q, H, F, r, nv, p, Theta=None, Psi=None, supertrace=True):
    """left = str((Q H + H Q) Theta), right = nv sum_i (-1)^i F_i str(H Psi_i), both as polynomials"""
    if Theta is None:
        Theta, Psi, _ = sym_theta_psi(Q, r, nv, p)
    alpha = sadd(smul(Q, H, p), smul(H, Q, p), p)
    prod = smul(alpha, Theta, p)
    left = sstr(prod, r, p) if supertrace else strace(prod, p)
    right = {}
    if Psi is not None:
        for i in range(nv):
            t = sstr(smul(H, Psi[i], p), r, p)
            right = padd(right, pmul(pderiv(F, i, p), t, p), p, nv * (-1) ** i)
    return left, right, alpha


# ----------------------------------------------------------------------------------------------------------
# diagonal characters and isotypic components for the Dwork form of degree n in n variables
# ----------------------------------------------------------------------------------------------------------
def canon_n(v, mod):
    return tuple((x - v[0]) % mod for x in v)


def _compositions(k, parts):
    if parts == 1:
        yield (k,)
        return
    for a in range(k + 1):
        for tail in _compositions(k - a, parts - 1):
            yield (a,) + tail


_COMP_CACHE = {}


def component_direct(d, chi, nv=6):
    """monomials of degree d in nv variables whose exponent vector is congruent to chi modulo nv and modulo (1,..,1)
    (the isotypic component of the character chi of the diagonal group of the Dwork form of degree nv)"""
    key = (d, tuple(chi), nv)
    if key in _COMP_CACHE:
        return _COMP_CACHE[key]
    out = []
    if d >= 0:
        for c in range(nv):
            base = [(x + c) % nv for x in chi]
            s = sum(base)
            if s > d or (d - s) % nv:
                continue
            for comp in _compositions((d - s) // nv, nv):
                out.append(tuple(b + nv * a for b, a in zip(base, comp)))
    out.sort()
    _COMP_CACHE[key] = out
    return out


def split_by_character(f, nv=6):
    out = {}
    for m, c in f.items():
        out.setdefault(canon_n(m, nv), {})[m] = c
    return out


def dwork_form(psi, p, nv=6):
    F = {}
    for i in range(nv):
        F[tuple(nv if j == i else 0 for j in range(nv))] = 1
    c = (-nv * psi) % p
    if c:
        F[(1,) * nv] = c
    return F


def rref_mod(M, p):
    A = np.array(M, dtype=np.int64) % p
    if A.ndim != 2 or A.size == 0:
        return A.reshape(0, A.shape[1] if A.ndim == 2 else 0), []
    n, m = A.shape
    piv, r = [], 0
    for c in range(m):
        if r >= n:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            A[nzr] = (A[nzr] - np.outer(col[nzr], A[r])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


_JAC_CACHE = {}


def dwork_jacobian_component(d, chi, psi, p, nv=6):
    """the component of character chi of J(F_psi) in degree d: returns (L, index, R, piv) with L the monomial list
    of the component of S_d and (R, piv) the reduced row echelon basis of the span of the products
    m (x_i^(nv-1) - psi P_i), deg m = d - nv + 1, char m = chi + e_i."""
    key = (d, tuple(chi), psi % p, p, nv)
    if key in _JAC_CACHE:
        return _JAC_CACHE[key]
    L = component_direct(d, chi, nv)
    idx = {m: k for k, m in enumerate(L)}
    rows = []
    for i in range(nv):
        ei = [0] * nv
        ei[i] = 1
        chim = canon_n([a + b for a, b in zip(chi, ei)], nv)
        for m in component_direct(d - nv + 1, chim, nv):
            v = np.zeros(len(L), dtype=np.int64)
            m1 = list(m)
            m1[i] += nv - 1
            v[idx[tuple(m1)]] = 1
            if psi % p:
                m2 = tuple(a + (0 if j == i else 1) for j, a in enumerate(m))
                v[idx[m2]] = (v[idx[m2]] - psi) % p
            rows.append(v)
    if rows and L:
        R, piv = rref_mod(np.array(rows), p)
    else:
        R, piv = np.zeros((0, len(L)), dtype=np.int64), []
    _JAC_CACHE[key] = (L, idx, R, piv)
    return _JAC_CACHE[key]


def dwork_normal_form(f, psi, p, nv=6):
    """(in_ideal, remainder) of a homogeneous polynomial modulo J(F_psi): exact linear algebra in every isotypic
    component that occurs in f.  The remainder is a polynomial supported on the non-pivot monomials."""
    rem = {}
    if not f:
        return True, rem
    d = sum(next(iter(f)))
    assert all(sum(m) == d for m in f), "not homogeneous"
    for chi, part in split_by_character(f, nv).items():
        L, idx, R, piv = dwork_jacobian_component(d, chi, psi, p, nv)
        v = np.zeros(len(L), dtype=np.int64)
        for m, c in part.items():
            v[idx[m]] = c % p
        if len(piv):
            v = (v - (v[piv] @ R)) % p
        for k in np.nonzero(v)[0]:
            rem[L[int(k)]] = int(v[k])
    return not rem, rem


def dwork_quotient_dim(d, chi, psi, p, nv=6):
    L, idx, R, piv = dwork_jacobian_component(d, chi, psi, p, nv)
    return len(L) - len(piv)


def character_orbits(d, nv=6):
    """orbits of the symmetric group on the characters of degree class d: list of (representative, orbit size).
    The Dwork form and its Jacobian ideal are invariant under permutations of the variables, so the dimension of
    an isotypic component of R(F_psi)_d depends on the orbit only."""
    orbits = {}
    for chi in all_characters(d, nv):
        key = min(tuple(sorted((x + c) % nv for x in chi)) for c in range(nv))
        if key not in orbits:
            orbits[key] = [canon_n(key, nv), 0]
        orbits[key][1] += 1
    return [(rep, n) for rep, n in orbits.values()]


def dwork_hilbert_function(d, psi, p, nv=6):
    """dim R(F_psi)_d as the sum over all characters of the dimensions of the isotypic components (one exact
    linear algebra problem per orbit of characters under permutations of the variables)"""
    return sum(n * dwork_quotient_dim(d, rep, psi, p, nv) for rep, n in character_orbits(d, nv))


def all_characters(d, nv=6):
    """canonical characters chi (first coordinate 0) whose coordinate sum is congruent to d modulo nv"""
    out = []
    for tail in itertools.product(range(nv), repeat=nv - 1):
        if sum(tail) % nv == d % nv:
            out.append((0,) + tail)
    return out


# ----------------------------------------------------------------------------------------------------------
# batch evaluation engine (exact mod p; float64 matmul is exact because all partial sums stay below 2^53)
# ----------------------------------------------------------------------------------------------------------
def _mm(X, Y):
    """matrix product of float64 arrays holding integers; exact because every partial sum stays below 2^53.  The
    errstate guard silences the spurious floating point flags that some BLAS builds raise in matmul."""
    with np.errstate(all="ignore"):
        return np.matmul(X, Y)


class Points:
    def __init__(self, p, nv, n, seed, emax=40):
        rng = np.random.default_rng(seed)
        self.p, self.nv, self.n = p, nv, n
        self.x = rng.integers(0, p, size=(nv, n), dtype=np.int64)
        self.pw = np.ones((nv, emax + 1, n), dtype=np.int64)
        for e in range(1, emax + 1):
            self.pw[:, e, :] = (self.pw[:, e - 1, :] * self.x) % p

    def monomials(self, monos):
        """values of a list of monomials: array (len(monos), n)"""
        if not len(monos):
            return np.zeros((0, self.n), dtype=np.int64)
        E = np.array(monos, dtype=np.int64)
        v = self.pw[0][E[:, 0]]
        for k in range(1, self.nv):
            v = (v * self.pw[k][E[:, k]]) % self.p
        return v

    def poly(self, f):
        if not f:
            return np.zeros(self.n, dtype=np.int64)
        ms = list(f.keys())
        cs = np.array([f[m] for m in ms], dtype=np.int64)
        return (cs[:, None] * self.monomials(ms)).sum(axis=0) % self.p

    def matrix(self, X, nr, nc):
        """values of a sparse polynomial matrix: float64 array (n, nr, nc) with integer entries in [0, p)"""
        out = np.zeros((nr * nc, self.n), dtype=np.int64)
        ms, cs, pos = [], [], []
        for (i, j), f in X.items():
            for m, c in f.items():
                ms.append(m)
                cs.append(c)
                pos.append(i * nc + j)
        if ms:
            step = 20000
            for a in range(0, len(ms), step):
                vals = (np.array(cs[a:a + step], dtype=np.int64)[:, None] * self.monomials(ms[a:a + step])) % self.p
                np.add.at(out, np.array(pos[a:a + step]), vals)
        out %= self.p
        return np.ascontiguousarray(out.reshape(nr, nc, self.n).transpose(2, 0, 1)).astype(np.float64)


def interpolate(vals, pts: Points, L):
    """the unique polynomial with monomials in L taking the given values at the points (exact, overdetermined).
    Returns (ok, poly): ok is False when the evaluation matrix has not full column rank or the values are not
    the values of a polynomial supported on L."""
    p = pts.p
    vals = np.array(vals, dtype=np.int64) % p
    if not L:
        return not vals.any(), {}
    V = pts.monomials(L).T                       # (n, len(L))
    R, piv = rref_mod(np.hstack([V, vals.reshape(-1, 1)]), p)
    nL = len(L)
    if nL in piv or len(piv) != nL:
        return False, {}
    coef = R[:nL, nL]
    return True, {L[k]: int(coef[k]) for k in range(nL) if coef[k]}


class NumMF:
    """numeric (batch) boundary-bulk computations for a factorisation (A, B) in nv variables"""

    def __init__(self, A, B, nv, pts: Points):
        self.p, self.nv, self.pts = pts.p, nv, pts
        self.r = r = len(A)
        SA, SB = smat(A), smat(B)
        self.SA, self.SB = SA, SB
        self.A = pts.matrix(SA, r, r)
        self.B = pts.matrix(SB, r, r)
        self.dA = [pts.matrix(sderiv(SA, i, self.p), r, r) for i in range(nv)]
        self.dB = [pts.matrix(sderiv(SB, i, self.p), r, r) for i in range(nv)]
        self._blocks = None

    def mm(self, X, Y):
        return np.mod(_mm(X, Y), self.p)

    def blocks(self):
        """Theta_00, Theta_11, Psi_i^(01), Psi_i^(10) at all points"""
        if self._blocks is not None:
            return self._blocks
        p, nv = self.p, self.nv
        n, r = self.pts.n, self.r
        ident = np.broadcast_to(np.eye(r), (n, r, r)).copy()

        def add(X, Y, c):
            return np.mod((X if X is not None else 0) + c * Y, p)
        # the even products: block 00 uses dA_a dB_b, block 11 uses dB_a dA_b
        out = {}
        for tag, U, V in (("00", self.dA, self.dB), ("11", self.dB, self.dA)):
            E = {}
            for a in range(nv):
                for b in range(a + 1, nv):
                    E[(a, b)] = np.mod(_mm(U[a], V[b]) - _mm(U[b], V[a]), p)
            M = {(): ident}
            for size in range(2, nv + 1, 2):
                for S in itertools.combinations(range(nv), size):
                    if size == 2:
                        M[S] = E[S]
                        continue
                    acc = None
                    for P in itertools.combinations(S, 2):
                        rest = tuple(x for x in S if x not in P)
                        acc = add(acc, self.mm(E[P], M[rest]), perm_sign(P + rest))
                    M[S] = acc
            out[tag] = M
        full = tuple(range(nv))
        Th00, Th11 = out["00"][full], out["11"][full]
        Psi01, Psi10 = [], []
        for i in range(nv):
            a01, a10 = None, None
            for s in range(nv):
                if s == i:
                    continue
                S = tuple(x for x in full if x not in (i, s))
                sg = perm_sign(S + (s,))
                a01 = add(a01, self.mm(out["00"][S], self.dA[s]), sg)
                a10 = add(a10, self.mm(out["11"][S], self.dB[s]), sg)
            Psi01.append(a01)
            Psi10.append(a10)
        self._blocks = (Th00, Th11, Psi01, Psi10)
        return self._blocks

    def str_theta(self):
        Th00, Th11, _, _ = self.blocks()
        return (np.trace(Th00, axis1=1, axis2=2) - np.trace(Th11, axis1=1, axis2=2)).astype(np.int64) % self.p

    def trace_theta00(self):
        Th00 = self.blocks()[0]
        return np.trace(Th00, axis1=1, axis2=2).astype(np.int64) % self.p

    def tau_raw(self, a0, a1):
        """str(alpha Theta) for alpha = diag(a0, a1) given as value arrays (n, r, r)"""
        Th00, Th11, _, _ = self.blocks()
        t0 = np.einsum("nij,nji->n", a0, Th00)
        t1 = np.einsum("nij,nji->n", a1, Th11)
        return (np.mod(t0, self.p) - np.mod(t1, self.p)).astype(np.int64) % self.p

    def commutator(self, h0, h1):
        """alpha = Q h + h Q for the odd h = [[0, h0], [h1, 0]] (value arrays): (A h1 + h0 B, B h0 + h1 A)"""
        a0 = np.mod(_mm(self.A, h1) + _mm(h0, self.B), self.p)
        a1 = np.mod(_mm(self.B, h0) + _mm(h1, self.A), self.p)
        return a0, a1

    def lemma_rhs(self, h0, h1, F):
        """nv sum_i (-1)^i F_i str(h Psi_i) at all points"""
        _, _, Psi01, Psi10 = self.blocks()
        tot = np.zeros(self.pts.n, dtype=np.int64)
        for i in range(self.nv):
            Fi = self.pts.poly(pderiv(F, i, self.p))
            t = np.mod(np.einsum("nij,nji->n", h0, Psi10[i]), self.p) - np.mod(np.einsum("nij,nji->n", h1, Psi01[i]), self.p)
            tot = (tot + self.nv * (-1) ** i * Fi * (t.astype(np.int64) % self.p)) % self.p
        return tot % self.p


# ----------------------------------------------------------------------------------------------------------
# types, twisted odd endomorphisms, null-homotopy systems
# ----------------------------------------------------------------------------------------------------------
def reconstruct_types6(A, B):
    """row types (b_i, rho_i) and column types (a_j, kappa_j) of a graded G_D-equivariant factorisation in six
    variables, read off from the degrees and characters of the entries: rho_i - kappa_j = character of A_ij,
    b_i - a_j = degree of A_ij, B_ji in degree 6 - (b_i - a_j) and character kappa_j - rho_i; normalised by the
    first column type (0, 0).  (The convention of lib/gddeform.reconstruct_types, without its imports.)  Every
    nonzero entry of A and B is checked against the result."""
    from gdtypes import ZERO, canon, cadd, csub, cneg
    r = len(A)

    def cd(f):
        cls = {canon(m) for m in f}
        degs = {sum(m) for m in f}
        assert len(cls) == 1 and len(degs) == 1, "entry not isotypic or not homogeneous"
        return next(iter(cls)), next(iter(degs))
    rel = {}
    for i in range(r):
        for j in range(r):
            if A[i][j]:
                rel[(i, j)] = cd(A[i][j])
            elif B[j][i]:
                c, d = cd(B[j][i])
                rel[(i, j)] = (cneg(c), 6 - d)
    rho, kappa = {}, {0: (0, ZERO)}
    changed = True
    while changed:
        changed = False
        for (i, j), (c, d) in rel.items():
            if j in kappa and i not in rho:
                rho[i] = (kappa[j][0] + d, cadd(kappa[j][1], c))
                changed = True
            elif i in rho and j not in kappa:
                kappa[j] = (rho[i][0] - d, csub(rho[i][1], c))
                changed = True
    assert len(rho) == r and len(kappa) == r, "support graph not connected"
    for i in range(r):
        for j in range(r):
            e, c = rho[i][0] - kappa[j][0], csub(rho[i][1], kappa[j][1])
            if A[i][j]:
                assert cd(A[i][j]) == (c, e), "inconsistent types (A)"
            if B[j][i]:
                assert cd(B[j][i]) == (cneg(c), 6 - e), "inconsistent types (B)"
    return [rho[i] for i in range(r)], [kappa[j] for j in range(r)]


def twisted_cells(rows, cols, t, chi):
    """monomial supports of an odd endomorphism of degree shift t and character twist chi for a six-variable
    equivariant factorisation with the given generator types: returns (sup0, sup1), sup0[(i, j)] the monomials of
    h0_ij (degree b_i - a_j + t, character rho_i - kappa_j + chi), sup1[(j, i)] those of h1_ji
    (degree 6 - (b_i - a_j) + t, character kappa_j - rho_i + chi).  t = 0, chi = 0 is the shape of Q itself."""
    from gdtypes import cadd, csub
    sup0, sup1 = {}, {}
    for i, (b, rho) in enumerate(rows):
        for j, (a, kappa) in enumerate(cols):
            e = b - a
            c = csub(rho, kappa)
            m0 = component_direct(e + t, cadd(c, chi), 6)
            if m0:
                sup0[(i, j)] = m0
            m1 = component_direct(6 - e + t, cadd(csub(kappa, rho), chi), 6)
            if m1:
                sup1[(j, i)] = m1
    return sup0, sup1


def random_twist(rows, cols, t, rng):
    """a character twist chi for which at least one cell of h0 is nonempty in degree shift t: pick a random cell
    (i, j) with b_i - a_j + t >= 0 and a random monomial m of that degree, chi = char(m) - (rho_i - kappa_j)"""
    from gdtypes import canon, csub
    cand = [(i, j) for i in range(len(rows)) for j in range(len(cols)) if rows[i][0] - cols[j][0] + t >= 0]
    if not cand:
        return None
    i, j = cand[rng.randrange(len(cand))]
    d = rows[i][0] - cols[j][0] + t
    e = [0] * 6
    for _ in range(d):
        e[rng.randrange(6)] += 1
    return csub(canon(e), csub(rows[i][1], cols[j][1]))


def random_odd(sup0, sup1, r, rng, p, cell_density=1.0, mono_density=1.0):
    """random odd endomorphism with the given supports, as two lists of lists (h0 shaped like A, h1 like B)"""
    z = lambda: [[{} for _ in range(r)] for _ in range(r)]  # noqa: E731
    h0, h1 = z(), z()
    for (i, j), ms in sup0.items():
        if cell_density >= 1.0 or rng.random() < cell_density:
            h0[i][j] = rand_poly(ms, rng, p, mono_density)
    for (j, i), ms in sup1.items():
        if cell_density >= 1.0 or rng.random() < cell_density:
            h1[j][i] = rand_poly(ms, rng, p, mono_density)
    return h0, h1


def solve_homotopy(A, B, target, sup0, sup1, p, chunk=3000):
    """Solve  A h1 + h0 B = target I,  B h0 + h1 A = target I  (that is Q h + h Q = target id) for an odd h with
    h0_ij supported on sup0[(i, j)] and h1_ji on sup1[(j, i)].  Exact linear algebra mod p on ALL coefficient
    equations (processed in chunks against a running echelon basis).  Returns a dict with
      solvable, n_unknowns, n_equations, rank_homogeneous, rank_augmented, and (h0, h1) when solvable
    (free unknowns set to 0)."""
    r = len(A)
    unk = []
    for (i, j), ms in sorted(sup0.items()):
        for m in ms:
            unk.append((0, i, j, m))
    for (j, i), ms in sorted(sup1.items()):
        for m in ms:
            unk.append((1, j, i, m))
    nu = len(unk)
    eqs = {}

    def add(key, idx, c):
        d = eqs.setdefault(key, {})
        d[idx] = (d.get(idx, 0) + c) % p
    Acol = [[(i, A[i][j]) for i in range(r) if A[i][j]] for j in range(r)]      # column j of A
    Arow = [[(j, A[i][j]) for j in range(r) if A[i][j]] for i in range(r)]
    Bcol = [[(j, B[j][i]) for j in range(r) if B[j][i]] for i in range(r)]      # column i of B
    Brow = [[(i, B[j][i]) for i in range(r) if B[j][i]] for j in range(r)]
    for t, (side, a, b, m) in enumerate(unk):
        if side == 0:
            i, j = a, b                                   # h0_ij
            for k, f in Brow[j]:                          # (h0 B)_{ik}
                for m2, c2 in f.items():
                    add(("00", i, k, tuple(x + y for x, y in zip(m, m2))), t, c2)
            for l, f in Bcol[i]:                          # (B h0)_{lj}
                for m2, c2 in f.items():
                    add(("11", l, j, tuple(x + y for x, y in zip(m, m2))), t, c2)
        else:
            j, i = a, b                                   # h1_ji
            for k, f in Acol[j]:                          # (A h1)_{ki}
                for m2, c2 in f.items():
                    add(("00", k, i, tuple(x + y for x, y in zip(m, m2))), t, c2)
            for l, f in Arow[i]:                          # (h1 A)_{jl}
                for m2, c2 in f.items():
                    add(("11", j, l, tuple(x + y for x, y in zip(m, m2))), t, c2)
    for i in range(r):
        for m in target:
            eqs.setdefault(("00", i, i, m), {})
            eqs.setdefault(("11", i, i, m), {})
    keys = list(eqs.keys())
    ne = len(keys)
    basis = np.zeros((0, nu + 1), dtype=np.int64)
    for a in range(0, ne, chunk):
        blk = np.zeros((min(chunk, ne - a), nu + 1), dtype=np.int64)
        for e, key in enumerate(keys[a:a + chunk]):
            for idx, c in eqs[key].items():
                blk[e, idx] = c
            tag, i, k, m = key
            if i == k and m in target:
                blk[e, nu] = target[m] % p
        basis, piv = rref_mod(np.vstack([basis, blk]), p)
    basis, piv = rref_mod(basis, p)
    rank_aug = len(piv)
    solvable = nu not in piv
    rank_hom = len([c for c in piv if c < nu])
    out = {"solvable": bool(solvable), "n_unknowns": nu, "n_equations": ne, "rank_homogeneous": rank_hom, "rank_augmented": rank_aug,
           "tangent_dim": nu - rank_hom}
    if solvable:
        h0 = [[{} for _ in range(r)] for _ in range(r)]
        h1 = [[{} for _ in range(r)] for _ in range(r)]
        for row, c in zip(basis, piv):
            v = int(row[nu])
            if v:
                side, a, b, m = unk[c]
                (h0 if side == 0 else h1)[a][b][m] = v
        out["h0"], out["h1"] = h0, h1
    return out


def check_homotopy(A, B, h0, h1, target, p):
    """exact check of A h1 + h0 B = target I and B h0 + h1 A = target I"""
    r = len(A)
    SA, SB, S0, S1 = smat(A), smat(B), smat(h0), smat(h1)
    tgt = {(i, i): dict(target) for i in range(r)} if target else {}
    e0 = sadd(sadd(smul(SA, S1, p), smul(S0, SB, p), p), tgt, p, -1)
    e1 = sadd(sadd(smul(SB, S0, p), smul(S1, SA, p), p), tgt, p, -1)
    return (not e0) and (not e1)


def mat_to_json(M):
    return [[i, j, [list(m) + [int(c)] for m, c in sorted(f.items())]] for i, row in enumerate(M) for j, f in enumerate(row) if f]


def mat_from_json(lst, r):
    M = [[{} for _ in range(r)] for _ in range(r)]
    for i, j, terms in lst:
        M[i][j] = {tuple(t[:-1]): t[-1] for t in terms}
    return M


# ----------------------------------------------------------------------------------------------------------
# the objects
# ----------------------------------------------------------------------------------------------------------
PROD6 = (1,) * 6


def psi_mod(num, den, p):
    return (num * pow(den, p - 2, p)) % p


def load_biplane():
    d = json.load(open(ROOT / "data" / "gd_nullhom_biplane16.json"))
    return d["symbols"], d["alpha_exponents_mod_2^s"], d["minimal_2_power_for_coefficients"], d["lam_0_recorded"]


def kummer_biplane(p):
    """rank-16 factorisation of the Fermat sextic on the Kummer (16, 6, 2) biplane (Wave 3): A_ij = alpha_ij x_v^3,
    B_ji = alpha_ij^(-1) x_v^3 on the incidences, v the symbol of the incidence"""
    import kummer32 as K
    sym, xs, s, _ = load_biplane()
    alpha = K.kummer_alpha(p, sym, xs, s)
    A = [[{} for _ in range(16)] for _ in range(16)]
    B = [[{} for _ in range(16)] for _ in range(16)]
    for (i, j), a in alpha.items():
        v = sym[i][j]
        A[i][j] = {K.mono(v, 3): a}
        B[j][i] = {K.mono(v, 3): pow(a, p - 2, p)}
    return A, B


def kummer_extension(p, U, psi):
    """rank-32 extension Q_Kummer (x) (x_U, -6 psi x_(U^c)) of Wave 3c (lib/kummer32.py)"""
    import kummer32 as K
    sym, xs, s, _ = load_biplane()
    alpha = K.kummer_alpha(p, sym, xs, s)
    return K.tensor_solution(U, p, psi, sym=sym, alpha=alpha)


def koszul32(p, degs, psi, source=None):
    """generalised Koszul factorisation K(degs) of rank 32: the tensor product of the rank-one factorisations
    (x_v^(d_v), x_v^(6 - d_v)), with -6 psi prod x carried by the Jacobian side of the variable `source`
    (default: the first variable of degree 1 or 5).  Returns (A, B, rows, cols)."""
    import gdtensor as T
    if source is None:
        source = next(v for v in range(6) if degs[v] in (1, 5))
    c = (-6 * psi) % p
    X = T.rank_one(p, 0, degs[0], c if source == 0 else 0)
    for v in range(1, 6):
        X = T.tensor_mf(p, X, T.rank_one(p, v, degs[v], c if source == v else 0))
    return X


def rank48(p, dx, fy, kd, psi_num, psi_den, split=None):
    """(3-cycle) x K_4 of Wave 3e (lib/gdtensor.py): returns (A, B, rows, cols)"""
    import gdtensor as T
    A, B, rows, cols, _ = T.tensor_solution(p, tuple(dx), tuple(fy), tuple(kd), psi_num, psi_den, split)
    return A, B, rows, cols


def koszul4(u, v, p):
    """rank-4 Koszul factorisation of u_0 v_0 + u_1 v_1 + u_2 v_2 (convention of lib/dwork_kl.koszul_mf)"""
    neg = lambda f: pscale(f, -1, p)  # noqa: E731
    u0, u1, u2 = u
    v0, v1, v2 = v
    A = [[v0, v1, v2, {}], [neg(u1), u0, {}, v2], [neg(u2), {}, u0, neg(v1)], [{}, neg(u2), u1, v0]]
    B = [[u0, neg(v1), neg(v2), {}], [u1, v0, {}, neg(v2)], [u2, {}, v0, v1], [{}, u2, neg(u1), u0]]
    return A, B


def koszul2(u, v, p):
    """rank-2 Koszul factorisation of u_0 v_0 + u_1 v_1"""
    neg = lambda f: pscale(f, -1, p)  # noqa: E731
    A = [[u[0], neg(v[1])], [u[1], v[0]]]
    B = [[v[0], v[1]], [neg(u[1]), u[0]]]
    return A, B


def root_of_minus_one(p, k):
    """an element eta of F_p with eta^k = -1 (None if there is none)"""
    for a in range(2, p):
        if pow(a, k, p) == p - 1:
            return a
    return None


def fermat_plane(p, etas=None):
    """Koszul factorisation of the Fermat sextic on the plane x_0 = eta_0 x_1, x_2 = eta_1 x_3, x_4 = eta_2 x_5
    (eta^6 = -1): u_k = x_(2k) - eta_k x_(2k+1), v_k = (x_(2k)^6 + x_(2k+1)^6) / u_k.  Returns (A, B, u, v)."""
    if etas is None:
        e = root_of_minus_one(p, 6)
        etas = [e, pow(e, 5, p), pow(e, 7, p)]
    assert all(pow(e, 6, p) == p - 1 for e in etas)
    u, v = [], []
    for k in range(3):
        a, b = 2 * k, 2 * k + 1
        ma = [0] * 6
        mb = [0] * 6
        ma[a] = 1
        mb[b] = 1
        u.append({tuple(ma): 1, tuple(mb): (-etas[k]) % p})
        vk = {}
        for j in range(6):
            m = [0] * 6
            m[a] = 5 - j
            m[b] = j
            vk[tuple(m)] = pow(etas[k], j, p)
        v.append(vk)
    A, B = koszul4(u, v, p)
    return A, B, u, v


def sqrt_mod(a, p):
    a %= p
    for x in range(p):
        if x * x % p == a:
            return x
    return None


def quartic_elliptic(p, psi):
    """Dwork quartic F = x_0^4 + .. + x_3^4 - 4 psi x_0 x_1 x_2 x_3 = (A + i B)(A - i B) - 2 (C - k D)(C + k D) with
    A = x_0^2 + x_1^2, B = x_2^2 + x_3^2, C = x_0 x_1 + psi x_2 x_3, D = x_2 x_3, k^2 = psi^2 - 1, i^2 = -1:
    the rank-2 Koszul factorisation of the quartic elliptic curve V(A + i B, C - k D), which exists for every psi.
    Returns (Amat, Bmat, dAmat, dBmat) where (dAmat, dBmat) is the derivative of the family with respect to psi."""
    i = sqrt_mod(p - 1, p)
    k = sqrt_mod(psi * psi - 1, p)
    assert i is not None and k is not None and k != 0
    x = lambda a, b=None: {tuple((1 if t == a else 0) + (1 if t == b else 0) for t in range(4)): 1}  # noqa: E731
    sq = lambda a: {tuple(2 if t == a else 0 for t in range(4)): 1}  # noqa: E731
    Aq = padd(sq(0), sq(1), p)
    Bq = padd(sq(2), sq(3), p)
    D = x(2, 3)
    C = padd(x(0, 1), D, p, psi)
    u = [padd(Aq, Bq, p, i), padd(C, D, p, -k)]
    v = [padd(Aq, Bq, p, -i), pscale(padd(C, D, p, k), -2, p)]
    Am, Bm = koszul2(u, v, p)
    kinv = pow(k, p - 2, p)
    du1 = pscale(D, 1 - psi * kinv, p)                    # d/dpsi (C - k D), dk/dpsi = psi / k
    dv1 = pscale(D, -2 * (1 + psi * kinv), p)
    dAm, dBm = koszul2([{}, du1], [{}, dv1], p)
    return Am, Bm, dAm, dBm, u, v


def general_normal_form_setup(F, d, nv, p):
    """echelon basis of J(F)_d for a general form F in few variables (dense linear algebra)"""
    mons = all_monomials(d, nv)
    idx = {m: k for k, m in enumerate(mons)}
    rows = []
    dF = [pderiv(F, i, p) for i in range(nv)]
    for g in dF:
        if not g:
            continue
        dg = sum(next(iter(g)))
        for m in all_monomials(d - dg, nv):
            v = np.zeros(len(mons), dtype=np.int64)
            for mm, c in g.items():
                v[idx[tuple(a + b for a, b in zip(m, mm))]] = c
            rows.append(v)
    R, piv = rref_mod(np.array(rows), p) if rows else (np.zeros((0, len(mons)), dtype=np.int64), [])
    return mons, idx, R, piv


def general_in_jacobian(f, F, nv, p, cache={}):
    if not f:
        return True, 0
    d = sum(next(iter(f)))
    key = (tuple(sorted(F.items())), d, nv, p)
    if key not in cache:
        cache[key] = general_normal_form_setup(F, d, nv, p)
    mons, idx, R, piv = cache[key]
    v = np.zeros(len(mons), dtype=np.int64)
    for m, c in f.items():
        v[idx[m]] = c % p
    if len(piv):
        v = (v - (v[piv] @ R)) % p
    return (not v.any()), len(mons) - len(piv)


def elementary_gauge(A, B, rows, cols, rng, p, n_moves=6):
    """apply random equivariant elementary unipotent gauge transformations (Wave 3e, Theorem 14):
    U = 1 + c m E_ik on the row module (A -> U A, B -> B U^-1) or on the column module (A -> A V^-1, B -> V B),
    m a monomial of the type difference, degree >= 1.  Returns (A, B, list of moves)."""
    from gdtypes import csub
    r = len(A)
    A = [[dict(f) for f in row] for row in A]
    B = [[dict(f) for f in row] for row in B]
    cand = []
    for side, L in (("row", rows), ("col", cols)):
        for i in range(r):
            for k in range(r):
                if i == k:
                    continue
                d = L[i][0] - L[k][0]
                if d >= 1:
                    ms = component_direct(d, csub(L[i][1], L[k][1]), 6)
                    if ms:
                        cand.append((side, i, k, ms))
    moves = []
    if not cand:
        return A, B, moves
    for _ in range(n_moves):
        side, i, k, ms = cand[rng.randrange(len(cand))]
        m = ms[rng.randrange(len(ms))]
        c = rng.randrange(1, p)
        mono = {m: c}
        if side == "row":                 # A: row_i += c m row_k ; B: col_k -= c m col_i
            for j in range(r):
                if A[k][j]:
                    A[i][j] = padd(A[i][j], pmul(mono, A[k][j], p), p)
            for j in range(r):
                if B[j][i]:
                    B[j][k] = padd(B[j][k], pmul(mono, B[j][i], p), p, -1)
        else:                             # V = 1 + c m E_ik on columns: A V^-1: col_k -= c m col_i ; V B: row_i += c m row_k
            for j in range(r):
                if A[j][i]:
                    A[j][k] = padd(A[j][k], pmul(mono, A[j][i], p), p, -1)
            for j in range(r):
                if B[k][j]:
                    B[i][j] = padd(B[i][j], pmul(mono, B[k][j], p), p)
        moves.append([side, i, k, list(m), c])
    return A, B, moves
