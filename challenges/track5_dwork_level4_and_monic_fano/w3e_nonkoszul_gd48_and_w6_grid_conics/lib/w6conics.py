#!/usr/bin/env python3
"""w6conics.py: the incidence system of weighted conics (O(1)-degree 2 rational curves) through a point of an index-1
weighted hypersurface W_{n+1} = {G = 0} in P(1^n, 2), deg G = n + 1, for the rungs n = 3, 4, 5 (Wave 3e, Task 2(B)).
n = 5 is W_6 = X / tau (G(x, x_5^2) = F for an x_5-even sextic F).

Parametrisation.  P = (P_x, P_y) a point of W with P_0 = 1.  A conic through P is
      x_i(s, t) = P_i s^2 + a_i s t + b_i t^2,        y(s, t) = P_y s^4 + c_1 s^3 t + c_2 s^2 t^2 + c_3 s t^3 + c_4 t^4,
with the gauge a_0 = 0 (this removes s -> s + mu t); the scaling t -> lambda t acts with weights a: 1, b: 2, c_k: k.
E_k = coefficient of s^(2n+2-k) t^k of G(x(s, t), y(s, t)) is weighted homogeneous of degree k.  E_1..E_4 are linear
in c_1..c_4 with the coefficient G_y(P), so the c are eliminated and E_5..E_{2n+2} remain: 2n - 2 equations in
a_1..a_{n-1} (weight 1) and b_0..b_{n-1} (weight 2), i.e. in the weighted projective space P(1^(n-1), 2^n) of
dimension 2n - 2, with weighted Bezout number prod_{k=5}^{2n+2} k / 2^n = a_2, a_d = ((n+1) d)! / (d!^n (2d)!).

Coordinates used for the computations: b_0 = L - lam . beta, b_i = P_i b_0 + beta_i (i >= 1), so that the constant
map x = P (s^2 + b_0 t^2) (the only degenerate solution for a general point) is a = 0, beta = 0, and L is a generic
form of weight 2.  Variable order of the exported systems: a_1..a_{n-1}, beta_1..beta_{n-1}, L.

Polynomials are dicts {packed exponent: coefficient mod p}; exponents are packed 5 bits per variable.
Only the standard library is used.  The C++ engine src/w6_conic_macaulay.cpp is compiled on demand into .build_cache/.
"""
from __future__ import annotations

import json
import os
import random
import shutil
import subprocess
import time
from itertools import product
from math import comb, factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SRC = ROOT / "src" / "w6_conic_macaulay.cpp"
BIN = ROOT / ".build_cache" / "w6_conic_macaulay"
SH = 5
MASK = (1 << SH) - 1


# ---------------------------------------------------------------------------------------------------------
# packed sparse polynomials
# ---------------------------------------------------------------------------------------------------------
def pack(e):
    k = 0
    for i, x in enumerate(e):
        k |= x << (SH * i)
    return k


def unpack(k, nv):
    return tuple((k >> (SH * i)) & MASK for i in range(nv))


def padd(f, g, p, cg=1):
    h = dict(f)
    for m, c in g.items():
        v = (h.get(m, 0) + cg * c) % p
        if v:
            h[m] = v
        else:
            h.pop(m, None)
    return h


def pscale(f, c, p):
    c %= p
    return {m: v * c % p for m, v in f.items()} if c else {}


def pmul(f, g, p):
    if len(f) > len(g):
        f, g = g, f
    h = {}
    for m1, c1 in f.items():
        for m2, c2 in g.items():
            k = m1 + m2
            h[k] = h.get(k, 0) + c1 * c2
    return {m: c % p for m, c in h.items() if c % p}


def wdeg(k, weights):
    return sum(w * ((k >> (SH * i)) & MASK) for i, w in enumerate(weights))


def peval(f, vals, p):
    nv = len(vals)
    s = 0
    for m, c in f.items():
        t = c
        for i in range(nv):
            e = (m >> (SH * i)) & MASK
            if e:
                t = t * pow(vals[i], e, p) % p
        s += t
    return s % p


# ---------------------------------------------------------------------------------------------------------
# hypersurfaces G(x_0..x_{n-1}, y) of weighted degree n + 1: dict {(e_0, .., e_{n-1}, k): c}
# ---------------------------------------------------------------------------------------------------------
def a_coeff(n, d):
    """quantum period coefficient a_d = ((n+1) d)! / (d!^n (2d)!) of W_{n+1} in P(1^n, 2)"""
    return factorial((n + 1) * d) // (factorial(d) ** n * factorial(2 * d))


def bezout(n):
    num = 1
    for k in range(5, 2 * n + 3):
        num *= k
    assert num % 2 ** n == 0
    return num // 2 ** n


def G_monomials(n):
    out = []
    for k in range((n + 1) // 2 + 1):
        d = n + 1 - 2 * k
        for e in product(range(d + 1), repeat=n):
            if sum(e) == d:
                out.append(tuple(e) + (k,))
    return out


def random_G(n, p, rng):
    """dense random G; the coefficient of every monomial is nonzero"""
    return {m: rng.randrange(1, p) for m in G_monomials(n)}


def G_from_sextic(F):
    """n = 5: G(x_0..x_4, y) from an x_5-even sextic F given as {6-tuple: c}"""
    G = {}
    for m, c in F.items():
        assert m[5] % 2 == 0, "F is not even in x_5"
        G[tuple(m[:5]) + (m[5] // 2,)] = c
    return G


def eval_G(G, x, y, p):
    n = len(x)
    s = 0
    for m, c in G.items():
        t = c
        for i in range(n):
            if m[i]:
                t = t * pow(x[i], m[i], p) % p
        if m[n]:
            t = t * pow(y, m[n], p) % p
        s += t
    return s % p


def G_partial(G, v):
    out = {}
    for m, c in G.items():
        if m[v]:
            mm = list(m)
            mm[v] -= 1
            out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[v]
    return out


def random_point(G, n, p, rng, avoid=None):
    """a random F_p-point (x, y) of W with x_0 = 1 and G_y != 0 (avoid: optional predicate on (x, y) to reject)"""
    Gy = G_partial(G, n)
    for _ in range(100000):
        x = [1] + [rng.randrange(p) for _ in range(n - 1)]
        roots = [y for y in range(p) if eval_G(G, x, y, p) == 0]
        rng.shuffle(roots)
        for y in roots:
            if eval_G(Gy, x, y, p) % p == 0:
                continue
            if avoid is not None and avoid(x, y):
                continue
            return x, y
    raise RuntimeError("no point found")


def taylor(G, n, P, Py, p):
    """T[(alpha, m)] = coefficient of X^alpha Y^m in G(P + X, P_y + Y)"""
    T = {}
    for mon, c in G.items():
        e, k0 = mon[:n], mon[n]
        for alpha in product(*[range(ei + 1) for ei in e]):
            coef = c % p
            for i in range(n):
                coef = coef * comb(e[i], alpha[i]) * pow(P[i], e[i] - alpha[i], p) % p
            if not coef:
                continue
            for m in range(k0 + 1):
                cc = coef * comb(k0, m) * pow(Py, k0 - m, p) % p
                if cc:
                    key = (tuple(alpha), m)
                    T[key] = (T.get(key, 0) + cc) % p
    return {k: v for k, v in T.items() if v}


# ---------------------------------------------------------------------------------------------------------
# the conic system
# ---------------------------------------------------------------------------------------------------------
def _series_solve(V, K, maxdeg, p, ysteps, ydeg):
    """V[k][j]: coefficient polynomials (t-degree j) of T_k(X(t)).  Y(t) = sum_{i in ysteps} c_i t^i with unknown
    polynomial coefficients; solves the coefficients of t^i, i in ysteps, for c_i (they enter with the constant
    V[1][0] = G_y(P)), and returns (c, E) with E[j] = coefficient of t^j of sum_k V_k Y^k for all j <= maxdeg."""
    gy = V[1][0].get(0, 0)
    assert gy % p, "G_y(P) = 0"
    inv = pow(gy, p - 2, p)
    c = {i: {} for i in ysteps}

    def powers(upto):
        Y = [dict() for _ in range(upto + 1)]
        for i in ysteps:
            if i <= upto:
                Y[i] = c[i]
        Yp = [[dict() for _ in range(upto + 1)] for _ in range(K + 1)]
        Yp[0][0] = {0: 1}
        for k in range(1, K + 1):
            for i in range(upto + 1):
                if not Yp[k - 1][i]:
                    continue
                for j in ysteps:
                    if i + j <= upto and Y[j]:
                        Yp[k][i + j] = padd(Yp[k][i + j], pmul(Yp[k - 1][i], Y[j], p), p)
        return Yp

    def coeff(Yp, j):
        tot = {}
        for k in range(K + 1):
            for i in range(0, j + 1):
                if Yp[k][i] and j - i < len(V[k]) and V[k][j - i]:
                    tot = padd(tot, pmul(V[k][j - i], Yp[k][i], p), p)
        return tot

    for i in sorted(ysteps):
        Yp = powers(i)
        c[i] = pscale(coeff(Yp, i), -inv, p)      # c_i = - (coefficient with c_i = 0) / G_y(P)
    Yp = powers(maxdeg)
    E = {j: coeff(Yp, j) for j in range(1, maxdeg + 1)}
    for i in ysteps:
        assert not E[i], "elimination of the y-coefficients failed"
    return c, E


def conic_equations_ab(T, n, p):
    """E_5..E_{2n+2} in the ring ab = (a_1..a_{n-1}, b_0..b_{n-1}), weights (1^(n-1), 2^n), and the eliminated c_1..c_4"""
    K = (n + 1) // 2
    maxdeg = 2 * n + 2
    V = [[dict() for _ in range(maxdeg + 1)] for _ in range(K + 1)]
    for (alpha, m), cf in T.items():
        for mb in product(*[range(alpha[i] + 1) for i in range(1, n)]):
            coef = cf
            for i in range(1, n):
                coef = coef * comb(alpha[i], mb[i - 1]) % p
            if not coef:
                continue
            aexp = tuple(alpha[i] - mb[i - 1] for i in range(1, n))
            bexp = (alpha[0],) + mb
            j = sum(aexp) + 2 * sum(bexp)
            if j > maxdeg:
                continue
            key = pack(aexp + bexp)
            V[m][j][key] = (V[m][j].get(key, 0) + coef) % p
    V = [[{k: v for k, v in d.items() if v} for d in row] for row in V]
    c, E = _series_solve(V, K, maxdeg, p, [1, 2, 3, 4], 4)
    return {j: E[j] for j in range(5, maxdeg + 1)}, c


def ab_weights(n):
    return [1] * (n - 1) + [2] * n


def abL_weights(n):
    return [1] * (n - 1) + [2] * n


def to_abL(f, n, p, P, lam):
    """substitute b_0 = L - lam . beta, b_i = P_i b_0 + beta_i (i >= 1).  Input ring ab (a_1..a_{n-1}, b_0..b_{n-1});
    output ring (a_1..a_{n-1}, beta_1..beta_{n-1}, L)."""
    na = n - 1
    nvo = 2 * n - 1
    # linear forms B_i in (beta_1..beta_{n-1}, L), stored in the output ring
    lin = []
    b0 = {pack([0] * (2 * n - 2) + [1]): 1}
    for i in range(1, n):
        e = [0] * nvo
        e[na + i - 1] = 1
        if lam[i - 1] % p:
            b0[pack(e)] = (-lam[i - 1]) % p
    lin.append(b0)
    for i in range(1, n):
        e = [0] * nvo
        e[na + i - 1] = 1
        lin.append(padd(pscale(b0, P[i], p), {pack(e): 1}, p))
    powc = [[{0: 1}] for _ in range(n)]

    def lpow(i, e):
        while len(powc[i]) <= e:
            powc[i].append(pmul(powc[i][-1], lin[i], p))
        return powc[i][e]
    cache = {}
    out = {}
    amask = (1 << (SH * na)) - 1
    for k, cf in f.items():
        ak = k & amask
        bk = k >> (SH * na)
        if bk not in cache:
            be = unpack(bk, n)
            q = {0: 1}
            for i in range(n):
                if be[i]:
                    q = pmul(q, lpow(i, be[i]), p)
            cache[bk] = q
        for m, c2 in cache[bk].items():
            key = ak + m
            out[key] = (out.get(key, 0) + cf * c2) % p
    return {k: v for k, v in out.items() if v}


def line_system(T, n, p, eliminate=True):
    """the weighted lines through P: x = P + A w (A_0 = 0), y = P_y + eta_1 w + eta_0 w^2.  Returns the coefficients
    l_3..l_{n+1} of w^k in the ring (A_1..A_{n-1}) after eliminating eta_1, eta_0 (eliminate=True), or l_1..l_{n+1} in
    the ring (A_1..A_{n-1}, eta_1, eta_0) with weights (1, .., 1, 1, 2) (eliminate=False)."""
    K = (n + 1) // 2
    maxdeg = n + 1
    na = n - 1
    V = [[dict() for _ in range(maxdeg + 1)] for _ in range(K + 1)]
    for (alpha, m), cf in T.items():
        if alpha[0]:
            continue
        j = sum(alpha)
        if j > maxdeg:
            continue
        key = pack(alpha[1:] + ((0, 0) if not eliminate else ()))
        V[m][j][key] = (V[m][j].get(key, 0) + cf) % p
    if eliminate:
        c, E = _series_solve(V, K, maxdeg, p, [1, 2], 2)
        return {j: E[j] for j in range(3, maxdeg + 1)}
    # keep eta_1 (variable index na) and eta_0 (index na + 1) as variables: Y = eta_1 w + eta_0 w^2
    e1 = {pack([0] * na + [1, 0]): 1}
    e0 = {pack([0] * na + [0, 1]): 1}
    Yp = [[dict() for _ in range(maxdeg + 1)] for _ in range(K + 1)]
    Yp[0][0] = {0: 1}
    for k in range(1, K + 1):
        for i in range(maxdeg + 1):
            if not Yp[k - 1][i]:
                continue
            if i + 1 <= maxdeg:
                Yp[k][i + 1] = padd(Yp[k][i + 1], pmul(Yp[k - 1][i], e1, p), p)
            if i + 2 <= maxdeg:
                Yp[k][i + 2] = padd(Yp[k][i + 2], pmul(Yp[k - 1][i], e0, p), p)
    out = {}
    for j in range(1, maxdeg + 1):
        tot = {}
        for k in range(K + 1):
            for i in range(j + 1):
                if Yp[k][i] and V[k][j - i]:
                    tot = padd(tot, pmul(V[k][j - i], Yp[k][i], p), p)
        out[j] = tot
    return out


class ConicSystem:
    """the eliminated conic system of (G, P) in the coordinates (a_1..a_{n-1}, beta_1..beta_{n-1}, L)"""

    def __init__(self, n, p, G, P, Py, lam=None, seed=0):
        assert P[0] % p == 1, "normalise P_0 = 1"
        assert eval_G(G, P, Py, p) == 0, "P is not on W"
        self.n, self.p, self.G, self.P, self.Py = n, p, G, list(P), Py
        rng = random.Random(seed)
        self.lam = list(lam) if lam is not None else [rng.randrange(p) for _ in range(n - 1)]
        self.T = taylor(G, n, P, Py, p)
        self.Gy = self.T.get(((0,) * n, 1), 0)
        assert self.Gy % p, "G_y(P) = 0"
        self.E_ab, self.c_ab = conic_equations_ab(self.T, n, p)
        self.E = {j: to_abL(f, n, p, self.P, self.lam) for j, f in self.E_ab.items()}
        self.nv = 2 * n - 1
        self.weights = abL_weights(n)
        self.names = [f"a{i}" for i in range(1, n)] + [f"be{i}" for i in range(1, n)] + ["L"]
        for j, f in self.E.items():
            assert all(wdeg(k, self.weights) == j for k in f), "E_j is not weighted homogeneous of degree j"

    # ---- derived systems (each: dict with nv, weights, gens (list of dict packed -> c), monos (list of exps)) ----
    def system_full(self):
        return {"nv": self.nv, "weights": self.weights, "gens": [self.E[j] for j in sorted(self.E)], "monos": []}

    def system_artin(self):
        """(E, L): set L = 0 and drop the variable L"""
        nv = self.nv - 1
        top = SH * nv
        gens = [{k: c for k, c in self.E[j].items() if (k >> top) == 0} for j in sorted(self.E)]
        return {"nv": nv, "weights": self.weights[:nv], "gens": gens, "monos": []}

    def system_local(self, T):
        """E + (a, beta)^T: the T-th infinitesimal neighbourhood of the degenerate point"""
        nab = self.nv - 1
        monos = []
        for e in product(range(T + 1), repeat=nab):
            if sum(e) == T:
                monos.append(tuple(e) + (0,))
        return {"nv": self.nv, "weights": self.weights, "gens": [self.E[j] for j in sorted(self.E)], "monos": monos}

    def system_a0(self, Tbeta=None):
        """the locus a = 0: the even equations in (beta, L), degrees halved; optionally + (beta)^Tbeta"""
        na = self.n - 1
        amask = (1 << (SH * na)) - 1
        gens = []
        for j in sorted(self.E):
            g = {k >> (SH * na): c for k, c in self.E[j].items() if (k & amask) == 0}
            if j % 2:
                assert not g, "an odd equation does not vanish identically on a = 0"
            else:
                gens.append(g)
        nv = self.n
        monos = []
        if Tbeta is not None:
            for e in product(range(Tbeta + 1), repeat=self.n - 1):
                if sum(e) == Tbeta:
                    monos.append(tuple(e) + (0,))
        return {"nv": nv, "weights": [1] * nv, "gens": gens, "monos": monos}

    def system_line(self):
        """the gauge-fixed line system l_3..l_{n+1} in A_1..A_{n-1}"""
        ls = line_system(self.T, self.n, self.p)
        return {"nv": self.n - 1, "weights": [1] * (self.n - 1), "gens": [ls[j] for j in sorted(ls)], "monos": []}


def jacobian_system(G, n, p):
    """the partial derivatives of G in the ring (x_0..x_{n-1}, y), weights (1^n, 2): Artinian iff W is quasi-smooth"""
    gens = []
    for v in range(n + 1):
        d = G_partial(G, v)
        gens.append({pack(m): c % p for m, c in d.items() if c % p})
    return {"nv": n + 1, "weights": [1] * n + [2], "gens": gens, "monos": []}


# ---------------------------------------------------------------------------------------------------------
# numeric cross-checks of the builder
# ---------------------------------------------------------------------------------------------------------
def _bin_mul(f, g, p):
    h = {}
    for (i1, j1), c1 in f.items():
        for (i2, j2), c2 in g.items():
            k = (i1 + i2, j1 + j2)
            h[k] = (h.get(k, 0) + c1 * c2) % p
    return h


def numeric_binary_form(G, n, p, xs, ys):
    """G(x(s,t), y(s,t)) for numeric binary forms xs[i] = {(i, j): c} (coefficient of s^i t^j), ys likewise"""
    tot = {}
    cache = {}

    def bpow(key, f, e):
        if (key, e) not in cache:
            cache[(key, e)] = {(0, 0): 1} if e == 0 else _bin_mul(bpow(key, f, e - 1), f, p)
        return cache[(key, e)]
    for m, c in G.items():
        t = {(0, 0): c % p}
        for i in range(n):
            if m[i]:
                t = _bin_mul(t, bpow(i, xs[i], m[i]), p)
        if m[n]:
            t = _bin_mul(t, bpow(n, ys, m[n]), p)
        for k, v in t.items():
            tot[k] = (tot.get(k, 0) + v) % p
    return {k: v for k, v in tot.items() if v}


def check_builder(cs: ConicSystem, rng, trials=3):
    """random (a, b): the eliminated c from the symbolic c_j, then the numeric coefficients of t^1..t^4 vanish and
    those of t^5..t^(2n+2) equal E_j in both coordinate systems.  Returns the number of mismatches."""
    n, p = cs.n, cs.p
    bad = 0
    for _ in range(trials):
        a = [0] + [rng.randrange(p) for _ in range(n - 1)]
        beta = [rng.randrange(p) for _ in range(n - 1)]
        Lv = rng.randrange(p)
        b0 = (Lv - sum(l * x for l, x in zip(cs.lam, beta))) % p
        b = [b0] + [(cs.P[i] * b0 + beta[i - 1]) % p for i in range(1, n)]
        vals_ab = a[1:] + b
        c = [peval(cs.c_ab[i], vals_ab, p) for i in (1, 2, 3, 4)]
        xs = [{(2, 0): cs.P[i], (1, 1): a[i], (0, 2): b[i]} for i in range(n)]
        ys = {(4, 0): cs.Py, (3, 1): c[0], (2, 2): c[1], (1, 3): c[2], (0, 4): c[3]}
        phi = numeric_binary_form(cs.G, n, p, xs, ys)
        top = 2 * n + 2
        for j in range(0, top + 1):
            val = phi.get((top - j, j), 0)
            if j <= 4:
                bad += val != 0
            else:
                bad += val != peval(cs.E_ab[j], vals_ab, p)
                bad += val != peval(cs.E[j], a[1:] + beta + [Lv], p)
    return bad


# ---------------------------------------------------------------------------------------------------------
# the semi-quasihomogeneous structure at the constant map (chart b_0 = -1, base points sigma = 0 and tau = 0)
#   x = (P - A - B) sigma tau + A tau^2 + B sigma^2            (A_0 = B_0 = 0)
#   y = (P_y - e1 - e0 - e3 - e4) sigma^2 tau^2 + e1 sigma tau^3 + e0 tau^4 + e3 sigma^3 tau + e4 sigma^4
# With w = tau / sigma, z = sigma / tau = 1 / w:  x / (sigma tau) = P + A (w - 1) + B (z - 1), and similarly for y.
# Ring "loc": A_1..A_{n-1}, B_1..B_{n-1}, e1, e0, e3, e4 with weights (1.., 1.., 1, 2, 1, 2).
# ---------------------------------------------------------------------------------------------------------
def loc_weights(n):
    return [1] * (2 * n - 2) + [1, 2, 1, 2]


def sqh_expansion(T, n, p):
    """W[k] (k = -(n+1)..n+1, k != 0 relevant): coefficient of w^k of G(P + A(w-1) + B(z-1), P_y + ...) modulo w z = 1"""
    na = n - 1
    nv = 2 * na + 4
    K = (n + 1) // 2

    def var(i):
        e = [0] * nv
        e[i] = 1
        return {pack(e): 1}
    # polynomials in (u, v) = (w - 1, z - 1): dict {(i, j): poly}
    def uvmul(f, g):
        h = {}
        for (i1, j1), q1 in f.items():
            for (i2, j2), q2 in g.items():
                key = (i1 + i2, j1 + j2)
                h[key] = padd(h.get(key, {}), pmul(q1, q2, p), p)
        return {k: q for k, q in h.items() if q}
    X = [None] + [{(1, 0): var(i - 1), (0, 1): var(na + i - 1)} for i in range(1, n)]
    e1, e0, e3, e4 = var(2 * na), var(2 * na + 1), var(2 * na + 2), var(2 * na + 3)
    Y = {(1, 0): padd(e1, pscale(e0, 2, p), p), (2, 0): e0, (0, 1): padd(e3, pscale(e4, 2, p), p), (0, 2): e4}
    one = {(0, 0): {0: 1}}
    xp = [[one] for _ in range(n)]
    for i in range(1, n):
        for _ in range(n + 1):
            xp[i].append(uvmul(xp[i][-1], X[i]))
    yp = [one]
    for _ in range(K):
        yp.append(uvmul(yp[-1], Y))
    H = {}
    for (alpha, m), cf in T.items():
        if alpha[0]:
            continue
        t = {(0, 0): {0: cf}}
        for i in range(1, n):
            if alpha[i]:
                t = uvmul(t, xp[i][alpha[i]])
        if m:
            t = uvmul(t, yp[m])
        for key, q in t.items():
            H[key] = padd(H.get(key, {}), q, p)
    W = {}
    for (i, j), q in H.items():
        if not q:
            continue
        for a in range(i + 1):
            for b in range(j + 1):
                cf = comb(i, a) * comb(j, b) * (-1) ** (i + j - a - b)
                W[a - b] = padd(W.get(a - b, {}), pscale(q, cf, p), p)
    return W


def sqh_check(T, n, p):
    """the lowest weighted-degree part of the w^k equation (k >= 1) is the line form l_k(A, e1, e0), of degree k, and
    that of the z^k equation is l_k(B, e3, e4); the w^0 equation is minus the sum of all the others.  Returns dict."""
    na = n - 1
    wts = loc_weights(n)
    W = sqh_expansion(T, n, p)
    ls = line_system(T, n, p, eliminate=False)        # ring (A_1..A_{n-1}, eta_1, eta_0)
    nvl = na + 2
    ok = True
    detail = {}
    for sign, label, offA, offE in ((1, "w", 0, 2 * na), (-1, "z", na, 2 * na + 2)):
        for k in range(1, n + 2):
            q = W.get(sign * k, {})
            degs = sorted({wdeg(m, wts) for m in q})
            low = {m: c for m, c in q.items() if wdeg(m, wts) == k}
            # embed l_k into the loc ring
            want = {}
            for m, c in ls[k].items():
                e = unpack(m, nvl)
                f = [0] * (2 * na + 4)
                for i in range(na):
                    f[offA + i] = e[i]
                f[offE] = e[na]
                f[offE + 1] = e[na + 1]
                want[pack(f)] = c
            good = bool(degs) and degs[0] == k and low == want
            detail[f"{label}^{k}"] = {"min_weighted_degree": degs[0] if degs else None, "n_terms": len(q), "initial_form_is_line_form": bool(good)}
            ok &= good
    tot = {}
    for k, q in W.items():
        tot = padd(tot, q, p)
    detail["sum_of_all_coefficients_is_zero"] = not tot
    ok &= not tot
    return {"ok": bool(ok), "per_equation": detail}


def sqh_numeric_identity(cs: ConicSystem, rng, trials=2):
    """the (sigma, tau) parametrisation is the (s, t) parametrisation of the chart b_0 = -1 under s = (sigma+tau)/2,
    t = (tau-sigma)/2, A_i = (P_i + a_i + b_i)/4, B_i = (P_i - a_i + b_i)/4: numeric comparison of the two binary
    forms G(x, y) for random parameter values.  Returns the number of mismatching coefficients."""
    n, p = cs.n, cs.p
    i2, i4 = pow(2, p - 2, p), pow(4, p - 2, p)
    bad = 0
    top = 2 * n + 2
    for _ in range(trials):
        a = [0] + [rng.randrange(p) for _ in range(n - 1)]
        b = [p - 1] + [rng.randrange(p) for _ in range(n - 1)]
        c = [rng.randrange(p) for _ in range(4)]
        xs = [{(2, 0): cs.P[i], (1, 1): a[i], (0, 2): b[i]} for i in range(n)]
        ys = {(4, 0): cs.Py, (3, 1): c[0], (2, 2): c[1], (1, 3): c[2], (0, 4): c[3]}
        phi = numeric_binary_form(cs.G, n, p, xs, ys)
        # substitute s = (sigma + tau)/2, t = (tau - sigma)/2
        S = {(1, 0): i2, (0, 1): i2}
        Tt = {(1, 0): (-i2) % p, (0, 1): i2}
        spow, tpow = [{(0, 0): 1}], [{(0, 0): 1}]
        for _k in range(top):
            spow.append(_bin_mul(spow[-1], S, p))
            tpow.append(_bin_mul(tpow[-1], Tt, p))
        phi_st = {}
        for (i, j), v in phi.items():
            for k, cc in _bin_mul(spow[i], tpow[j], p).items():
                phi_st[k] = (phi_st.get(k, 0) + v * cc) % p
        # the same map in (sigma, tau) coordinates
        A = [0] + [(cs.P[i] + a[i] + b[i]) * i4 % p for i in range(1, n)]
        B = [0] + [(cs.P[i] - a[i] + b[i]) * i4 % p for i in range(1, n)]
        xs2 = [{(1, 1): (cs.P[i] - A[i] - B[i]) % p, (0, 2): A[i], (2, 0): B[i]} for i in range(n)]
        ysub = {}
        for (i, j), v in ys.items():
            for k, cc in _bin_mul(spow[i], tpow[j], p).items():
                ysub[k] = (ysub.get(k, 0) + v * cc) % p
        phi2 = numeric_binary_form(cs.G, n, p, xs2, ysub)
        keys = set(phi_st) | set(phi2)
        bad += sum(1 for k in keys if (phi_st.get(k, 0) - phi2.get(k, 0)) % p)
        # x agrees as well
        for i in range(n):
            xi = {}
            for (u, v), val in xs[i].items():
                for k, cc in _bin_mul(spow[u], tpow[v], p).items():
                    xi[k] = (xi.get(k, 0) + val * cc) % p
            bad += sum(1 for k in set(xi) | set(xs2[i]) if (xi.get(k, 0) - xs2[i].get(k, 0)) % p)
    return bad


# ---------------------------------------------------------------------------------------------------------
# Hilbert series helpers (exact integers)
# ---------------------------------------------------------------------------------------------------------
def series_ci(degs, weights, upto):
    """coefficients 0..upto of prod (1 - T^d) / prod (1 - T^w)"""
    s = [0] * (upto + 1)
    s[0] = 1
    for w in weights:
        for i in range(w, upto + 1):
            s[i] += s[i - w]
    for d in degs:
        for i in range(upto, d - 1, -1):
            s[i] -= s[i - d]
    return s


def conic_degs(n):
    return list(range(5, 2 * n + 3))


def line_hf(n):
    """Hilbert function of the Artinian complete intersection of degrees 3..n+1 in n-1 variables (total (n+1)!/2)"""
    h = [1]
    for d in range(3, n + 2):
        new = [0] * (len(h) + d - 1)
        for i, v in enumerate(h):
            for j in range(d):
                new[i + j] += v
        h = new
    return h


def tensor_square_parts(h):
    """graded dimensions of Sym^2 and Lambda^2 of a graded space with Hilbert function h: (plus[d], minus[d])"""
    top = 2 * (len(h) - 1)
    plus, minus = [0] * (top + 1), [0] * (top + 1)
    for d in range(top + 1):
        s = 0
        for i in range(len(h)):
            j = d - i
            if 0 <= j < len(h) and i < j:
                s += h[i] * h[j]
        plus[d] = minus[d] = s
        if d % 2 == 0 and d // 2 < len(h):
            v = h[d // 2]
            plus[d] += v * (v + 1) // 2
            minus[d] += v * (v - 1) // 2
    return plus, minus


def local_prediction(n, T):
    """stable Hilbert function (even degree, odd degree) of R / (E + (a, beta)^T) predicted by gr = B (x) B"""
    plus, minus = tensor_square_parts(line_hf(n))
    return sum(plus[:T]), sum(minus[:T])


# ---------------------------------------------------------------------------------------------------------
# engine glue
# ---------------------------------------------------------------------------------------------------------
def engine_bin():
    if BIN.exists() and BIN.stat().st_mtime >= SRC.stat().st_mtime:
        return BIN
    BIN.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    tmp = BIN.with_name(f"{BIN.name}.{os.getpid()}.tmp")          # build aside, then rename: safe with concurrent callers
    subprocess.run([cxx, "-O2", "-std=c++20", "-pthread", str(SRC), "-o", str(tmp)], check=True)
    os.replace(tmp, BIN)
    return BIN


def write_system(path, p, sysd):
    nv = sysd["nv"]
    lines = [f"p {p}", f"nvars {nv}", "weights " + " ".join(str(w) for w in sysd["weights"])]
    for g in sysd["gens"]:
        lines.append(f"poly {len(g)}")
        for k in sorted(g):
            lines.append(f"{g[k]} " + " ".join(str(x) for x in unpack(k, nv)))
    for e in sysd["monos"]:
        lines.append("mono " + " ".join(str(x) for x in e))
    lines.append("end")
    Path(path).write_text("\n".join(lines) + "\n")


def parse_engine(text):
    out = {"hf": {}, "deg": {}, "result": None, "chain": None, "charpoly": None, "pchain": None}
    for line in text.splitlines():
        if line.startswith("DEG "):
            tok = line.split()
            d = int(tok[1])
            rec = {}
            for kv in tok[2:]:
                k, v = kv.split("=")
                rec[k] = float(v) if "." in v else int(v)
            out["deg"][d] = rec
            out["hf"][d] = rec["hf"]
        elif line.startswith("RESULT "):
            out["result"] = json.loads(line[7:])
        elif line.startswith("CHAIN "):
            out["chain"] = json.loads(line[6:])
        elif line.startswith("CHARPOLY "):
            out["charpoly"] = json.loads(line[9:])
        elif line.startswith("PCHAIN "):
            out["pchain"] = json.loads(line[7:])
    return out


def run_engine(sysd, p, maxdeg, mode="nf", threads=1, extra=(), workdir=None, tag="sys", timeout=None, keep=False):
    binp = engine_bin()
    wd = Path(workdir) if workdir else (ROOT / ".build_cache")
    wd.mkdir(parents=True, exist_ok=True)
    # unique file name: several drivers may share the work directory
    path = wd / f"w6conic_{tag}_{os.getpid()}_{random.getrandbits(32):08x}.sys"
    write_system(path, p, sysd)
    cmd = [str(binp), str(path), f"--mode={mode}", f"--maxdeg={maxdeg}", f"--threads={threads}"] + list(extra)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if not keep:
        path.unlink(missing_ok=True)
    if proc.returncode != 0:
        raise RuntimeError(f"engine failed ({proc.returncode}): {proc.stderr[:500]}")
    res = parse_engine(proc.stdout)
    res["wall_s"] = round(time.time() - t0, 2)
    res["hf_list"] = [res["hf"].get(d) for d in range(maxdeg + 1)]
    return res
