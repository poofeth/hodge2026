#!/usr/bin/env python3
"""w6_conics.py: the 12 x 12 incidence system of weighted conics (O(1)-degree 2 rational curves) through a point of
W_6 = X / tau in P(1^5, 2), and its solution count over the algebraic closure of F_p via Singular (Task 2(B), Wave 3d).

W_6 = {G(x_0..x_4, y) = 0} with G(x, x_5^2) = F(x, x_5) (F even in x_5).  A weighted conic through the point
P = (P_x, P_y) is the image of P^1 -> P(1^5, 2),
      x_i(s, t) = P_i s^2 + a_i s t + b_i t^2,      y(s, t) = P_y s^4 + c_1 s^3 t + c_2 s^2 t^2 + c_3 s t^3 + c_4 t^4,
so that (s, t) = (1, 0) maps to P.  The stabiliser of (1, 0) in the reparametrisation group is (s, t) -> (s + alpha t,
beta t) (two parameters; the weighted scaling of the target is absorbed by fixing x(1, 0) = P exactly), fixed by the
gauge a_0 = 0 (alpha, needs P_0 != 0) and L(a) = 1 for a random linear form L in a_1..a_4 (beta; only the degenerate
maps with a = 0, double lines, are lost).  Unknowns: a_1..a_4 (one linear relation), b_0..b_4, c_1..c_4: 12.
Equations: G(x(s, t), y(s, t)) is a form of degree 12 in (s, t) whose s^12 coefficient is G(P) = 0; the 12 other
coefficients E_1..E_12 must vanish: 12 equations of degree <= 6.  The expected dimension of the family of conics on
W_6 is 16 - 13 = 3 and through a general point 3 - 3 = 0: a finite fibre whose degree (vdim of the ideal) is the
number of conics through a general point counted over the algebraic closure.
Modes
   python3 w6_conics.py setup [p] [seed]        write scratch/w6_conics_p<p>_seed<seed>.sing and the data json
   python3 w6_conics.py facecheck [p] [seed]    a conic on face 1 through a point of face 1 solves the system exactly,
                                                and the Jacobian of the 12 equations has rank 8 there (4-dimensional
                                                family of face conics through the point: the face component is
                                                transversal to the expected count)
The Singular script computes dim and vdim of the ideal (and the lex elimination polynomial if zero-dimensional)."""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import w6hexa as H  # noqa: E402

DATA = HERE / "data" / "w6_hexa8_construction_Q.json"
NU = 12  # unknowns: a1 a2 a3 a4 b0 b1 b2 b3 b4 c1 c2 c3 c4 minus one linear relation handled in Singular
VARS = ["a1", "a2", "a3", "a4", "b0", "b1", "b2", "b3", "b4", "c1", "c2", "c3", "c4"]


def load_F(p):
    Q8 = json.loads(DATA.read_text())
    F = H.reduce_mod(H.from_json(Q8["F"]), p)
    hx = Q8["hexa"]
    l = H.reduce_mod(H.from_json(hx["l"]), p)
    lams = [H.reduce_mod(H.from_json(x), p) for x in hx["lam"]]
    Q0 = H.reduce_mod(H.from_json(hx["Q0"]), p)
    return F, l, lams, Q0


def G_from_F(F):
    """G(x_0..x_4, y): exponent 6-tuples (x_0..x_4, y) with y-exponent = x_5-exponent / 2"""
    G = {}
    for m, c in F.items():
        assert m[5] % 2 == 0
        G[(m[0], m[1], m[2], m[3], m[4], m[5] // 2)] = c
    return G


def eval_lin(f, x, p):
    return sum(c * x[m.index(1)] for m, c in f.items()) % p


def eval_G(G, x, y, p):
    s = 0
    for m, c in G.items():
        t = c
        for i in range(5):
            if m[i]:
                t = t * pow(x[i], m[i], p) % p
        if m[5]:
            t = t * pow(y, m[5], p) % p
        s += t
    return s % p


def cubic_roots(coeffs, p):
    """roots in F_p of c3 y^3 + c2 y^2 + c1 y + c0 (brute force)"""
    c3, c2, c1, c0 = coeffs
    return [y for y in range(p) if (c3 * y ** 3 + c2 * y ** 2 + c1 * y + c0) % p == 0]


def random_point(G, p, rng, avoid=()):
    """a random F_p-point of W_6 with P_0 != 0, off the given linear forms (faces), and smooth"""
    while True:
        x = [rng.randrange(p) for _ in range(5)]
        if x[0] == 0:
            continue
        # cubic in y
        cs = [0, 0, 0, 0]
        for m, c in G.items():
            t = c
            for i in range(5):
                if m[i]:
                    t = t * pow(x[i], m[i], p) % p
            cs[3 - m[5]] = (cs[3 - m[5]] + t) % p
        roots = cubic_roots(cs, p)
        if not roots:
            continue
        y = rng.choice(roots)
        if any(all(eval_lin(f, x, p) == 0 for f in fs) for fs in avoid):
            continue
        # smooth point: some partial derivative nonzero
        grad = []
        for i in range(6):
            s = 0
            for m, c in G.items():
                if m[i]:
                    mm = list(m)
                    mm[i] -= 1
                    t = c * m[i]
                    for j in range(5):
                        if mm[j]:
                            t = t * pow(x[j], mm[j], p) % p
                    if mm[5]:
                        t = t * pow(y, mm[5], p) % p
                    s += t
            grad.append(s % p)
        if any(grad):
            return x, y


def singular_script(G, P, p, L, out_json_name):
    """Singular code: ring with the 13 unknowns and s, t; the parametrisation; G(x(s,t), y(s,t)); the coefficients;
    the gauge relation; std basis, dim, vdim; lex elimination if zero-dimensional."""
    x, y = P
    lines = []
    lines.append(f'ring R = {p}, ({",".join(VARS)},s,t), dp;')
    for i in range(5):
        ai = "0" if i == 0 else f"a{i}"
        lines.append(f"poly x{i} = {x[i]}*s^2 + ({ai})*s*t + b{i}*t^2;")
    lines.append(f"poly yy = {y}*s^4 + c1*s^3*t + c2*s^2*t^2 + c3*s*t^3 + c4*t^4;")
    terms = []
    for m, c in G.items():
        mon = "*".join([f"x{i}^{m[i]}" for i in range(5) if m[i]] + ([f"yy^{m[5]}"] if m[5] else []))
        terms.append(f"({c})*{mon}" if mon else f"({c})")
    lines.append("poly GG = " + " + ".join(terms) + ";")
    lines.append("poly GG1 = subst(GG, s, 1);")
    lines.append("matrix M = coeffs(GG1, t);")
    lines.append("int nr = nrows(M);")
    lines.append('if (M[1,1] != 0) { "ERROR: G(P) != 0"; }')
    lines.append("ideal I;")
    lines.append("int k; for (k = 2; k <= nr; k++) { I[k-1] = M[k,1]; }")
    lines.append("I = I, " + " + ".join(f"({L[i]})*a{i+1}" for i in range(4)) + " - 1;")
    lines.append(f'ring S = {p}, ({",".join(VARS)}), dp;')
    lines.append("ideal I = imap(R, I);")
    lines.append('"n_equations:", size(I);')
    lines.append("int tt = timer;")
    lines.append("option(redSB);")
    lines.append("ideal J = std(I);")
    lines.append('"std_time_s:", timer - tt;')
    lines.append('"dim:", dim(J);')
    lines.append('"vdim:", vdim(J);')
    lines.append('"std_size:", size(J);')
    lines.append("if (dim(J) == 0) {")
    lines.append('  LIB "primdec.lib"; LIB "triang.lib";')
    lines.append("  // number of distinct points over the algebraic closure: degree of the radical")
    lines.append("  ideal Jr = std(radical(J));")
    lines.append('  "vdim_radical:", vdim(Jr);')
    lines.append(f'  ring T = {p}, ({",".join(VARS)}), lp;')
    lines.append("  ideal Jl = fglm(S, J);")
    lines.append('  "lex_last_poly_degree:", deg(Jl[1]);')
    lines.append('  "lex_last_poly:", Jl[1];')
    lines.append('  LIB "factor.lib"; list fl = factorize(Jl[1]); "factor_degrees:"; int kk; for (kk = 1; kk <= size(fl[1]); kk++) { deg(fl[1][kk]), fl[2][kk]; }')
    lines.append("}")
    lines.append('"DONE";')
    lines.append("quit;")
    return "\n".join(lines) + "\n"


def setup(p=251, seed=1):
    F, l, lams, Q0 = load_F(p)
    G = G_from_F(F)
    rng = random.Random(seed)
    avoid = [[l, lam] for lam in lams]
    P = random_point(G, p, rng, avoid)
    L = [rng.randrange(1, p) for _ in range(4)]
    script = singular_script(G, P, p, L, "")
    path = HERE / "scratch" / f"w6_conics_p{p}_seed{seed}.sing"
    path.write_text(script)
    meta = {"p": p, "seed": seed, "point_x": P[0], "point_y": P[1], "gauge_L": L, "n_unknowns_after_gauge": 12, "n_G_monomials": len(G)}
    (HERE / "scratch" / f"w6_conics_p{p}_seed{seed}.json").write_text(json.dumps(meta, indent=1))
    print("wrote", path.name, meta)
    return path


# ---------------------------------------------------------------------------------------------------------
# face check: an explicit conic on face 1 through a point of face 1 satisfies the system; Jacobian rank 8
# ---------------------------------------------------------------------------------------------------------
class MPoly:
    """sparse multivariate polynomial over F_p in n variables: dict exponent tuple -> coeff"""

    def __init__(self, n, p, terms=None):
        self.n, self.p = n, p
        self.t = dict(terms or {})

    @classmethod
    def const(cls, n, p, c):
        return cls(n, p, {(0,) * n: c % p} if c % p else {})

    @classmethod
    def var(cls, n, p, i, c=1):
        e = [0] * n
        e[i] = 1
        return cls(n, p, {tuple(e): c % p})

    def __add__(self, o):
        r = dict(self.t)
        for m, c in o.t.items():
            v = (r.get(m, 0) + c) % self.p
            if v:
                r[m] = v
            else:
                r.pop(m, None)
        return MPoly(self.n, self.p, r)

    def __mul__(self, o):
        if isinstance(o, int):
            return MPoly(self.n, self.p, {m: (c * o) % self.p for m, c in self.t.items() if (c * o) % self.p})
        r = {}
        for m1, c1 in self.t.items():
            for m2, c2 in o.t.items():
                m = tuple(a + b for a, b in zip(m1, m2))
                r[m] = (r.get(m, 0) + c1 * c2) % self.p
        return MPoly(self.n, self.p, {m: c for m, c in r.items() if c})

    def pow(self, k):
        out = MPoly.const(self.n, self.p, 1)
        for _ in range(k):
            out = out * self
        return out

    def eval(self, vals):
        s = 0
        for m, c in self.t.items():
            t = c
            for i, e in enumerate(m):
                if e:
                    t = t * pow(vals[i], e, self.p) % self.p
            s += t
        return s % self.p

    def diff(self, i):
        r = {}
        for m, c in self.t.items():
            if m[i]:
                mm = list(m)
                mm[i] -= 1
                r[tuple(mm)] = (r.get(tuple(mm), 0) + c * m[i]) % self.p
        return MPoly(self.n, self.p, {m: c for m, c in r.items() if c})


def build_equations(G, P, p):
    """E_1..E_12 as MPoly in the 13 variables a1..a4, b0..b4, c1..c4 (gauge a_0 = 0 imposed; the beta gauge is left
    to the caller); variables indexed as VARS; s, t handled as extra variables 13, 14 then split."""
    n = 15
    x, y = P
    V = lambda i: MPoly.var(n, p, i)  # noqa: E731
    s, t = V(13), V(14)
    xs = []
    for i in range(5):
        ai = MPoly.const(n, p, 0) if i == 0 else V(i - 1)
        xs.append(s * s * x[i] + ai * s * t + V(4 + i) * t * t)
    yy = s.pow(4) * y + V(9) * s.pow(3) * t + V(10) * s * s * t * t + V(11) * s * t.pow(3) + V(12) * t.pow(4)
    GG = MPoly(n, p)
    xpow = [[xs[i].pow(k) for k in range(7)] for i in range(5)]
    ypow = [yy.pow(k) for k in range(4)]
    for m, c in G.items():
        term = MPoly.const(n, p, c)
        for i in range(5):
            if m[i]:
                term = term * xpow[i][m[i]]
        if m[5]:
            term = term * ypow[m[5]]
        GG = GG + term
    eqs = {}
    for m, c in GG.t.items():
        k = m[14]
        assert m[13] + k == 12
        eqs.setdefault(k, {})[m[:13]] = c
    E = [MPoly(13, p, eqs.get(k, {})) for k in range(13)]
    return E


def facecheck(p=251, seed=1):
    import numpy as np
    from hlib import rank_mod
    F, l, lams, Q0 = load_F(p)
    G = G_from_F(F)
    rng = random.Random(seed)
    # a point of face 1: l = lam_1 = 0, y = -Q0rest/e5; x_0 != 0
    lc, fc = H.lin_coeffs(l), H.lin_coeffs(lams[0])
    A = np.array([lc[:5], fc[:5]], dtype=np.int64) % p
    from hlib import nullspace_right
    K = nullspace_right(A, p)                # 3 basis vectors of the face plane
    e5 = Q0[(0, 0, 0, 0, 0, 2)]
    Qr = {m: c for m, c in Q0.items() if m != (0, 0, 0, 0, 0, 2)}

    def yof(x):
        v = 0
        for m, c in Qr.items():
            t = c
            for i in range(5):
                if m[i]:
                    t = t * pow(x[i], m[i], p) % p
            v += t
        return (-v * pow(e5, p - 2, p)) % p
    while True:
        co = [rng.randrange(p) for _ in range(3)]
        x = [int(sum(co[j] * K[j][i] for j in range(3)) % p) for i in range(5)]
        if x[0]:
            break
    y = yof(x)
    assert eval_G(G, x, y, p) == 0
    # a conic in the face plane through x: x(s,t) = x s^2 + a s t + b t^2 with a, b in the plane, a_0 = 0
    while True:
        ca = [rng.randrange(p) for _ in range(3)]
        a = [int(sum(ca[j] * K[j][i] for j in range(3)) % p) for i in range(5)]
        if a[0] == 0 and any(a):
            break
        # adjust: make a_0 = 0 by adding a multiple of x (the reparametrisation alpha)
        if a[0]:
            lam_ = (-a[0] * pow(x[0], p - 2, p)) % p
            a = [(a[i] + lam_ * x[i]) % p for i in range(5)]
            if any(a):
                break
    cb = [rng.randrange(p) for _ in range(3)]
    b = [int(sum(cb[j] * K[j][i] for j in range(3)) % p) for i in range(5)]
    # y(s,t) = -Q0rest(x(s,t))/e5: a quartic in (s,t); its coefficients give c_1..c_4 (and P_y at s^4)
    n = 2
    s, t = MPoly.var(n, p, 0), MPoly.var(n, p, 1)
    xs = [s * s * x[i] + s * t * a[i] + t * t * b[i] for i in range(5)]
    Yq = MPoly(n, p)
    for m, c in Qr.items():
        term = MPoly.const(n, p, c)
        for i in range(5):
            if m[i]:
                term = term * xs[i].pow(m[i])
        Yq = Yq + term
    Yq = Yq * ((-pow(e5, p - 2, p)) % p)
    cs = [Yq.t.get((4 - k, k), 0) for k in range(5)]
    assert cs[0] == y
    vals = a[1:5] + b + cs[1:5]
    E = build_equations(G, (x, y), p)
    resid = [E[k].eval(vals) for k in range(13)]
    Jac = np.array([[E[k].diff(i).eval(vals) for i in range(13)] for k in range(1, 13)], dtype=np.int64) % p
    rk = int(rank_mod(Jac, p))
    # beta-gauge: the tangent direction of the scaling (a -> beta a, b -> beta^2 b, c_k -> beta^k c_k) lies in the kernel
    out = {"p": p, "point_on_face_1": [x, y], "residuals": resid, "all_zero": all(v == 0 for v in resid), "jacobian_rank_12x13": rk,
           "kernel_dim_13_unknowns": 13 - rk, "expected_kernel_dim": 4 + 1, "note": "4-dimensional family of face conics through the point plus the beta gauge direction"}
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "setup"
    p = int(sys.argv[2]) if len(sys.argv) > 2 else 251
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    if mode == "setup":
        setup(p, seed)
    elif mode == "facecheck":
        facecheck(p, seed)
    else:
        raise SystemExit(__doc__)
