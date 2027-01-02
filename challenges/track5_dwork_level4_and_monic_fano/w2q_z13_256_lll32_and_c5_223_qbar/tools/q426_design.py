#!/usr/bin/env python3
"""Design a Q-rational surface network on a sextic fourfold F = G(x_0..x_3) + x_4^6 + x_5^6.

The family. Six quadrics u_0, ..., u_5 with u_4 = x_4^2, u_5 = x_5^2 and u_0, ..., u_3 in the first four
variables give F = sum_i u_i^3, so F = G(x_0..x_3) + x_4^6 + x_5^6 and the Jacobian ring of F is the
tensor product of the four variable Jacobian quotient with two truncated polynomial rings.

The surfaces. For a pairing of {0..5} into three pairs and cube roots w_l of unity,
    F = sum_l z_l q_l,   z_l = u_{i_l} + w_l u_{j_l},   q_l = u_{i_l}^2 - w_l u_{i_l} u_{j_l} + w_l^2 u_{j_l}^2,
so V(z_1, z_2, z_3) lies on X, and the same holds after any invertible change of basis of the three
generators with the inverse transpose applied to the cofactors. A generator of rank at most two that
factors over Q into two linear forms splits the complete intersection into components, and two
independent such generators give four (1,1,2) quadric surfaces defined over Q.

The design. Fix linear forms L, M, L2, M2 and integers a, a2 and put
    q   = L2^2 + M2^2 - 2 (L^2 + M^2),          q2 = (L^2 + M^2) - (L2^2 + M2^2),
    u_0 = -L^2  - a q,        u_1 = -M^2  - (1 - a) q,
    u_2 = -L2^2 - a2 q2,      u_3 = -M2^2 - (2 - a2) q2.
Then u_2 + u_3 = q and u_0 + u_1 = q2, and both q and q2 have rank four when L, M, L2, M2 are
independent, so no component below is a plane. In the pairing (0,4), (1,5), (2,3) the span of the three
generators contains
    (u_0 + x_4^2) + a q = x_4^2 - L^2    and   (u_1 + x_5^2) + (1 - a) q = x_5^2 - M^2,
and in the pairing (2,4), (3,5), (0,1) it contains
    (u_2 + x_4^2) + a2 q2 = x_4^2 - L2^2  and  (u_3 + x_5^2) + (2 - a2) q2 = x_5^2 - M2^2,
each of which factors over Q as a difference of two squares. Four pairings therefore carry four
Q-rational (1,1,2) quadric surfaces each, sixteen in total, and the fifteen pairings with all cube roots
equal to one carry a Q-rational (2,2,2) complete intersection each.
"""
import argparse
import itertools
import json
import os
import sys
from fractions import Fraction

NV = 6


def mons(d, nv=NV):
    out = []

    def rec(v, rem, cur):
        if v == nv - 1:
            out.append(tuple(cur + [rem]))
            return
        for e in range(rem, -1, -1):
            rec(v + 1, rem - e, cur + [e])
    rec(0, d, [])
    return out


MON = {d: mons(d) for d in range(0, 13)}
IDX = {d: {m: i for i, m in enumerate(MON[d])} for d in MON}


class Poly:
    """Dense homogeneous polynomial with integer coefficients."""

    __slots__ = ("d", "c")

    def __init__(self, d, c=None):
        self.d = d
        self.c = list(c) if c is not None else [0] * len(MON[d])

    def __add__(self, o):
        assert self.d == o.d
        return Poly(self.d, [a + b for a, b in zip(self.c, o.c)])

    def __sub__(self, o):
        assert self.d == o.d
        return Poly(self.d, [a - b for a, b in zip(self.c, o.c)])

    def __mul__(self, o):
        if isinstance(o, int):
            return Poly(self.d, [a * o for a in self.c])
        R = Poly(self.d + o.d)
        MA, MB, ID = MON[self.d], MON[o.d], IDX[self.d + o.d]
        for i, a in enumerate(self.c):
            if not a:
                continue
            ma = MA[i]
            for j, b in enumerate(o.c):
                if not b:
                    continue
                mb = MB[j]
                R.c[ID[tuple(ma[t] + mb[t] for t in range(NV))]] += a * b
        return R

    __rmul__ = __mul__

    def is_zero(self):
        return all(x == 0 for x in self.c)


def var(i):
    m = [0] * NV
    m[i] = 1
    p = Poly(1)
    p.c[IDX[1][tuple(m)]] = 1
    return p


def lin(coeffs):
    p = Poly(1)
    for i, a in enumerate(coeffs):
        if a:
            m = [0] * NV
            m[i] = 1
            p.c[IDX[1][tuple(m)]] = a
    return p


def sym_matrix(q):
    """The 6 x 6 symmetric matrix (doubled off diagonal) of a quadric."""
    A = [[0] * NV for _ in range(NV)]
    for i, a in enumerate(q.c):
        if not a:
            continue
        m = MON[2][i]
        idxs = [t for t in range(NV) for _ in range(m[t])]
        if idxs[0] == idxs[1]:
            A[idxs[0]][idxs[0]] = 2 * a
        else:
            A[idxs[0]][idxs[1]] = a
            A[idxs[1]][idxs[0]] = a
    return A


def mat_rank(A):
    from fractions import Fraction as Fr
    B = [[Fr(x) for x in row] for row in A]
    n = len(B)
    m = len(B[0])
    r = 0
    for c in range(m):
        p = None
        for i in range(r, n):
            if B[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        B[r], B[p] = B[p], B[r]
        pv = B[r][c]
        B[r] = [x / pv for x in B[r]]
        for i in range(n):
            if i != r and B[i][c] != 0:
                f = B[i][c]
                B[i] = [x - f * y for x, y in zip(B[i], B[r])]
        r += 1
    return r


def is_square(n):
    if n < 0:
        return None
    r = int(n ** 0.5)
    while r * r > n:
        r -= 1
    while (r + 1) * (r + 1) <= n:
        r += 1
    return r if r * r == n else None


def factor_diff_of_squares(A, B):
    """A^2 - B^2 factors as (A - B)(A + B) for linear forms A and B."""
    return (A - B, A + B)


def build(params):
    L = lin(params["L"] + [0, 0])
    M = lin(params["M"] + [0, 0])
    L2 = lin(params["L2"] + [0, 0])
    M2 = lin(params["M2"] + [0, 0])
    a = params["a"]
    a2 = params["a2"]
    x4 = var(4)
    x5 = var(5)
    LL = L * L
    MM = M * M
    L22 = L2 * L2
    M22 = M2 * M2
    q = L22 + M22 - (LL + MM) * 2
    q2 = (LL + MM) - (L22 + M22)
    u = [None] * 6
    u[0] = (LL * -1) - q * a
    u[1] = (MM * -1) - q * (1 - a)
    u[2] = (L22 * -1) - q2 * a2
    u[3] = (M22 * -1) - q2 * (2 - a2)
    u[4] = x4 * x4
    u[5] = x5 * x5
    assert (u[2] + u[3] - q).is_zero(), "u_2 + u_3 must be q"
    assert (u[0] + u[1] - q2).is_zero(), "u_0 + u_1 must be q2"
    F = Poly(6)
    for i in range(6):
        F = F + u[i] * u[i] * u[i]
    return u, F, {"L": L, "M": M, "L2": L2, "M2": M2, "q": q, "q2": q2, "a": a, "a2": a2,
                  "LL": LL, "MM": MM, "L22": L22, "M22": M22}


def pairings():
    out = []
    items = [0, 1, 2, 3, 4, 5]
    for j1 in range(1, 6):
        rest = [t for t in items[1:] if t != j1]
        for k in range(3):
            r2 = [t for t in rest[1:] if t != rest[1:][k]]
            out.append([(0, j1), (rest[0], rest[1:][k]), (r2[0], r2[1])])
    return out


def emit_surfaces(u, F, D):
    """The sixteen Q-rational (1,1,2) surfaces, plus the rational (2,2,2) complete intersections."""
    x4, x5 = var(4), var(5)
    surfaces = []

    def koszul(i, j):
        return u[i] * u[i] - u[i] * u[j] + u[j] * u[j]

    # the four designed pairings
    designs = [
        # (i paired with 4, j paired with 5, k, l), the two span coefficients, the two square roots
        (0, 1, 2, 3, D["a"], 1 - D["a"], D["L"], D["M"]),
        (1, 0, 2, 3, 1 - D["a"], D["a"], D["M"], D["L"]),
        (2, 3, 0, 1, D["a2"], 2 - D["a2"], D["L2"], D["M2"]),
        (3, 2, 0, 1, 2 - D["a2"], D["a2"], D["M2"], D["L2"]),
    ]
    for (i, j, k, l, c1, c2, Af, Bf) in designs:
        z1 = u[i] + u[4]
        z2 = u[j] + u[5]
        z3 = u[k] + u[l]
        q1 = koszul(i, 4)
        q2 = koszul(j, 5)
        q3 = koszul(k, l)
        assert (F - (z1 * q1 + z2 * q2 + z3 * q3)).is_zero(), "pairing identity"
        # g1 = z1 + c1 z3 = x_4^2 - Af^2, g2 = z2 + c2 z3 = x_5^2 - Bf^2, g3 = z3
        g1 = z1 + z3 * c1
        g2 = z2 + z3 * c2
        g3 = z3
        assert (g1 - (x4 * x4 - Af * Af)).is_zero(), "first split"
        assert (g2 - (x5 * x5 - Bf * Bf)).is_zero(), "second split"
        # the inverse transpose of C = [[1,0,c1],[0,1,c2],[0,0,1]] applied to (q1,q2,q3)
        h1 = q1
        h2 = q2
        h3 = q3 - q1 * c1 - q2 * c2
        assert (F - (g1 * h1 + g2 * h2 + g3 * h3)).is_zero(), "changed basis identity"
        for s1 in (1, -1):
            for s2 in (1, -1):
                A1, A2 = factor_diff_of_squares(x4, Af * s1)
                B1, B2 = factor_diff_of_squares(x5, Bf * s2)
                assert (A1 * A2 - g1).is_zero() and (B1 * B2 - g2).is_zero()
                S = {"tag": "d%d%d_%d%d" % (i, j, 0 if s1 > 0 else 1, 0 if s2 > 0 else 1),
                     "type": "112", "rational": True,
                     "g": [A1, B1, g3], "h": [A2 * h1, B2 * h2, h3],
                     "degs": [1, 1, 2]}
                assert (F - sum((S["g"][t] * S["h"][t] for t in range(1, 3)), S["g"][0] * S["h"][0])).is_zero()
                surfaces.append(S)
    # the fifteen rational (2,2,2) complete intersections, one per pairing with all cube roots one
    for pr in pairings():
        z = [u[pr[t][0]] + u[pr[t][1]] for t in range(3)]
        qc = [koszul(pr[t][0], pr[t][1]) for t in range(3)]
        assert (F - (z[0] * qc[0] + z[1] * qc[1] + z[2] * qc[2])).is_zero()
        surfaces.append({"tag": "c" + "".join("%d%d" % p for p in pr), "type": "222", "rational": True,
                         "g": z, "h": qc, "degs": [2, 2, 2]})
    return surfaces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", default="1,0,0,0")
    ap.add_argument("--M", default="0,1,0,0")
    ap.add_argument("--L2", default="0,0,1,0")
    ap.add_argument("--M2", default="0,0,0,1")
    ap.add_argument("--a", type=int, default=1)
    ap.add_argument("--a2", type=int, default=2)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    params = {"L": [int(x) for x in args.L.split(",")], "M": [int(x) for x in args.M.split(",")],
              "L2": [int(x) for x in args.L2.split(",")], "M2": [int(x) for x in args.M2.split(",")],
              "a": args.a, "a2": args.a2}
    u, F, D = build(params)
    surf = emit_surfaces(u, F, D)
    for s in surf:
        assert all(p.d == d for p, d in zip(s["g"], s["degs"]))
        assert all(p.d == 6 - d for p, d in zip(s["h"], s["degs"]))
    out = {"params": params,
           "u": [x.c for x in u],
           "q2_rank": mat_rank(sym_matrix(D["q2"])),
           "F": F.c,
           "q_rank": mat_rank(sym_matrix(D["q"])),
           "u_ranks": [mat_rank(sym_matrix(x)) for x in u],
           "surfaces": [{"tag": s["tag"], "type": s["type"], "rational": s["rational"], "degs": s["degs"]}
                        for s in surf],
           "nsurf": len(surf),
           "degflat": [d for s in surf for d in s["degs"]],
           "gflat": [c for s in surf for p in s["g"] for c in p.c],
           "hflat": [c for s in surf for p in s["h"] for c in p.c]}
    json.dump(out, open(args.out, "w"))
    print(json.dumps({"surfaces": len(surf), "q_rank": out["q_rank"], "q2_rank": out["q2_rank"],
                      "u_ranks": out["u_ranks"],
                      "types": {t: sum(1 for s in surf if s["type"] == t) for t in ("112", "122", "222")},
                      "F_terms": sum(1 for x in F.c if x)}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
