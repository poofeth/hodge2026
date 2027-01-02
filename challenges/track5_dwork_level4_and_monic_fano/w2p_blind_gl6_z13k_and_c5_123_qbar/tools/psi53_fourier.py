#!/usr/bin/env python3
"""Exact Fourier form of 3125 F_{5/3} and the C_5 weight bookkeeping.

Coordinates. With zeta a primitive fifth root of unity and x_j = (1/5) sum_k zeta^{jk} u_k for
j = 0..4, the cyclic shift j -> j+1 acts by u_k -> zeta^k u_k and fixes x_5, so every C_5 isotypic
piece is spanned by monomials of a fixed weight sum_k k a_k modulo 5.

    3125 F = sum_{|a| = 6, weight 0} multinomial(a) u^a  +  3125 x_5^6  -  10 x_5 prod_{j=0}^4 L_j,
    L_j = sum_k zeta^{jk} u_k.

The product of the five linear forms has integer coefficients because the Galois group permutes the
factors, so the whole expression is integral. Variables are ordered (x_5, u_0, u_1, u_2, u_3, u_4)
with weights (0, 0, 1, 2, 3, 4).

This module is imported by the (1,2,3) and (2,2,3) tools and also runs standalone as a self check
against the numbers published by the previous wave.
"""
import itertools
import json
import sys
from fractions import Fraction

NV = 6          # x_5, u_0, u_1, u_2, u_3, u_4
WT = [0, 0, 1, 2, 3, 4]


def zmul(a, b):
    """Product in Z[zeta]/(1 + zeta + ... + zeta^4), elements as length 5 coefficient lists."""
    r = [0] * 9
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                r[i + j] += x * y
    for i in range(8, 4, -1):
        if r[i]:
            r[i - 5] += r[i]
            r[i] = 0
    out = r[:5]
    # reduce modulo 1 + zeta + zeta^2 + zeta^3 + zeta^4 by subtracting out[4] from every coordinate
    c = out[4]
    return [out[i] - c for i in range(5)]


def multinomial(a):
    from math import factorial
    n = factorial(sum(a))
    for x in a:
        n //= factorial(x)
    return n


def poly_mul(a, b):
    r = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(ma[i] + mb[i] for i in range(NV))
            r[m] = r.get(m, 0) + ca * cb
    return {m: c for m, c in r.items() if c}


def poly_add(a, b, s=1):
    r = dict(a)
    for m, c in b.items():
        r[m] = r.get(m, 0) + s * c
        if r[m] == 0:
            del r[m]
    return r


def weight(m):
    return sum(WT[i] * m[i] for i in range(NV)) % 5


def product_of_linear_forms():
    """prod_{j=0}^4 L_j as a polynomial in u_0..u_4 with integer coefficients."""
    cur = {tuple([0] * NV): [1, 0, 0, 0, 0]}
    for j in range(5):
        lin = {}
        for k in range(5):
            e = [0] * NV
            e[1 + k] = 1
            z = [0] * 5
            z[(j * k) % 5] = 1
            lin[tuple(e)] = z
        nxt = {}
        for ma, ca in cur.items():
            for mb, cb in lin.items():
                m = tuple(ma[i] + mb[i] for i in range(NV))
                t = zmul(ca, cb)
                prev = nxt.get(m, [0] * 5)
                nxt[m] = [prev[i] + t[i] for i in range(5)]
        cur = {m: c for m, c in nxt.items() if any(c)}
    out = {}
    for m, c in cur.items():
        assert c[1] == 0 and c[2] == 0 and c[3] == 0 and c[4] == 0, (m, c)
        if c[0]:
            out[m] = c[0]
    return out


def F3125():
    """3125 F_{5/3} in the Fourier coordinates, with integer coefficients."""
    out = {}
    for a in itertools.product(range(7), repeat=5):
        if sum(a) != 6:
            continue
        m = (0,) + a
        if weight(m) % 5:
            continue
        out[m] = out.get(m, 0) + multinomial(a)
    m = [0] * NV
    m[0] = 6
    out[tuple(m)] = out.get(tuple(m), 0) + 3125
    prod = product_of_linear_forms()
    x5 = {tuple([1] + [0] * 5): 1}
    out = poly_add(out, poly_mul(x5, prod), -10)
    return {m: c for m, c in out.items() if c}


def restrict_to_H(P):
    """Substitute u_0 = 5 v and x_5 = 3 v, the hyperplane 3 u_0 - 5 x_5 = 0 written with v = u_0 / 5.

    Returns a polynomial in (v, u_1, u_2, u_3, u_4) indexed the same way, with x_5 dropped and slot 1
    reused for v.
    """
    out = {}
    for m, c in P.items():
        coef = c * (3 ** m[0]) * (5 ** m[1])
        mm = (0, m[0] + m[1], m[2], m[3], m[4], m[5])
        out[mm] = out.get(mm, 0) + coef
    return {m: c for m, c in out.items() if c}


def restrict_vars(P, keep):
    """Set every variable outside keep to zero."""
    out = {}
    for m, c in P.items():
        if all(m[i] == 0 for i in range(NV) if i not in keep):
            out[m] = c
    return out


def pretty(P):
    names = ["x5", "v", "u1", "u2", "u3", "u4"]
    parts = []
    for m in sorted(P, reverse=True):
        t = str(P[m])
        for i in range(NV):
            if m[i] == 1:
                t += "*" + names[i]
            elif m[i] > 1:
                t += "*" + names[i] + "^" + str(m[i])
        parts.append(t)
    return " + ".join(parts)


def selfcheck():
    res = {}
    P = F3125()
    res["terms_of_3125F"] = len(P)
    res["all_weight_zero"] = all(weight(m) == 0 for m in P)
    # the published Fourier form of the quadric: -5 (e_2 - e_1^2) = 3 u_0^2 + u_1 u_4 + u_2 u_3
    # here only used as a consistency anchor through the (1,2,3) membership test below
    H = restrict_to_H(P)
    res["terms_of_3125F_on_H"] = len(H)
    v6 = tuple([0, 6, 0, 0, 0, 0])
    res["Phi_v6_coefficient"] = H.get(v6, 0)
    res["Phi_matches_2200000"] = H.get(v6, 0) == 2200000
    plane = restrict_vars(H, {1, 2, 3})
    res["plane_v_u1_u2"] = pretty(plane)
    expected = {(0, 6, 0, 0, 0, 0): 2200000, (0, 3, 1, 2, 0, 0): 3750,
                (0, 2, 3, 1, 0, 0): 2250, (0, 0, 2, 4, 0, 0): 15}
    res["plane_matches_published"] = plane == expected
    # the (1,2,3) witness: Q = 3 u_0^2 + u_1 u_4 + u_2 u_3 scaled to H, C from e_3 - lambda e_1^3
    return res, P, H


if __name__ == "__main__":
    r, _, _ = selfcheck()
    print(json.dumps(r, indent=1))
    ok = r["all_weight_zero"] and r["Phi_matches_2200000"] and r["plane_matches_published"]
    print("SELFCHECK_PASS", ok)
    sys.exit(0 if ok else 1)
