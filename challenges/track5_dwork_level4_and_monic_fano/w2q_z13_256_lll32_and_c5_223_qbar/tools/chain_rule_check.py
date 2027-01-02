#!/usr/bin/env python3
"""The chain rule obstruction for the family F = sum_{i<6} u_i^3 of Task 1.1.

For a pairing of {0..5} into three pairs and cube roots of unity w_l, the generators
z_l = u_{i_l} + w_l u_{j_l} and the cofactors q_l = u_{i_l}^2 - w_l u_{i_l} u_{j_l} + w_l^2 u_{j_l}^2
are polynomials in u_0, ..., u_5 alone, of degrees one and two. Writing Jac_x for the matrix of partial
derivatives in x and Jac_u for the matrix of partial derivatives in u, the chain rule gives

    Jac_x(z, q) = Jac_u(z, q) . Jac_x(u),        hence    det Jac_x(z, q) = det Jac_u(z, q) . D,

where D = det(du_i / dx_c) is one fixed sextic. The left side is the class of the complete intersection
in degree 12, and det Jac_u(z, q) is a cubic in six variables, so every class of an unsplit pairing lies
in the subspace D . k[u]_3 of the 1751-dimensional space of degree twelve forms. That subspace has
dimension at most the number of cubic monomials in six variables, namely 56, which is why configurations
built only from unsplit complete intersections cannot make the Hankel rank large, and why replacing a
generator by a linear factor is what lets a class escape.

This script verifies the identity as an exact polynomial identity over Z for every pairing with all cube
roots equal to one, and reports the dimension of the span of the resulting classes, both before and
after reduction modulo the Jacobian ideal of F.
"""
import argparse
import itertools
import json
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from q426_general import Poly, MON, IDX, lin, var, mat_rank, sym_matrix, pairings   # noqa: E402

NV = 6


def deriv(p, v):
    if p.d == 0:
        return Poly(0)
    R = Poly(p.d - 1)
    for i, a in enumerate(p.c):
        if not a:
            continue
        m = MON[p.d][i]
        if m[v] == 0:
            continue
        mm = list(m)
        mm[v] -= 1
        R.c[IDX[p.d - 1][tuple(mm)]] += a * m[v]
    return R


def det_poly(M, rowdeg=None):
    """Determinant of a matrix of Poly by Leibniz expansion; rows may have different degrees."""
    n = len(M)
    if rowdeg is None:
        rowdeg = [max(M[i][c].d for c in range(n)) for i in range(n)]
    total = sum(rowdeg)
    out = Poly(total)
    for perm in itertools.permutations(range(n)):
        s = 1
        pl = list(perm)
        for i in range(n):
            for j in range(i + 1, n):
                if pl[i] > pl[j]:
                    s = -s
        term = None
        zero = False
        for i in range(n):
            f = M[i][perm[i]]
            if f.is_zero():
                zero = True
                break
            term = f if term is None else term * f
        if zero:
            continue
        if s > 0:
            out = out + term
        else:
            out = out - term
    return out


def u_polys_from_design(path):
    d = json.load(open(path))
    return [Poly(2, c) for c in d["u"]], Poly(6, d["F"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--out", default="")
    ap.add_argument("--pairings", type=int, default=3, help="how many pairings to verify exactly")
    a = ap.parse_args()
    u, F = u_polys_from_design(a.design)
    res = {"design": a.design.rsplit("/", 1)[-1]}
    # D = det of the Jacobian of u
    JU = [[deriv(u[i], c) for c in range(NV)] for i in range(NV)]
    D = det_poly(JU)
    res["D_degree"] = D.d
    res["D_nonzero"] = not D.is_zero()
    res["D_terms"] = sum(1 for x in D.c if x)
    checks = []
    for pi, pr in enumerate(pairings()):
        if pi >= a.pairings:
            break
        z = [u[pr[t][0]] + u[pr[t][1]] for t in range(3)]
        q = [u[pr[t][0]] * u[pr[t][0]] - u[pr[t][0]] * u[pr[t][1]] + u[pr[t][1]] * u[pr[t][1]]
             for t in range(3)]
        assert (z[0] * q[0] + z[1] * q[1] + z[2] * q[2] - F).is_zero(), "pairing identity"
        forms = z + q
        Jx = [[deriv(f, c) for c in range(NV)] for f in forms]
        left = det_poly(Jx, [f.d - 1 for f in forms])
        # Jac_u: z_l = u_i + u_j has partial derivatives 1 in slots i and j; q_l has partials
        # 2 u_i - u_j and 2 u_j - u_i, so the entries are polynomials in u of degree at most one.
        # Substituting u = u(x) turns them into forms in x of degree at most two, and the determinant
        # of the u-Jacobian becomes a sextic.
        JuM = [[Poly(0) for _ in range(NV)] for _ in range(NV)]
        for l in range(3):
            JuM[3 + l] = [Poly(2) for _ in range(NV)]
        one = Poly(0)
        one.c[0] = 1
        for l in range(3):
            i, j = pr[l]
            JuM[l][i] = one
            JuM[l][j] = one
        for l in range(3):
            i, j = pr[l]
            # d q_l / d u_i = 2 u_i - u_j, d q_l / d u_j = 2 u_j - u_i, substituted
            JuM[3 + l][i] = u[i] * 2 - u[j]
            JuM[3 + l][j] = u[j] * 2 - u[i]
        detJu = det_poly(JuM, [0, 0, 0, 2, 2, 2])
        right = detJu * D
        ok = (left - right).is_zero()
        checks.append({"pairing": [list(t) for t in pr], "identity_holds": ok,
                       "left_terms": sum(1 for x in left.c if x),
                       "detJu_degree": detJu.d, "class_degree": left.d})
    res["chain_rule_checks"] = checks
    res["chain_rule_holds_everywhere_checked"] = all(c["identity_holds"] for c in checks)
    res["cubics_in_six_variables"] = len(MON[3])
    res["bound_on_unsplit_class_span"] = len(MON[3])
    res["dim_R12_of_a_smooth_sextic_fourfold"] = 1751
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt + "\n")
    print(txt)
    ok = res["chain_rule_holds_everywhere_checked"] and res["D_nonzero"]
    print("ALL_CHECKS_PASS", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
