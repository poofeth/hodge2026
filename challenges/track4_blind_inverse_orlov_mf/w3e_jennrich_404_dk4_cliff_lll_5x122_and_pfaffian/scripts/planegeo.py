#!/usr/bin/env python3
"""planegeo.py: plane configurations in P^5 over F_p with many pairwise incidences.

Three constructions, all exact linear algebra over F_p.

1.  alpha planes.  Identify P^5 with the Pluecker space P(Lambda^2 F^4), so that the Klein quadric
    Q = G(2,4) is p01 p23 - p02 p13 + p03 p12 = 0.  A point v of P^3 gives the alpha plane
    A_v = { v ^ w }, the lines through v.  Two alpha planes A_v, A_w meet in exactly the point v ^ w,
    and three of them share a point only if v, w, u are collinear.  So s points of P^3 with no three
    collinear give s planes with all C(s, 2) incidences and no triple point, with no equation solved.

2.  ruling planes.  A plane Pi not inside Q meets Q in a conic, which is one ruling of a quadric
    surface S_Pi in P^3, and Pi meets A_v exactly when v lies on S_Pi, in the single point given by the
    line of the ruling through v.  Nine points of P^3 fix S by one linear solve, and when S is smooth
    and split over F_p each of its two rulings spans a plane of P^5 meeting all nine alpha planes.
    The two ruling planes of one S are disjoint.

3.  bilinear two node solves.  A plane meeting d given planes B_1..B_d: fix p1 on B_1, let p2 run over
    B_2 and p3 over B_3.  Meeting B_j for j >= 4 is det[p1; p2; p3; B_j] = 0, bilinear in (p2, p3), so
    for fixed p2 it is linear in p3 and p2 is admissible when the (d-3) x 3 coefficient matrix drops
    rank.  All p^2 + p + 1 points p2 of P^2(F_p) are tested at once, so d <= 7 is a finite scan.
"""
from __future__ import annotations

import itertools

import numpy as np

from hlib import det_mod, nullspace_right, rank_mod, row_space

P = 251
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def wedge(v, w, p=P):
    """Pluecker coordinates of v ^ w in the order 01, 02, 03, 12, 13, 23."""
    return np.array([(int(v[i]) * int(w[j]) - int(v[j]) * int(w[i])) % p for i, j in PAIRS],
                    dtype=np.int64)


def klein_form():
    """Symmetric Gram matrix of the Klein quadric p01 p23 - p02 p13 + p03 p12."""
    G = np.zeros((6, 6), dtype=np.int64)
    for a, b, s in ((0, 5, 1), (1, 4, -1), (2, 3, 1)):
        G[a, b] = G[b, a] = s
    return G


def alpha_plane(v, p=P):
    rows = [wedge(v, e, p) for e in np.eye(4, dtype=np.int64)]
    R = row_space(np.array(rows, dtype=np.int64), p)
    assert R.shape[0] == 3
    return R


def meet_dim(R1, R2, p=P):
    """Projective dimension + 1 of the intersection of two planes given by 3 x 6 row spaces."""
    return 6 - int(rank_mod(np.vstack([R1, R2]), p))


def quadric_through(points, p=P):
    """Symmetric 4 x 4 matrices A with v^T A v = 0 at every point, as a basis of solutions."""
    mons = [(i, j) for i in range(4) for j in range(i, 4)]
    rows = []
    for v in points:
        rows.append([(int(v[i]) * int(v[j])) % p for i, j in mons])
    K = nullspace_right(np.array(rows, dtype=np.int64) % p, p)
    out = []
    inv2 = pow(2, p - 2, p)
    for k in K:
        A = np.zeros((4, 4), dtype=np.int64)
        for c, (i, j) in zip(k, mons):
            if i == j:
                A[i, i] = int(c) % p
            else:
                A[i, j] = A[j, i] = int(c) * inv2 % p
        out.append(A)
    return out


def _sqrt(a, p=P):
    a %= p
    for r in range(p):
        if r * r % p == a:
            return r
    return None


def _qform(A, v, p=P):
    return int(v @ A @ v) % p


def _points_on_quadric(A, rng, p=P, want=6, tries=400):
    """F_p points of the quadric surface v^T A v = 0, from random secant lines."""
    pts = []
    for _ in range(tries):
        a = np.array([rng.randrange(p) for _ in range(4)], dtype=np.int64)
        b = np.array([rng.randrange(p) for _ in range(4)], dtype=np.int64)
        # q(a + t b) = q(a) + 2 t B(a, b) + t^2 q(b)
        qa, qb, bab = _qform(A, a), _qform(A, b), int(a @ A @ b) % p
        if qb == 0:
            continue
        disc = (bab * bab - qa * qb) % p
        r = _sqrt(disc, p)
        if r is None:
            continue
        inv = pow(qb, p - 2, p)
        for s in (r, (-r) % p):
            t = ((-bab + s) * inv) % p
            v = (a + t * b) % p
            if v.any():
                pts.append(v)
        if len(pts) >= want:
            break
    return pts


def _lines_through(A, x, rng, p=P):
    """The two lines of the split quadric through its point x, as pairs of spanning vectors."""
    # tangent plane T_x = { y : x^T A y = 0 }
    T = nullspace_right((A @ x % p).reshape(1, 4), p)          # 3 x 4, contains x
    for _ in range(60):
        c1 = np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64)
        c2 = np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64)
        a, b = (c1 @ T) % p, (c2 @ T) % p
        if rank_mod(np.vstack([x, a, b]), p) < 3:
            continue
        qa, qb, bab = _qform(A, a), _qform(A, b), int(a @ A @ b) % p
        if qb == 0:
            continue
        disc = (bab * bab - qa * qb) % p
        r = _sqrt(disc, p)
        if r is None or r == 0:
            return None
        inv = pow(qb, p - 2, p)
        ys = [((a + ((-bab + s) * inv % p) * b) % p) for s in (r, (-r) % p)]
        return [(x.copy(), y) for y in ys]
    return None


def _lines_meet(l1, l2, p=P):
    return int(det_mod(np.vstack([l1[0], l1[1], l2[0], l2[1]]) % p, p)) == 0


def ruling_planes(A, rng, p=P):
    """The two planes of P^5 spanned by the Pluecker points of the two rulings of a smooth split
    quadric surface, or None when the surface is singular or not split over F_p."""
    if det_mod(A % p, p) == 0:
        return None
    pts = _points_on_quadric(A, rng, p, want=8)
    if len(pts) < 4:
        return None
    fam = [[], []]
    first = _lines_through(A, pts[0], rng, p)
    if first is None:
        return None
    fam[0].append(first[0])
    fam[1].append(first[1])
    for x in pts[1:]:
        ls = _lines_through(A, x, rng, p)
        if ls is None:
            return None
        for l in ls:
            # a line of the same ruling is skew to the reference line of that ruling
            if not _lines_meet(l, fam[0][0], p) and not any(
                    rank_mod(np.vstack([l[0], l[1], m[0], m[1]]), p) == 2 for m in fam[0]):
                fam[0].append(l)
            elif not _lines_meet(l, fam[1][0], p) and not any(
                    rank_mod(np.vstack([l[0], l[1], m[0], m[1]]), p) == 2 for m in fam[1]):
                fam[1].append(l)
        if len(fam[0]) >= 3 and len(fam[1]) >= 3:
            break
    out = []
    for f in fam:
        if len(f) < 3:
            return None
        R = row_space(np.array([wedge(l[0], l[1], p) for l in f], dtype=np.int64), p)
        if R.shape[0] != 3:
            return None
        out.append(R)
    return out


# ---------------------------------------------------------------------------------------
# bilinear two node determinantal solve
# ---------------------------------------------------------------------------------------
_P2 = None


def p2_points(p=P):
    """All points of P^2(F_p), normalized, as a (p^2 + p + 1) x 3 array."""
    global _P2
    if _P2 is not None and _P2[0] == p:
        return _P2[1]
    pts = [(1, a, b) for a in range(p) for b in range(p)]
    pts += [(0, 1, b) for b in range(p)] + [(0, 0, 1)]
    _P2 = (p, np.array(pts, dtype=np.int64))
    return _P2[1]


def _det4_rows(rows, p=P):
    return int(det_mod(np.array(rows, dtype=np.int64) % p, p))


def plane_meeting(Rs, rng, p=P, tries=30):
    """A plane meeting each of the given planes (3 x 6 row spaces) in a point, d = len(Rs) <= 7.

    Returns (R, nodes) with nodes[j] a point of the new plane on Rs[j], or (None, None).
    """
    d = len(Rs)
    if d == 8:
        return plane_meeting8(Rs, rng, p)
    if d > 8:
        raise ValueError("plane_meeting handles at most 8 prescribed planes")

    def pick(R):
        while True:
            c = np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64)
            v = (c @ R) % p
            if v.any():
                return v

    if d <= 3:
        pts = [pick(R) for R in Rs]
        while len(pts) < 3:
            pts.append(np.array([rng.randrange(p) for _ in range(6)], dtype=np.int64))
        R = row_space(np.array(pts, dtype=np.int64), p)
        return (R, pts[:d]) if R.shape[0] == 3 else (None, None)
    allp = p2_points(p)
    for _ in range(tries):
        p1 = pick(Rs[0])
        B2, B3 = Rs[1], Rs[2]
        # coefficient tensor: M_j[s, t] = det[p1; B2[s]; B3[t]; B_j], so the condition for plane j
        # is sum_{s,t} a_s b_t M_j[s, t] = 0 with p2 = a B2, p3 = b B3
        Ms = []
        for j in range(3, d):
            Bj = Rs[j]
            M = np.zeros((3, 3), dtype=np.int64)
            for s in range(3):
                for t in range(3):
                    M[s, t] = _det4_rows([p1, B2[s], B3[t], Bj[0], Bj[1], Bj[2]], p)
            Ms.append(M)
        if d - 3 <= 2:
            a = np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64)
            cands = [a]
        else:
            # rows of the (d - 3) x 3 matrix in b, for every a at once
            rows = np.stack([(allp @ M) % p for M in Ms], axis=1)       # N x (d-3) x 3
            ok = np.ones(len(allp), dtype=bool)
            for trip in itertools.combinations(range(d - 3), 3):
                sub = rows[:, list(trip), :]
                det = (sub[:, 0, 0] * (sub[:, 1, 1] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 1])
                       - sub[:, 0, 1] * (sub[:, 1, 0] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 0])
                       + sub[:, 0, 2] * (sub[:, 1, 0] * sub[:, 2, 1] - sub[:, 1, 1] * sub[:, 2, 0])) % p
                ok &= det == 0
            idx = np.nonzero(ok)[0]
            if idx.size == 0:
                continue
            cands = [allp[i] for i in rng.sample(list(idx), min(len(idx), 12))]
        for a in cands:
            L = np.array([(a @ M) % p for M in Ms], dtype=np.int64) % p
            K = nullspace_right(L, p) if L.size else np.eye(3, dtype=np.int64)
            if K.shape[0] == 0:
                continue
            b = K[rng.randrange(K.shape[0])] if K.shape[0] > 1 else K[0]
            p2, p3 = (a @ B2) % p, (b @ B3) % p
            if not p2.any() or not p3.any():
                continue
            R = row_space(np.array([p1, p2, p3], dtype=np.int64), p)
            if R.shape[0] != 3:
                continue
            if all(meet_dim(R, Rj, p) == 1 for Rj in Rs):
                nodes = [p1, p2, p3] + [nullspace_point(R, Rj, p) for Rj in Rs[3:]]
                return R, nodes
    return None, None


def nullspace_point(R1, R2, p=P):
    """The intersection point of two planes meeting in a point."""
    K = nullspace_right(np.vstack([R1, (-R2) % p]).T % p, p)    # [x, y] with x R1 = y R2
    x = K[0][:3]
    return (x @ R1) % p


# ---------------------------------------------------------------------------------------
# incidence bookkeeping and the common degree 6 system
# ---------------------------------------------------------------------------------------
def incidence_graph(Rs, p=P):
    """Pairwise intersection dimensions, the node points, and the triple point test."""
    k = len(Rs)
    inter, nodes = {}, {}
    for a in range(k):
        for b in range(a + 1, k):
            dmt = meet_dim(Rs[a], Rs[b], p)
            if dmt:
                inter[(a, b)] = dmt
                if dmt == 1:
                    q = nullspace_point(Rs[a], Rs[b], p)
                    nodes[(a, b)] = q
    # a point lies on a third plane when it is in that plane's row space
    triple = []
    for (a, b), q in nodes.items():
        for c in range(k):
            if c in (a, b):
                continue
            if rank_mod(np.vstack([Rs[c], q.reshape(1, -1)]), p) == 3:
                triple.append((a, b, c))
    return inter, nodes, triple


def _grid28():
    return [(i, j, 1) for i in range(7) for j in range(7 - i)]


def restriction_rows(R, p=P):
    """28 x 462 matrix of f -> (f at 28 unisolvent points of the plane), kernel = I_{Z,6}."""
    from hlib import monomials
    mons = np.array(monomials(6), dtype=np.int64)                # 462 x 6
    pts = (np.array(_grid28(), dtype=np.int64) @ R) % p          # 28 x 6
    out = np.ones((28, len(mons)), dtype=np.int64)
    for v in range(6):
        pw = np.ones((28, 7), dtype=np.int64)
        for e in range(1, 7):
            pw[:, e] = (pw[:, e - 1] * pts[:, v]) % p
        out = (out * pw[:, mons[:, v]]) % p
    return out


def common_sextics(Rs, p=P):
    """Basis (rows) of C_6 = sextics containing every plane, and the codimension."""
    M = np.vstack([restriction_rows(R, p) for R in Rs]) % p
    C = nullspace_right(M, p)
    return C, 462 - C.shape[0]


def plane_forms(R, p=P):
    """Three linear forms cutting the plane with row space R, as sparse polynomials."""
    from hlib import linform
    L = nullspace_right(R, p)
    return [linform([int(x) for x in r], p) for r in L]


def plane_meeting8(Rs, rng, p=P, lines=6):
    """A plane meeting 8 given planes.  Five conditions on (p1, p2, p3) in (P^2)^3 cut a curve, so p1
    runs over every point of a random line of B_1 (p + 1 values), p2 over all of P^2(F_p), and p3 is
    the kernel of the 5 x 3 coefficient matrix, admissible when all ten of its 3 x 3 minors vanish.
    Every candidate is checked to span a plane meeting all eight planes in single points, which
    rejects the dependent triples on which every determinant vanishes trivially."""
    assert len(Rs) == 8
    allp = p2_points(p)
    B1, B2, B3 = Rs[0], Rs[1], Rs[2]
    trips = list(itertools.combinations(range(5), 3))
    for _ in range(lines):
        u = (np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64) @ B1) % p
        w = (np.array([rng.randrange(p) for _ in range(3)], dtype=np.int64) @ B1) % p
        if rank_mod(np.vstack([u, w]), p) < 2:
            continue
        Mu, Mw = [], []
        for j in range(3, 8):
            for base, out in ((u, Mu), (w, Mw)):
                M = np.zeros((3, 3), dtype=np.int64)
                for s_ in range(3):
                    for t_ in range(3):
                        M[s_, t_] = _det4_rows([base, B2[s_], B3[t_]] + list(Rs[j]), p)
                out.append(M)
        Mu, Mw = np.array(Mu), np.array(Mw)
        for tpar in range(p + 1):
            if tpar == p:
                p1, Ms = w, Mw
            else:
                p1, Ms = (u + tpar * w) % p, (Mu + tpar * Mw) % p
            rows = np.stack([(allp @ M) % p for M in Ms], axis=1)       # N x 5 x 3
            ok = np.ones(len(allp), dtype=bool)
            for trip in trips:
                sub = rows[:, list(trip), :]
                det = (sub[:, 0, 0] * ((sub[:, 1, 1] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 1]) % p)
                       - sub[:, 0, 1] * ((sub[:, 1, 0] * sub[:, 2, 2] - sub[:, 1, 2] * sub[:, 2, 0]) % p)
                       + sub[:, 0, 2] * ((sub[:, 1, 0] * sub[:, 2, 1] - sub[:, 1, 1] * sub[:, 2, 0]) % p)) % p
                ok &= det == 0
                if not ok.any():
                    break
            for i in np.nonzero(ok)[0]:
                a = allp[i]
                L = np.array([(a @ M) % p for M in Ms], dtype=np.int64) % p
                K = nullspace_right(L, p)
                if K.shape[0] == 0:
                    continue
                b = K[0]
                p2, p3 = (a @ B2) % p, (b @ B3) % p
                R = row_space(np.array([p1, p2, p3], dtype=np.int64), p)
                if R.shape[0] != 3:
                    continue
                if all(meet_dim(R, Rj, p) == 1 for Rj in Rs):
                    return R, [p1, p2, p3] + [nullspace_point(R, Rj, p) for Rj in Rs[3:]]
    return None, None
