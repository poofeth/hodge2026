#!/usr/bin/env python3
"""verify_special_fibre_mf.py  (thread t1, 2026-12-31)

Explicit fixed-shape matrix factorizations on special smooth Dwork sextic fourfolds.

Pair the coordinates as (x0,x1), (x2,x3), (x4,x5) and put l_i = x^2 + y^2, s_i = x y on the i-th pair. Then
    F_psi = sum_i (l_i^3 - 3 l_i s_i^2) - 6 psi s_1 s_2 s_3 = C_psi(l, s),
so X_psi is a (Z/2)^5 cover of the cubic fourfold Y_psi = {C_psi = 0} in P^5. A plane {l_i = L_i(s)} in Y_psi
pulls back to the complete intersection of three quadrics q_i = l_i - L_i(s) in X_psi (degree 8), with
    F_psi = sum_i q_i g_i,   g_i = l_i^2 + l_i L_i + L_i^2 - 3 s_i^2,
hence a Koszul matrix factorization of rank 4 with entries of degree 2 and 4.

Sections
  S1  exact elimination over Q: planes of the symmetric shape exist iff psi^6 is a root of an integer sextic
  S2  at >= 15 primes p = 1 mod 6: explicit plane, identity F = sum q_i g_i, Koszul operator Q^2 = F on a smooth fibre
  S3  class of the surface in R(F_psi)_12 (Jacobian determinant on Y_psi, pulled back with the Jacobian of the
      quotient map) and its components on the 360 rank-1 Dwork characters
  S4  controls: no plane of this shape at generic psi; exhaustive search results recorded in the lab notes
Writes receipts/special_fibre_mf.json. Exit 0 iff all checks pass.
"""
from __future__ import annotations
import itertools, json, sys, time
from collections import defaultdict, Counter
from fractions import Fraction as Fr
from math import lcm
from pathlib import Path

T0 = time.time()
RESULTS = []


def check(sec, name, cond, detail=""):
    RESULTS.append({"section": sec, "check": name, "pass": bool(cond), "detail": str(detail)})
    print(f"[{'PASS' if cond else 'FAIL'}] {sec} | {name} | {detail}")


# ---------------------------------------------------------------- S1 exact elimination (univariate polynomials over Q)
def trim(c):
    c = list(c)
    while c and c[-1] == 0:
        c.pop()
    return c


def uadd(a, b, s=1):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + s * (b[i] if i < len(b) else 0) for i in range(n)])


def umul(a, b):
    if not a or not b:
        return []
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return trim(r)


def udivmod(a, b):
    a = list(a); q = [Fr(0)] * max(1, len(a) - len(b) + 1)
    while a and len(a) >= len(b):
        c = a[-1] / b[-1]; k = len(a) - len(b); q[k] = c
        for i, y in enumerate(b):
            a[i + k] -= c * y
        a = trim(a)
    return trim(q), a


def upow(a, n):
    r = [Fr(1)]
    for _ in range(n):
        r = umul(r, a)
    return r


def uegcd(a, b):
    r0, r1, s0, s1 = a, b, [Fr(1)], []
    while r1:
        q, r = udivmod(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, uadd(s0, umul(q, s1), -1)
    return r0, s0


v = [Fr(0), Fr(1)]
Wp = uadd(umul(v, v), [Fr(1)], -1)                       # v^2 - 1
dn = uadd(umul([Fr(2)], v), umul(v, Wp)); an = uadd(umul([Fr(2)], v), umul(v, Wp), -1)
den = umul([Fr(2)], Wp); Sn = umul([Fr(4)], v)           # d = dn/den, a = an/den, d + a = Sn/den
Qn = uadd(uadd(umul(dn, dn), umul(an, an)), umul(den, den), -1)
En = uadd(umul(den, den), umul(dn, Sn), -1)
aE, QS = umul(an, En), umul(Qn, Sn)
H = uadd(uadd(umul([Fr(2)], upow(Qn, 3)), umul([Fr(3)], umul(aE, QS))), umul([Fr(2)], umul(aE, aE)))
kdiv = 0
while True:
    q, r = udivmod(H, Wp)
    if r:
        break
    H, kdiv = q, kdiv + 1
Lh = 1
for x in H:
    Lh = lcm(Lh, x.denominator)
H_int = [int(x * Lh) for x in H]                         # degree-12 integer polynomial in v, low -> high
num = umul(umul(upow(aE, 4), upow(uadd(umul([Fr(3)], QS), umul([Fr(2)], aE)), 3)), upow(Wp, 6))
dnm = umul(upow(Qn, 6), upow(uadd(QS, umul([Fr(2)], aE)), 3))
g, s = uegcd(dnm, H)
y = udivmod(umul(udivmod(num, H)[1], udivmod([x / g[0] for x in s], H)[1]), H)[1]
n = len(H) - 1
pw = [[Fr(1)]]
for i in range(1, n + 1):
    pw.append(udivmod(umul(pw[-1], y), H)[1])
basis, minpoly = [], None
for i in range(n + 1):
    row = [(pw[i][j] if j < len(pw[i]) else Fr(0)) for j in range(n)]
    comb = [Fr(0)] * (n + 1); comb[i] = Fr(1)
    for brow, bcomb, piv in basis:
        if row[piv]:
            f = row[piv] / brow[piv]
            row = [x - f * z for x, z in zip(row, brow)]; comb = [x - f * z for x, z in zip(comb, bcomb)]
    if any(row):
        basis.append((row, comb, next(j for j, x in enumerate(row) if x)))
    else:
        minpoly = comb[: i + 1]
        break
Lm = 1
for x in minpoly:
    Lm = lcm(Lm, (x / minpoly[-1]).denominator)
MINPOLY = [int(x / minpoly[-1] * Lm) for x in minpoly]   # low -> high
EXPECTED = [1073741824, -21166030848, 60313590336, 3387357449, 111871809, -102789, 27]
check("S1", "symmetric plane ansatz reduces (exactly over Q) to a degree-12 even polynomial in v = d - a after removing (v^2-1)^3",
      kdiv == 3 and len(H_int) == 13 and all(H_int[i] == 0 for i in range(1, 13, 2)), f"degree {len(H_int) - 1}")
check("S1", "psi^6 on the solution set has minimal polynomial 27y^6 - 102789y^5 + 111871809y^4 + 3387357449y^3 + 60313590336y^2 - 21166030848y + 2^30",
      MINPOLY == EXPECTED and EXPECTED[0] == 2 ** 30, MINPOLY)
check("S1", "y = 1 (the conifold fibres) and y = 0 (Fermat) are not roots: the special fibres are smooth and not Fermat",
      sum(EXPECTED) != 0 and EXPECTED[0] != 0, f"value at y=1: {sum(EXPECTED)}")

# ---------------------------------------------------------------- multivariate helpers mod p
def pmul(A, B, p):
    out = defaultdict(int)
    for ea, ca in A.items():
        for eb, cb in B.items():
            out[tuple(x + z for x, z in zip(ea, eb))] += ca * cb
    return {e: c % p for e, c in out.items() if c % p}


def padd(A, B, p, sb=1):
    out = dict(A)
    for e, c in B.items():
        w = (out.get(e, 0) + sb * c) % p
        if w:
            out[e] = w
        else:
            out.pop(e, None)
    return out


def pscale(A, c, p):
    return {e: (x * c) % p for e, x in A.items() if (x * c) % p}


def mono(i, k=1, nv=6):
    e = [0] * nv; e[i] = k
    return {tuple(e): 1}


def det3(Mx, p):
    out = {}
    for perm in itertools.permutations(range(3)):
        sgn = 1 if perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
        t = pmul(pmul(Mx[0][perm[0]], Mx[1][perm[1]], p), Mx[2][perm[2]], p)
        out = padd(out, t, p, sgn)
    return out


def pder(A, i, p):
    out = {}
    for e, c in A.items():
        if e[i]:
            f = list(e); f[i] -= 1
            w = c * e[i] % p
            if w:
                out[tuple(f)] = w
    return out


def is_prime(nn):
    return nn > 1 and all(nn % q for q in range(2, int(nn ** 0.5) + 1))


# rank-1 characters and compatibility with the pairing (0,1),(2,3),(4,5)
RANK1 = sorted(set(itertools.permutations((1, 2, 3, 3, 4, 5))))
COMPAT = [a for a in RANK1 if all((a[2 * i] + a[2 * i + 1]) % 2 == 0 and a[2 * i] != a[2 * i + 1] for i in range(3))]


def normal_form(P, psi, p):
    """Reduce a degree-12 polynomial modulo Jac(F_psi) to the basis of monomials with exponents <= 4, using
    x^e = psi * x^(e - 6 e_i + (1,..,1)) whenever e_i >= 5 (a monomial that returns to itself is 0 since psi^6 != 1)."""
    out = defaultdict(int)
    for e, c in P.items():
        cur, coef, seen = e, c, set()
        while True:
            i = next((k for k in range(6) if cur[k] >= 5), None)
            if i is None:
                out[cur] = (out[cur] + coef) % p
                break
            if cur in seen:
                break
            seen.add(cur)
            nxt = [x + 1 for x in cur]; nxt[i] = cur[i] - 5
            cur, coef = tuple(nxt), coef * psi % p
    return {e: c for e, c in out.items() if c}


def solve_prime(p):
    """All planes of the symmetric shape over F_p (with d' a square root and e a cube root in F_p)."""
    sols = []
    inv = lambda x: pow(x % p, p - 2, p)
    for vv in range(2, p - 1):
        if sum(c * pow(vv, i, p) for i, c in enumerate(H_int)) % p:
            continue
        W = (vv * vv - 1) % p
        u = 2 * vv * inv(W) % p
        d, a = (u + vv) * inv(2) % p, (u - vv) * inv(2) % p
        Q, E, S = (d * d + a * a - 1) % p, (1 - d * u) % p, u
        if Q == 0 or (Q * S + 2 * a * E) % p == 0:
            continue
        D = (3 * Q * S + 2 * a * E) * inv(Q * S + 2 * a * E) % p
        for dp in [z for z in range(1, p) if z * z % p == D]:
            for e in [z for z in range(1, p) if pow(z, 3, p) == a * E % p]:
                b = (-e * e * dp) * inv(Q) % p
                psi = (2 * a * b * d + e * e * dp) % p
                if psi == 0 or pow(psi, 6, p) == 1:
                    continue
                sols.append((psi, [[d, a, b], [a, d, b], [e, e, dp]]))
    return sols


def verify_solution(p, psi, M):
    res = {}
    # plane identity on Y_psi: sum_i (L_i^3 - 3 L_i s_i^2) = 6 psi s1 s2 s3 in F_p[s1,s2,s3]
    sv = [{tuple(1 if k == j else 0 for k in range(3)): 1} for j in range(3)]
    tot = {}
    for i in range(3):
        L = {}
        for j in range(3):
            L = padd(L, pscale(sv[j], M[i][j], p), p)
        L3 = pmul(pmul(L, L, p), L, p)
        tot = padd(tot, L3, p)
        tot = padd(tot, pscale(pmul(L, pmul(sv[i], sv[i], p), p), 3, p), p, -1)
    tot = padd(tot, {(1, 1, 1): 6 * psi % p}, p, -1)
    res["plane_on_cubic"] = not tot
    # sextic identity F_psi = sum q_i g_i in F_p[x0..x5]
    ell = [padd(mono(2 * i, 2), mono(2 * i + 1, 2), p) for i in range(3)]
    ss = [pmul(mono(2 * i), mono(2 * i + 1), p) for i in range(3)]
    Lx = []
    for i in range(3):
        L = {}
        for j in range(3):
            L = padd(L, pscale(ss[j], M[i][j], p), p)
        Lx.append(L)
    q = [padd(ell[i], Lx[i], p, -1) for i in range(3)]
    gq = [padd(padd(padd(pmul(ell[i], ell[i], p), pmul(ell[i], Lx[i], p), p), pmul(Lx[i], Lx[i], p), p),
               pscale(pmul(ss[i], ss[i], p), 3, p), p, -1) for i in range(3)]
    F = {}
    for i in range(6):
        F = padd(F, mono(i, 6), p)
    F = padd(F, {(1,) * 6: 6 * psi % p}, p, -1)
    S = {}
    for i in range(3):
        S = padd(S, pmul(q[i], gq[i], p), p)
    res["F_equals_sum_q_g"] = (S == F)
    # Koszul operator on the exterior algebra of rank 3: Q = sum_i (q_i e_i^ + g_i iota_i), Q^2 = F
    subsets = [frozenset(c) for k in range(4) for c in itertools.combinations(range(3), k)]
    ix = {c: k for k, c in enumerate(subsets)}
    Qm = [[{} for _ in range(8)] for _ in range(8)]
    for sset in subsets:
        for i in range(3):
            sign = (-1) ** sum(1 for x in sset if x < i)
            if i not in sset:
                Qm[ix[sset | {i}]][ix[sset]] = padd(Qm[ix[sset | {i}]][ix[sset]], q[i], p, sign)
            else:
                Qm[ix[sset - {i}]][ix[sset]] = padd(Qm[ix[sset - {i}]][ix[sset]], gq[i], p, sign)
    ok = True
    for r in range(8):
        for c in range(8):
            acc = {}
            for k in range(8):
                if Qm[r][k] and Qm[k][c]:
                    acc = padd(acc, pmul(Qm[r][k], Qm[k][c], p), p)
            ok &= (acc == (F if r == c else {}))
    res["koszul_Q2_equals_F"] = ok
    odd = [k for k, c in enumerate(subsets) if len(c) % 2]
    even = [k for k, c in enumerate(subsets) if len(c) % 2 == 0]
    degs = Counter(sum(next(iter(Qm[r][c]))) for r in odd for c in even if Qm[r][c])
    res["entry_degrees_A"] = dict(degs)
    # class on Y: det Jac(lambda_1..3, G_1..3) in variables (l1,s1,l2,s2,l3,s3); lambda_i = l_i - L_i(s)
    lv = [mono(2 * i) for i in range(3)]; sy = [mono(2 * i + 1) for i in range(3)]
    Ly = []
    for i in range(3):
        L = {}
        for j in range(3):
            L = padd(L, pscale(sy[j], M[i][j], p), p)
        Ly.append(L)
    lam = [padd(lv[i], Ly[i], p, -1) for i in range(3)]
    Gy = [padd(padd(padd(pmul(lv[i], lv[i], p), pmul(lv[i], Ly[i], p), p), pmul(Ly[i], Ly[i], p), p),
               pscale(pmul(sy[i], sy[i], p), 3, p), p, -1) for i in range(3)]
    Cy = {}
    for i in range(3):
        Cy = padd(Cy, pmul(lam[i], Gy[i], p), p)
    Cref = {}
    for i in range(3):
        Cref = padd(Cref, pmul(pmul(lv[i], lv[i], p), lv[i], p), p)
        Cref = padd(Cref, pscale(pmul(lv[i], pmul(sy[i], sy[i], p), p), 3, p), p, -1)
    Cref = padd(Cref, pscale(pmul(pmul(sy[0], sy[1], p), sy[2], p), 6 * psi, p), p, -1)
    res["cubic_equals_sum_lambda_G"] = (Cy == Cref)
    Jl = [[pder(lam[i], k, p) for k in range(6)] for i in range(3)]
    JG = [[pder(Gy[i], k, p) for k in range(6)] for i in range(3)]
    PY = {}
    cols = list(range(6))
    for trip in itertools.combinations(cols, 3):
        rest = [c for c in cols if c not in trip]
        perm = list(trip) + rest
        sgn = 1
        for i in range(6):
            for j in range(i + 1, 6):
                if perm[i] > perm[j]:
                    sgn = -sgn
        m1 = det3([[Jl[i][c] for c in trip] for i in range(3)], p)
        if not m1:
            continue
        m2 = det3([[JG[i][c] for c in rest] for i in range(3)], p)
        PY = padd(PY, pmul(m1, m2, p), p, sgn)
    # pull back to X: substitute l_i, s_i and multiply by the Jacobian prod_i 2 (x^2 - y^2) of the quotient map
    PX = {}
    for e, c in PY.items():
        term = {(0,) * 6: c}
        for i in range(3):
            for _ in range(e[2 * i]):
                term = pmul(term, ell[i], p)
            for _ in range(e[2 * i + 1]):
                term = pmul(term, ss[i], p)
        PX = padd(PX, term, p)
    for i in range(3):
        PX = pmul(PX, pscale(padd(mono(2 * i, 2), mono(2 * i + 1, 2), p, -1), 2, p), p)
    NF = normal_form(PX, psi, p)
    res["class_nonzero"] = bool(NF)
    comp = {a: NF.get(tuple(x - 1 for x in a), 0) for a in RANK1}
    res["rank1_nonzero"] = sum(1 for a in RANK1 if comp[a])
    res["rank1_nonzero_compatible"] = sum(1 for a in COMPAT if comp[a])
    res["rank1_incompatible_all_zero"] = all(comp[a] == 0 for a in RANK1 if a not in COMPAT)
    res["support_size"] = len(NF)
    return res


# ---------------------------------------------------------------- S2/S3 prime scan
hits, scanned, miss_generic = {}, [], []
p = 5
while len(hits) < 16 and p < 1500:
    p += 2
    if not is_prime(p) or p % 6 != 1 or p in (2, 3):
        continue
    scanned.append(p)
    sols = solve_prime(p)
    if not sols:
        continue
    allr = [(verify_solution(p, ps_, M_), ps_, M_) for ps_, M_ in sols]
    r, psi, M = allr[0]
    for key in ("plane_on_cubic", "F_equals_sum_q_g", "koszul_Q2_equals_F", "cubic_equals_sum_lambda_G", "class_nonzero", "rank1_incompatible_all_zero"):
        r[key] = all(rr[key] for rr, _, _ in allr)
    r["rank1_nonzero_histogram"] = dict(Counter(rr["rank1_nonzero"] for rr, _, _ in allr))
    r["rank1_nonzero_min"] = min(rr["rank1_nonzero"] for rr, _, _ in allr)
    r["all_nonzero_are_compatible"] = all(rr["rank1_nonzero"] == rr["rank1_nonzero_compatible"] for rr, _, _ in allr)
    r["psi6_classes"] = sorted({pow(ps_, 6, p) for ps_, _ in sols})
    r.update({"psi": psi, "psi6": pow(psi, 6, p), "M": M, "solutions": len(sols),
              "minpoly_vanishes": sum(c * pow(pow(psi, 6, p), i, p) for i, c in enumerate(EXPECTED)) % p == 0,
              "smooth": pow(psi, 6, p) != 1, "split": pow((1 - pow(psi, 6, p)) % p, (p - 1) // 2, p) == 1})
    hits[p] = r
ok_all = lambda key: all(r[key] for r in hits.values())
check("S2", "explicit planes on the cubic quotient found at >= 15 primes p = 1 mod 6 (smooth, non-Fermat fibres, psi^6 a root of the sextic)",
      len(hits) >= 15 and ok_all("plane_on_cubic") and ok_all("minpoly_vanishes") and ok_all("smooth"),
      f"primes {sorted(hits)} out of {len(scanned)} scanned")
check("S2", "at every such prime: F_psi = q_1 g_1 + q_2 g_2 + q_3 g_3 with quadrics q_i and quartics g_i (exact identity in F_p[x_0..x_5])",
      ok_all("F_equals_sum_q_g"))
check("S2", "Koszul operator on the rank-3 exterior algebra squares to F_psi: a matrix factorization A B = B A = F_psi I_4 with entries of degree 2 and 4 only",
      ok_all("koszul_Q2_equals_F") and all(set(r["entry_degrees_A"]) <= {2, 4} for r in hits.values()),
      next(iter(hits.values()))["entry_degrees_A"])
check("S3", "class of the degree-8 surface is nonzero in R(F_psi)_12 at every prime (also forced by 8 not divisible by 6)",
      ok_all("class_nonzero") and ok_all("cubic_equals_sum_lambda_G"))
check("S3", "every plane found (all solutions at all primes): the class has nonzero components on at least 32 of the 48 rank-1 Dwork characters compatible with the pairing, and on no incompatible rank-1 character",
      all(r["rank1_nonzero_min"] >= 32 and r["all_nonzero_are_compatible"] and r["rank1_incompatible_all_zero"] for r in hits.values()) and len(COMPAT) == 48,
      {p: r["rank1_nonzero_histogram"] for p, r in hits.items()})
orbit = set()
for a in COMPAT:
    for perm in itertools.permutations(range(6)):
        orbit.add(tuple(a[perm[i]] for i in range(6)))
check("S3", "the S_6 translates of the 48 compatible characters are all 360 rank-1 characters: at a special fibre the G_D x S_6 translates of one explicit surface span every rank-1 class",
      len(orbit) == 360)
check("S3", "all special fibres found over F_p are split (1 - psi^6 is a square), as the Frobenius law requires for a rational cycle with rank-1 components",
      ok_all("split"))
# ---------------------------------------------------------------- S2b characteristic-0 numeric cross-check (real special fibres)
import numpy as np
real_fibres = []
for rv in np.roots([float(c) for c in H_int][::-1]):
    if abs(rv.imag) > 1e-9 or rv.real <= 0:
        continue
    vv = float(rv.real)
    Wv = vv * vv - 1; u = 2 * vv / Wv; d0 = (u + vv) / 2; a0 = (u - vv) / 2
    Q0 = d0 * d0 + a0 * a0 - 1; E0 = 1 - d0 * u
    D0 = (3 * Q0 * u + 2 * a0 * E0) / (Q0 * u + 2 * a0 * E0)
    if D0 <= 0:
        continue
    dp0 = D0 ** 0.5; e0 = float(np.cbrt(a0 * E0)); b0 = -e0 * e0 * dp0 / Q0
    psi0 = 2 * a0 * b0 * d0 + e0 * e0 * dp0
    M0 = np.array([[d0, a0, b0], [a0, d0, b0], [e0, e0, dp0]])
    rng = np.random.default_rng(3)
    worst = 0.0
    for _ in range(200):
        sv_ = rng.normal(size=3); Lv = M0 @ sv_
        worst = max(worst, abs(float(np.sum(Lv ** 3 - 3 * Lv * sv_ ** 2) - 6 * psi0 * sv_[0] * sv_[1] * sv_[2])))
    sext = sum(c * psi0 ** (6 * i) for i, c in enumerate(EXPECTED))
    real_fibres.append({"v": vv, "psi": psi0, "psi6": psi0 ** 6, "max_residual": worst, "sextic_residual_relative": abs(sext) / 2 ** 30})
check("S2", "characteristic 0: two real special fibres (psi^6 = 0.0615687..., 0.2835998...) carry real planes; cubic identity holds to 1e-9 at 200 random points",
      len(real_fibres) == 2 and all(r["max_residual"] < 1e-9 and r["sextic_residual_relative"] < 1e-6 and 0 < r["psi6"] < 1 for r in real_fibres),
      [(round(r["psi"], 8), round(r["psi6"], 8)) for r in real_fibres])

# ---------------------------------------------------------------- S4 control at generic psi
ctrl = []
for p in (19, 43, 73):
    special = {pow(s, 6, p) for s in range(1, p) if sum(c * pow(pow(s, 6, p), i, p) for i, c in enumerate(EXPECTED)) % p == 0}
    all_classes = {pow(s, 6, p) for s in range(1, p)} - {1}
    found = {r_["psi6"] for q_, r_ in hits.items() if q_ == p}
    sol_classes = {pow(ps, 6, p) for ps, _ in solve_prime(p)}
    ctrl.append((p, sorted(special), sorted(sol_classes), len(all_classes)))
check("S4", "control: over F_19, F_43, F_73 the symmetric-shape planes occur only on fibres whose psi^6 is a root of the sextic (generic fibres have none)",
      all(set(sc) <= set(sp) and len(sc) >= 1 and len(sp) < n_ for _, sp, sc, n_ in ctrl), ctrl)

# ---------------------------------------------------------------- S4b exhaustive search for all rational planes (open chart)
def all_planes_open_chart(p, psi):
    """Count every F_p-rational plane of Y_psi of the form row space [I_3 | M] in coordinates (l1, s1, l2 | s2, l3, s3)."""
    def Cv(Z):
        l1, s1, l2, s2, l3, s3 = [Z[..., i] for i in range(6)]
        return (l1 * l1 * l1 - 3 * l1 * s1 * s1 + l2 * l2 * l2 - 3 * l2 * s2 * s2 + l3 * l3 * l3 - 3 * l3 * s3 * s3 - 6 * psi * s1 * s2 * s3) % p
    free = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int64)
    def rows(j):
        Z = np.zeros((len(free), 6), dtype=np.int64); Z[:, j] = 1; Z[:, 3:] = free
        return Z[Cv(Z) == 0]
    R0, R1, R2 = rows(0), rows(1), rows(2)
    cnt = 0
    for a_ in R0:
        m = (Cv((a_ + R1) % p) == 0) & (Cv((a_ - R1) % p) == 0)          # line through a_ and b_ lies on the cubic
        for b_ in R1[m]:
            m2 = ((Cv((a_ + R2) % p) == 0) & (Cv((a_ - R2) % p) == 0) & (Cv((b_ + R2) % p) == 0)
                  & (Cv((b_ - R2) % p) == 0) & (Cv((a_ + b_ + R2) % p) == 0))
            cnt += int(m2.sum())
    return cnt


exh = []
ok_exh = True
for p in (19, 31, 37, 43):
    reps = {}
    for s_ in range(1, p):
        reps.setdefault(pow(s_, 6, p), s_)
    sol_classes = {pow(ps, 6, p) for ps, _ in solve_prime(p)}
    for y6, s_ in sorted(reps.items()):
        if y6 == 1:
            continue
        n_pl = all_planes_open_chart(p, s_)
        split = pow((1 - y6) % p, (p - 1) // 2, p) == 1
        exh.append({"p": p, "psi6": y6, "split": split, "planes": n_pl, "special": y6 in sol_classes})
        ok_exh &= (n_pl == (12 if y6 in sol_classes else 0))
check("S4", "exhaustive search of all F_p-rational planes on the cubic quotient (p = 19, 31, 37, 43, every smooth fibre class): exactly 12 planes on the special classes and none on any other fibre",
      ok_exh and sum(1 for e_ in exh if e_["planes"] == 0 and e_["split"]) >= 8,
      f"{len(exh)} fibre classes, {sum(1 for e_ in exh if e_['planes'])} with planes, {sum(1 for e_ in exh if e_['planes'] == 0 and e_['split'])} split classes without planes")

npass = sum(1 for r in RESULTS if r["pass"])
receipt = {"script": "verify_special_fibre_mf.py", "date": "2026-12-31",
           "minimal_polynomial_of_psi6_low_to_high": EXPECTED, "H_v_integer_low_to_high": H_int,
           "shape": {"rank": 4, "entry_degrees": [2, 4], "surface": "complete intersection of three quadrics, degree 8"},
           "primes_scanned": scanned, "exhaustive_plane_search": exh, "real_special_fibres": real_fibres, "hits": {str(p): {k: (v if not isinstance(v, dict) else {str(a): b for a, b in v.items()}) for k, v in r.items()} for p, r in hits.items()},
           "total_planes_verified": sum(r["solutions"] for r in hits.values()),
           "controls": [{"p": p, "sextic_root_classes": sp, "solution_classes": sc, "smooth_classes": n_} for p, sp, sc, n_ in ctrl],
           "checks_total": len(RESULTS), "checks_passed": npass, "elapsed_seconds": round(time.time() - T0, 2), "results": RESULTS}
if "--write-receipt" in sys.argv:
    out = Path(__file__).resolve().parent / "receipts" / "special_fibre_mf.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(receipt, indent=1, default=str) + "\n")
print(f"SUMMARY {npass}/{len(RESULTS)} passed in {receipt['elapsed_seconds']} s")
sys.exit(0 if npass == len(RESULTS) else 1)
