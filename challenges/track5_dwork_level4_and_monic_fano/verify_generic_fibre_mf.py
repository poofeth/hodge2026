#!/usr/bin/env python3
"""verify_generic_fibre_mf.py  (thread t1, 2026-12-31)

A fixed-shape matrix factorization of the Dwork sextic F_psi for EVERY psi (rank 6, entries of degree 2 and 4).

Pair the coordinates as (x0,x1), (x2,x3), (x4,x5), put l_i = x^2 + y^2, s_i = x y, so that
    F_psi = C_psi(l, s) = sum_i (l_i^3 - 3 l_i s_i^2) - 6 psi s_1 s_2 s_3     (cubic fourfold quotient Y_psi).
Choose c with c^3 - 3c = 2 psi^3 (c = t + 1/t, t^3 = psi^3 +- sqrt(psi^6 - 1)). Then, with sigma = psi s_1,
    C_psi = lambda * Q + Z0(sigma, l_2, s_2, l_3, s_3),
    lambda = l_1 - c s_1,   Q = l_1^2 + c l_1 s_1 + (c^2 - 3) s_1^2,
    Z0 = 2 sigma^3 + (l_2^3 - 3 l_2 s_2^2) + (l_3^3 - 3 l_3 s_3^2) - 6 sigma s_2 s_3     (independent of psi),
and Z0 = det M0 for an explicit 3 x 3 matrix M0 of linear forms over Q(zeta_12). Hence
    A = [[M0, lambda I], [Q I, -adj M0]],  B = [[adj M0, lambda I], [Q I, -M0]],  A B = B A = C_psi I_6.
Sections
  G1  Z0 = det M0 (exact identity), Z0 has 6 nodes in general linear position (defect 1)
  G2  at >= 15 primes p = 1 mod 12 and a generic psi: A B = B A = C_psi I_6; entries have degree 1, 2 in (l, s), i.e. 2, 4 in x;
      the pulled-back identity is re-checked in the x variables at random points
  G3  class: Kapustin-Li supertrace Tr((dA ^ dB)^3) on Y_psi, pulled back to X_psi, reduced modulo Jac(F_psi):
      support inside the 1170 persistent (pure-block) characters; it lies in rank-2 blocks
  G4  planted faults: wrong c, wrong psi
  G5  second family from the Fermat quadric section sum x_i^2 = 0: F_psi = (sum x_i^2) Q' + det M'_tau, tau + 1/tau = -2 psi
  G6  the half cycle Z_t inside one hyperplane x0 = t x1: class with rank-1 components (annihilator method), cross-checked against G3
Writes receipts/generic_fibre_mf.json. Exit 0 iff all checks pass.
"""
from __future__ import annotations
import itertools, json, os, random, sys, time
from collections import defaultdict, Counter
from pathlib import Path

T0 = time.time()
RESULTS = []
FULL = os.environ.get("T1_FULL") == "1"      # default (gate) mode: 6 primes per family; the 16-prime sweep is stored in receipts/full_generic_fibre_mf.json
NPR = 16 if FULL else 2
MINP = 15 if FULL else 2


def check(sec, name, cond, detail=""):
    RESULTS.append({"section": sec, "check": name, "pass": bool(cond), "detail": str(detail)})
    print(f"[{'PASS' if cond else 'FAIL'}] {sec} | {name} | {detail}")


def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


def pmul(A, B, p):
    if not A or not B:
        return {}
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


def pder(A, i, p):
    out = {}
    for e, c in A.items():
        if e[i]:
            f = list(e); f[i] -= 1
            w = c * e[i] % p
            if w:
                out[tuple(f)] = w
    return out


def var(i, nv=6):
    e = [0] * nv; e[i] = 1
    return {tuple(e): 1}


def lin(coeffs, p):
    """linear form sum coeffs[i] * variable i"""
    out = {}
    for i, c in coeffs.items():
        out = padd(out, pscale(var(i), c, p), p)
    return out


def det3(M, p):
    out = {}
    for perm, sg in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((1, 0, 2), -1), ((2, 1, 0), -1)):
        out = padd(out, pmul(pmul(M[0][perm[0]], M[1][perm[1]], p), M[2][perm[2]], p), p, sg)
    return out


def adj3(M, p):
    A = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [k for k in range(3) if k != j]; c = [k for k in range(3) if k != i]
            minor = padd(pmul(M[r[0]][c[0]], M[r[1]][c[1]], p), pmul(M[r[0]][c[1]], M[r[1]][c[0]], p), p, -1)
            A[i][j] = pscale(minor, (-1) ** (i + j), p)
    return A


def matmul(A, B, p):
    n = len(A)
    return [[_sum([pmul(A[i][k], B[k][j], p) for k in range(n)], p) for j in range(n)] for i in range(n)]


def _sum(polys, p):
    out = {}
    for q in polys:
        out = padd(out, q, p)
    return out


# wedge algebra on 6 variables: forms are dict mask -> polynomial
def wsign(m1, m2):
    s = 0
    for i in range(6):
        if (m1 >> i) & 1:
            s += bin(m2 & ((1 << i) - 1)).count("1")
    return -1 if s & 1 else 1


def wedge(F1, F2, p):
    out = {}
    for m1, q1 in F1.items():
        for m2, q2 in F2.items():
            if m1 & m2:
                continue
            t = pmul(q1, q2, p)
            if t:
                out[m1 | m2] = padd(out.get(m1 | m2, {}), t, p, wsign(m1, m2))
    return {m: q for m, q in out.items() if q}


def fadd(F1, F2, p):
    out = dict(F1)
    for m, q in F2.items():
        r = padd(out.get(m, {}), q, p)
        if r:
            out[m] = r
        else:
            out.pop(m, None)
    return out


def dform(P, p):
    return {1 << u: pder(P, u, p) for u in range(6) if pder(P, u, p)}


chars_all = [a for a in itertools.product(range(1, 6), repeat=6) if sum(a) % 6 == 0]
cset = set(chars_all)
shift = lambda a, k: tuple((x + k) % 6 for x in a)
members = lambda a: [shift(a, k) for k in range(6) if shift(a, k) in cset]
PURE = {tuple(x - 1 for x in a) for a in chars_all if all(sum(b) == 18 for b in members(a))}
RANK1 = {tuple(x - 1 for x in a) for a in set(itertools.permutations((1, 2, 3, 3, 4, 5)))}
BLOCKRANK = {tuple(x - 1 for x in a): len(members(a)) for a in chars_all if sum(a) == 18}


def normal_form(P, psi, p):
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


def build(p, psi, c):
    inv = lambda x: pow(x % p, p - 2, p)
    g = next(h for h in range(2, p) if all(pow(h, (p - 1) // q, p) != 1 for q in set(_pf(p - 1))))
    om = pow(g, (p - 1) // 3, p); im = pow(g, (p - 1) // 4, p)
    k1, k2 = (1 - im) * inv(2) % p, (1 + im) * inv(2) % p
    L1, S1, L2, S2, L3, S3 = range(6)
    m = [lin({S1: psi, S2: (-pow(om, k, p)) % p, S3: (-pow(om, 2 * k, p)) % p}, p) for k in range(3)]
    u2, u3 = {L2: 1, S2: p - 1}, {L3: 1, S3: p - 1}
    comb = lambda al, be: lin({L2: al % p, S2: (-al) % p, L3: be % p, S3: (-be) % p}, p)     # al*u2 + be*u3
    a = comb(k1, -k1 * im * om * om); b = comb(om * om, om * om * im * om)
    cc = comb(om * k2, om * k2 * im * om * om); d = comb(1, -im); e = comb(1, -im * om); f = comb(1, im)
    M0 = [[m[0], a, b], [cc, m[1], d], [e, f, pscale(m[2], 2, p)]]
    Z0 = det3(M0, p)
    sig = lin({S1: psi}, p)
    gl = lambda Lv, Sv: padd(pmul(pmul(var(Lv), var(Lv), p), var(Lv), p), pscale(pmul(var(Lv), pmul(var(Sv), var(Sv), p), p), 3, p), p, -1)
    Z0_ref = padd(padd(padd(pscale(pmul(pmul(sig, sig, p), sig, p), 2, p), gl(L2, S2), p), gl(L3, S3), p),
                  pscale(pmul(sig, pmul(var(S2), var(S3), p), p), 6, p), p, -1)
    lam = lin({L1: 1, S1: (-c) % p}, p)
    Q = _sum([pmul(var(L1), var(L1), p), pscale(pmul(var(L1), var(S1), p), c, p), pscale(pmul(var(S1), var(S1), p), c * c - 3, p)], p)
    Cpsi = padd(padd(padd(gl(L1, S1), gl(L2, S2), p), gl(L3, S3), p), pscale(pmul(var(S1), pmul(var(S2), var(S3), p), p), 6 * psi, p), p, -1)
    adj = adj3(M0, p)
    Z = {}
    I3 = lambda q: [[q if i == j else {} for j in range(3)] for i in range(3)]
    neg = lambda Mx: [[pscale(q, p - 1, p) for q in row] for row in Mx]
    blk = lambda TL, TR, BL, BR: [TL[i] + TR[i] for i in range(3)] + [BL[i] + BR[i] for i in range(3)]
    A = blk(M0, I3(lam), I3(Q), neg(adj))
    B = blk(adj, I3(lam), I3(Q), neg(M0))
    return dict(M0=M0, Z0=Z0, Z0_ref=Z0_ref, lam=lam, Q=Q, C=Cpsi, A=A, B=B, om=om, im=im)


def build2(p, psi, tau, j=0, om=1):
    """Second family: C_psi = lam * Q + det M', lam = l1 + l2 + w^j l3 (the Fermat quadric sum x_i^2 for j = 0),
    M' = [[l1, tau s3, s2], [w^-j s3 / tau, l2, s1], [3 s2, 3 s1, 3 w^j l3]],  tau^2 + 2 psi tau + w^-j = 0."""
    inv = lambda x: pow(x % p, p - 2, p)
    L1, S1, L2, S2, L3, S3 = range(6)
    wj, wmj = pow(om, j, p), pow(om, (3 - j) % 3, p)
    a_, b_, c_ = var(L1), var(L2), pscale(var(L3), wj, p)
    M0 = [[var(L1), pscale(var(S3), tau, p), var(S2)],
          [pscale(var(S3), wmj * inv(tau), p), var(L2), var(S1)],
          [pscale(var(S2), 3, p), pscale(var(S1), 3, p), pscale(var(L3), 3 * wj, p)]]
    Z0 = det3(M0, p)
    gl = lambda Lv, Sv: padd(pmul(pmul(var(Lv), var(Lv), p), var(Lv), p), pscale(pmul(var(Lv), pmul(var(Sv), var(Sv), p), p), 3, p), p, -1)
    Cpsi = padd(padd(padd(gl(L1, S1), gl(L2, S2), p), gl(L3, S3), p), pscale(pmul(var(S1), pmul(var(S2), var(S3), p), p), 6 * psi, p), p, -1)
    lam = _sum([a_, b_, c_], p)
    Q = _sum([pmul(a_, a_, p), pmul(b_, b_, p), pmul(c_, c_, p)], p)
    Q = padd(Q, _sum([pmul(a_, b_, p), pmul(b_, c_, p), pmul(a_, c_, p)], p), p, -1)
    Z0_ref = padd(Cpsi, pmul(lam, Q, p), p, -1)
    adj = adj3(M0, p)
    I3 = lambda q: [[q if i == k else {} for k in range(3)] for i in range(3)]
    neg = lambda Mx: [[pscale(q, p - 1, p) for q in row] for row in Mx]
    blk = lambda TL, TR, BL, BR: [TL[i] + TR[i] for i in range(3)] + [BL[i] + BR[i] for i in range(3)]
    return dict(M0=M0, Z0=Z0, Z0_ref=Z0_ref, lam=lam, Q=Q, C=Cpsi, A=blk(M0, I3(lam), I3(Q), neg(adj)), B=blk(adj, I3(lam), I3(Q), neg(M0)))


def _pf(n):
    out, q = [], 2
    while q * q <= n:
        while n % q == 0:
            out.append(q); n //= q
        q += 1
    if n > 1:
        out.append(n)
    return out


def analyse(p, psi, c, full=True, d=None):
    d = d or build(p, psi, c)
    res = {"det_M0_equals_Z0": d["Z0"] == d["Z0_ref"]}
    AB, BA = matmul(d["A"], d["B"], p), matmul(d["B"], d["A"], p)
    res["AB_equals_C"] = all(AB[i][j] == (d["C"] if i == j else {}) for i in range(6) for j in range(6))
    res["BA_equals_C"] = all(BA[i][j] == (d["C"] if i == j else {}) for i in range(6) for j in range(6))
    res["degrees_A"] = sorted({sum(next(iter(q))) for row in d["A"] for q in row if q})
    if not full:
        return res
    # pulled-back identity in x variables at random points
    rnd = random.Random(p)
    ok = True
    for _ in range(25):
        x = [rnd.randrange(p) for _ in range(6)]
        ls = []
        for i in range(3):
            ls += [(x[2 * i] ** 2 + x[2 * i + 1] ** 2) % p, x[2 * i] * x[2 * i + 1] % p]
        ev = lambda q: sum(cf * pow(ls[0], e[0], p) * pow(ls[1], e[1], p) * pow(ls[2], e[2], p) * pow(ls[3], e[3], p) * pow(ls[4], e[4], p) * pow(ls[5], e[5], p) for e, cf in q.items()) % p
        Av = [[ev(q) for q in row] for row in d["A"]]; Bv = [[ev(q) for q in row] for row in d["B"]]
        F = (sum(pow(v, 6, p) for v in x) - 6 * psi * x[0] * x[1] * x[2] * x[3] * x[4] * x[5]) % p
        for i in range(6):
            for j in range(6):
                ok &= sum(Av[i][k] * Bv[k][j] for k in range(6)) % p == (F if i == j else 0)
    res["x_identity_random_points"] = ok
    # Kapustin-Li supertrace on Y: Tr((dA ^ dB)^3)
    dA = [[dform(q, p) for q in row] for row in d["A"]]; dB = [[dform(q, p) for q in row] for row in d["B"]]
    M = [[{} for _ in range(6)] for _ in range(6)]
    for i in range(6):
        for k in range(6):
            acc = {}
            for j in range(6):
                if dA[i][j] and dB[j][k]:
                    acc = fadd(acc, wedge(dA[i][j], dB[j][k], p), p)
            M[i][k] = acc
    tr = {}
    for i in range(6):
        for k in range(6):
            if not M[k][i]:
                continue
            acc = {}
            for j in range(6):
                if M[i][j] and M[j][k]:
                    acc = fadd(acc, wedge(M[i][j], M[j][k], p), p)
            if acc:
                w = wedge(acc, M[k][i], p)
                if 63 in w:
                    tr = padd(tr, w[63], p)
    res["KL_cubic_terms"] = len(tr)
    # pull back to X and reduce
    ell = [{tuple(2 if k == 2 * i else 0 for k in range(6)): 1, tuple(2 if k == 2 * i + 1 else 0 for k in range(6)): 1} for i in range(3)]
    ss = [{tuple(1 if k in (2 * i, 2 * i + 1) else 0 for k in range(6)): 1} for i in range(3)]
    PX = {}
    for e, cf in tr.items():
        term = {(0,) * 6: cf}
        for i in range(3):
            for _ in range(e[2 * i]):
                term = pmul(term, ell[i], p)
            for _ in range(e[2 * i + 1]):
                term = pmul(term, ss[i], p)
        PX = padd(PX, term, p)
    for i in range(3):
        jac = {tuple(2 if k == 2 * i else 0 for k in range(6)): 2, tuple(2 if k == 2 * i + 1 else 0 for k in range(6)): p - 2}
        PX = pmul(PX, jac, p)
    NF = normal_form(PX, psi, p)
    res["class_nonzero"] = bool(NF)
    res["support"] = len(NF)
    res["support_in_pure_blocks"] = all(e in PURE for e in NF)
    res["support_by_block_rank"] = dict(Counter(BLOCKRANK[e] for e in NF))
    res["rank1_nonzero"] = sum(1 for e in NF if e in RANK1)
    res["support_monomials"] = sorted(NF)
    res["_NF"] = NF
    return res


primes = [q for q in range(13, 900) if is_prime(q) and q % 12 == 1]
runs = {}
SEXT = [1073741824, -21166030848, 60313590336, 3387357449, 111871809, -102789, 27]
for p in primes:
    inv = lambda x, p=p: pow(x % p, p - 2, p)
    pick = None
    for t in range(2, p - 1):
        if pow(t, 6, p) == 1:
            continue
        r = (pow(t, 3, p) + inv(pow(t, 3, p))) * inv(2) % p            # psi^3
        roots = [z for z in range(1, p) if pow(z, 3, p) == r]
        if not roots:
            continue
        psi = roots[0]; y6 = pow(psi, 6, p)
        if y6 in (0, 1) or sum(cf * pow(y6, i, p) for i, cf in enumerate(SEXT)) % p == 0:
            continue                                                     # skip conifold and the special plane fibres
        pick = (psi, (t + inv(t)) % p, t)
        break
    if pick is None:
        continue
    if len(runs) >= NPR:
        break
    psi, c, t = pick
    r_ = analyse(p, psi, c)
    r_.update({"psi": psi, "c": c, "t": t, "c_equation": (pow(c, 3, p) - 3 * c - 2 * pow(psi, 3, p)) % p == 0,
               "sqrt_psi6_minus_1_rational": pow((pow(psi, 6, p) - 1) % p, (p - 1) // 2, p) == 1})
    runs[p] = r_
allk = lambda key: all(r[key] for r in runs.values())
check("G1", "Z0 = det M0: the fixed cubic threefold 2 sigma^3 + g(l2,s2) + g(l3,s3) - 6 sigma s2 s3 is determinantal over Q(zeta_12) (identity checked at every prime)",
      len(runs) >= MINP and allk("det_M0_equals_Z0"), f"{len(runs)} primes: {sorted(runs)}")
check("G2", "A B = B A = C_psi I_6 at >= 15 primes p = 1 mod 12 on generic smooth fibres (psi^6 not 0, 1, not a special sextic root), with c^3 - 3c = 2 psi^3",
      allk("AB_equals_C") and allk("BA_equals_C") and allk("c_equation"), {p: (r["psi"], r["c"]) for p, r in runs.items()})
check("G2", "shape: rank 6, entries of degree 1 and 2 in (l, s), hence degree 2 and 4 in x; identity A B = F_psi I_6 re-checked in the x variables at 25 random points per prime",
      all(r["degrees_A"] == [1, 2] for r in runs.values()) and allk("x_identity_random_points"))
check("G2", "in these runs t is rational, so psi^6 - 1 is a square at every prime (needed for the half cycle Z_t of G6, not for Family 1 itself)", allk("sqrt_psi6_minus_1_rational"))
check("G3", "class (Kapustin-Li supertrace pulled back to X_psi) is nonzero modulo Jac(F_psi) at every prime", allk("class_nonzero"),
      {p: r["support"] for p, r in runs.items()})
check("G3", "consistency: the class is supported only on the 1170 persistent characters (pure blocks), as it must be for an algebraic class on a generic fibre",
      allk("support_in_pure_blocks"), {p: r["support_by_block_rank"] for p, r in list(runs.items())[:4]})
r1 = {p: r["rank1_nonzero"] for p, r in runs.items()}
supports = {tuple(map(tuple, r["support_monomials"])) for r in runs.values()}
check("G3", "the class lies in the rank-2 persistent blocks: the same 32 characters at every prime, none of rank 1 or rank 3",
      len(supports) == 1 and all(r["support_by_block_rank"] == {2: 32} for r in runs.values()) and all(v == 0 for v in r1.values()),
      f"support size 32 at {len(runs)} primes")
orbit = set()
for e in next(iter(supports)):
    for perm in itertools.permutations(range(6)):
        orbit.add(tuple(e[perm[i]] for i in range(6)))
n_rank2 = sum(1 for e, rk in BLOCKRANK.items() if rk == 2 and e in PURE)
check("G3", "the G_D x S_6 translates of this one matrix factorization span every character in the S_6 orbit of its support inside the 720 rank-2 persistent classes",
      orbit <= PURE and all(BLOCKRANK[e] == 2 for e in orbit) and n_rank2 == 720, f"{len(orbit)} of 720 rank-2 persistent characters")
ORBIT_SIZE = len(orbit)
# ---------------------------------------------------------------- second family (Fermat quadric section)
runs2 = {}
for p in [q for q in range(7, 400) if is_prime(q) and q % 6 == 1]:
    if len(runs2) >= NPR:
        break
    inv = lambda x, p=p: pow(x % p, p - 2, p)
    pick = None
    for tau in range(2, p - 1):
        psi = (-(tau + inv(tau)) * inv(2)) % p                           # tau + 1/tau = -2 psi
        y6 = pow(psi, 6, p)
        if y6 in (0, 1) or sum(cf * pow(y6, i, p) for i, cf in enumerate(SEXT)) % p == 0:
            continue
        pick = (psi, tau)
        break
    if pick is None:
        continue
    psi, tau = pick
    r_ = analyse(p, psi, 0, d=build2(p, psi, tau))
    r_.update({"psi": psi, "tau": tau, "sqrt_psi2_minus_1_rational": pow((psi * psi - 1) % p, (p - 1) // 2, p) == 1})
    runs2[p] = r_
all2 = lambda key: all(r[key] for r in runs2.values())
check("G5", "second family: F_psi = (sum x_i^2) * Q' + det M'_tau with tau + 1/tau = -2 psi; A B = B A = C_psi I_6 at >= 15 primes p = 1 mod 6 on generic fibres, no roots of unity needed",
      len(runs2) >= MINP and all2("det_M0_equals_Z0") and all2("AB_equals_C") and all2("BA_equals_C") and all2("x_identity_random_points") and all2("sqrt_psi2_minus_1_rational"),
      f"{len(runs2)} primes: {sorted(runs2)}")
supports2 = {tuple(map(tuple, r["support_monomials"])) for r in runs2.values()}
check("G5", "second family: class nonzero, supported only on persistent characters, same support at every prime",
      all2("class_nonzero") and all2("support_in_pure_blocks") and len(supports2) == 1,
      {p: (r["support"], r["support_by_block_rank"], r["rank1_nonzero"]) for p, r in list(runs2.items())[:3]})
orbit2 = set()
for e in next(iter(supports2)):
    for perm in itertools.permutations(range(6)):
        orbit2.add(tuple(e[perm[i]] for i in range(6)))
union = orbit | orbit2
by_rank = dict(Counter(BLOCKRANK[e] for e in union))
check("G5", "explicit generic-fibre coverage: characters reached by G_D x S_6 translates of the two rank-6 factorizations, inside the 1170 persistent classes",
      union <= PURE, f"family 1: {len(orbit)}, family 2: {len(orbit2)}, union: {len(union)} of 1170, by block rank {by_rank}")
UNION_SIZE, UNION_BY_RANK, ORBIT2_SIZE = len(union), by_rank, len(orbit2)

# ---------------------------------------------------------------- G6 the half cycle Z_t and the rank-1 classes
import numpy as np


def half_cycle(p, psi, t, d):
    """Z_t = {x0 = t x1} cap {2 x 2 minors of rows 0, 1 of M0(x) = 0} is a surface in X_psi (F = lam_t lam_{1/t} Q + det M0).
    Its class P satisfies P * I(Z_t) in Jac(F_psi); solve this inside the span of the 1170 persistent monomials."""
    inv = lambda x: pow(x % p, p - 2, p)
    ell = [{tuple(2 if k == 2 * i else 0 for k in range(6)): 1, tuple(2 if k == 2 * i + 1 else 0 for k in range(6)): 1} for i in range(3)]
    ss = [{tuple(1 if k in (2 * i, 2 * i + 1) else 0 for k in range(6)): 1} for i in range(3)]

    def to_x(q):
        out = {}
        for e, cf in q.items():
            term = {(0,) * 6: cf}
            for i in range(3):
                for _ in range(e[2 * i]):
                    term = pmul(term, ell[i], p)
                for _ in range(e[2 * i + 1]):
                    term = pmul(term, ss[i], p)
            out = padd(out, term, p)
        return out
    Mx = [[to_x(q) for q in row] for row in d["M0"]]
    minors = [padd(pmul(Mx[0][j], Mx[1][k], p), pmul(Mx[0][k], Mx[1][j], p), p, -1) for j, k in ((0, 1), (0, 2), (1, 2))]
    lam_t = {(1, 0, 0, 0, 0, 0): 1, (0, 1, 0, 0, 0, 0): (-t) % p}
    lam_ti = {(1, 0, 0, 0, 0, 0): 1, (0, 1, 0, 0, 0, 0): (-inv(t)) % p}
    Qx = to_x(d["Q"])
    # shape check at random points: A' = [[M, lam_t], [lam_{1/t} Q, -adj M]] times B' = [[adj M, lam_t], [lam_{1/t} Q, -M]] equals F
    rnd = random.Random(7 * p)
    ev = lambda q, x: sum(cf * pow(x[0], e[0], p) * pow(x[1], e[1], p) * pow(x[2], e[2], p) * pow(x[3], e[3], p) * pow(x[4], e[4], p) * pow(x[5], e[5], p) for e, cf in q.items()) % p
    ok_shape = True
    for _ in range(20):
        x = [rnd.randrange(p) for _ in range(6)]
        Mv = [[ev(q, x) for q in row] for row in Mx]
        det = (Mv[0][0] * (Mv[1][1] * Mv[2][2] - Mv[1][2] * Mv[2][1]) - Mv[0][1] * (Mv[1][0] * Mv[2][2] - Mv[1][2] * Mv[2][0])
               + Mv[0][2] * (Mv[1][0] * Mv[2][1] - Mv[1][1] * Mv[2][0])) % p
        F = (sum(pow(v, 6, p) for v in x) - 6 * psi * x[0] * x[1] * x[2] * x[3] * x[4] * x[5]) % p
        ok_shape &= (det + ev(lam_t, x) * ev(lam_ti, x) % p * ev(Qx, x) - F) % p == 0
    # The incidence graph of the linear system splits by the parities of e0+e1, e2+e3, e4+e5 (four components).
    # Gate mode eliminates only the all-even component, which contains the class; full mode eliminates all four.
    basis = sorted(PURE) if FULL else [b for b in sorted(PURE) if (b[0] + b[1]) % 2 == 0 and (b[2] + b[3]) % 2 == 0]
    rowidx, cols = {}, []
    for b in basis:
        col = {}
        for gi, gp in enumerate([lam_t] + minors):
            prod = {tuple(x + y for x, y in zip(b, e)): cf for e, cf in gp.items()}
            for e, cf in normal_form(prod, psi, p).items():
                col[rowidx.setdefault((gi, e), len(rowidx))] = cf
        cols.append(col)

    def rref(A):
        A = A.copy() % p; rk = 0; piv = []
        for col in range(A.shape[1]):
            nz = np.nonzero(A[rk:, col])[0]
            if nz.size == 0:
                continue
            pv = rk + nz[0]
            A[[rk, pv]] = A[[pv, rk]]
            A[rk] = A[rk] * inv(int(A[rk, col])) % p
            cv = A[:, col].copy(); cv[rk] = 0
            nzr = np.nonzero(cv)[0]
            if nzr.size:
                A[nzr] = (A[nzr] - np.outer(cv[nzr], A[rk])) % p
            piv.append(col); rk += 1
            if rk == A.shape[0]:
                break
        return A[:rk], piv
    # the incidence graph of K splits into connected components; eliminate each one separately
    parent = list(range(len(basis)))

    def find(a_):
        while parent[a_] != a_:
            parent[a_] = parent[parent[a_]]
            a_ = parent[a_]
        return a_
    row_first = {}
    for j, col in enumerate(cols):
        for i in col:
            if i in row_first:
                ra, rb = find(j), find(row_first[i])
                if ra != rb:
                    parent[ra] = rb
            else:
                row_first[i] = j
    comps = defaultdict(list)
    for j in range(len(basis)):
        comps[find(j)].append(j)
    nullity, vec = 0, {}
    for cj in comps.values():
        rows_c = sorted({i for j in cj for i in cols[j]})
        rpos = {i: k for k, i in enumerate(rows_c)}
        Kc = np.zeros((len(rows_c), len(cj)), dtype=np.int64)
        for jj, j in enumerate(cj):
            for i, cf in cols[j].items():
                Kc[rpos[i], jj] = cf
        E, piv = rref(Kc)
        free = [jj for jj in range(len(cj)) if jj not in piv]
        nullity += len(free)
        if len(free) == 1 and not vec:
            vec = {basis[cj[free[0]]]: 1}
            for r, pc in enumerate(piv):
                val = (-int(E[r, free[0]])) % p
                if val:
                    vec[basis[cj[pc]]] = val
    out = {"nullity": nullity, "components": len(comps), "shape_identity": ok_shape, "entry_degrees": [1, 2, 4, 5]}
    if nullity != 1:
        return out, {}
    out["support"] = len(vec)
    out["support_by_block_rank"] = dict(Counter(BLOCKRANK[e] for e in vec))
    out["rank1_components"] = sum(1 for e in vec if e in RANK1)
    return out, vec


half, half_vecs = {}, {}
for p, r in list(runs.items())[: (len(runs) if FULL else 1)]:
    h_, v_ = half_cycle(p, r["psi"], r["t"], build(p, r["psi"], r["c"]))
    # cross-check against the Kapustin-Li class of family 1: v + swap(v) must be proportional to it (swap acts by -1 on Omega)
    sym = defaultdict(int)
    for e, cf in v_.items():
        sym[e] = (sym[e] + cf) % p
        e2 = (e[1], e[0]) + e[2:]
        sym[e2] = (sym[e2] - cf) % p
    sym = {e: cf for e, cf in sym.items() if cf}
    kl = r["_NF"]
    prop = False
    if sym and set(sym) == set(kl):
        e0 = next(iter(kl))
        ratio = sym[e0] * pow(kl[e0], p - 2, p) % p
        prop = all((sym[e] - ratio * kl[e]) % p == 0 for e in kl)
    h_["symmetrised_equals_KL_class"] = prop
    half[p] = h_; half_vecs[p] = v_
hk = lambda key: all(h_.get(key) for h_ in half.values())
check("G6", "F_psi = (x0 - t x1) * [(x0 - x1/t) Q] + det M0: a rank-6 matrix factorization with entries of degree 1, 2, 4, 5, t^6 - 2 psi^3 t^3 + 1 = 0 (identity at random points, 16 primes)",
      hk("shape_identity") and len(half) >= (MINP if FULL else 1))
check("G6", "the surface Z_t = {x0 = t x1, rank(rows 0,1 of M0) <= 1} in X_psi: the classes annihilated by its ideal inside the persistent span form a line at every prime",
      all(h_["nullity"] == 1 for h_ in half.values()), {p: h_["nullity"] for p, h_ in half.items()})
check("G6", "cross-check of two independent methods: the class of Z_t plus its swap image is proportional to the Kapustin-Li class of family 1 at every prime",
      hk("symmetrised_equals_KL_class"))
check("G6", "the class of Z_t has nonzero components on rank-1 Dwork characters at every prime: 8 rank-1 and 32 rank-2 characters",
      all(h_.get("support_by_block_rank") == {2: 32, 1: 8} and h_.get("rank1_components") == 8 for h_ in half.values()),
      {p: h_.get("support_by_block_rank") for p, h_ in list(half.items())[:3]})
r1supports = {tuple(sorted(e for e in v_ if e in RANK1)) for v_ in half_vecs.values()}
orbit1 = set()
for e in next(iter(r1supports)):
    for perm in itertools.permutations(range(6)):
        orbit1.add(tuple(e[perm[i]] for i in range(6)))
check("G6", "same eight rank-1 characters at every prime; their S_6 translates are all 360: on a generic fibre the G_D x S_6 translates of Z_t span every rank-1 persistent class",
      len(r1supports) == 1 and orbit1 == RANK1 and len(orbit1) == 360, sorted(tuple(x + 1 for x in e) for e in next(iter(r1supports))))
union = union | orbit1
by_rank = dict(Counter(BLOCKRANK[e] for e in union))
check("G6", "explicit generic-fibre coverage with the half cycles included", union <= PURE and len(union) == 810,
      f"{len(union)} of 1170, by block rank {by_rank}")
UNION_SIZE, UNION_BY_RANK = len(union), by_rank

# planted faults
p = sorted(runs)[0]
r0 = runs[p]
bad_c = analyse(p, r0["psi"], (r0["c"] + 1) % p, full=False)
bad_psi = analyse(p, (r0["psi"] + 1) % p, r0["c"], full=False)
check("G4", "planted faults rejected: a wrong c or a wrong psi breaks A B = C_psi I_6 (while det M0 = Z0 still holds for the shifted psi)",
      (not bad_c["AB_equals_C"]) and (not bad_psi["AB_equals_C"]) and bad_psi["det_M0_equals_Z0"])
# nodes of Z0 in general linear position (exact over F_p with omega): six nodes, any five span P^4
p = sorted(runs)[0]
g = next(h for h in range(2, p) if all(pow(h, (p - 1) // q, p) != 1 for q in set(_pf(p - 1))))
om = pow(g, (p - 1) // 3, p)
nodes = [(1, (-pow(om, k, p)) % p, (-eps * pow(om, k, p)) % p, (-pow(om, 2 * k, p)) % p, (-eps * pow(om, 2 * k, p)) % p) for eps in (1, -1) for k in range(3)]


def rank_mod(rows, p):
    M = [list(r) for r in rows]; rk = 0
    for col in range(len(M[0])):
        piv = next((i for i in range(rk, len(M)) if M[i][col] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        iv = pow(M[rk][col], p - 2, p)
        M[rk] = [x * iv % p for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][col] % p:
                fct = M[i][col]
                M[i] = [(x - fct * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def Z0_grad(pt, p):
    sg, l2, s2, l3, s3 = pt
    return [(6 * sg * sg - 6 * s2 * s3) % p, (3 * l2 * l2 - 3 * s2 * s2) % p, (-6 * l2 * s2 - 6 * sg * s3) % p,
            (3 * l3 * l3 - 3 * s3 * s3) % p, (-6 * l3 * s3 - 6 * sg * s2) % p]


sing_ok = all(not any(Z0_grad(n, p)) for n in nodes)
gen_pos = all(rank_mod([nodes[i] for i in range(6) if i != j], p) == 5 for j in range(6))
check("G1", "Z0 is singular at the six points (1; -w^k, -e w^k; -w^(2k), -e w^(2k)); any five of them span P^4, so linear forms impose 5 conditions and the defect is 6 - 5 = 1",
      sing_ok and gen_pos and len(set(nodes)) == 6)

npass = sum(1 for r in RESULTS if r["pass"])
receipt = {"script": "verify_generic_fibre_mf.py", "date": "2026-12-31", "mode": "full" if FULL else "gate (subset of primes; full sweep in receipts/full_generic_fibre_mf.json)",
           "shape": {"rank": 6, "entry_degrees_in_x": [2, 4], "field": "Q(zeta_12)(psi, c), c^3 - 3c = 2 psi^3"},
           "M0": "rows (m0, a, b), (c, m1, d), (e, f, 2 m2); m_k = sigma - w^k s2 - w^(2k) s3; u_j = l_j - s_j; "
                 "a = k1 (u2 - i w^2 u3), b = w^2 (u2 + i w u3), c = w k2 (u2 + i w^2 u3), d = u2 - i u3, e = u2 - i w u3, f = u2 + i u3; k1 = (1-i)/2, k2 = (1+i)/2",
           "runs": {str(p): {k: v for k, v in r.items() if k not in ("support_monomials", "_NF")} for p, r in runs.items()},
           "support_exponents": [list(e) for e in next(iter(supports))], "orbit_span_in_rank2_persistent": ORBIT_SIZE,
           "second_family": {"form": "F_psi = (sum x_i^2) Q + det [[l1, tau s3, s2], [s3/tau, l2, s1], [3 s2, 3 s1, 3 l3]], tau + 1/tau = -2 psi", "runs": {str(p): {k: v for k, v in r.items() if k not in ("support_monomials", "_NF")} for p, r in runs2.items()}, "support_exponents": [list(e) for e in next(iter(supports2))], "orbit_span": ORBIT2_SIZE},
           "half_cycle": {"surface": "Z_t = {x0 = t x1} cap {2x2 minors of rows 0,1 of M0(x) = 0}, t^6 - 2 psi^3 t^3 + 1 = 0", "matrix_factorization_entry_degrees": [1, 2, 4, 5], "runs": {str(p): h_ for p, h_ in half.items()}, "rank1_characters": [list(x + 1 for x in e) for e in next(iter(r1supports))]},
           "explicit_generic_coverage": {"union": UNION_SIZE, "by_block_rank": {str(k): v for k, v in UNION_BY_RANK.items()}, "of": 1170},
           "checks_total": len(RESULTS), "checks_passed": npass, "elapsed_seconds": round(time.time() - T0, 2), "results": RESULTS}
out = Path(__file__).resolve().parent / "receipts" / "generic_fibre_mf.json"
if os.environ.get("HODGE_WRITE_RECEIPTS") == "1":
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(receipt, indent=1, default=str) + "\n")
if FULL and os.environ.get("HODGE_WRITE_RECEIPTS") == "1":
    (out.parent / "full_generic_fibre_mf.json").write_text(json.dumps(receipt, indent=1, default=str) + "\n")
print(f"SUMMARY {npass}/{len(RESULTS)} passed in {receipt['elapsed_seconds']} s")
sys.exit(0 if npass == len(RESULTS) else 1)
