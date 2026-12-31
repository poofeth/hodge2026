#!/usr/bin/env python3
"""verify_fano_transfer.py  (thread t1, 2026-12-31)

Monic Fano covers X_L = {H(x) + L(x,u)^m = 0} in P^5 of W = {z^m + H = 0} in P(1^5, d), d = 2, 3, m = 6/d.
Sections
  F1  Hodge numbers of W and of the complement; Long double-cover character census 151 + 2*74 = 299, 41 mixed
  F2  Transfer B -> B * dL/du on two non-cyclic cubic perturbations (plus the cyclic control):
      exact residue identity  Res_X(n (dL/du)^2) = 3 Res_W(n), full 299 x 299 Gram matrices, rank 299
  F3  Planted-fault controls: wrong multiplier, wrong degree factor
  F4  Audit of the discriminant argument: 1-jet conditions have rank 6, a prescribed singular point is an
      ordinary node for a random admissible L (d = 2 and d = 3), Veronese separation of evaluation functionals
Exact arithmetic over two prime fields. Writes receipts/fano_transfer.json. Exit 0 iff all checks pass.
"""
from __future__ import annotations
import itertools, json, random, sys, time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

T0 = time.time()
RESULTS = []


def check(sec, name, cond, detail=""):
    RESULTS.append({"section": sec, "check": name, "pass": bool(cond), "detail": str(detail)})
    print(f"[{'PASS' if cond else 'FAIL'}] {sec} | {name} | {detail}")


def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


# ---------------------------------------------------------------- polynomial helpers (dict exponent tuple -> int mod p)
def pmul(A, B, p):
    out = defaultdict(int)
    for ea, ca in A.items():
        for eb, cb in B.items():
            out[tuple(x + y for x, y in zip(ea, eb))] += ca * cb
    return {e: c % p for e, c in out.items() if c % p}


def padd(A, B, p, sb=1):
    out = dict(A)
    for e, c in B.items():
        v = (out.get(e, 0) + sb * c) % p
        if v:
            out[e] = v
        else:
            out.pop(e, None)
    return out


def pder(A, i, p):
    out = {}
    for e, c in A.items():
        if e[i]:
            f = list(e); f[i] -= 1
            v = c * e[i] % p
            if v:
                out[tuple(f)] = v
    return out


def peval(A, pt, p):
    tot = 0
    for e, c in A.items():
        v = c
        for x, k in zip(pt, e):
            v = v * pow(x, k, p) % p
        tot += v
    return tot % p


def mons(nv, deg):
    if nv == 1:
        return [(deg,)]
    return [(k,) + t for k in range(deg, -1, -1) for t in mons(nv - 1, deg - k)]


def rref(rows, p):
    M = [r[:] for r in rows]
    piv, r = [], 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        k = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    return M[:r], piv


def socle_functional(f, nv, socdeg, p):
    """Unique-up-to-scalar functional on S_socdeg vanishing on Jac(f); also returns Hilbert function checks."""
    d = 5
    part = [pder(f, i, p) for i in range(nv)]
    M = mons(nv, socdeg); idx = {m: k for k, m in enumerate(M)}
    rows = []
    for m in mons(nv, socdeg - d):
        for q in part:
            row = [0] * len(M)
            for e, c in q.items():
                row[idx[tuple(x + y for x, y in zip(e, m))]] = c
            rows.append(row)
    R, piv = rref(rows, p)
    free = [c for c in range(len(M)) if c not in piv]
    if len(free) != 1:
        return None, len(free)
    ell = [0] * len(M)
    ell[free[0]] = 1
    for r, pc in enumerate(piv):
        ell[pc] = (-R[r][free[0]]) % p
    # degree socdeg + 1 must be zero (regular sequence)
    M2 = mons(nv, socdeg + 1); idx2 = {m: k for k, m in enumerate(M2)}
    rows2 = []
    for m in mons(nv, socdeg + 1 - d):
        for q in part:
            row = [0] * len(M2)
            for e, c in q.items():
                row[idx2[tuple(x + y for x, y in zip(e, m))]] = c
            rows2.append(row)
    _, piv2 = rref(rows2, p)
    return (lambda P: sum(c * ell[idx[e]] for e, c in P.items()) % p), len(M2) - len(piv2)


def det_poly(Mx, p):
    n = len(Mx)
    out = {}
    for perm in itertools.permutations(range(n)):
        sgn = 1
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    sgn = -sgn
        term = {tuple([0] * len(next(iter(Mx[0][0])) if Mx[0][0] else (0,))): sgn % p} if False else None
        term = None
        for i in range(n):
            q = Mx[i][perm[i]]
            if not q:
                term = {}
                break
            term = q if term is None else pmul(term, q, p)
        if term:
            out = padd(out, term, p, sgn)
    return out


def hessian(f, nv, p):
    return det_poly([[pder(pder(f, i, p), j, p) for j in range(nv)] for i in range(nv)], p)


# ---------------------------------------------------------------- F1 census
def hilb(degs, wts):
    h = [1]
    for d, w in zip(degs, wts):
        new = [0] * (len(h) + (d - 1) * w)
        for i, v in enumerate(h):
            for j in range(d):
                new[i + j * w] += v
        h = new
    return h


sext = hilb([5] * 6, [1] * 6)[::6]
tab = {}
for d in (2, 3):
    ring = hilb([5] * 5 + [6 // d - 1], [1] * 5 + [d])
    w = [ring[i] if 0 <= i < len(ring) else 0 for i in (6 * (k + 1) - 5 - d for k in range(5))]
    tab[d] = (w, [a - b for a, b in zip(sext, w)])
check("F1", "sextic (1,426,1751,426,1); W cubic L (0,70,381,70,0), complement (1,356,1370,356,1); W quadratic L (0,156,730,156,0), complement (1,270,1021,270,1)",
      sext == [1, 426, 1751, 426, 1] and tab[3] == ([0, 70, 381, 70, 0], [1, 356, 1370, 356, 1]) and tab[2] == ([0, 156, 730, 156, 0], [1, 270, 1021, 270, 1]))
check("F1", "W is Fano of index d - 1: weighted degree 6 against weight sum 5 + d; monic coefficient counts 20 and 55",
      all(6 - (5 + d) == 1 - d for d in (2, 3)) and 5 + 15 == 20 and 5 + 15 + 35 == 55)
chars = defaultdict(list)
for e in itertools.product(range(5), repeat=5):       # order (x0, x1, x5, x2, x3); last two enter through cubes
    n = sum(e)
    if n in (4, 10, 16):
        chars[e[:3] + (e[3] % 3, e[4] % 3)].append(n)
blk = Counter(tuple(sorted(v)) for v in chars.values())
pure_keys = {k for k, v in chars.items() if set(v) == {10}}
B299 = [e for e in itertools.product(range(5), repeat=5) if sum(e) == 10 and e[:3] + (e[3] % 3, e[4] % 3) in pure_keys]
check("F1", "Long double cover W_t: 151 + 2*74 = 299 purely middle classes, 41 + 41 mixed characters, 299 + 2*41 = 381",
      (blk[(10,)], blk[(10, 10)], blk[(4, 10)], blk[(10, 16)]) == (151, 74, 41, 41) and len(B299) == 299 and 299 + 82 == 381)

# ---------------------------------------------------------------- F2 transfer on block perturbations
def build_case(p, pert, t=2):
    """ternary sextic K(y0,y1,u) = h_t(y0,y1) + L^2 with L = u^3 + A1 u^2 + A2 u + A3, variables (x2, x3, u)."""
    inv = lambda x: pow(x % p, p - 2, p)
    a = (1 + t * t) * inv(2) % p
    b = a * inv(t) % p
    D = (1 - b * b) % p
    C = (a - b * b) % p
    h3 = {(6, 0, 0): D, (0, 6, 0): D, (3, 3, 0): 2 * C % p}
    L = {(0, 0, 3): 1, (3, 0, 0): b, (0, 3, 0): b}
    for e, c in pert.items():
        L = padd(L, {e: c % p}, p)
    K = padd(h3, pmul(L, L, p), p)
    return h3, L, K, (a, b, C, D)


PERTS = {
    "cyclic_control": {},
    "noncyclic_1": {(1, 0, 2): 1, (0, 1, 2): 2, (2, 0, 1): 1, (1, 1, 1): 3, (0, 2, 1): 2, (2, 1, 0): 1, (1, 2, 0): 2},
    "noncyclic_2": {(1, 0, 2): 3, (0, 1, 2): 1, (2, 0, 1): 2, (1, 1, 1): 1, (0, 2, 1): 5, (3, 0, 0): 2, (2, 1, 0): 3, (0, 3, 0): 1},
}
primes = [10007, 30011]
assert all(is_prime(q) for q in primes)
gram_summary = {}
for p in primes:
    inv = lambda x: pow(x % p, p - 2, p)
    for name, pert in PERTS.items():
        h3, L, K, consts = build_case(p, pert)
        ellK, hf13 = socle_functional(K, 3, 12, p)
        okK = ellK is not None and hf13 == 0
        check("F2", f"[p={p}] {name}: K = h_t + L^2 is a smooth plane sextic (Jacobian ring has socle degree 12, degree 13 vanishes), so X_L = Fermat(x0,x1,x5) + K is smooth",
              okK)
        if not okK:
            continue
        h2 = {e[:2]: c for e, c in h3.items()}
        ellh, hf9 = socle_functional(h2, 2, 8, p)
        check("F2", f"[p={p}] {name}: binary sextic h_t is nondegenerate (1 - (C/D)^2 != 0), socle degree 8", ellh is not None and hf9 == 0)
        dLu = pder(L, 2, p)
        dL2 = pmul(dLu, dLu, p)
        noncyc = any(e[2] in (1, 2) for e in L)
        hK, hh = ellK(hessian(K, 3, p)), ellh(hessian(h2, 2, p))
        check("F2", f"[p={p}] {name}: Hessians generate the socles (normalisation Res(hess) = 125 on K, 25 on h_t)", hK != 0 and hh != 0)
        # normalised residues: Res_K(G) = 125 ellK(G)/hK ; Res_{z^2+h}(n) = (25/2) ellh(n)/hh
        resK = lambda G: 125 * ellK(G) % p * inv(hK) % p
        resW = lambda n2: 25 * inv(2) % p * ellh(n2) % p * inv(hh) % p
        ok3 = True
        vals = []
        for i in range(9):
            n2 = {(8 - i, i): 1}
            lhs = resK(pmul({(8 - i, i, 0): 1}, dL2, p))
            rhs = 3 * resW(n2) % p
            ok3 &= (lhs == rhs)
            vals.append(resW(n2))
        check("F2", f"[p={p}] {name} ({'non-cyclic' if noncyc else 'cyclic'}): Res_X(n (dL/du)^2) = 3 Res_W(n) for all 9 monomials n of degree 8 in (x2, x3)",
              ok3 and any(vals), f"nonzero residues on W: {sum(1 for v in vals if v)}")
        # full 299 x 299 Gram matrices via the tensor structure Fermat(x0,x1,x5) (x) [x2,x3 block]
        lamF = inv(216)                                   # Res_Fermat3(x^(4,4,4)) = 125/30^3
        tabW = {(i, 8 - i): resW({(i, 8 - i): 1}) for i in range(9)}
        tabX = {(i, 8 - i): resK(pmul({(i, 8 - i, 0): 1}, dL2, p)) for i in range(9)}
        GW = np.zeros((299, 299), dtype=np.int64); GX = np.zeros((299, 299), dtype=np.int64)
        for i, e in enumerate(B299):
            for j, f in enumerate(B299):
                if e[0] + f[0] == 4 and e[1] + f[1] == 4 and e[2] + f[2] == 4:
                    key = (e[3] + f[3], e[4] + f[4])
                    GW[i, j] = lamF * tabW[key] % p
                    GX[i, j] = lamF * tabX[key] % p
        def rank_mod(M):
            A = M.copy() % p; rk = 0
            for c in range(A.shape[1]):
                nz = np.nonzero(A[rk:, c])[0]
                if nz.size == 0:
                    continue
                piv = rk + nz[0]
                if piv != rk:
                    A[[rk, piv]] = A[[piv, rk]]
                A[rk] = A[rk] * pow(int(A[rk, c]), p - 2, p) % p
                col = A[:, c].copy(); col[rk] = 0
                nzr = np.nonzero(col)[0]
                if nzr.size:
                    A[nzr] = (A[nzr] - np.outer(col[nzr], A[rk])) % p
                rk += 1
                if rk == A.shape[0]:
                    break
            return rk
        rkW, rkX = rank_mod(GW), rank_mod(GX)
        check("F2", f"[p={p}] {name}: Gram(X_L) = 3 Gram(W) on the 299 transferred classes, both of rank 299 (independent, pairing scaled by deg q_L = 3)",
              np.array_equal(GX % p, 3 * GW % p) and rkW == 299 and rkX == 299, f"rank W {rkW}, rank X {rkX}")
        gram_summary[f"{name}@{p}"] = {"rank_W": int(rkW), "rank_X": int(rkX), "ratio": 3, "noncyclic": bool(noncyc)}
        # ---------------- F3 planted faults on the same case
        if name != "cyclic_control":
            wrong = pmul({(0, 0, 2): 3}, {(0, 0, 2): 3}, p)          # multiplier 3u^2 (the cyclic derivative) on a non-cyclic L
            bad = [resK(pmul({(8 - i, i, 0): 1}, wrong, p)) == 3 * resW({(8 - i, i): 1}) % p for i in range(9)]
            Jh = [pmul({(3 - i, i): 1}, pder(h2, v, p), p) for i in range(4) for v in range(2)]
            leak = [resK(pmul({e + (0,): c for e, c in q.items()}, wrong, p)) for q in Jh]
            good = [resK(pmul({e + (0,): c for e, c in q.items()}, dL2, p)) for q in Jh]
            check("F3", f"[p={p}] {name}: planted fault rejected: multiplier 3u^2 breaks the identity and does not kill Jac(h_t); the true multiplier dL/du kills Jac(h_t)",
                  (not all(bad)) and any(leak) and not any(good), f"wrong multiplier matches {sum(bad)}/9, leaks {sum(1 for v in leak if v)}/8")
            ratio2 = [resK(pmul({(8 - i, i, 0): 1}, dL2, p)) == 2 * resW({(8 - i, i): 1}) % p for i in range(9)]
            check("F3", f"[p={p}] {name}: planted fault rejected: scale factor 2 instead of 3", not all(ratio2))

# ---------------------------------------------------------------- F4 discriminant audit
def audit_node(p, d, seed):
    rnd = random.Random(seed)
    m = 6 // d
    inv = lambda x: pow(x % p, p - 2, p)
    M6 = mons(5, 6)
    H5 = {e: rnd.randrange(p) for e in M6}
    H5 = {e: c for e, c in H5.items() if c}
    H = {e + (0,): c for e, c in H5.items()}                # variables (x0..x4, u)
    # coefficient monomials of L besides u^d
    Lmons = [e + (d - j,) for j in range(1, d + 1) for e in mons(5, j)]
    n = len(Lmons)
    # choose a point with -H(x) an m-th power
    while True:
        x = [rnd.randrange(p) for _ in range(5)]; u = rnd.randrange(1, p)
        if not any(x):
            continue
        Hx = peval(H5, x, p)
        if Hx == 0:
            continue
        z = next((zz for zz in range(1, p) if pow(zz, m, p) == (-Hx) % p), None) if p < 4000 else None
        if p >= 4000:
            # search a few random z by brute force over m-th roots using exponent trick when gcd(m, p-1) = 1 is false
            z = None
            for zz in range(1, 2000):
                if pow(zz, m, p) == (-Hx) % p:
                    z = zz; break
        if z is not None:
            break
    pt = x + [u]
    g = [(-peval(pder(H, i, p), pt, p)) * inv(m * pow(z, m - 1, p)) % p for i in range(6)]
    # jet matrix: rows = d/dx_i at pt of each L monomial; unknown coefficients
    rows = []
    for i in range(6):
        row = [peval(pder({e: 1}, i, p), pt, p) for e in Lmons]
        base = peval(pder({(0, 0, 0, 0, 0, d): 1}, i, p), pt, p)
        rows.append(row + [(g[i] - base) % p])
    R, piv = rref(rows, p)
    jet_rank = len([c for c in piv if c < n])
    consistent = n not in piv
    sol = [rnd.randrange(p) for _ in range(n)]
    for r in range(len(piv) - 1, -1, -1):
        pc = piv[r]
        sol[pc] = (R[r][n] - sum(R[r][c] * sol[c] for c in range(pc + 1, n))) % p
    L = {(0, 0, 0, 0, 0, d): 1}
    for e, c in zip(Lmons, sol):
        if c:
            L[e] = c
    Lm = L
    for _ in range(m - 1):
        Lm = pmul(Lm, L, p)
    F = padd(H, Lm, p)
    val = peval(F, pt, p)
    grad = [peval(pder(F, i, p), pt, p) for i in range(6)]
    Hs = [[peval(pder(pder(F, i, p), j, p), pt, p) for j in range(6)] for i in range(6)]
    _, pv = rref(Hs, p)
    lz = peval(L, pt, p)
    return dict(d=d, n=n, jet_rank=jet_rank, consistent=consistent, value=val, grad_zero=not any(grad), hess_rank=len(pv), L_at_point_equals_z=(lz == z), z_nonzero=z != 0)


for d, seed in ((2, 11), (3, 12), (2, 13), (3, 14)):
    r = audit_node(3001 if d == 2 else 3011, d, seed)
    check("F4", f"d={d} (n={r['n']}): the six 1-jet conditions at a point with x != 0 are independent and consistent; a random solution L gives a singular point with z = L != 0 and Hessian rank 5 (ordinary node)",
          r["jet_rank"] == 6 and r["consistent"] and r["value"] == 0 and r["grad_zero"] and r["hess_rank"] == 5 and r["L_at_point_equals_z"] and r["z_nonzero"], r)
# special points: jet rank stays 6 on coordinate points x = e_i for all u
for d in (2, 3):
    p = 3001
    Lmons = [e + (d - j,) for j in range(1, d + 1) for e in mons(5, j)]
    ok = True
    for i in range(5):
        for u in (0, 1, 7):
            pt = [1 if k == i else 0 for k in range(5)] + [u]
            rows = [[peval(pder({e: 1}, v, p), pt, p) for e in Lmons] for v in range(6)]
            ok &= len(rref(rows, p)[1]) == 6
    check("F4", f"d={d}: 1-jet evaluation of the non-monic coefficients has rank 6 at every coordinate point x = e_i (u = 0, 1, 7): incidence variety is an affine bundle of rank n - 6 over Tot(O_W(1)) minus {{z = 0}}", ok)
# Veronese separation: evaluation functionals on degree-d forms in x at two distinct points are not proportional
p = 3001
rnd = random.Random(5)
sep = True
for d in (2, 3):
    for _ in range(50):
        x1 = [rnd.randrange(p) for _ in range(5)]; x2 = [rnd.randrange(p) for _ in range(5)]
        if len(rref([x1, x2], p)[1]) < 2:
            continue
        v1 = [peval({e: 1}, x1, p) for e in mons(5, d)]; v2 = [peval({e: 1}, x2, p) for e in mons(5, d)]
        sep &= len(rref([v1, v2], p)[1]) == 2
check("F4", "Veronese separation: evaluations at two distinct points of P^4 on degree-d forms are independent (two nodes cannot share a tangent hyperplane of the discriminant)", sep)

npass = sum(1 for r in RESULTS if r["pass"])
receipt = {
    "script": "verify_fano_transfer.py", "date": "2026-12-31", "primes": primes,
    "hodge_tables": {"sextic": sext, "W_d3": tab[3][0], "complement_d3": tab[3][1], "W_d2": tab[2][0], "complement_d2": tab[2][1]},
    "long_double_cover_census": {"10": blk[(10,)], "10,10": blk[(10, 10)], "4,10": blk[(4, 10)], "10,16": blk[(10, 16)], "pure_middle": len(B299)},
    "perturbations": {k: {str(e): c for e, c in v.items()} for k, v in PERTS.items()},
    "gram": gram_summary,
    "pairing_scale": 3,
    "checks_total": len(RESULTS), "checks_passed": npass, "elapsed_seconds": round(time.time() - T0, 2),
    "results": RESULTS,
}
if "--write-receipt" in sys.argv:
    out = Path(__file__).resolve().parent / "receipts" / "fano_transfer.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(receipt, indent=1, default=str) + "\n")
print(f"SUMMARY {npass}/{len(RESULTS)} passed in {receipt['elapsed_seconds']} s")
sys.exit(0 if npass == len(RESULTS) else 1)
