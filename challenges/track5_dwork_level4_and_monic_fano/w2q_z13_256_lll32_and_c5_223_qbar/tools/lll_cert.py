#!/usr/bin/env python3
"""Certified lattice bounds on minimal polynomials of 13-adically known numbers (Wave 2q, Task 1.2).

For kappa known modulo N = 13^K and a degree bound d, the relation lattice is

    L_d(N) = { c in Z^(d+1) : c_0 + c_1 kappa + ... + c_d kappa^d = 0 mod N },

of index exactly N in Z^(d+1) (the map c -> sum c_j kappa^j mod N is onto, since e_0 maps to 1).
Every integer polynomial of degree at most d that vanishes at kappa in Z_13, in particular every
multiple of the minimal polynomial of an algebraic kappa, is a vector of L_d(N).

Reduction. The lattice is built by feeding precision: start from the Hermite basis of L_d(13^m0),
reduce, and repeatedly pass to the sublattice L_d(13^(m+s)) of L_d(13^m), which is the kernel of
c -> (sum c_j kappa^j) / 13^m mod 13^s; a basis of that kernel is written down exactly from any basis
vector whose value is a unit. Each stage is reduced by an L^2-style LLL (delta = 0.99, eta = 0.51):
the Gram matrix is kept as exact integers and updated exactly under every row operation, and only the
Cholesky factor used to take decisions is floating point. Every basis vector is an exact lattice vector
at every moment.

Certificate. The final basis is checked with exact integer arithmetic only:
  * every row satisfies the congruence modulo N;
  * the Gram determinant equals N^2, so the rows span all of L_d(N) and not a sublattice;
  * the integral Gram-Schmidt data d_i (leading Gram minors) give ||b_i*||^2 = d_(i+1) / d_i exactly,
    the size and Lovasz conditions are verified exactly (eta 0.52, delta 0.98), and
  * lambda_1(L)^2 >= min_i ||b_i*||^2, which holds for every basis.
Hence no nonzero integer polynomial of degree <= d with P(kappa) = 0 has Euclidean norm below
beta = min ||b_i*||, and no such polynomial has height (max |c_j|) below beta / sqrt(d + 1).

No third party libraries.
"""
import argparse
import json
import math
import random
import sys
import time
from fractions import Fraction

LB = 13 ** 8


def from_limbs(limbs):
    v = 0
    for i, x in enumerate(limbs):
        v += int(x) * LB ** i
    return v


# ----------------------------------------------------------------------------------------------
# L^2-style LLL on an exact integer Gram matrix
# ----------------------------------------------------------------------------------------------
def lll_reduce(B, delta=0.99, eta=0.51, max_iter=10 ** 7):
    """Reduce the integer basis B in place. Returns (B, iterations, swaps)."""
    n = len(B)
    if n <= 1:
        return B, 0, 0
    dim = len(B[0])
    G = [[0] * n for _ in range(n)]
    for i in range(n):
        bi = B[i]
        for j in range(i + 1):
            bj = B[j]
            s = 0
            for t in range(dim):
                s += bi[t] * bj[t]
            G[i][j] = s
            G[j][i] = s
    # Decision arithmetic: IEEE doubles while every Gram entry stays below 2^1000, otherwise 40-digit
    # decimals, whose exponent range is unbounded. A genuine relation makes the basis span a huge range
    # of lengths, so no common rescaling is used: it would flush the short vector to zero.
    maxbits = max(abs(G[i][i]).bit_length() for i in range(n))
    if maxbits <= 1000:
        fl = float
        zero = 0.0
        dlt, et, half = float(delta), float(eta), 0.5
    else:
        import decimal
        ctx = decimal.Context(prec=40, Emax=10 ** 9, Emin=-10 ** 9)
        decimal.setcontext(ctx)
        fl = decimal.Decimal
        zero = decimal.Decimal(0)
        dlt, et, half = decimal.Decimal(str(delta)), decimal.Decimal(str(eta)), decimal.Decimal("0.5")

    r = [[zero] * n for _ in range(n)]
    mu = [[zero] * n for _ in range(n)]

    def chol_row(i):
        ri = r[i]
        mui = mu[i]
        Gi = G[i]
        for j in range(i):
            s = fl(Gi[j])
            rj = r[j]
            muj = mu[j]
            for l in range(j):
                s -= muj[l] * ri[l]
            ri[j] = s
            if not rj[j] > 0:
                raise ArithmeticError("non positive Gram-Schmidt norm in the decision arithmetic")
            mui[j] = s / rj[j]
        s = fl(Gi[i])
        for l in range(i):
            s -= mui[l] * ri[l]
        ri[i] = s

    def row_sub(k, j, X):
        # b_k <- b_k - X b_j, with the exact Gram update
        bk, bj = B[k], B[j]
        for t in range(dim):
            bk[t] -= X * bj[t]
        Gkj = G[k][j]
        Gjj = G[j][j]
        for l in range(n):
            if l != k:
                v = G[k][l] - X * G[j][l]
                G[k][l] = v
                G[l][k] = v
        G[k][k] = G[k][k] - 2 * X * Gkj + X * X * Gjj

    chol_row(0)
    k = 1
    it = 0
    swaps = 0
    while k < n:
        it += 1
        if it > max_iter:
            raise RuntimeError("LLL iteration cap reached")
        # size reduction of b_k, repeated until the float data certify |mu| <= eta
        for _pass in range(200):
            chol_row(k)
            muk = mu[k]
            if all(abs(muk[j]) <= et for j in range(k)):
                break
            for j in range(k - 1, -1, -1):
                m = muk[j]
                if abs(m) > half:
                    X = int(round(m))
                    if X:
                        row_sub(k, j, X)
                        muj = mu[j]
                        for l in range(j):
                            muk[l] -= X * muj[l]
                        muk[j] -= X
        # Lovasz condition
        if dlt * r[k - 1][k - 1] > r[k][k] + mu[k][k - 1] ** 2 * r[k - 1][k - 1]:
            B[k], B[k - 1] = B[k - 1], B[k]
            G[k], G[k - 1] = G[k - 1], G[k]
            for row in G:
                row[k], row[k - 1] = row[k - 1], row[k]
            swaps += 1
            k = max(k - 1, 1)
            chol_row(k - 1)
        else:
            k += 1
    return B, it, swaps


# ----------------------------------------------------------------------------------------------
# exact certificate
# ----------------------------------------------------------------------------------------------
def integral_gso(B):
    """Leading Gram minors d_0 .. d_n and the integers lambda_ij = d_(j+1) mu_ij (exact)."""
    n = len(B)
    dim = len(B[0])
    G = [[sum(B[i][t] * B[j][t] for t in range(dim)) for j in range(n)] for i in range(n)]
    d = [1] + [0] * n
    lam = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            u = G[i][j]
            for l in range(j):
                num = d[l + 1] * u - lam[i][l] * lam[j][l]
                q, rem = divmod(num, d[l])
                if rem:
                    raise ArithmeticError("non exact division in integral Gram-Schmidt")
                u = q
            if j < i:
                lam[i][j] = u
            else:
                d[i + 1] = u
    return d, lam


def certify(B, kappa, N, d):
    n = len(B)
    member = all(sum(B[i][j] * pow(kappa, j, N) for j in range(d + 1)) % N == 0 for i in range(n))
    dd, lam = integral_gso(B)
    index_ok = dd[n] == N * N
    bstar2 = [Fraction(dd[i + 1], dd[i]) for i in range(n)]
    size_ok = True
    for i in range(n):
        for j in range(i):
            if abs(Fraction(lam[i][j], dd[j + 1])) > Fraction(52, 100):
                size_ok = False
    lov_ok = True
    for i in range(1, n):
        m = Fraction(lam[i][i - 1], dd[i])
        if bstar2[i] + m * m * bstar2[i - 1] < Fraction(98, 100) * bstar2[i - 1]:
            lov_ok = False
    beta2 = min(bstar2)
    return {"members_ok": member, "index_is_N": index_ok, "size_reduced_exact": size_ok,
            "lovasz_exact": lov_ok, "beta_squared": beta2}


def isqrt_floor_frac(fr):
    """floor(sqrt(p/q)) for a positive Fraction."""
    p, q = fr.numerator, fr.denominator
    return math.isqrt(p // q) if p // q > 0 else 0


# ----------------------------------------------------------------------------------------------
# the relation lattice, built by feeding precision
# ----------------------------------------------------------------------------------------------
def relation_basis(kappa, K, d, m0=8, s=8, stats=None):
    N0 = 13 ** min(m0, K)
    B = [[0] * (d + 1) for _ in range(d + 1)]
    B[0][0] = N0
    for j in range(1, d + 1):
        B[j][j] = 1
        B[j][0] = (-pow(kappa, j, N0)) % N0
    m = min(m0, K)
    tot_it = tot_sw = 0
    B, it, sw = lll_reduce(B)
    tot_it += it
    tot_sw += sw
    while m < K:
        step = min(s, K - m)
        M = 13 ** (m + step)
        pw = [pow(kappa, j, M) for j in range(d + 1)]
        base = 13 ** m
        t = []
        for row in B:
            v = sum(row[j] * pw[j] for j in range(d + 1)) % M
            assert v % base == 0
            t.append(v // base)
        # peel digits that every basis vector already satisfies
        while step > 0 and all(x % 13 == 0 for x in t):
            t = [x // 13 for x in t]
            step -= 1
            m += 1
        if step == 0:
            continue
        mod = 13 ** step
        units = [i for i in range(len(B)) if t[i] % 13]
        kk = min(units, key=lambda i: sum(x * x for x in B[i]))
        inv = pow(t[kk], -1, mod)
        nb = []
        for i in range(len(B)):
            if i == kk:
                continue
            c = (t[i] * inv) % mod
            if c > mod // 2:
                c -= mod
            nb.append([B[i][j] - c * B[kk][j] for j in range(d + 1)])
        nb.append([mod * x for x in B[kk]])
        B, it, sw = lll_reduce(nb)
        tot_it += it
        tot_sw += sw
        m += step
    if stats is not None:
        stats["iterations"] = tot_it
        stats["swaps"] = tot_sw
    return B


def test_value(kappa, K, d):
    N = 13 ** K
    t0 = time.time()
    st = {}
    B = relation_basis(kappa % N, K, d, stats=st)
    cert = certify(B, kappa % N, N, d)
    best = min(B, key=lambda v: sum(x * x for x in v))
    h = max(abs(x) for x in best)
    exact_rel = sum(best[j] * pow(kappa, j, N) for j in range(d + 1)) % N == 0
    beta2 = cert["beta_squared"]
    beta = isqrt_floor_frac(beta2)
    hbound = isqrt_floor_frac(beta2 / (d + 1))
    # Gaussian heuristic for the shortest vector of a lattice of determinant N in dimension d + 1
    n = d + 1
    log10_gh = 0.5 * math.log10(n / (2 * math.pi * math.e)) + K * math.log10(13) / n
    return {
        "degree": d,
        "shortest_found": best if h < 10 ** 6 else None,
        "shortest_found_height": h,
        "shortest_found_height_log10": round(math.log10(h), 3) if h > 0 else None,
        "shortest_is_relation": exact_rel,
        "certificate": {k: v for k, v in cert.items() if k != "beta_squared"},
        "certified_norm_lower_bound": beta,
        "certified_height_lower_bound": hbound,
        "certified_height_lower_bound_log10": round(math.log10(hbound), 3) if hbound > 0 else None,
        "gaussian_heuristic_log10": round(log10_gh, 3),
        "pigeonhole_threshold_log10": round(K * math.log10(13) / n, 3),
        "lll_swaps": st.get("swaps"),
        "seconds": round(time.time() - t0, 2),
    }


# ----------------------------------------------------------------------------------------------
# positive controls: algebraic numbers with known small minimal polynomials
# ----------------------------------------------------------------------------------------------
def poly_mod(f, g, p):
    f = [x % p for x in f]
    while f and f[-1] == 0:
        f.pop()
    inv = pow(g[-1], -1, p)
    while len(f) >= len(g):
        c = (f[-1] * inv) % p
        sh = len(f) - len(g)
        for i in range(len(g)):
            f[sh + i] = (f[sh + i] - c * g[i]) % p
        while f and f[-1] == 0:
            f.pop()
    return f


def poly_mulmod(a, b, g, p):
    r = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    return poly_mod(r, g, p)


def poly_gcd(a, b, p):
    a = [x % p for x in a]
    b = [x % p for x in b]
    while a and a[-1] == 0:
        a.pop()
    while b and b[-1] == 0:
        b.pop()
    while b:
        a, b = b, poly_mod(a, b, p)
    return a


def irreducible_mod_p(f, p):
    """Ben-Or test over F_p for a monic f given low to high."""
    n = len(f) - 1
    x = [0, 1]
    xp = x[:]
    for i in range(1, n // 2 + 1):
        # xp <- xp^p mod f
        res = [1]
        base = xp[:]
        e = p
        while e:
            if e & 1:
                res = poly_mulmod(res, base, f, p)
            base = poly_mulmod(base, base, f, p)
            e >>= 1
        xp = res
        h = xp[:] + [0] * max(0, 2 - len(xp))
        h[1] = (h[1] - 1) % p
        g = poly_gcd(f, h, p)
        if len(g) > 1:
            return False
    return True


def hensel_root(f, r0, K):
    N = 13 ** K
    x = r0
    prec = 1
    while prec < K:
        prec = min(2 * prec, K)
        M = 13 ** prec
        fx = sum(c * pow(x, i, M) for i, c in enumerate(f)) % M
        dfx = sum(i * c * pow(x, i - 1, M) for i, c in enumerate(f) if i) % M
        x = (x - fx * pow(dfx, -1, M)) % M
    assert sum(c * pow(x, i, N) for i, c in enumerate(f)) % N == 0
    return x


def control_polynomial(deg):
    """First x^deg + a x^k + b, in a fixed order, irreducible over Q (by a prime), with a simple
    root modulo 13."""
    for k in (1, 2, 3):
        for a in (1, -1, 2, -2, 3, -3):
            for b in (1, -1, 2, -2, 3, -3, 5, -5):
                if k >= deg:
                    continue
                f = [0] * (deg + 1)
                f[deg] = 1
                f[k] += a
                f[0] += b
                roots = [r for r in range(13) if sum(c * r ** i for i, c in enumerate(f)) % 13 == 0]
                simple = [r for r in roots if sum(i * c * r ** (i - 1) for i, c in enumerate(f) if i) % 13]
                if not simple:
                    continue
                prime = None
                for p in (2, 3, 5, 7, 11, 17, 19, 23, 29, 31, 37, 41, 43, 47):
                    if irreducible_mod_p(f, p):
                        prime = p
                        break
                if prime is None:
                    continue
                return f, simple[0], prime
    raise RuntimeError("no control polynomial found for degree %d" % deg)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lift", required=True, help="lift256 output with cross ratios")
    ap.add_argument("--degrees", default="1-8", help="e.g. 1-32 or 1,2,4,8,16,32")
    ap.add_argument("--count", type=int, default=2, help="number of distinct cross ratios")
    ap.add_argument("--controls", default="", help="control degrees, e.g. 2,8,16,32")
    ap.add_argument("--random-control", action="store_true")
    ap.add_argument("--out", default="")
    a = ap.parse_args()
    degs = []
    for part in a.degrees.split(","):
        if "-" in part:
            lo, hi = part.split("-")
            degs.extend(range(int(lo), int(hi) + 1))
        elif part:
            degs.append(int(part))
    data = json.load(open(a.lift))
    K = int(data["K"])
    N = 13 ** K
    res = {"K": K, "modulus": "13^%d" % K, "degrees": degs, "cases": [], "controls": []}
    t0 = time.time()
    # controls first: they calibrate what "found" means at this precision
    if a.controls:
        for dc in [int(x) for x in a.controls.split(",") if x]:
            f, r0, prime = control_polynomial(dc)
            kap = hensel_root(f, r0, K)
            tests = [test_value(kap, K, dc)]
            if dc > 1:
                tests.append(test_value(kap, K, dc - 1))
            t_at = tests[0]
            found = t_at["shortest_found"]
            recovered = found is not None and (found == f or found == [-x for x in f])
            res["controls"].append({
                "kind": "root of an irreducible polynomial",
                "polynomial_low_to_high": f, "irreducible_mod": prime, "root_mod_13": r0,
                "degree": dc, "tests": tests,
                "recovered_exactly_at_its_degree": recovered,
                "not_found_below_its_degree": (dc == 1 or tests[1]["certified_height_lower_bound"] > 10 ** 3),
            })
            print("[control] degree %d recovered=%s (%.1fs)" % (dc, recovered, time.time() - t0), flush=True)
        # rational control 7/11 at degree 1
        rat = (7 * pow(11, -1, N)) % N
        t1 = test_value(rat, K, 1)
        res["controls"].append({"kind": "rational 7/11", "degree": 1, "tests": [t1],
                                "recovered_exactly_at_its_degree": t1["shortest_found"] in ([-7, 11], [7, -11])})
    if a.random_control:
        rng = random.Random(20270102)
        rnd = rng.randrange(1, N)
        rtests = [test_value(rnd, K, d) for d in degs]
        res["controls"].append({"kind": "pseudo-random 13-adic number, seed 20270102", "tests": rtests,
                                "nothing_found": all(t["certified_height_lower_bound"] > 10 ** 3 for t in rtests)})
        print("[control] random done (%.1fs)" % (time.time() - t0), flush=True)
    seen = set()
    for c in data["cross_ratios"]:
        kap = from_limbs(c["kappa"]) % N
        if kap in seen:
            continue
        seen.add(kap)
        if len(res["cases"]) >= a.count:
            break
        tests = []
        for d in degs:
            tests.append(test_value(kap, K, d))
            print("[kappa %d] degree %d: certified height bound 10^%s (%.1fs)"
                  % (len(res["cases"]), d, tests[-1]["certified_height_lower_bound_log10"], time.time() - t0),
                  flush=True)
        res["cases"].append({"surface": c["surface"], "factor": c["factor"], "kinds": c["kinds"],
                             "kappa_mod_13": kap % 13, "tests": tests})
    allc = [t for c in res["cases"] for t in c["tests"]]
    res["summary"] = {
        "all_certificates_valid": all(t["certificate"]["members_ok"] and t["certificate"]["index_is_N"] and
                                      t["certificate"]["size_reduced_exact"] and t["certificate"]["lovasz_exact"]
                                      for t in allc + [t for c in res["controls"] for t in c["tests"]]),
        "controls_recovered": all(c.get("recovered_exactly_at_its_degree", True) for c in res["controls"]),
        "min_certified_height_bound_log10_by_degree": {
            str(d): min(t["certified_height_lower_bound_log10"] for t in allc if t["degree"] == d) for d in degs
        } if allc else {},
        "seconds": round(time.time() - t0, 1),
    }
    txt = json.dumps(res, indent=1)
    if a.out:
        open(a.out, "w").write(txt + "\n")
    print(json.dumps(res["summary"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
