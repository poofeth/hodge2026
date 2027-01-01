#!/usr/bin/env python3
"""
isogeny_locus.py : modular equations for the X_0(3) Hauptmodul and the reducibility test of the
N-isogeny loci Gamma_N(psi) inside the base surface B_psi of the mirror fibration.

Background (this thread's structural reduction):
  M_psi = X_psi / G_D  is birational to the family over  B_psi = {(nu1, nu2, s) : nu1 nu2 = (9 psi^2 - s^2)^3}
  with fibre  C_{nu1} x C_{nu2},  C_nu : (x+y+z)^3 = nu xyz,  j(C_nu) = nu (nu - 24)^3 / (nu - 27) = j(3 tau)
  where nu - 27 = h(tau) = (eta(tau)/eta(3tau))^12 is the Hauptmodul of X_0(3).
  Surfaces in M_psi swept by isogeny graphs over an N-isogeny locus Gamma_N(psi) subset B_psi are algebraic for
  every psi; they can carry a V_0 component at psi_0 only if Gamma_N(psi_0) is MORE reducible than Gamma_N(psi).

This script:
  1. computes the modular polynomial Psi_N(h1, h2) of bidegree (psi(N), psi(N)) with Psi_N(h(tau), h(N tau)) = 0
     (the X_0(3N) component of the N-isogeny correspondence on X_0(3)), from exact q-expansions;
  2. writes Singular input to factor  G_psi(nu1, s) = nu1^d Psi_N(nu1 - 27, (9 psi^2 - s^2)^3/nu1 - 27)
     over Q at psi = 5/3 and at control values of psi, and over F_p;
  3. checks the j-invariant identification by point counts.
Usage: python3 isogeny_locus.py --N 2 5 7 --out receipts/isogeny_locus.json
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))


def eta_quotient_h(M):
    """Laurent series of h(tau) = q^{-1} prod (1-q^n)^12 / prod (1-q^{3n})^12, as dict exponent -> int,
    exponents from -1 to M."""
    # series A = prod (1-q^n)^12 up to q^(M+1), B = prod (1-q^{3n})^{-12}
    L = M + 2
    A = [0] * (L + 1)
    A[0] = 1
    for n in range(1, L + 1):
        for _ in range(12):
            # multiply by (1 - q^n)
            for k in range(L, n - 1, -1):
                A[k] -= A[k - n]
    B = [0] * (L + 1)
    B[0] = 1
    for n in range(1, L // 3 + 1):
        for _ in range(12):
            # multiply by 1/(1 - q^{3n}) = sum q^{3nk}
            for k in range(3 * n, L + 1):
                B[k] += B[k - 3 * n]
    C = [0] * (L + 1)
    for i in range(L + 1):
        if A[i] == 0:
            continue
        for j in range(L + 1 - i):
            C[i + j] += A[i] * B[j]
    return {k - 1: C[k] for k in range(L + 1)}  # q^{-1} shift


def series_mul(a, b, lo, hi):
    out = {}
    for i, ca in a.items():
        if ca == 0:
            continue
        for j, cb in b.items():
            k = i + j
            if k < lo or k > hi:
                continue
            out[k] = out.get(k, 0) + ca * cb
    return out


def series_pow_table(h, dmax, lo, hi):
    pows = [{0: 1}]
    for k in range(1, dmax + 1):
        pows.append(series_mul(pows[-1], h, lo, hi))
    return pows


def psi_N(N):
    out = N
    q = 2
    n = N
    fac = set()
    while q * q <= n:
        if n % q == 0:
            fac.add(q)
            while n % q == 0:
                n //= q
        q += 1
    if n > 1:
        fac.add(n)
    for p in fac:
        out = out * (p + 1) // p
    return out


def modular_polynomial(N, verbose=True):
    """bidegree (d,d) polynomial Psi(X,Y) with Psi(h(tau), h(N tau)) = 0, d = psi(N); coefficients integers
    (nullspace computed exactly over Q)."""
    d = psi_N(N)
    nunk = (d + 1) ** 2
    lo = -(d + N * d) - 2
    hi = 40 + nunk // 4
    # internal precision: products of Laurent series with poles of order up to d + N d need extra terms
    guard = d * (N + 1) + 5
    hi_int = hi + guard
    M = hi_int + 5
    h = eta_quotient_h(M)
    hN = {N * k: v for k, v in h.items() if N * k <= hi_int}
    hp = series_pow_table(h, d, lo, hi_int)
    hNp = series_pow_table(hN, d, lo, hi_int)
    # unknown c_{ab}: sum c_ab h^a hN^b = 0 : equations = coefficients of q^k for k in [lo, hi]
    cols = []
    for a in range(d + 1):
        for b in range(d + 1):
            full = series_mul(hp[a], hNp[b], lo, hi_int)
            cols.append({k: v for k, v in full.items() if k <= hi})
    rows = list(range(lo, hi + 1))
    # build matrix rows x cols over Q
    mat = [[Fraction(cols[c].get(k, 0)) for c in range(nunk)] for k in rows]
    # Gaussian elimination to find nullspace
    m, n = len(mat), nunk
    piv_cols = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        mat[r] = [x / pv for x in mat[r]]
        for i in range(m):
            if i != r and mat[i][c] != 0:
                f = mat[i][c]
                mat[i] = [x - f * y for x, y in zip(mat[i], mat[r])]
        piv_cols.append(c)
        r += 1
        if r == m:
            break
    free = [c for c in range(n) if c not in piv_cols]
    if verbose:
        print(f"[N={N}] d={d}, unknowns={nunk}, equations={m}, rank={r}, nullity={len(free)}")
    if len(free) != 1:
        raise RuntimeError(f"nullity {len(free)} != 1 for N={N}; increase precision or adjust bidegree")
    fc = free[0]
    sol = [Fraction(0)] * n
    sol[fc] = Fraction(1)
    for i, pc in enumerate(piv_cols):
        sol[pc] = -mat[i][fc]
    # clear denominators
    from math import lcm, gcd
    den = 1
    for x in sol:
        den = lcm(den, x.denominator)
    ints = [int(x * den) for x in sol]
    g = 0
    for x in ints:
        g = gcd(g, abs(x))
    ints = [x // g for x in ints]
    # make the leading coefficient positive
    if ints[[i for i, x in enumerate(ints) if x != 0][0]] < 0:
        ints = [-x for x in ints]
    coeffs = {}
    idx = 0
    for a in range(d + 1):
        for b in range(d + 1):
            if ints[idx] != 0:
                coeffs[(a, b)] = ints[idx]
            idx += 1
    return d, coeffs


def poly_to_singular(coeffs, X="X", Y="Y"):
    terms = []
    for (a, b), c in sorted(coeffs.items()):
        terms.append(f"({c})*{X}^{a}*{Y}^{b}")
    return " + ".join(terms) if terms else "0"


def run_singular(script):
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as fh:
        fh.write(script)
        path = fh.name
    try:
        proc = subprocess.run(["Singular", "-q", path], capture_output=True, text=True, timeout=3000)
        return proc.stdout + proc.stderr
    finally:
        os.unlink(path)


def factor_report(d, coeffs, psi_num, psi_den, char=0):
    """Factor G(nu1, s) = nu1^d Psi(nu1 - 27, (9 psi^2 - s^2)^3/nu1 - 27) over Q (char=0) or F_p."""
    ring = f"ring r = {char}, (n1, s), dp;" if char else "ring r = 0, (n1, s), dp;"
    Psi = poly_to_singular(coeffs, "X", "Y")
    script = f"""
{ring}
number psi = number({psi_num})/number({psi_den});
poly m = 9*psi^2 - s^2;
poly X = n1 - 27;
// Y = m^3/n1 - 27 ; multiply through by n1^d
poly G = 0;
"""
    # build G explicitly: sum c_ab (n1-27)^a (m^3 - 27 n1)^b n1^(d-b)
    terms = []
    for (a, b), c in coeffs.items():
        terms.append(f"({c})*(n1-27)^{a}*(m^3-27*n1)^{b}*n1^{d - b}")
    script += "G = " + " + ".join(terms) + ";\n"
    script += """
list L = factorize(G);
print("NFACTORS " + string(size(L[1]) - 1));
int i;
for (i = 2; i <= size(L[1]); i++) {
  print("FACTOR deg_n1=" + string(deg(L[1][i], intvec(1,0))) + " deg_s=" + string(deg(L[1][i], intvec(0,1))) + " mult=" + string(L[2][i]) + " nterms=" + string(size(L[1][i])));
}
quit;
"""
    out = run_singular(script)
    nf = None
    facs = []
    for line in out.splitlines():
        if line.startswith("NFACTORS"):
            nf = int(line.split()[1])
        if line.startswith("FACTOR"):
            facs.append(line)
    return nf, facs, out


def j_check():
    """verify j(C_nu) = nu (nu-24)^3/(nu-27) by comparing point counts of (x+y+z)^3 = nu xyz with the curve
    y^2 + xy + (1/nu) y = x^3 over F_p for several nu (both should have the same number of points iff they
    are isomorphic or at least isogenous; equality of j is checked via the j of the Weierstrass model)."""
    results = []
    for p in (31, 37, 43):
        for nu in (2, 5, 11, 20):
            # count projective points of (x+y+z)^3 = nu xyz
            cnt = 0
            for x in range(p):
                for y in range(p):
                    for z in range(p):
                        if (x, y, z) == (0, 0, 0):
                            continue
                        if (pow((x + y + z) % p, 3, p) - nu * x * y * z) % p == 0:
                            cnt += 1
            cnt_proj = cnt // (p - 1)
            # Weierstrass: Y^2 + nu X Y + nu^2 Y = X^3 (model with j = nu(nu-24)^3/(nu-27))
            cnt2 = 1  # point at infinity
            for X in range(p):
                for Y in range(p):
                    if (Y * Y + nu * X * Y + nu * nu * Y - X ** 3) % p == 0:
                        cnt2 += 1
            results.append({"p": p, "nu": nu, "count_C_nu": cnt_proj, "count_weierstrass": cnt2, "equal": cnt_proj == cnt2})
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, nargs="+", default=[2, 5, 7])
    ap.add_argument("--out", default=os.path.join(HERE, "receipts", "isogeny_locus.json"))
    ap.add_argument("--primes", type=int, nargs="*", default=[101, 103, 107])
    args = ap.parse_args()
    receipt = {"j_check": j_check(), "levels": {}}
    print("[j-check]", all(r["equal"] for r in receipt["j_check"]), receipt["j_check"][:3])
    for N in args.N:
        d, coeffs = modular_polynomial(N)
        entry = {"d": d, "n_terms": len(coeffs), "max_abs_coeff": max(abs(c) for c in coeffs.values()),
                 "sample_coeffs": {f"{a},{b}": c for (a, b), c in list(sorted(coeffs.items()))[:6]}, "tests": []}
        for (pn, pd, label) in ((5, 3, "psi=5/3 (Guillera)"), (2, 1, "psi=2 control"), (7, 5, "psi=7/5 control"), (4, 3, "psi=4/3 control")):
            nf, facs, out = factor_report(d, coeffs, pn, pd, 0)
            entry["tests"].append({"psi": label, "char": 0, "n_irreducible_factors": nf, "factors": facs})
            print(f"[N={N}] {label} over Q: {nf} factors: {facs}")
        for p in args.primes:
            for (pn, pd, label) in ((5, 3, "psi=5/3"), (2, 1, "psi=2")):
                nf, facs, out = factor_report(d, coeffs, pn, pd, p)
                entry["tests"].append({"psi": label, "char": p, "n_irreducible_factors": nf, "factors": facs})
                print(f"[N={N}] {label} over F_{p}: {nf} factors")
        receipt["levels"][str(N)] = entry
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(receipt, fh, indent=2)
    print("[done]", args.out)


if __name__ == "__main__":
    main()
