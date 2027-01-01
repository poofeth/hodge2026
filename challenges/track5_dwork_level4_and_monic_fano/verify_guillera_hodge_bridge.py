#!/usr/bin/env python3
"""
verify_guillera_hodge_bridge.py

Tests the bridge discovered in this thread between Ramanujan/Guillera type formulas and the rational Hodge
classes certified in receipts/hodge_*.json:

    Let omega' be the rational middle Hodge class at z0 (coordinates c in the lattice basis e_k) and let
    Omega, theta Omega, ..., be the periods of the holomorphic form and its theta-derivatives over e_k.
    Write  theta^h Omega = A Omega + B theta Omega + ... + C omega'  (h = (r-1)/2; decomposition F^h = F^{h+1} + H^{h,h}).
    Claim: (A, B) are the rationals  A = -c0/c2,  B = -c1/c2  where  c2 n^2 + c1 n + c0  is the polynomial of the
    Ramanujan type formula  sum_n a_n (c2 n^2 + c1 n + c0) z0^n = const / pi^2  (rank 5), or  A = -c0/c1 for
    sum a_n (c1 n + c0) z0^n = const / pi (rank 3).  Equivalently the operator  c2 theta^2 + c1 theta + c0
    applied to Omega at z0 is exactly proportional to the Hodge class.  Also checks the constant:
        c2 * C * (gamma0 . omega') = kappa * const / pi^2,   kappa := (period of the torus cycle gamma0) / phi0(z0),
    where gamma0 = T0-invariant lattice vector and phi0 is the hypergeometric series, both recomputed here.

Known formulas used (with a_n = prod_k (alpha_k)_n / n!^r):
  Dwork (1/6,1/3,1/2,2/3,5/6):  z0 = (3/5)^6,    532 n^2 + 126 n + 9,   375/(4 pi^2)        [Guillera]
                                z0 = -1/80^3,    5418 n^2 + 693 n + 29, 128 sqrt(5)/pi^2    [Guillera, conjectural]
  (1/2)^5:                      z0 = -1/4,       20 n^2 + 8 n + 1,      8/pi^2              [Guillera]
                                z0 = -1/1024,    820 n^2 + 180 n + 13,  128/pi^2            [Guillera]
  (1/4,1/2,3/4):                z0 = -1/4,       20 n + 3,              8/pi                [Ramanujan]
Negative control: a perturbed polynomial (coefficient +1) must fail the (A, B) test.
Writes receipts/guillera_hodge_bridge_receipt.json.
"""
import glob
import json
import os
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 60
HERE = os.path.dirname(os.path.abspath(__file__))
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459")
SQRT5 = Decimal(5).sqrt()

FORMULAS = {
    ("1/6,1/3,1/2,2/3,5/6", "729/15625"): {"poly": (9, 126, 532), "const": Decimal(375) / 4, "pi_power": 2, "name": "Guillera (3/5)^6"},
    ("1/6,1/3,1/2,2/3,5/6", "-1/512000"): {"poly": (29, 693, 5418), "const": Decimal(128) * SQRT5, "pi_power": 2, "name": "Guillera -1/80^3 (conjectural)"},
    ("1/2,1/2,1/2,1/2,1/2", "-1/4"): {"poly": (1, 8, 20), "const": Decimal(8), "pi_power": 2, "name": "Guillera -1/4"},
    ("1/2,1/2,1/2,1/2,1/2", "-1/1024"): {"poly": (13, 180, 820), "const": Decimal(128), "pi_power": 2, "name": "Guillera -1/1024"},
    ("1/4,1/2,3/4", "-1/4"): {"poly": (3, 20), "const": Decimal(8), "pi_power": 1, "name": "Ramanujan -1/4"},
}


class DC:
    __slots__ = ("re", "im")

    def __init__(self, re, im=Decimal(0)):
        self.re, self.im = Decimal(re), Decimal(im)

    def __add__(self, o):
        return DC(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return DC(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        if isinstance(o, DC):
            return DC(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        d = Decimal(o)
        return DC(self.re * d, self.im * d)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, DC):
            den = o.re * o.re + o.im * o.im
            return DC((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)
        d = Decimal(o)
        return DC(self.re / d, self.im / d)

    def conj(self):
        return DC(self.re, -self.im)

    def __abs__(self):
        return (self.re * self.re + self.im * self.im).sqrt()


def parse_complex(s):
    s = s.strip().strip("()").replace(" ", "")
    if "j" not in s:
        return DC(Decimal(s))
    body = s[:-1]
    idx = None
    for i in range(len(body) - 1, 0, -1):
        if body[i] in "+-" and body[i - 1] not in "eE":
            idx = i
            break
    return DC(Decimal(body[:idx]), Decimal(body[idx:]))


def solve_ls(M, rhs):
    """least squares (normal equations) for complex DC matrices; M: list of rows (lists of DC), rhs: list of DC"""
    n = len(M[0])
    # normal matrix N = M^H M, b = M^H rhs
    N = [[DC(0) for _ in range(n)] for _ in range(n)]
    b = [DC(0) for _ in range(n)]
    for row, y in zip(M, rhs):
        for i in range(n):
            ci = row[i].conj()
            b[i] = b[i] + ci * y
            for j in range(n):
                N[i][j] = N[i][j] + ci * row[j]
    # Gaussian elimination
    A = [N[i][:] + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda i: abs(A[i][c]))
        A[c], A[piv] = A[piv], A[c]
        pv = A[c][c]
        A[c] = [x / pv for x in A[c]]
        for i in range(n):
            if i != c:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]


def hyper_series(alphas, z0, j, nterms=400):
    al = [Fraction(s) for s in alphas.split(",")]
    r = len(al)
    z = Fraction(z0)
    term = Fraction(1)
    tot = Fraction(0)
    for n in range(nterms):
        if n > 0:
            num = Fraction(1)
            for a in al:
                num *= (n - 1 + a)
            term = term * num / Fraction(n) ** r * z
        tot += term * Fraction(n) ** j
        if n > 50 and abs(term) < Fraction(1, 10 ** 70):
            break
    return Decimal(tot.numerator) / Decimal(tot.denominator)


def invariant_vector(T0):
    r = len(T0)
    A = [[Fraction(T0[i][j]) - Fraction(int(i == j)) for j in range(r)] for i in range(r)]
    piv_cols, rr = [], 0
    for c in range(r):
        piv = next((i for i in range(rr, r) if A[i][c] != 0), None)
        if piv is None:
            continue
        A[rr], A[piv] = A[piv], A[rr]
        pv = A[rr][c]
        A[rr] = [x / pv for x in A[rr]]
        for i in range(r):
            if i != rr and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[rr])]
        piv_cols.append(c)
        rr += 1
    free = [c for c in range(r) if c not in piv_cols]
    v = [Fraction(0)] * r
    v[free[0]] = Fraction(1)
    for i, pc in enumerate(piv_cols):
        v[pc] = -A[i][free[0]]
    return v


def main():
    t0 = time.time()
    rec = {"cases": [], "all_passed": True}
    files = sorted(f for f in glob.glob(os.path.join(HERE, "guillera_receipts", "hodge_*.json")) if "verification" not in f)
    for path in files:
        R = json.load(open(path))
        key = (R["operator"]["alphas"], R["z0"])
        if key not in FORMULAS or R["result"].get("relation") is None:
            continue
        fm = FORMULAS[key]
        r = R["operator"]["rank"]
        h = (r - 1) // 2
        P = [[parse_complex(s) for s in row] for row in R["periods_lattice_basis_at_z0"]]
        c = R["result"]["relation"]
        m = [int(x) for x in R["checks"]["intersection_numbers_e_k_dot_delta"]]
        G = [[m[abs(a - b)] for b in range(r)] for a in range(r)]
        Gc = [sum(G[k][b] * c[b] for b in range(r)) for k in range(r)]
        # theta^h P_k = sum_{j<h} X_j theta^j P_k + C (e_k . omega')
        rows = [[P[k][j] for j in range(h)] + [DC(Gc[k])] for k in range(r)]
        rhs = [P[k][h] for k in range(r)]
        sol = solve_ls(rows, rhs)
        resid = max(abs(rhs[k] - sum((rows[k][i] * sol[i] for i in range(h + 1)), DC(0))) for k in range(r))
        poly = fm["poly"]
        lead = poly[-1]
        predicted = [Fraction(-poly[j], lead) for j in range(h)]
        ok_coeffs = True
        coeff_report = []
        for j in range(h):
            pr = Decimal(predicted[j].numerator) / Decimal(predicted[j].denominator)
            err = abs(sol[j] - DC(pr))
            coeff_report.append({"j": j, "computed": f"{sol[j].re:.25f}{sol[j].im:+.3e}j", "predicted": str(predicted[j]), "abs_err": f"{err:.3e}"})
            if err > Decimal("1e-20"):
                ok_coeffs = False
        C = sol[h]
        # constant check
        v = invariant_vector(R["checks"]["T0_lattice_basis"])
        per0 = sum((P[k][0] * int(v[k]) for k in range(r)), DC(0))
        phi0 = hyper_series(key[0], key[1], 0)
        kappa = per0 / phi0
        g_om = sum(int(v[k]) * Gc[k] for k in range(r))
        lhs = C * (lead * g_om)
        rhs_const = kappa * (fm["const"] / PI ** fm["pi_power"])
        err_const = abs(lhs - rhs_const) / abs(rhs_const)
        ok_const = err_const < Decimal("1e-20")
        # direct series check of the formula itself (independent of receipts)
        series_val = sum(Decimal(poly[j]) * hyper_series(key[0], key[1], j) for j in range(len(poly)))
        formula_val = fm["const"] / PI ** fm["pi_power"]
        err_formula = abs(series_val - formula_val) / abs(formula_val)
        # planted fault: perturb the linear coefficient
        bad_pred = Fraction(-(poly[1] + 1), lead) if h >= 2 else Fraction(-(poly[0] + 1), lead)
        bp = Decimal(bad_pred.numerator) / Decimal(bad_pred.denominator)
        fault_detected = abs(sol[1 if h >= 2 else 0] - DC(bp)) > Decimal("1e-6")
        passed = ok_coeffs and ok_const and fault_detected and resid < Decimal("1e-22") and err_formula < Decimal("1e-40")
        case = {"file": os.path.basename(path), "formula": fm["name"], "z0": key[1], "polynomial_c0_c1_c2": list(poly),
                "hodge_class": c, "decomposition_coeffs": coeff_report, "max_residual": f"{resid:.3e}",
                "C": f"{C.re:.20f}{C.im:+.3e}j", "gamma0": [str(x) for x in v], "gamma0_dot_omega": str(g_om),
                "kappa": f"{kappa.re:.20f}{kappa.im:+.3e}j", "constant_relative_error": f"{err_const:.3e}",
                "series_vs_formula_relative_error": f"{err_formula:.3e}", "planted_fault_detected": fault_detected, "passed": passed}
        rec["cases"].append(case)
        rec["all_passed"] &= passed
        print(f"[{'PASS' if passed else 'FAIL'}] {fm['name']}: A,B computed {[cr['computed'][:14] for cr in coeff_report]} predicted {[cr['predicted'] for cr in coeff_report]} "
              f"| const rel err {err_const:.1e} | series check {err_formula:.1e} | (gamma0.omega')={g_om}")
    rec["elapsed_s"] = round(time.time() - t0, 2)
    if not rec["cases"]:
        print("no matching receipts")
        sys.exit(1)
    if os.environ.get("HODGE_WRITE_RECEIPTS") == "1":
        with open(os.path.join(HERE, "guillera_receipts", "guillera_hodge_bridge_receipt.json"), "w") as fh:
            json.dump(rec, fh, indent=2)
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED")
    sys.exit(0 if rec["all_passed"] else 1)


if __name__ == "__main__":
    main()
