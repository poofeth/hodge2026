#!/usr/bin/env python3
"""gdgate.py: Python side of the C++ psi-grading gate src/gd_gate.cpp (Wave 3e, Task 1).

  gate_bin()                       builds src/gd_gate.cpp into .build_cache/gd_gate on demand
  cfg_line(rows, cols, ident)      one configuration in the CFG line format of the enumerators
  run_gate(configs, ...)           runs the C++ gate on a list of (ident, rows, cols); returns one dict per input
  python_gate(rows, cols)          the exact rational gate of lib/gdsolve.py (independent implementation)
  verify_certificate(rows, cols, nu_list, scale)
                                   exact re-verification of a C++ certificate with lib/gdsolve.py: the entries
                                   [side, i, j, e0..e5, value] are mapped onto gdsolve.System variables and
                                   gdsolve.verify_grading is applied (number of violated equations, 0 = valid)
  torsion_certificate(rows, cols)  for a configuration on which N_P is forced to vanish: an explicit integer
                                   combination of nu-constraints equal to m * N_P (exact, checked term by term)

A type is (degree, character) with the character a 6-tuple in (Z/6)^6 normalised by first coordinate 0, as in
lib/gdtypes.py.  Only the standard library and the Wave 3c/3d libraries of this directory are used.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from gdsolve import System, psi_grading, verify_grading  # noqa: E402

SRC = ROOT / "src" / "gd_gate.cpp"
BIN = ROOT / ".build_cache" / "gd_gate"


def build(src: Path, binp: Path, opt="-O2"):
    if binp.exists() and binp.stat().st_mtime >= src.stat().st_mtime:
        return binp
    binp.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    subprocess.run([cxx, opt, "-std=c++20", "-pthread", str(src), "-o", str(binp)], check=True)
    return binp


def gate_bin():
    return build(SRC, BIN)


def cfg_line(rows, cols, ident=""):
    assert len(rows) == len(cols)
    ident = str(ident)
    assert "CFG" not in ident and '"' not in ident and "\\" not in ident and "\n" not in ident
    parts = [ident, "CFG", str(len(rows))] if ident else ["CFG", str(len(rows))]
    for R in rows:
        parts += ["R", str(R[0])] + [str(x) for x in R[1]]
    for K in cols:
        parts += ["C", str(K[0])] + [str(x) for x in K[1]]
    return " ".join(parts)


def run_gate(configs, threads=1, dump=False, stats_only=False, fault=0, timeout=None):
    """configs: iterable of (ident, rows, cols).  Returns a list of dicts in the same order."""
    text = "\n".join(cfg_line(rows, cols, ident) for ident, rows, cols in configs) + "\n"
    args = [str(gate_bin()), f"--threads={threads}"]
    if dump:
        args.append("--dump")
    if stats_only:
        args.append("--stats-only")
    if fault:
        args.append(f"--fault={fault}")
    proc = subprocess.run(args, input=text, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"gd_gate failed ({proc.returncode}): {proc.stderr[:400]}")
    return [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]


def python_gate(rows, cols):
    """exact rational gate (lib/gdsolve.py).  Returns dict(verdict, n_vars, n_eqs, n_terms, n_constraints, ...)"""
    S = System(rows, cols)
    S.build_equations()
    out = {"n_vars": S.nvars, "n_eqs": len(S.eqs), "n_terms": sum(len(t) for t in S.eqs.values())}
    unsat = S.unsatisfiable_diagonal()
    out["unsat_one"] = sum(1 for k in unsat if S.rhs_kind(k) == "one")
    out["unsat_psi"] = sum(1 for k in unsat if S.rhs_kind(k) == "psi")
    if out["unsat_one"]:
        out["verdict"] = "incomplete"
        return out
    if out["unsat_psi"]:
        out["verdict"] = "no_P_term"
        return out
    g = psi_grading(S)
    out["n_constraints"] = g["n_constraints"]
    if g["solvable"]:
        out.update({"verdict": "gradable" if g["verify_violations"] == 0 else "unresolved", "scale": g["scale"],
                    "verify_violations": g["verify_violations"], "nu_min": min(g["nu"]), "nu_max": max(g["nu"])})
    else:
        out["verdict"] = "NOT_GRADABLE"
    return out


def verify_certificate(rows, cols, nu_list, scale, S=None):
    """number of violated equations of the certificate (0 = valid), recomputed with lib/gdsolve.py"""
    if S is None:
        S = System(rows, cols)
        S.build_equations()
    nu = [0] * S.nvars
    for rec in nu_list:
        side, i, j = rec[0], rec[1], rec[2]
        m = tuple(rec[3:9])
        key = ("A" if side == 0 else "B", i, j, m)
        if key not in S.vidx:
            return -1
        nu[S.vidx[key]] = rec[9]
    return verify_grading(S, nu, scale)


# ----------------------------------------------------------------------------------------------------------
# exact torsion certificate
# ----------------------------------------------------------------------------------------------------------
def nu_constraints(S: System):
    """the constraint rows of the nu-system exactly as in gdsolve.psi_grading, with N_P kept as an unknown:
    list of (dict var -> int, coefficient of N_P, description).  Every row is an identity that a grading must
    satisfy:  sum_v row[v] nu(v) + cP * N_P = 0."""
    if S.eqs is None:
        S.build_equations()
    rows = []
    for key, terms in S.eqs.items():
        if not terms:
            continue
        kind = S.rhs_kind(key)
        if kind in ("one", "psi"):
            for (a, b) in terms:
                row = {}
                row[a] = row.get(a, 0) + 1
                row[b] = row.get(b, 0) + 1
                rows.append((row, -1 if kind == "psi" else 0, (key, (a, b), None)))
        else:
            a0, b0 = terms[0]
            for (a, b) in terms[1:]:
                row = {}
                for (c, s) in ((a, 1), (b, 1), (a0, -1), (b0, -1)):
                    row[c] = row.get(c, 0) + s
                row = {c: v for c, v in row.items() if v != 0}
                rows.append((row, 0, (key, (a, b), (a0, b0))))
    return rows


def torsion_certificate(rows, cols, S=None):
    """Exact elimination over Q with tracking of the combinations.  Returns None if N_P is not forced to zero
    (the configuration is gradable over Q), otherwise dict(order_multiple m, combination [(constraint index,
    integer multiplier)], n_constraints_used, verified) with  sum_k mult_k * constraint_k = m * N_P  checked
    exactly.  Slow (Fractions); meant for the few configurations flagged by the C++ gate."""
    if S is None:
        S = System(rows, cols)
        S.build_equations()
    cons = nu_constraints(S)
    NP = S.nvars                                   # column index of N_P
    pivots = {}                                    # col -> (row dict, combination dict)
    for idx, (row, cP, _) in enumerate(cons):
        r = {c: Fraction(v) for c, v in row.items()}
        if cP:
            r[NP] = Fraction(cP)
        comb = {idx: Fraction(1)}
        while r:
            lead = min(r)
            if lead not in pivots:
                break
            prow, pcomb = pivots[lead]
            f = r[lead]
            for c, v in prow.items():
                nv = r.get(c, 0) - f * v
                if nv == 0:
                    r.pop(c, None)
                else:
                    r[c] = nv
            for c, v in pcomb.items():
                nv = comb.get(c, 0) - f * v
                if nv == 0:
                    comb.pop(c, None)
                else:
                    comb[c] = nv
        if not r:
            continue
        lead = min(r)
        inv = 1 / r[lead]
        r = {c: v * inv for c, v in r.items()}
        comb = {c: v * inv for c, v in comb.items()}
        if lead == NP:
            # N_P = 0 is forced: comb . constraints = N_P
            den = 1
            for v in comb.values():
                den = den * v.denominator // __import__("math").gcd(den, v.denominator)
            mult = {c: int(v * den) for c, v in comb.items()}
            g = 0
            for v in mult.values():
                g = __import__("math").gcd(g, abs(v))
            m = den
            if g > 1 and den % g == 0:
                mult = {c: v // g for c, v in mult.items()}
                m = den // g
            # exact check
            tot = {}
            totP = 0
            for c, v in mult.items():
                row, cP, _ = cons[c]
                for x, y in row.items():
                    tot[x] = tot.get(x, 0) + v * y
                totP += v * cP
            tot = {x: y for x, y in tot.items() if y != 0}
            return {"order_multiple": abs(totP), "m_from_elimination": m, "n_constraints_used": len(mult), "verified": (not tot) and totP != 0,
                    "combination": sorted(mult.items()), "constraints": [cons[c][2] for c in sorted(mult)]}
        pivots[lead] = (r, comb)
    return None


def describe_torsion_certificate(S: System, cert):
    """storable form of torsion_certificate: list of [multiplier, tag, p, q, M(6), term a (9 ints), term b (9 ints),
    ref a (9 ints) or None, ref b (9 ints) or None] with variables as [side, i, j, e0..e5] (side 0 = A, 1 = B)"""
    def dv(t):
        side, a, b, mon = S.vars[t]
        return [0 if side == "A" else 1, a, b] + list(mon)
    out = []
    for (idx, mult), (key, t1, t0) in zip(cert["combination"], cert["constraints"]):
        out.append([mult, 0 if key[0] == "AB" else 1, key[1], key[2], list(key[3]), dv(t1[0]), dv(t1[1]),
                    None if t0 is None else dv(t0[0]), None if t0 is None else dv(t0[1])])
    return {"order_multiple": cert["order_multiple"], "rows": out}


def verify_torsion_certificate(rows, cols, cert, S=None):
    """Exact re-check of a stored torsion certificate: every row must be a genuine nu-constraint of the configuration
    (a term of a diagonal x_v^6 or prod x equation, or the difference of two terms of one other equation), and the
    integer combination must equal m * N_P with m = order_multiple != 0.  Returns (valid, m)."""
    if S is None:
        S = System(rows, cols)
        S.build_equations()

    def vid(d):
        return S.vidx.get(("A" if d[0] == 0 else "B", d[1], d[2], tuple(d[3:9])))
    tot, totP = {}, 0
    for (mult, tag, p_, q_, M, ta, tb, ra, rb) in cert["rows"]:
        key = ("AB" if tag == 0 else "BA", p_, q_, tuple(M))
        terms = S.eqs.get(key)
        a, b = vid(ta), vid(tb)
        if terms is None or a is None or b is None or (a, b) not in terms:
            return False, 0
        kind = S.rhs_kind(key)
        if kind in ("one", "psi"):
            if ra is not None:
                return False, 0
            for x in (a, b):
                tot[x] = tot.get(x, 0) + mult
            if kind == "psi":
                totP -= mult
        else:
            if ra is None:
                return False, 0
            a0, b0 = vid(ra), vid(rb)
            if a0 is None or b0 is None or (a0, b0) not in terms:
                return False, 0
            for x, sgn in ((a, 1), (b, 1), (a0, -1), (b0, -1)):
                tot[x] = tot.get(x, 0) + sgn * mult
    if any(v != 0 for v in tot.values()) or totP == 0:
        return False, 0
    return abs(totP) == cert["order_multiple"], abs(totP)
