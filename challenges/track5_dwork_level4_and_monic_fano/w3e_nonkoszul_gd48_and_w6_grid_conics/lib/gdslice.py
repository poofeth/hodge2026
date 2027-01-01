#!/usr/bin/env python3
"""gdslice.py: the psi-grading gate modulo unipotent gauge (Wave 3e, Task 1).

Setting.  A multiplicity-free, repeat-free type configuration (rows R_i, columns K_j).  Besides the torus, the gauge
group of a factorisation (A, B) contains the unipotent transformations
    row generator (i, k, m):     U = 1 + c m E_ik,  m a monomial of type R_i - R_k (degree >= 1):
                                 A -> U A  (row i += c m row k),   B -> B U^-1  (column k of B -= c m column i of B);
    column generator (i, k, m):  V = 1 + c m E_ik,  m a monomial of type K_i - K_k (degree >= 1):
                                 A -> A V^-1  (column k of A -= c m column i of A),   B -> V B  (row i of B += c m row k).
They map factorisations of F_psi to factorisations of F_psi on the same types.  The type-level gate of Wave 3c
(lib/gdsolve.py) asks for a grading of ALL coefficient variables and can fail because of variables that are pure
gauge.  This module removes such variables by a slice that is valid for EVERY solution, and then asks for a grading
of the remaining ones.

Facts used (multiplicity-free, repeat-free configurations).
 (P) The two factors of a diagonal x_v^6 equation that has exactly one term are nonzero in every solution.  In a
     repeat-free, multiplicity-free configuration these are all coefficients of the power monomials of the power
     cells ("power coefficients"); with repeats or multiplicities only some of them are guaranteed, and only those
     are used below (the set `nz`).
 (Q) A generator with parameter c changes a variable y = target[m mu] by +-c times the source variable z =
     source[mu]; for a given generator and target variable the source variable is unique.  (In a repeat-free
     configuration power coefficients are never targets; in general a variable of `nz` is never taken as a pivot.)

Slice (dynamic triangular peeling).  A set I of variables known to vanish is built step by step, together with a
list of used generators:
   pivot step:   choose an unused generator g and a target y of g whose source is a power coefficient, y not in I,
                 such that every OTHER unused generator that has y as a target has its source for y in I.  Then y
                 is added to I and g is marked used.
   forced step:  an equation with right hand side 0 whose only term without a factor in I is x y, x a power
                 coefficient, puts y into I.
   discard step: an unused generator is marked as never to be used (always allowed; it is needed when two
                 generators can only act on the same targets, for example a row generator and a column generator
                 whose joint action on their two common targets has determinant a b - a' b' = 1 - 1 = 0).
Claim.  Every factorisation on the configuration is gauge equivalent to one in which all variables of the final set
I vanish.  Proof: apply the generators in the order of their pivot steps (discarded generators are never applied),
choosing the parameter of g so that its pivot y becomes 0 (possible by (P), (Q)).  Invariant: after the step of
g_t, all variables put into I up to that step vanish, and they keep vanishing under all later operations.  Indeed
a later generator g_s changes a pivot y_t only by c_s times its source z for y_t; g_s was unused and not discarded
at the step of y_t, so z was in I at that step and vanishes by the invariant; a variable put into I by a forced step vanishes in every solution in which the earlier members
of I vanish, which is the case at all later times by induction.

Sliced gate.  If the nu-system restricted to the variables outside I (terms with a factor in I dropped) has an
integer solution with N = 0 on the diagonal x_v^6 equations and N = s >= 1 on the diagonal prod x equations, every
sliced solution lies in an algebraic psi-family (var -> t^nu var maps it to a solution at t^s psi), hence every
factorisation on the configuration is gauge equivalent to a member of a psi-family and has lam_psi = 0.
Certificate: the ordered list of steps and the integer grading; `verify_slice_certificate` replays it from the
definitions (lib/gdsolve.py for variables and equations).
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from gdsolve import System, psi_grading, verify_grading  # noqa: E402
from gdtypes import NV, component, csub  # noqa: E402


def madd(m1, m2):
    return tuple(a + b for a, b in zip(m1, m2))


def power_cells(S: System):
    """dict (i, j) -> (symbol w, degree d, A power monomial, B power monomial) for the power cells"""
    out = {}
    for i, R in enumerate(S.rows):
        for j, K in enumerate(S.cols):
            e = R[0] - K[0]
            if not 1 <= e <= 5:
                continue
            chi = csub(R[1], K[1])
            for w in range(NV):
                v = [0] * NV
                v[w] = e
                if tuple((x - v[0]) % 6 for x in v) == chi:
                    ma = tuple(e if a == w else 0 for a in range(NV))
                    mb = tuple(6 - e if a == w else 0 for a in range(NV))
                    out[(i, j)] = (w, e, ma, mb)
                    break
    return out


def unipotent_generators(S: System):
    """list of (side, i, k, m): side 'row' (U = 1 + c m E_ik on the row module) or 'col' (V = 1 + c m E_ik)"""
    gens = []
    for side, L in (("row", S.rows), ("col", S.cols)):
        for i, X in enumerate(L):
            for k, Y in enumerate(L):
                if i == k:
                    continue
                d = X[0] - Y[0]
                if d < 1:
                    continue
                for m in component(d, csub(X[1], Y[1])):
                    gens.append((side, i, k, m))
    return gens


def generator_action(S: System, g):
    """list of (target variable, source variable): the generator with parameter c changes target by +-c * source"""
    side, i, k, m = g
    r = S.r
    out = []
    if side == "row":
        for j in range(r):
            for mu in S.Amons[k][j]:                       # A_(i,j)[m mu] += c A_(k,j)[mu]
                out.append((S.vidx[("A", i, j, madd(m, mu))], S.vidx[("A", k, j, mu)]))
            for mu in S.Bmons[j][i]:                       # B_(j,k)[m mu] -= c B_(j,i)[mu]
                out.append((S.vidx[("B", j, k, madd(m, mu))], S.vidx[("B", j, i, mu)]))
    else:
        for j in range(r):
            for mu in S.Amons[j][i]:                       # A_(j,k)[m mu] -= c A_(j,i)[mu]
                out.append((S.vidx[("A", j, k, madd(m, mu))], S.vidx[("A", j, i, mu)]))
            for mu in S.Bmons[k][j]:                       # B_(i,j)[m mu] += c B_(k,j)[mu]
                out.append((S.vidx[("B", i, j, madd(m, mu))], S.vidx[("B", k, j, mu)]))
    return out


def power_variables(S: System):
    """variables that are nonzero in every solution: the two factors of a diagonal x_v^6 equation that has exactly
    one term.  In a repeat-free, multiplicity-free configuration these are all power coefficients; with repeats or
    multiplicities only part of them is guaranteed (the slice then uses fewer pivots but stays valid).  Returns
    None if some diagonal x_v^6 equation has no term at all (incomplete configuration)."""
    if S.eqs is None:
        S.build_equations()
    out = set()
    for key, terms in S.eqs.items():
        if S.rhs_kind(key) == "one":
            if not terms:
                return None
            if len(terms) == 1:
                out.update(terms[0])
    return out


class Slicer:
    """state of the dynamic peeling on a System"""

    def __init__(self, S: System):
        if S.eqs is None:
            S.build_equations()
        self.S = S
        self.nz = power_variables(S)
        assert self.nz is not None, "incomplete configuration (a diagonal x_v^6 equation has no term)"
        self.gens = unipotent_generators(S)
        self.acts = [generator_action(S, g) for g in self.gens]
        self.by_target = {}
        for gi, act in enumerate(self.acts):
            seen = set()
            for (t, s) in act:
                assert t not in seen, "two sources for one target of one generator"
                seen.add(t)
                self.by_target.setdefault(t, []).append((gi, s))
        self.remaining = set(range(len(self.gens)))
        self.discarded = []
        self.I = set()
        self.steps = []                   # ("pivot", gi, target, source), ("forced", variable, equation key), ("discard", gi)
        # equations with right hand side 0: live term bookkeeping
        self.zero_eqs = [(key, terms) for key, terms in S.eqs.items() if S.rhs_kind(key) is None and terms]
        self.eqs_of_var = {}
        for e, (_, terms) in enumerate(self.zero_eqs):
            for (a, b) in terms:
                self.eqs_of_var.setdefault(a, set()).add(e)
                self.eqs_of_var.setdefault(b, set()).add(e)

    def _forced_closure(self, start_eqs):
        work = list(start_eqs)
        while work:
            e = work.pop()
            key, terms = self.zero_eqs[e]
            live = [(a, b) for (a, b) in terms if a not in self.I and b not in self.I]
            if len(live) != 1:
                continue
            a, b = live[0]
            y = b if (a in self.nz and b not in self.nz) else (a if (b in self.nz and a not in self.nz) else None)
            if y is None:
                continue
            self.I.add(y)
            self.steps.append(("forced", y, key))
            work.extend(self.eqs_of_var.get(y, ()))

    def pivot_ok(self, gi, t, s):
        if gi not in self.remaining or s not in self.nz or t in self.nz or t in self.I:
            return False
        for (g2, z2) in self.by_target[t]:
            if g2 != gi and g2 in self.remaining and z2 not in self.I:
                return False
        return True

    def blockers(self, gi, t):
        return sorted({g2 for (g2, z2) in self.by_target[t] if g2 != gi and g2 in self.remaining and z2 not in self.I})

    def run(self, with_forced=True, discard=True):
        if with_forced:
            self._forced_closure(range(len(self.zero_eqs)))
        while self.remaining:
            progress = True
            while progress and self.remaining:
                progress = False
                for gi in sorted(self.remaining):
                    pick = None
                    for (t, s) in self.acts[gi]:
                        if s in self.nz and self.pivot_ok(gi, t, s):
                            pick = (t, s)
                            break
                    if pick is None:
                        continue
                    t, s = pick
                    self.I.add(t)
                    self.remaining.discard(gi)
                    self.steps.append(("pivot", gi, t, s))
                    progress = True
                    if with_forced:
                        self._forced_closure(self.eqs_of_var.get(t, ()))
            if not self.remaining or not discard:
                break
            # stuck: every candidate pivot of every unused generator is also a target of another unused generator.
            # Discard the blockers of the candidate with the fewest blockers (deterministic choice).
            best = None
            for gi in sorted(self.remaining):
                for (t, s) in self.acts[gi]:
                    if s in self.nz and t not in self.nz and t not in self.I:
                        bl = self.blockers(gi, t)
                        if best is None or len(bl) < len(best[2]):
                            best = (gi, t, bl)
            if best is None:
                break                                  # the unused generators have no admissible pivot at all
            for g2 in best[2]:
                self.remaining.discard(g2)
                self.discarded.append(g2)
                self.steps.append(("discard", g2))
        return self


def sliced_gate(rows, cols, S=None, with_forced=True, grade=True):
    """the gate modulo unipotent gauge.  Returns dict: n_generators, n_peeled, n_unpeeled, n_forced_zero, n_active,
    verdict in {'gradable_after_slice', 'NOT_GRADABLE_after_slice', 'sliced_no_P_term', 'not_repeat_free'}, and the
    certificate pieces (slicer, nu, scale)."""
    if S is None:
        S = System(rows, cols)
        S.build_equations()
    if power_variables(S) is None:
        return {"verdict": "incomplete", "n_vars": S.nvars}
    sl = Slicer(S).run(with_forced)
    active = set(range(S.nvars)) - sl.I
    npiv = sum(1 for st in sl.steps if st[0] == "pivot")
    nfor = sum(1 for st in sl.steps if st[0] == "forced")
    out = {"n_vars": S.nvars, "n_generators": len(sl.gens), "n_peeled": npiv, "n_discarded": len(sl.discarded), "n_unpeeled": len(sl.remaining), "n_forced_zero": nfor,
           "n_active": len(active), "slicer": sl, "active": active}
    dead = 0
    for key, terms in S.eqs.items():
        if S.rhs_kind(key) == "psi" and not any(a in active and b in active for (a, b) in terms):
            dead += 1
    out["dead_P_equations"] = dead
    if dead:
        out["verdict"] = "sliced_no_P_term"
        return out
    if not grade:
        return out
    g = psi_grading(S, active)
    out["solvable"] = bool(g["solvable"])
    if g["solvable"]:
        out.update({"verdict": "gradable_after_slice" if g["verify_violations"] == 0 else "unresolved", "nu": g["nu"], "scale": g["scale"],
                    "verify_violations": g["verify_violations"], "nu_min": min(g["nu"]), "nu_max": max(g["nu"])})
    else:
        out["verdict"] = "NOT_GRADABLE_after_slice"
    return out


# ----------------------------------------------------------------------------------------------------------
# certificates
# ----------------------------------------------------------------------------------------------------------
def describe_var(S: System, t):
    side, a, b, mon = S.vars[t]
    return [0 if side == "A" else 1, a, b] + list(mon)


def certificate(S: System, res):
    """descriptive certificate of a sliced_gate result: {'steps': [...], 'nu': [...], 'scale': s}
       step ['p', side, i, k, m0..m5, <target var 9 ints>, <source var 9 ints>]   (side 0 = row generator, 1 = column)
       step ['f', <var 9 ints>, tag, p, q, M0..M5]                                 (tag 0 = AB, 1 = BA)
       step ['d', side, i, k, m0..m5]                                              (generator never used)
       nu entry [side, a, b, e0..e5, value] for the nonzero weights of the active variables"""
    sl = res["slicer"]
    steps = []
    for st in sl.steps:
        if st[0] == "pivot":
            _, gi, t, s = st
            side, i, k, m = sl.gens[gi]
            steps.append(["p", 0 if side == "row" else 1, i, k] + list(m) + describe_var(S, t) + describe_var(S, s))
        elif st[0] == "discard":
            side, i, k, m = sl.gens[st[1]]
            steps.append(["d", 0 if side == "row" else 1, i, k] + list(m))
        else:
            _, y, key = st
            steps.append(["f"] + describe_var(S, y) + [0 if key[0] == "AB" else 1, key[1], key[2]] + list(key[3]))
    nu = []
    for t in sorted(res["active"]):
        if res["nu"][t]:
            nu.append(describe_var(S, t) + [res["nu"][t]])
    return {"steps": steps, "nu": nu, "scale": res["scale"]}


def verify_slice_certificate(rows, cols, cert, S=None):
    """Replays a certificate from the definitions.  Returns dict with `valid` and the individual checks."""
    if S is None:
        S = System(rows, cols)
        S.build_equations()
    nz = power_variables(S)
    if nz is None:
        return {"valid": False, "reason": "incomplete configuration"}
    gens = unipotent_generators(S)
    gindex = {g: n for n, g in enumerate(gens)}
    acts = [generator_action(S, g) for g in gens]
    by_target = {}
    for gi, act in enumerate(acts):
        for (t, s) in act:
            by_target.setdefault(t, []).append((gi, s))

    def vid(d):
        return S.vidx.get(("A" if d[0] == 0 else "B", d[1], d[2], tuple(d[3:9])))
    remaining = set(range(len(gens)))
    inactive = set()
    ok_steps, npiv, nforced, reason = True, 0, 0, ""
    for st in cert["steps"]:
        if st[0] == "p":
            g = ("row" if st[1] == 0 else "col", st[2], st[3], tuple(st[4:10]))
            gi = gindex.get(g)
            t, s = vid(st[10:19]), vid(st[19:28])
            if gi is None or gi not in remaining or t is None or s is None or (t, s) not in acts[gi] or s not in nz or t in nz or t in inactive:
                ok_steps, reason = False, f"bad pivot step {st[:10]}"
                break
            if any(g2 != gi and g2 in remaining and z2 not in inactive for (g2, z2) in by_target[t]):
                ok_steps, reason = False, f"pivot affected by another unused generator {st[:10]}"
                break
            remaining.discard(gi)
            inactive.add(t)
            npiv += 1
        elif st[0] == "d":
            g = ("row" if st[1] == 0 else "col", st[2], st[3], tuple(st[4:10]))
            gi = gindex.get(g)
            if gi is None or gi not in remaining:
                ok_steps, reason = False, f"bad discard step {st}"
                break
            remaining.discard(gi)
        elif st[0] == "f":
            y = vid(st[1:10])
            key = ("AB" if st[10] == 0 else "BA", st[11], st[12], tuple(st[13:19]))
            terms = S.eqs.get(key)
            if y is None or terms is None or S.rhs_kind(key) is not None or y in nz:
                ok_steps, reason = False, f"bad forced step {st}"
                break
            live = [(a, b) for (a, b) in terms if a not in inactive and b not in inactive]
            if len(live) != 1 or not ((live[0][0] in nz and live[0][1] == y) or (live[0][1] in nz and live[0][0] == y)):
                ok_steps, reason = False, f"forced step does not follow {st}"
                break
            inactive.add(y)
            nforced += 1
        else:
            ok_steps, reason = False, "unknown step"
            break
    active = set(range(S.nvars)) - inactive
    nu = [0] * S.nvars
    ok_nu = True
    for rec in cert["nu"]:
        t = vid(rec[:9])
        if t is None or t not in active:
            ok_nu = False
            break
        nu[t] = rec[9]
    scale = cert["scale"]
    viol = verify_grading(S, nu, scale, active) if (ok_steps and ok_nu) else -1
    dead = sum(1 for key, terms in S.eqs.items() if S.rhs_kind(key) == "psi" and not any(a in active and b in active for (a, b) in terms))
    return {"steps_valid": bool(ok_steps), "reason": reason, "grading_entries_valid": bool(ok_nu), "grading_violations": viol, "dead_P_equations": dead,
            "n_pivots": npiv, "n_forced": nforced, "n_active": len(active), "n_unused_generators": len(remaining),
            "valid": bool(ok_steps and ok_nu and viol == 0 and dead == 0 and isinstance(scale, int) and scale >= 1)}
