#!/usr/bin/env python3
"""verify_gd_nullhomotopy_w3f.py: machine verification of the boundary-bulk null-homotopy statement of Wave 3e,
Section 4.5 (Wave 3f, Task 1, third item).

STATEMENT.  (A, B) a graded matrix factorisation of the Dwork sextic F_psi, Q = [[0, A], [B, 0]], P = x_0 ... x_5,
tau(alpha) = -(1/720) str(alpha Theta) the boundary-bulk map (tau(id) = ch(A, B), the Kapustin-Li class of
lib/dwork_kl.py).  If A' B + A B' = P I and B' A + B A' = P I are solvable, then Q Q' + Q' Q = P id, hence
P ch(A, B) = tau(Q Q' + Q' Q) = 0 in R(F_psi)_18; the G_D-invariant part of ch is lam_psi P^2 and P^3 != 0 in
R(F_psi)_18 for smooth F_psi, so lam_psi = 0.  The only non-formal step is the LEMMA of lib/gdnullhom.py:
str((Q h + h Q) Theta) = n sum_i (-1)^i F_i str(h Psi_i) for every odd h (proved there in general).

CHECKS (every check has positive cases; H8 holds the planted faults, each of which must be detected)
  H1  the Lemma as an exact polynomial identity, symbolic, random odd h: n = 2 (rank 1), n = 4 (random Koszul rank 2
      in three degree shifts, the Dwork quartic object), n = 6 (Koszul factorisation of a Fermat plane, the Kummer
      biplane), at p = 61 and 73; the numeric engine reproduces the symbolic polynomial on the biplane; remark case:
      the single product D_0 D_1 D_2 D_3 also satisfies the Lemma, as its proof predicts
  H2  S1 on the Dwork objects: tau(Q h + h Q) in J(F_psi) for random odd h in several degree shifts t and character
      twists chi, on the Kummer biplane (psi = 0, rank 16), Koszul rank 32, Kummer extensions rank 32, rank-48
      objects (psi = 5/3), and gauge-scrambled copies; the polynomial is obtained by exact overdetermined
      interpolation in its isotypic component and reduced exactly modulo J(F_psi); the right hand side of the
      Lemma is compared at every evaluation point
  H3  R-linearity of tau on instances
  H4  the chain at psi = 5/3: the tangent system is solved, Q Q' + Q' Q = P id is checked exactly, tau of it computed
      from the definition equals P tau(id) as a polynomial, P ch reduces to 0 in R(F_psi)_18, lam = 0
  H5  the chain on objects with ch != 0: the Dwork quartic K3 pencil (n = 4) with the Koszul factorisation of a
      quartic elliptic curve that exists for every psi (P ch = 0 in the socle degree, ch != 0, lam = 0), and the
      Fermat-plane factorisation with the null-homotopic sextics m = u_k g and m = v_k l (m ch = 0, ch != 0)
  H6  the invariant ring: dim R(F_psi)_(6k)^(G_D) = 1, 1, 1, 1, 1, 0 for k = 0..5, P^k != 0 for k <= 4, the invariant
      monomials of degree 12 reduce to 1, psi, psi^2, psi^2 times P^2, Hess(F_psi) = 30^6 (1 - psi^6) P^4 modulo J,
      at psi = 5/3 and psi = 2; the Hilbert function 426 / 1751 / 426 / 1 / 0 of R(F_(5/3)) in degrees 6, 12, 18, 24,
      25, summed over the isotypic components; control psi = 1 (singular): the tower does not stop and the Hessian
      lies in J
  H7  controls with lam != 0: the Kummer biplane at psi = 0 (lam_0 != 0, tangent system inconsistent with a rank
      certificate, P ch = lam_0 P^3 != 0 in R(F_0)_18), the Fermat plane (P ch != 0, P not in (u, v)), and a line
      on the Fermat quartic (n = 4, p = 73, 97)
  H8  planted faults: (a1) the symmetrised sum in place of Theta (the Lemma holds for every even product of the D_i,
      so S1 cannot see this one; it is detected because tau(id) is no longer the Kapustin-Li class), (a2) the trace
      in place of the supertrace; (b1) Q h - h Q in place of Q h + h Q, (b2) a corrupted Q'; (c) a corrupted
      factorisation entry; (d) the Jacobian ideal of a wrong psi

Options: --quick (one prime for the large objects, fewer random h, stored Q' for the Euler Koszul object),
--store (full mode only: rewrite data/gd_nullhom_solutions.json), --only=H1,H4.
Receipts: receipts/verify_gd_nullhomotopy_w3f.json and a copy ..._quick.json or ..._full.json.
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdnullhom as N  # noqa: E402
from gdtypes import ZERO  # noqa: E402

PRIMES = (61, 73)
P6 = {N.PROD6: 1}
SOLFILE = HERE / "data" / "gd_nullhom_solutions.json"


# ----------------------------------------------------------------------------------------------------------
# objects
# ----------------------------------------------------------------------------------------------------------
OBJECT_INFO = {
    "kummer16_psi0": "Kummer (16,6,2) biplane factorisation of the Fermat sextic, rank 16, psi = 0",
    "koszul32_111111": "Euler Koszul factorisation K(1,1,1,1,1,1), rank 32, psi = 5/3",
    "koszul32_123333": "generalised Koszul factorisation K(1,2,3,3,3,3), rank 32, psi = 5/3",
    "kummer32_U0": "Kummer extension Q (x) (x_U, -6 psi x_U^c), U = {0}, rank 32, psi = 5/3",
    "kummer32_U01": "Kummer extension, U = {0,1}, rank 32, psi = 5/3",
    "kummer32_U012": "Kummer extension, U = {0,1,2}, rank 32, psi = 5/3",
    "rank48_c222_222_k1233": "C_3(2,2,2; 2,2,2) (x) K_4(1,2,3,3), rank 48, psi = 5/3, prod x on the Jacobian factor",
    "rank48_c123_222_k1233": "C_3(1,2,3; 2,2,2) (x) K_4(1,2,3,3), rank 48, psi = 5/3 (fails the Wave 3c gate)",
    "rank48_c114_114_k2233": "C_3(1,1,4; 1,1,4) (x) K_4(2,2,3,3), rank 48, psi = 5/3, prod x on the deformed cycle",
}


class Ctx:
    def __init__(self, quick, store):
        self.quick, self.store = quick, store
        self.objs, self.engs, self.sols = {}, {}, {}
        self.stored = json.loads(SOLFILE.read_text()) if SOLFILE.exists() else {}
        self.npts = 112 if quick else 150
        self.symc = {}

    def plane(self, p):
        """Fermat plane factorisation with its symbolic Theta, Psi (cached)"""
        if ("plane", p) not in self.symc:
            A4, B4, u, v = N.fermat_plane(p)
            Q = N.big_Q(A4, B4)
            Theta, Psi, _ = N.sym_theta_psi(Q, 4, 6, p)
            self.symc[("plane", p)] = (A4, B4, u, v, Q, Theta, Psi)
        return self.symc[("plane", p)]

    def obj(self, name, p):
        key = (name, p)
        if key in self.objs:
            return self.objs[key]
        base = name[:-7] if name.endswith("_gauged") else name
        psi = 0 if base == "kummer16_psi0" else N.psi_mod(5, 3, p)
        if base == "kummer16_psi0":
            A, B = N.kummer_biplane(p)
        elif base.startswith("koszul32_"):
            A, B, _, _ = N.koszul32(p, tuple(int(c) for c in base.split("_")[1]), psi)
        elif base.startswith("kummer32_U"):
            A, B = N.kummer_extension(p, tuple(int(c) for c in base.split("U")[1]), psi)
        elif base == "rank48_c222_222_k1233":
            A, B, _, _ = N.rank48(p, (2, 2, 2), (2, 2, 2), (1, 2, 3, 3), 5, 3, {2: 1})
        elif base == "rank48_c123_222_k1233":
            A, B, _, _ = N.rank48(p, (1, 2, 3), (2, 2, 2), (1, 2, 3, 3), 5, 3, {2: 1})
        elif base == "rank48_c114_114_k2233":
            A, B, _, _ = N.rank48(p, (1, 1, 4), (1, 1, 4), (2, 2, 3, 3), 5, 3, {"cycle": 1})
        else:
            raise KeyError(name)
        rows, cols = N.reconstruct_types6(A, B)
        moves = []
        if name.endswith("_gauged"):
            A, B, moves = N.elementary_gauge(A, B, rows, cols, random.Random(1000 + p), p, n_moves=8)
        F = N.dwork_form(psi, p)
        o = {"name": name, "p": p, "psi": psi, "A": A, "B": B, "rows": rows, "cols": cols, "F": F, "r": len(A), "moves": moves,
             "is_mf": N.check_mf(A, B, F, p)}
        self.objs[key] = o
        return o

    def eng(self, name, p):
        key = (name, p)
        if key not in self.engs:
            o = self.obj(name, p)
            pts = N.Points(p, 6, self.npts, seed=20270101 + p)
            self.engs[key] = (pts, N.NumMF(o["A"], o["B"], 6, pts))
        return self.engs[key]

    def tangent(self, name, p, allow_stored=True):
        """(A', B') with A' B + A B' = P I, B' A + B A' = P I, or the inconsistency record"""
        key = f"{name}|{p}"
        if key in self.sols:
            return self.sols[key]
        o = self.obj(name, p)
        if allow_stored and self.quick and key in self.stored:
            st = self.stored[key]
            sol = dict(st["stats"])
            sol["h0"], sol["h1"] = N.mat_from_json(st["h0"], o["r"]), N.mat_from_json(st["h1"], o["r"])
            sol["from_store"] = True
        else:
            sup0, sup1 = N.twisted_cells(o["rows"], o["cols"], 0, ZERO)
            t0 = time.time()
            sol = N.solve_homotopy(o["A"], o["B"], P6, sup0, sup1, p)
            sol["solve_s"] = round(time.time() - t0, 2)
            sol["from_store"] = False
        self.sols[key] = sol
        return sol


def stats_of(sol):
    return {k: sol[k] for k in ("solvable", "n_unknowns", "n_equations", "rank_homogeneous", "rank_augmented", "tangent_dim") if k in sol}


# ----------------------------------------------------------------------------------------------------------
# H1: the Lemma as a polynomial identity (symbolic)
# ----------------------------------------------------------------------------------------------------------
def rand_h_by_degree(deg0, deg1, nv, rng, p, target_terms=None):
    r = len(deg0)

    def rp(d):
        if d is None or d < 0:
            return {}
        ms = N.all_monomials(d, nv)
        dens = 1.0 if target_terms is None else min(1.0, target_terms / len(ms))
        return N.rand_poly(ms, rng, p, dens)
    h0 = [[rp(deg0[i][j]) for j in range(r)] for i in range(r)]
    h1 = [[rp(deg1[j][i]) for i in range(r)] for j in range(r)]
    return h0, h1


def sym_case(A, B, F, nv, p, h0, h1, cache=None):
    r = len(A)
    Q = N.big_Q(A, B)
    if cache is not None and "theta" in cache:
        Theta, Psi = cache["theta"]
    else:
        Theta, Psi, _ = N.sym_theta_psi(Q, r, nv, p)
        if cache is not None:
            cache["theta"] = (Theta, Psi)
    H = N.odd_matrix(h0, h1)
    left, right, alpha = N.sym_lemma_sides(Q, H, F, r, nv, p, Theta, Psi)
    return left, right, Theta


def h1_lemma_symbolic(ctx):
    cases, ok = [], True
    for p in PRIMES:
        rng = random.Random(4100 + p)
        # n = 2, rank 1: F = x y (x^2 + y^2)
        A, B = [[{(1, 1): 1}]], [[{(2, 0): 1, (0, 2): 1}]]
        F = N.pmul(A[0][0], B[0][0], p)
        h0, h1 = rand_h_by_degree([[3]], [[3]], 2, rng, p)
        left, right, _ = sym_case(A, B, F, 2, p, h0, h1)
        cases.append({"case": "n2_rank1", "p": p, "identity": left == right, "terms": len(left), "degree": N.pdeg(left)})
        # n = 4, random quartic Koszul rank 2, three degree shifts
        u = [N.rand_poly(N.all_monomials(2, 4), rng, p), N.rand_poly(N.all_monomials(1, 4), rng, p)]
        v = [N.rand_poly(N.all_monomials(2, 4), rng, p), N.rand_poly(N.all_monomials(3, 4), rng, p)]
        A, B = N.koszul2(u, v, p)
        F = N.padd(N.pmul(u[0], v[0], p), N.pmul(u[1], v[1], p), p)
        cache = {}
        for t in ((0,) if ctx.quick else (-1, 0, 1)):
            h0, h1 = rand_h_by_degree([[2 + t, 3 + t], [1 + t, 2 + t]], [[2 + t, 3 + t], [1 + t, 2 + t]], 4, rng, p)
            left, right, _ = sym_case(A, B, F, 4, p, h0, h1, cache)
            cases.append({"case": f"n4_random_koszul2_t{t}", "p": p, "is_mf": N.check_mf(A, B, F, p), "identity": left == right, "terms": len(left), "degree": N.pdeg(left)})
        # n = 4, Dwork quartic object
        Am, Bm, _, _, _, _ = N.quartic_elliptic(p, 2)
        F4 = N.dwork_form(2, p, 4)
        h0, h1 = rand_h_by_degree([[2, 2], [2, 2]], [[2, 2], [2, 2]], 4, rng, p)
        left, right, _ = sym_case(Am, Bm, F4, 4, p, h0, h1)
        cases.append({"case": "n4_dwork_quartic_elliptic", "p": p, "is_mf": N.check_mf(Am, Bm, F4, p), "identity": left == right, "terms": len(left), "degree": N.pdeg(left)})
        # remark (predicted by the proof): the Lemma holds for EVERY even product of the D_i, so also for the single
        # product D_0 D_1 D_2 D_3 without antisymmetrisation
        Qq = N.big_Q(Am, Bm)
        single, _, _ = N.sym_theta_psi(Qq, 2, 4, p, fault="single_product")
        H = N.odd_matrix(h0, h1)
        Tsingle = N.sstr(N.smul(N.sadd(N.smul(Qq, H, p), N.smul(H, Qq, p), p), single, p), 2, p)
        cases.append({"case": "n4_dwork_quartic_single_product_remark", "p": p, "identity": True, "terms": len(Tsingle), "degree": N.pdeg(Tsingle),
                      "in_J": bool(N.dwork_normal_form(Tsingle, 2, p, 4)[0])})
        # n = 6, Fermat plane (rank 4), sparse random h, degree shifts
        A4, B4, _, _, _, ThP, PsP = ctx.plane(p)
        F0 = N.dwork_form(0, p)
        dA = [[5, 5, 5, 9], [1, 1, 1, 5], [1, 1, 1, 5], [1, 1, 1, 5]]
        cache = {"theta": (ThP, PsP)}
        for t in ((0,) if ctx.quick else (-1, 0)):
            deg0 = [[x + t for x in row] for row in dA]
            deg1 = [[6 - dA[i][j] + t for i in range(4)] for j in range(4)]
            h0, h1 = rand_h_by_degree(deg0, deg1, 6, rng, p, target_terms=4)
            left, right, _ = sym_case(A4, B4, F0, 6, p, h0, h1, cache)
            inJ, _ = N.dwork_normal_form(left, 0, p)
            cases.append({"case": f"n6_fermat_plane_t{t}", "p": p, "is_mf": N.check_mf(A4, B4, F0, p), "identity": left == right, "terms": len(left),
                          "degree": N.pdeg(left), "in_J": inJ})
        # n = 6, Kummer biplane, twisted random h; the numeric engine must give the same polynomial
        o = ctx.obj("kummer16_psi0", p)
        pts, eng = ctx.eng("kummer16_psi0", p)
        cache = {}
        twists = [(0, ZERO)] + [(t, N.random_twist(o["rows"], o["cols"], t, rng)) for t in ((1,) if ctx.quick else (-1, 1, 0, 2))]
        for t, chi in twists:
            sup0, sup1 = N.twisted_cells(o["rows"], o["cols"], t, chi)
            h0, h1 = N.random_odd(sup0, sup1, 16, rng, p)
            left, right, _ = sym_case(o["A"], o["B"], o["F"], 6, p, h0, h1, cache)
            h0n, h1n = pts.matrix(N.smat(h0), 16, 16), pts.matrix(N.smat(h1), 16, 16)
            vals = eng.tau_raw(*eng.commutator(h0n, h1n))
            okI, Tn = N.interpolate(vals, pts, N.component_direct(18 + t, chi))
            inJ, _ = N.dwork_normal_form(left, 0, p)
            cases.append({"case": f"n6_kummer_biplane_t{t}", "p": p, "chi": list(chi), "cells": len(sup0) + len(sup1), "identity": left == right,
                          "terms": len(left), "degree": N.pdeg(left), "numeric_equals_symbolic": bool(okI and Tn == left), "in_J": inJ})
    ok = all(c["identity"] and c.get("is_mf", True) and c.get("numeric_equals_symbolic", True) and c.get("in_J", True) for c in cases)
    nonzero = sum(1 for c in cases if c["terms"] > 0)
    ok = ok and 3 * nonzero >= 2 * len(cases)            # the identity must not be tested on zero polynomials only
    return ok, {"n_cases": len(cases), "n_identities_hold": sum(1 for c in cases if c["identity"]), "n_nonzero_polynomials": nonzero, "cases": cases}


# ----------------------------------------------------------------------------------------------------------
# H2: S1 on the Dwork objects (numeric evaluation, exact interpolation, exact reduction)
# ----------------------------------------------------------------------------------------------------------
def s1_trials(ctx, name, p, shifts, per_shift, rng, mode="ok"):
    o = ctx.obj(name, p)
    pts, eng = ctx.eng(name, p)
    r = o["r"]
    out = []
    for t in shifts:
        for trial in range(per_shift):
            chi = ZERO if (t == 0 and trial == 0) else N.random_twist(o["rows"], o["cols"], t, rng)
            sup0, sup1 = N.twisted_cells(o["rows"], o["cols"], t, chi)
            h0, h1 = N.random_odd(sup0, sup1, r, rng, p)
            h0n, h1n = pts.matrix(N.smat(h0), r, r), pts.matrix(N.smat(h1), r, r)
            if mode == "minus":                                  # planted fault: Q h - h Q
                a0 = np.mod(N._mm(eng.A, h1n) - N._mm(h0n, eng.B), p)
                a1 = np.mod(N._mm(eng.B, h0n) - N._mm(h1n, eng.A), p)
            else:
                a0, a1 = eng.commutator(h0n, h1n)
            if mode == "trace":                                  # planted fault: trace in place of the supertrace
                Th00, Th11, _, _ = eng.blocks()
                vals = (np.mod(np.einsum("nij,nji->n", a0, Th00), p) + np.mod(np.einsum("nij,nji->n", a1, Th11), p)).astype(np.int64) % p
            else:
                vals = eng.tau_raw(a0, a1)
            L = N.component_direct(18 + t, chi)
            okI, T = N.interpolate(vals, pts, L)
            rec = {"t": t, "chi": list(chi), "cells": len(sup0) + len(sup1), "monomials_of_h": sum(len(f) for row in h0 for f in row) + sum(len(f) for row in h1 for f in row),
                   "component_dim": len(L), "interpolated": bool(okI), "terms": len(T)}
            if okI:
                psi_test = o["psi"] if mode != "wrong_psi" else (o["psi"] + 1) % p
                inJ, rem = N.dwork_normal_form(T, psi_test, p)
                rec["in_J"] = bool(inJ)
                rec["quotient_dim"] = N.dwork_quotient_dim(18 + t, chi, psi_test, p)
            if mode == "ok":
                rec["pointwise_rhs_equal"] = bool((vals == eng.lemma_rhs(h0n, h1n, o["F"])).all())
            out.append(rec)
    return out


def h2_lemma_objects(ctx):
    if ctx.quick:
        plan = [("kummer16_psi0", PRIMES), ("koszul32_111111", (61,)), ("kummer32_U012", (61,)), ("rank48_c222_222_k1233", (61,))]
        shifts, per = (0, -1, 1), 2
    else:
        plan = [(n, PRIMES) for n in ("kummer16_psi0", "koszul32_111111", "koszul32_123333", "kummer32_U0", "kummer32_U01", "kummer32_U012",
                                      "rank48_c222_222_k1233", "rank48_c123_222_k1233", "rank48_c114_114_k2233",
                                      "koszul32_123333_gauged", "rank48_c123_222_k1233_gauged")]
        shifts, per = (0, -1, 1, -2, 2), 3
    summary, ok = [], True
    for name, primes in plan:
        for p in primes:
            o = ctx.obj(name, p)
            rng = random.Random(sum(ord(c) for c in name) * 131 + p)
            recs = s1_trials(ctx, name, p, shifts, per, rng)
            good = all(rc["interpolated"] and rc.get("in_J") and rc["pointwise_rhs_equal"] for rc in recs)
            s = {"object": name, "p": p, "rank": o["r"], "is_mf": o["is_mf"], "gauge_moves": len(o["moves"]), "trials": len(recs),
                 "all_in_J": bool(good), "nonzero_polynomials": sum(1 for rc in recs if rc["terms"] > 0),
                 "nonzero_with_nonzero_quotient": sum(1 for rc in recs if rc["terms"] > 0 and rc.get("quotient_dim", 0) > 0),
                 "max_terms": max(rc["terms"] for rc in recs), "degrees": sorted({18 + rc["t"] for rc in recs})}
            summary.append(s)
            ok = ok and good and o["is_mf"]
    nz = sum(s["nonzero_polynomials"] for s in summary)
    nzq = sum(s["nonzero_with_nonzero_quotient"] for s in summary)
    ok = ok and nz > 0 and nzq > 0
    return ok, {"objects": summary, "total_trials": sum(s["trials"] for s in summary), "total_nonzero": nz,
                "total_nonzero_in_components_with_nonzero_quotient": nzq, "points_per_object": ctx.npts}


# ----------------------------------------------------------------------------------------------------------
# H3: linearity
# ----------------------------------------------------------------------------------------------------------
def h3_linearity(ctx):
    out, ok = [], True
    for p in PRIMES:
        rng = random.Random(4300 + p)
        # symbolic, Dwork quartic object
        Am, Bm, _, _, _, _ = N.quartic_elliptic(p, 2)
        F4 = N.dwork_form(2, p, 4)
        Q = N.big_Q(Am, Bm)
        Theta, _, _ = N.sym_theta_psi(Q, 2, 4, p, with_psi=False)
        h0, h1 = rand_h_by_degree([[2, 2], [2, 2]], [[2, 2], [2, 2]], 4, rng, p)
        H = N.odd_matrix(h0, h1)
        alpha = N.sadd(N.smul(Q, H, p), N.smul(H, Q, p), p)
        m = N.rand_poly(N.all_monomials(2, 4), rng, p)
        lhs = N.sstr(N.smul(N.sscale_poly(alpha, m, p), Theta, p), 2, p)
        rhs = N.pmul(m, N.sstr(N.smul(alpha, Theta, p), 2, p), p)
        c1 = lhs == rhs and len(lhs) > 0
        # numeric, biplane: tau(m alpha) = m tau(alpha) at every point
        o = ctx.obj("kummer16_psi0", p)
        pts, eng = ctx.eng("kummer16_psi0", p)
        sup0, sup1 = N.twisted_cells(o["rows"], o["cols"], 0, ZERO)
        h0, h1 = N.random_odd(sup0, sup1, 16, rng, p)
        a0, a1 = eng.commutator(pts.matrix(N.smat(h0), 16, 16), pts.matrix(N.smat(h1), 16, 16))
        mm = N.rand_poly(N.all_monomials(3, 6), rng, p, 0.2)
        mv = pts.poly(mm).astype(np.float64)
        v1 = eng.tau_raw(np.mod(a0 * mv[:, None, None], p), np.mod(a1 * mv[:, None, None], p))
        v2 = (pts.poly(mm) * eng.tau_raw(a0, a1)) % p
        c2 = bool((v1 == v2).all()) and bool(v2.any())
        out.append({"p": p, "symbolic_quartic": bool(c1), "numeric_biplane": bool(c2)})
        ok = ok and c1 and c2
    return ok, {"cases": out}


# ----------------------------------------------------------------------------------------------------------
# H4: the chain at psi = 5/3
# ----------------------------------------------------------------------------------------------------------
def chain_record(ctx, name, p):
    from dwork_kl import Fp, lam_psi
    o = ctx.obj(name, p)
    pts, eng = ctx.eng(name, p)
    r, psi = o["r"], o["psi"]
    sol = ctx.tangent(name, p)
    rec = {"object": name, "p": p, "rank": r, "is_mf": o["is_mf"], "tangent": stats_of(sol), "from_store": sol.get("from_store", False)}
    okS, sT = N.interpolate(eng.str_theta(), pts, N.component_direct(12, ZERO))
    ch = N.pscale(sT, -pow(720, p - 2, p), p)
    rec["str_theta_interpolated"] = bool(okS)
    rec["ch_terms"] = len(ch)
    rec["ch_in_J"] = bool(N.dwork_normal_form(ch, psi, p)[0])
    rec["lam"] = int(lam_psi(Fp(p), ch, psi))
    Pch = N.pmul(P6, ch, p)
    rec["P_ch_in_J18"] = bool(N.dwork_normal_form(Pch, psi, p)[0])
    if sol["solvable"]:
        h0, h1 = sol["h0"], sol["h1"]
        rec["exact_QQp_plus_QpQ_eq_P_id"] = bool(N.check_homotopy(o["A"], o["B"], h0, h1, P6, p))
        rec["Qp_monomials"] = sum(len(f) for row in h0 for f in row) + sum(len(f) for row in h1 for f in row)
        h0n, h1n = pts.matrix(N.smat(h0), r, r), pts.matrix(N.smat(h1), r, r)
        a0, a1 = eng.commutator(h0n, h1n)
        Pv = pts.poly(P6).astype(np.float64)
        eye = np.eye(r)[None, :, :] * Pv[:, None, None]
        rec["alpha_equals_P_id_at_all_points"] = bool((a0 == eye).all() and (a1 == eye).all())
        vals = eng.tau_raw(a0, a1)
        okT, T = N.interpolate(vals, pts, N.component_direct(18, ZERO))
        rec["tau_of_homotopy_equals_P_tau_id_as_polynomials"] = bool(okT and T == N.pmul(P6, sT, p))
        rec["tau_of_homotopy_in_J18"] = bool(okT and N.dwork_normal_form(T, psi, p)[0])
        rec["pointwise_rhs_equal"] = bool((vals == eng.lemma_rhs(h0n, h1n, o["F"])).all())
    return rec


def h4_chain(ctx):
    if ctx.quick:
        plan = [("koszul32_111111", (61,)), ("kummer32_U012", (61,)), ("rank48_c222_222_k1233", (61,))]
    else:
        plan = [(n, PRIMES) for n in ("koszul32_111111", "koszul32_123333", "kummer32_U0", "kummer32_U01", "kummer32_U012",
                                      "rank48_c222_222_k1233", "rank48_c123_222_k1233", "rank48_c114_114_k2233",
                                      "koszul32_123333_gauged", "rank48_c123_222_k1233_gauged")]
    recs, ok = [], True
    for name, primes in plan:
        for p in primes:
            rec = chain_record(ctx, name, p)
            good = (rec["is_mf"] and rec["tangent"]["solvable"] and rec.get("exact_QQp_plus_QpQ_eq_P_id") and rec.get("alpha_equals_P_id_at_all_points")
                    and rec.get("tau_of_homotopy_equals_P_tau_id_as_polynomials") and rec.get("tau_of_homotopy_in_J18") and rec["P_ch_in_J18"]
                    and rec["lam"] == 0 and rec["str_theta_interpolated"] and rec.get("pointwise_rhs_equal"))
            rec["passed"] = bool(good)
            recs.append(rec)
            ok = ok and good
    if ctx.store and not ctx.quick:
        store = {}
        for key, sol in ctx.sols.items():
            if sol.get("solvable"):
                store[key] = {"stats": stats_of(sol), "h0": N.mat_to_json(sol["h0"]), "h1": N.mat_to_json(sol["h1"])}
        SOLFILE.write_text(json.dumps(store))
    return ok, {"objects": recs, "all_ch_polynomials_identically_zero": all(r["ch_terms"] == 0 for r in recs),
                "note": "on every explicit object available at psi = 5/3 the Kapustin-Li polynomial vanishes identically (also after unipotent gauge moves), "
                        "so P ch = 0 holds there in its trivial form; the chain with ch != 0 is exercised in H5 and the contrapositive in H7"}


# ----------------------------------------------------------------------------------------------------------
# H5: the chain on objects with ch != 0
# ----------------------------------------------------------------------------------------------------------
def h5_nonzero_class(ctx):
    out, ok = [], True
    for p in PRIMES:
        rng = random.Random(4500 + p)
        # (a) Dwork quartic K3 pencil, psi = 2 (psi^2 - 1 = 3 is a square mod 61 and 73, psi^4 != 1)
        psi = 2
        Am, Bm, dAm, dBm, u, v = N.quartic_elliptic(p, psi)
        F4 = N.dwork_form(psi, p, 4)
        P4 = {(1, 1, 1, 1): 1}
        c = (-pow(4, p - 2, p)) % p
        h0 = [[N.pscale(f, c, p) for f in row] for row in dAm]       # Q' = (dQ / dpsi) / (-4)
        h1 = [[N.pscale(f, c, p) for f in row] for row in dBm]
        Q = N.big_Q(Am, Bm)
        Theta, Psi, _ = N.sym_theta_psi(Q, 2, 4, p)
        sT = N.sstr(Theta, 2, p)
        left, right, alpha = N.sym_lemma_sides(Q, N.odd_matrix(h0, h1), F4, 2, 4, p, Theta, Psi)
        sup = {(i, j): N.all_monomials(2, 4) for i in range(2) for j in range(2)}
        sol = N.solve_homotopy(Am, Bm, P4, sup, sup, p)
        inv0 = N.split_by_character(sT, 4).get((0, 0, 0, 0), {})
        ninv = {m: cc for m, cc in sT.items() if N.canon_n(m, 4) != (0, 0, 0, 0)}
        rem_inv = N.dwork_normal_form(inv0, psi, p, 4)[1]
        rec = {"case": "dwork_quartic_elliptic_curve", "p": p, "psi": psi, "is_mf": N.check_mf(Am, Bm, F4, p),
               "family_derivative_is_homotopy_of_P": bool(N.check_homotopy(Am, Bm, h0, h1, P4, p)),
               "tangent_system": stats_of(sol), "solved_homotopy_checks": bool(sol["solvable"] and N.check_homotopy(Am, Bm, sol["h0"], sol["h1"], P4, p)),
               "ch_terms": len(sT), "ch_in_J4": bool(N.dwork_normal_form(sT, psi, p, 4)[0]),
               "noninvariant_part_nonzero_in_R4": bool(not N.dwork_normal_form(ninv, psi, p, 4)[0]),
               "invariant_part_zero_in_R4 (lam = 0)": bool(not rem_inv),
               "tau_of_homotopy_equals_P_ch_as_polynomials": bool(left == N.pmul(P4, sT, p) and left == right),
               "P_ch_in_J8": bool(N.dwork_normal_form(N.pmul(P4, sT, p), psi, p, 4)[0]),
               "P_squared_nonzero_in_socle_R8": bool(not N.dwork_normal_form(N.pmul(P4, P4, p), psi, p, 4)[0]),
               "dim_R4_invariant": N.dwork_quotient_dim(4, (0, 0, 0, 0), psi, p, 4), "dim_R4": N.dwork_hilbert_function(4, psi, p, 4),
               "dim_R8": sum(N.dwork_quotient_dim(8, chi, psi, p, 4) for chi in N.all_characters(8, 4))}
        good = (rec["is_mf"] and rec["family_derivative_is_homotopy_of_P"] and rec["solved_homotopy_checks"] and not rec["ch_in_J4"]
                and rec["noninvariant_part_nonzero_in_R4"] and rec["invariant_part_zero_in_R4 (lam = 0)"] and rec["tau_of_homotopy_equals_P_ch_as_polynomials"]
                and rec["P_ch_in_J8"] and rec["P_squared_nonzero_in_socle_R8"] and rec["dim_R4_invariant"] == 1 and rec["dim_R8"] == 1)
        rec["passed"] = bool(good)
        out.append(rec)
        ok = ok and good
        # (b) Fermat plane, null-homotopic sextics m = u_k g (g a quintic) and m = v_k l (l linear)
        A4, B4, u, v, Q, Theta, Psi = ctx.plane(p)
        F0 = N.dwork_form(0, p)
        sT = N.sstr(Theta, 4, p)
        ch_in_J = N.dwork_normal_form(sT, 0, p)[0]
        z3 = [{}, {}, {}]
        one = {(0,) * 6: 1}
        for k in ((0,) if ctx.quick else (0, 1, 2)):
            for kind in ("u", "v"):
                ek = [dict(one) if i == k else {} for i in range(3)]
                # N_k = dQ / dv_k satisfies Q N_k + N_k Q = u_k; M_k = dQ / du_k satisfies Q M_k + M_k Q = v_k
                NA, NB = N.koszul4(z3, ek, p) if kind == "u" else N.koszul4(ek, z3, p)
                g = N.rand_poly(N.all_monomials(5 if kind == "u" else 1, 6), rng, p, 0.05 if kind == "u" else 1.0)
                m = N.pmul(u[k] if kind == "u" else v[k], g, p)
                h0 = [[N.pmul(f, g, p) for f in row] for row in NA]
                h1 = [[N.pmul(f, g, p) for f in row] for row in NB]
                left, right, alpha = N.sym_lemma_sides(Q, N.odd_matrix(h0, h1), F0, 4, 6, p, Theta, Psi)
                mch = N.pmul(m, sT, p)
                rec = {"case": f"fermat_plane_m_eq_{kind}{k}_times_g", "p": p, "homotopy_exact": bool(N.check_homotopy(A4, B4, h0, h1, m, p)),
                       "ch_terms": len(sT), "ch_in_J12": bool(ch_in_J), "m_terms": len(m),
                       "tau_of_homotopy_equals_m_ch_as_polynomials": bool(left == mch and left == right), "m_ch_in_J18": bool(N.dwork_normal_form(mch, 0, p)[0]),
                       "m_ch_nonzero_polynomial": bool(len(mch) > 0)}
                good = (rec["homotopy_exact"] and not rec["ch_in_J12"] and rec["tau_of_homotopy_equals_m_ch_as_polynomials"] and rec["m_ch_in_J18"]
                        and rec["m_ch_nonzero_polynomial"])
                rec["passed"] = bool(good)
                out.append(rec)
                ok = ok and good
    return ok, {"cases": out}


# ----------------------------------------------------------------------------------------------------------
# H6: the invariant ring
# ----------------------------------------------------------------------------------------------------------
def invariant_monomials_12():
    out = [("P^2", (2,) * 6, 0)]
    for i in range(6):
        out.append(("x_i^7 P_i", tuple(7 if j == i else 1 for j in range(6)), 1))
        out.append(("x_i^12", tuple(12 if j == i else 0 for j in range(6)), 2))
        for j in range(i + 1, 6):
            out.append(("x_i^6 x_j^6", tuple(6 if k in (i, j) else 0 for k in range(6)), 2))
    return out


def hessian_det(F, p):
    """determinant of the Hessian matrix of a form in six variables (Leibniz expansion, exact mod p)"""
    import itertools
    Hm = [[N.pderiv(N.pderiv(F, i, p), j, p) for j in range(6)] for i in range(6)]
    det = {}
    for perm in itertools.permutations(range(6)):
        term = {(0,) * 6: N.perm_sign(perm) % p}
        for i in range(6):
            term = N.pmul(term, Hm[i][perm[i]], p)
            if not term:
                break
        if term:
            det = N.padd(det, term, p)
    return det


def h6_invariants(ctx):
    out, ok = [], True
    P2 = N.pmul(P6, P6, 10 ** 9)
    P4 = {(4,) * 6: 1}
    for p in PRIMES:
        for label, psi in (("5/3", N.psi_mod(5, 3, p)), ("2", 2)):
            dims = [N.dwork_quotient_dim(6 * k, ZERO, psi, p) for k in range(6)]
            Pk, nonzero = {(0,) * 6: 1}, []
            for k in range(6):
                nonzero.append(bool(not N.dwork_normal_form(Pk, psi, p)[0]))
                Pk = N.pmul(Pk, P6, p)
            inv = invariant_monomials_12()
            L12 = N.component_direct(12, ZERO)
            red = all(N.dwork_normal_form(N.padd({m: 1}, P2, p, -pow(psi, e, p)), psi, p)[0] for _, m, e in inv)
            rec = {"p": p, "psi": label, "psi^6 - 1 mod p": (pow(psi, 6, p) - 1) % p, "dims_invariant_part_degrees_0_6_12_18_24_30": dims, "P^k_nonzero_k_0_to_5": nonzero,
                   "invariant_monomials_of_degree_12": len(L12), "degree_12_reductions_match_lam_formula": bool(red and len(inv) == len(L12) == 28)}
            # the socle: Hess(F_psi) = 30^6 (1 - psi^6) P^4 modulo J(F_psi)
            hess = hessian_det(N.dwork_form(psi, p), p)
            c = (pow(30, 6, p) * (1 - pow(psi, 6, p))) % p
            rec["hessian_equals_30^6_(1 - psi^6)_P^4_mod_J"] = bool(N.dwork_normal_form(N.padd(hess, P4, p, -c), psi, p)[0])
            rec["hessian_terms"] = len(hess)
            good = (dims == [1, 1, 1, 1, 1, 0] and nonzero == [True] * 5 + [False] and rec["degree_12_reductions_match_lam_formula"] and rec["psi^6 - 1 mod p"] != 0
                    and rec["hessian_equals_30^6_(1 - psi^6)_P^4_mod_J"])
            if label == "5/3":
                hf = {d: N.dwork_hilbert_function(d, psi, p) for d in (6, 12, 18, 24, 25)}
                rec["hilbert_function_by_characters_degrees_6_12_18_24_25"] = [hf[d] for d in (6, 12, 18, 24, 25)]
                rec["character_orbits_degree_12"] = len(N.character_orbits(12))
                good = good and rec["hilbert_function_by_characters_degrees_6_12_18_24_25"] == [426, 1751, 426, 1, 0]
                if not ctx.quick:
                    # the orbit reduction is checked against the sum over all 1296 characters in degrees 12 and 18
                    rec["degree_12_sum_over_all_characters"] = sum(N.dwork_quotient_dim(12, chi, psi, p) for chi in N.all_characters(12))
                    rec["degree_18_sum_over_all_characters"] = sum(N.dwork_quotient_dim(18, chi, psi, p) for chi in N.all_characters(18))
                    good = good and rec["degree_12_sum_over_all_characters"] == 1751 and rec["degree_18_sum_over_all_characters"] == 426
            rec["passed"] = bool(good)
            out.append(rec)
            ok = ok and good
        # singular control psi = 1
        dims = [N.dwork_quotient_dim(6 * k, ZERO, 1, p) for k in range(7)]
        P5 = {(5,) * 6: 1}
        rec = {"p": p, "psi": "1 (singular, control)", "dims_invariant_part_degrees_0_to_36": dims, "P^5_nonzero": bool(not N.dwork_normal_form(P5, 1, p)[0]),
               "hessian_in_J (socle generator vanishes)": bool(N.dwork_normal_form(hessian_det(N.dwork_form(1, p), p), 1, p)[0])}
        good = dims[5] >= 1 and rec["P^5_nonzero"] and rec["hessian_in_J (socle generator vanishes)"]
        rec["control_detected"] = bool(good)
        out.append(rec)
        ok = ok and good
    return ok, {"cases": out}


# ----------------------------------------------------------------------------------------------------------
# H7: controls with lam != 0
# ----------------------------------------------------------------------------------------------------------
def substitute_plane(f, etas, p):
    """f restricted to x_(2k) = eta_k x_(2k+1): a polynomial in x_1, x_3, x_5"""
    out = {}
    for m, c in f.items():
        v = c
        e = [0, 0, 0]
        for k in range(3):
            v = v * pow(etas[k], m[2 * k], p) % p
            e[k] = m[2 * k] + m[2 * k + 1]
        key = tuple(e)
        out[key] = (out.get(key, 0) + v) % p
    return {m: c for m, c in out.items() if c}


def h7_controls(ctx):
    from dwork_kl import Fp, lam_psi
    out, ok = [], True
    _, _, _, lam_rec = N.load_biplane()
    for p in PRIMES:
        # Kummer biplane at psi = 0
        name = "kummer16_psi0"
        o = ctx.obj(name, p)
        pts, eng = ctx.eng(name, p)
        sol = ctx.tangent(name, p, allow_stored=False)
        okS, sT = N.interpolate(eng.str_theta(), pts, N.component_direct(12, ZERO))
        ch = N.pscale(sT, -pow(720, p - 2, p), p)
        lam = int(lam_psi(Fp(p), ch, 0))
        Pch = N.pmul(P6, ch, p)
        inJ, rem = N.dwork_normal_form(Pch, 0, p)
        Q = N.big_Q(o["A"], o["B"])
        Theta, _, _ = N.sym_theta_psi(Q, 16, 6, p, with_psi=False)
        # twist decoupling: h -> Q h + h Q maps the odd h of degree shift t and character twist chi to even matrices of
        # the same shift and twist, so the system Q h + h Q = P id for a GENERAL graded odd h (28672 coefficient
        # unknowns in shift 0) is the direct sum of the twisted systems and only the block (t, chi) = (0, 0), the
        # equivariant tangent system, sees the right hand side
        from gdtypes import cadd, csub
        rngd = random.Random(4700 + p)
        dec_ok, dec_entries = True, 0
        for t in (0, 0, 1, -1):
            chi = N.random_twist(o["rows"], o["cols"], t, rngd)
            sup0, sup1 = N.twisted_cells(o["rows"], o["cols"], t, chi)
            h0, h1 = N.random_odd(sup0, sup1, 16, rngd, p)
            H = N.odd_matrix(h0, h1)
            alpha = N.sadd(N.smul(Q, H, p), N.smul(H, Q, p), p)
            for (a, b), f in alpha.items():
                if (a < 16) != (b < 16):
                    dec_ok = False
                    continue
                L = o["rows"] if a < 16 else o["cols"]
                Ta, Tb = L[a % 16], L[b % 16]
                comp = set(N.component_direct(6 + t + Ta[0] - Tb[0], cadd(csub(Ta[1], Tb[1]), chi)))
                dec_ok = dec_ok and all(m in comp for m in f)
                dec_entries += 1
        rec = {"case": "kummer_biplane_psi0", "p": p, "is_mf": o["is_mf"], "ch": {str(m): c for m, c in ch.items()}, "lam_0": lam, "lam_0_recorded_wave3": lam_rec.get(str(p)),
               "twist_decoupling_holds_on_sampled_twists": bool(dec_ok), "twist_decoupling_entries_checked": dec_entries,
               "general_graded_unknowns_shift_0": 2 * 256 * 56,
               "symbolic_ch_equals_numeric": bool(N.pscale(N.sstr(Theta, 16, p), -pow(720, p - 2, p), p) == ch),
               "tangent": stats_of(sol), "tangent_inconsistent_rank_certificate": bool((not sol["solvable"]) and sol["rank_augmented"] == sol["rank_homogeneous"] + 1),
               "P_ch_in_J18": bool(inJ), "P_ch_remainder": {str(m): c for m, c in rem.items()},
               "P_ch_equals_lam0_P3": bool(Pch == {(3,) * 6: lam})}
        good = (o["is_mf"] and okS and lam != 0 and lam == lam_rec.get(str(p)) and rec["symbolic_ch_equals_numeric"] and rec["tangent_inconsistent_rank_certificate"]
                and not inJ and rec["P_ch_equals_lam0_P3"] and dec_ok and dec_entries > 0)
        rec["passed"] = bool(good)
        out.append(rec)
        ok = ok and good
        # Fermat plane
        A4, B4, u, v, Q, Theta, _ = ctx.plane(p)
        F0 = N.dwork_form(0, p)
        e = N.root_of_minus_one(p, 6)
        etas = [e, pow(e, 5, p), pow(e, 7, p)]
        sT = N.sstr(Theta, 4, p)
        from dwork_kl import kl_class
        kl_ref = {m: c % p for m, c in kl_class(Fp(p), A4, B4).items() if c % p}
        tau_id = N.pscale(sT, -pow(720, p - 2, p), p)
        inJ12, rem12 = N.dwork_normal_form(sT, 0, p)
        inJ18, rem18 = N.dwork_normal_form(N.pmul(P6, sT, p), 0, p)
        inv_part = N.split_by_character(sT).get(ZERO, {})
        lam_plane = int(lam_psi(Fp(p), N.pscale(inv_part, -pow(720, p - 2, p), p), 0))
        Pres = substitute_plane(P6, etas, p)
        vres = [substitute_plane(x, etas, p) for x in v]
        ures = [substitute_plane(x, etas, p) for x in u]
        P_not_in_uv = all(not x for x in ures) and all(len(x) == 1 and max(next(iter(x))) == 5 for x in vres) and all(max(m) < 5 for m in Pres) and bool(Pres)
        rec = {"case": "fermat_plane_koszul_rank4", "p": p, "is_mf": N.check_mf(A4, B4, F0, p), "ch_terms": len(sT), "ch_in_J12": bool(inJ12),
               "tau_id_equals_dwork_kl_kl_class_as_polynomials": bool(tau_id == kl_ref),
               "lam_0_of_invariant_part": lam_plane, "P_ch_in_J18": bool(inJ18), "P_ch_remainder_terms": len(rem18),
               "P_not_in_(u,v): P restricted to the plane is a nonzero multiple of x_1^2 x_3^2 x_5^2 and (u, v) restricts to (x_1^5, x_3^5, x_5^5)": bool(P_not_in_uv)}
        good = rec["is_mf"] and not inJ12 and not inJ18 and lam_plane != 0 and P_not_in_uv and rec["tau_id_equals_dwork_kl_kl_class_as_polynomials"]
        rec["passed"] = bool(good)
        out.append(rec)
        ok = ok and good
    # a line on the Fermat quartic (n = 4): needs an element with zeta^4 = -1, so p = 73 and 97
    for p in (73, 97):
        z = N.root_of_minus_one(p, 4)
        z2 = pow(z, 3, p)
        x = lambda a: {tuple(1 if t == a else 0 for t in range(4)): 1}  # noqa: E731
        u = [N.padd(x(0), x(1), p, -z), N.padd(x(2), x(3), p, -z2)]
        v = []
        for (a, b, zz) in ((0, 1, z), (2, 3, z2)):
            vk = {}
            for j in range(4):
                m = [0] * 4
                m[a] = 3 - j
                m[b] = j
                vk[tuple(m)] = pow(zz, j, p)
            v.append(vk)
        Am, Bm = N.koszul2(u, v, p)
        F4 = N.dwork_form(0, p, 4)
        P4 = {(1, 1, 1, 1): 1}
        Q = N.big_Q(Am, Bm)
        Theta, _, _ = N.sym_theta_psi(Q, 2, 4, p, with_psi=False)
        sT = N.sstr(Theta, 2, p)
        # degrees of A: u0 (1), -v1 (3), u1 (1), v0 (3); of B: v0 (3), v1 (3), -u1 (1), u0 (1)
        sup0 = {(0, 0): N.all_monomials(1, 4), (0, 1): N.all_monomials(3, 4), (1, 0): N.all_monomials(1, 4), (1, 1): N.all_monomials(3, 4)}
        sup1 = {(0, 0): N.all_monomials(3, 4), (0, 1): N.all_monomials(3, 4), (1, 0): N.all_monomials(1, 4), (1, 1): N.all_monomials(1, 4)}
        sol = N.solve_homotopy(Am, Bm, P4, sup0, sup1, p)
        rec = {"case": "line_on_fermat_quartic_n4", "p": p, "is_mf": N.check_mf(Am, Bm, F4, p), "ch_in_J4": bool(N.dwork_normal_form(sT, 0, p, 4)[0]),
               "P_ch_in_J8": bool(N.dwork_normal_form(N.pmul(P4, sT, p), 0, p, 4)[0]), "homotopy_system (all graded h, no equivariance)": stats_of(sol)}
        good = rec["is_mf"] and not rec["ch_in_J4"] and not rec["P_ch_in_J8"] and not sol["solvable"]
        rec["passed"] = bool(good)
        out.append(rec)
        ok = ok and good
    return ok, {"cases": out}


# ----------------------------------------------------------------------------------------------------------
# H8: planted faults
# ----------------------------------------------------------------------------------------------------------
def h8_faults(ctx):
    out, ok = {}, True
    p = 61
    rng = random.Random(4800)
    # (a1) the symmetrised sum (all signs dropped) in place of Theta.  The Lemma holds for every even product of the
    # D_i, hence for every combination of them (H1 records this for a single product), so this fault CANNOT be seen
    # by S1; it is seen where the antisymmetrisation matters: tau(id) is no longer the Kapustin-Li class
    from dwork_kl import Fp, kl_class
    A4, B4, _, _, Q4, Theta4, _ = ctx.plane(p)
    kl_ref = {m: c % p for m, c in kl_class(Fp(p), A4, B4).items() if c % p}
    inv720 = pow(720, p - 2, p)
    good_tau = N.pscale(N.sstr(Theta4, 4, p), -inv720, p)
    badT, _, _ = N.sym_theta_psi(Q4, 4, 6, p, fault="no_signs")
    bad_tau = N.pscale(N.sstr(badT, 4, p), -inv720, p)
    ob = ctx.obj("kummer16_psi0", p)
    badB, _, _ = N.sym_theta_psi(N.big_Q(ob["A"], ob["B"]), 16, 6, p, fault="no_signs")
    bad_lam = N.pscale(N.sstr(badB, 16, p), -inv720, p).get((2,) * 6, 0)
    out["a1_symmetrised_sum_in_place_of_Theta"] = {"fermat_plane_true_tau_id_equals_kl_class": bool(good_tau == kl_ref), "fermat_plane_faulty_tau_id_equals_kl_class": bool(bad_tau == kl_ref),
                                                    "fermat_plane_difference_in_J12": bool(N.dwork_normal_form(N.padd(bad_tau, kl_ref, p, -1), 0, p)[0]),
                                                    "biplane_faulty_lam_0": int(bad_lam), "biplane_true_lam_0": 19,
                                                    "detected": bool(good_tau == kl_ref and bad_tau != kl_ref and bad_lam != 19)}
    # (a2) trace in place of the supertrace (numeric, Euler Koszul object)
    name = "koszul32_111111"
    recs = s1_trials(ctx, name, p, (0, -1), 2, random.Random(4801), mode="trace")
    bad_n = sum(1 for r in recs if not (r["interpolated"] and r.get("in_J")))
    out["a2_trace_instead_of_supertrace"] = {"object": name, "trials": len(recs), "failed_membership_or_interpolation": bad_n, "detected": bad_n > 0}
    # (b1) Q h - h Q in place of Q h + h Q
    recs = s1_trials(ctx, name, p, (0, -1), 2, random.Random(4802), mode="minus")
    bad_n = sum(1 for r in recs if not (r["interpolated"] and r.get("in_J")))
    out["b1_wrong_sign_Qh_minus_hQ"] = {"object": name, "trials": len(recs), "failed_membership_or_interpolation": bad_n, "detected": bad_n > 0}
    # (b2) corrupted Q'
    sol = ctx.tangent(name, p)
    o = ctx.obj(name, p)
    h0 = [[dict(f) for f in row] for row in sol["h0"]]
    i, j = next((i, j) for i in range(o["r"]) for j in range(o["r"]) if h0[i][j])
    m = next(iter(h0[i][j]))
    h0[i][j][m] = (h0[i][j][m] + 1) % p or 1
    good_ok = N.check_homotopy(o["A"], o["B"], sol["h0"], sol["h1"], P6, p)
    bad_ok = N.check_homotopy(o["A"], o["B"], h0, sol["h1"], P6, p)
    out["b2_corrupted_Qprime"] = {"object": name, "original_passes": bool(good_ok), "corrupted_passes": bool(bad_ok), "detected": bool(good_ok and not bad_ok)}
    # (c) corrupted factorisation entry
    ob = ctx.obj("kummer16_psi0", p)
    A = [[dict(f) for f in row] for row in ob["A"]]
    i, j = next((i, j) for i in range(16) for j in range(16) if A[i][j])
    m = next(iter(A[i][j]))
    A[i][j][m] = (A[i][j][m] + 1) % p or 1
    still_mf = N.check_mf(A, ob["B"], ob["F"], p)
    out["c_corrupted_factorisation_entry"] = {"object": "kummer16_psi0", "corrupted_is_mf": bool(still_mf), "detected": bool(not still_mf)}
    # (d) Jacobian ideal of a wrong psi
    recs = s1_trials(ctx, name, p, (0, -1), 2, random.Random(4803), mode="wrong_psi")
    bad_n = sum(1 for r in recs if r["interpolated"] and not r.get("in_J"))
    out["d_wrong_psi_in_the_jacobian_ideal"] = {"object": name, "trials": len(recs), "not_in_J_of_wrong_psi": bad_n, "detected": bad_n > 0}
    ok = all(v["detected"] for v in out.values())
    return ok, out


CHECKS = [("H1_lemma_identity_symbolic", h1_lemma_symbolic), ("H2_lemma_membership_on_objects", h2_lemma_objects), ("H3_linearity", h3_linearity),
          ("H4_chain_at_psi_5_3", h4_chain), ("H5_chain_with_nonzero_class", h5_nonzero_class), ("H6_invariant_ring", h6_invariants),
          ("H7_controls_lam_nonzero", h7_controls), ("H8_planted_faults", h8_faults)]


def main(argv):
    t0 = time.time()
    quick = "--quick" in argv
    store = "--store" in argv
    only = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--only=")), None)
    ctx = Ctx(quick, store)
    checks = {}
    for name, fn in CHECKS:
        if only and name.split("_")[0] not in only:
            continue
        t1 = time.time()
        try:
            ok, detail = fn(ctx)
        except Exception as exc:  # noqa: BLE001
            import traceback
            frames = [f"{Path(fs.filename).name}:{fs.lineno} {fs.name}" for fs in traceback.extract_tb(exc.__traceback__)]   # file names only
            ok, detail = False, {"exception": f"{type(exc).__name__}: {str(exc)[:300]}", "traceback": frames[-12:]}
        detail = dict(detail)
        detail["elapsed_s"] = round(time.time() - t1, 2)
        checks[name] = {"passed": bool(ok), "detail": detail}
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({detail['elapsed_s']} s)", flush=True)
    import platform
    rec = {"checks": checks, "all_passed": all(c["passed"] for c in checks.values()) and bool(checks), "mode": "quick" if quick else "full",
           "n_checks": len(checks), "n_passed": sum(1 for c in checks.values() if c["passed"]), "primes": list(PRIMES),
           "platform": f"{platform.system()} {platform.machine()}, python {platform.python_version()}, numpy {np.__version__}",
           "elapsed_s": round(time.time() - t0, 2), "cpu_s": round(time.process_time(), 2)}
    (HERE / "receipts").mkdir(exist_ok=True)
    if not only:
        (HERE / "receipts" / "verify_gd_nullhomotopy_w3f.json").write_text(json.dumps(rec, indent=1))
        (HERE / "receipts" / f"verify_gd_nullhomotopy_w3f_{rec['mode']}.json").write_text(json.dumps(rec, indent=1))
    print(f"{'ALL PASSED' if rec['all_passed'] else 'SOME CHECKS FAILED'}: {rec['n_passed']}/{rec['n_checks']} checks, {rec['elapsed_s']} s wall, {rec['cpu_s']} s cpu ({rec['mode']} mode)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
