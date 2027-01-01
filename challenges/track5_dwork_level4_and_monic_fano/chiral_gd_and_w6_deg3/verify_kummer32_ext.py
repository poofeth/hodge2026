#!/usr/bin/env python3
"""verify_kummer32_ext.py: standalone verifier for Task 1(a) of Wave 3c Thread 2c: the rank-32 (16 + 16) extensions
[[A_0, U], [V, D]] of the rigid Kummer (16, 6, 2) biplane as G_D-equivariant matrix factorisations of the Dwork
sextic F_psi, tested at the Guillera point psi = 5/3 over the completely split primes p = 61, 73.

Everything is recomputed from data/biplane16_search.json (the Kummer symbols and fourth-root exponents of Wave 3)
with the helpers in lib/ (gdtypes, gdsolve, kummer32, gddeform, dwork_kl, hlib).  Checks:

  K1  p = 61, 73 are completely split (-1, 19, -3 squares) and the Kummer types are 16 + 16 distinct types;
  K2  exhaustive cell tables: among the 992 + 992 candidate new column / row types (one Jacobian or prodx cell with
      a Kummer row / column) the only power cells are the own Jacobian cell and the cross cells on incident pairs,
      with the symbol of the Kummer cell and degree 2 + [v in T] + [v in T'];
  K3  classification: exactly 62 admissible pairs of 16-tuples, all CONSTANT (T = U on rows, T' = U^c on columns);
  K4  planted faults: every single-vertex change of a constant assignment leaves a generator without a power cell;
  K5  psi-grading certificate for each of the 62 configurations (exact integers, re-verified term by term, unique
      modulo gauge): every solution of A B = B A = F_psi I_32 on these types lies in the family
      var -> t^nu var over psi -> t psi, hence is first-order deformable and has lam_psi = 0 (Theorem 3 of W3B);
  K6  duality: the configuration of U^c is the transposed dual (A^T, B^T) of the configuration of U;
  K7  explicit factorisations at psi = 5/3 over F_61 and F_73: the tensor products Q (x) (x_U, -6 psi x_{U^c}) for
      all 62 U, the Jacobian-Koszul branch and random members of the 32-parameter orbit for |U| = 1, members of the
      one-parameter non-tensor family for |U| = 2; each satisfies A B = B A = F I_32, moves in its psi-family, passes
      (i.e. FAILS TO BE RIGID under) the linear tangent test, and has Kapustin-Li class 0, lam_{5/3} = 0;
  K8  solution sets: Smith invariants of the rectangle systems (two Kummer classes, a one-dimensional torus for
      |U| = 2, uniqueness for |U| = 1), forced two-term shape of the rectangle equations, and forward propagation
      (unique completion) for |U| = 3 (both classes), |U| = 2 (every tau in F_p^*), |U| = 1 (zero, Kummer and
      random values of the 32 free cells); tangent dimension = automorphism dimension (+1 for |U| = 2, 4);
  K9  positive controls: the Kummer rank-16 factorisation at psi = 0 is rigid with lam_0 != 0 (and the conjugate
      class has -lam_0); its prod x equations are unsatisfiable for psi != 0; the Koszul rank-32 configuration is
      psi-gradable; the two-variable toy x^2 + y^2 - 2 psi x y is NOT gradable (the gate can say no);
  K10 planted faults: corrupted grading certificates, corrupted solutions and a wrong psi are all rejected.

Exit 0 iff all checks pass.  Writes receipts/verify_kummer32_ext.json.
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from dwork_kl import Fp, check_mf, dwork_F, lam_psi  # noqa: E402
from gddeform import first_order_deformation  # noqa: E402
from gdsolve import System, _solve_sparse, apply_grading, propagate, psi_grading, verify_grading  # noqa: E402
from gdtypes import NV, cadd, canon, cneg, csub  # noqa: E402
from hlib import run_hlab  # noqa: E402
import kummer32 as K32  # noqa: E402

PSI = Fraction(5, 3)
PRIMES = (61, 73)
G_PROD = {(1,) * NV: 1}


def jp(P, p):
    return [list(m) + [int(c) % p] for m, c in sorted(P.items())]


def kl_class(p, F, A, B):
    r = len(A)
    blk = {"weight": 1, "rank": r, "A": [[jp(A[i][j], p) for j in range(r)] for i in range(r)],
           "B": [[jp(B[i][j], p) for j in range(r)] for i in range(r)]}
    res = run_hlab("kl", p, {"F_monomials": jp(F, p), "blocks": [blk]})
    assert res.get("status") == "OK", res
    return {tuple(t[:6]): t[6] % p for t in res["P_KL_monomials"]}


def is_square(a, p):
    a %= p
    return a == 0 or pow(a, (p - 1) // 2, p) == 1


def neg_type(T):
    return (-T[0], cneg(T[1]))


def translate(T, t):
    return (T[0] + t[0], cadd(T[1], t[1]))


def isomorphic_by_translation(rows_a, cols_a, rows_b, cols_b):
    sb_r, sb_c = set(rows_b), set(cols_b)
    for R in rows_b:
        t = (R[0] - rows_a[0][0], csub(R[1], rows_a[0][1]))
        if {translate(X, t) for X in rows_a} == sb_r and {translate(X, t) for X in cols_a} == sb_c:
            return True
    return False


def kummer16(p, conj=False, alpha=None):
    sym = K32.load_biplane()[0]
    if alpha is None:
        alpha = K32.kummer_alpha(p)
    A = [[{} for _ in range(16)] for _ in range(16)]
    B = [[{} for _ in range(16)] for _ in range(16)]
    for (i, j), a in alpha.items():
        if conj:
            a = pow(a, p - 2, p)
        A[i][j] = {K32.mono(sym[i][j], 3): a}
        B[j][i] = {K32.mono(sym[i][j], 3): pow(a, p - 2, p)}
    return A, B


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True, "psi": "5/3", "primes": list(PRIMES)}

    def check(name, ok, detail):
        rec["checks"][name] = {"passed": bool(ok), "detail": detail}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:520]}  ({time.time()-t0:.1f}s)", flush=True)

    sym, xs, s2 = K32.load_biplane()
    rows16, cols16 = K32.kummer_types(sym)
    cells, cidx = K32.kummer_cells(sym)

    # ------------------------------------------------------------------ K1
    split = {p: {"-1": is_square(-1, p), "19": is_square(19, p), "-3": is_square(-3, p)} for p in PRIMES}
    check("K1_split_primes_and_kummer_types",
          all(all(v.values()) for v in split.values()) and len(set(rows16)) == 16 and len(set(cols16)) == 16 and len(cells) == 96
          and not (set(rows16) & set(cols16)),
          {"squares_mod_p": split, "kummer_row_types": len(set(rows16)), "kummer_col_types": len(set(cols16)), "power_cells": len(cells)})

    # ------------------------------------------------------------------ K2
    tables = K32.power_tables(sym)
    jac_row, jac_col, cross, stats = tables
    rule_bad = 0
    hist = {}
    for (i, T, j, Tp), (v, f) in cross.items():
        ok = sym[i][j] == v and (T ^ Tp) >= (K32.FULL - {v}) and f == 2 + (v in T) + (v in Tp)
        rule_bad += not ok
        hist[f] = hist.get(f, 0) + 1
    conv_bad = 0
    for i in range(16):
        for j in range(16):
            v = sym[i][j]
            if v < 0:
                continue
            for T in K32.OPTS:
                for Tp in K32.OPTS:
                    if (T ^ Tp) >= (K32.FULL - {v}) and (i, T, j, Tp) not in cross:
                        conv_bad += 1
    jac_ok = all(set(len(T) for T in jac_row[i]) == {1, 5} and len(jac_row[i]) == 12 for i in range(16)) and \
        all(set(len(T) for T in jac_col[j]) == {1, 5} and len(jac_col[j]) == 12 for j in range(16))
    check("K2_exhaustive_cell_tables",
          stats["kummer_row_x_new_col_other_index"] == 0 and stats["new_row_x_kummer_col_other_index"] == 0 and stats["cross_non_incident"] == 0
          and stats["cross_symbol_mismatch"] == 0 and stats["cross_total"] == 11712 and stats["distinct_new_col_types"] == 992
          and stats["distinct_new_row_types"] == 992 and stats["new_types_equal_to_kummer_types"] == 0 and rule_bad == 0 and conv_bad == 0
          and jac_ok and hist == {3: 5952, 2: 2880, 4: 2880},
          {**stats, "cross_rule_violations": rule_bad, "cross_rule_converse_missing": conv_bad, "cross_degree_histogram": hist,
           "own_jacobian_cells_only_for_size_1_or_5": jac_ok})

    # ------------------------------------------------------------------ K3
    sols, nodes, _ = K32.admissible_assignments(sym, tables)
    const = []
    for Trow, Tcol in sols:
        if len(set(Trow)) == 1 and len(set(Tcol)) == 1 and Tcol[0] == K32.FULL - Trow[0]:
            const.append(tuple(sorted(Trow[0])))
    sizes = {}
    for U in const:
        sizes[len(U)] = sizes.get(len(U), 0) + 1
    ALLU = sorted(const, key=lambda U: (len(U), U))
    check("K3_classification_62_constant_assignments",
          len(sols) == 62 and len(const) == 62 and len(set(const)) == 62 and sizes == {1: 6, 2: 15, 3: 20, 4: 15, 5: 6},
          {"admissible_assignments": len(sols), "constant": len(const), "by_size_of_U": sizes, "search_nodes": nodes,
           "candidate_space": "62^32"})

    # ------------------------------------------------------------------ K4
    fault_total = fault_rejected = 0
    for U in [(0,), (0, 1), (0, 1, 2), (1, 2, 3, 4), (0, 2, 3, 4, 5)]:
        Uf = frozenset(U)
        for where in ("row", "col"):
            for T in K32.OPTS:
                base = Uf if where == "row" else K32.FULL - Uf
                if T == base:
                    continue
                Trow = [Uf] * 16
                Tcol = [K32.FULL - Uf] * 16
                if where == "row":
                    Trow[0] = T
                else:
                    Tcol[0] = T
                r_, c_ = K32.extension_config(Trow, Tcol, sym)
                fault_total += 1
                fault_rejected += bool(K32.coverage_defects(r_, c_))
    rng = random.Random(20270101)
    rand_rej = 0
    for _ in range(200):
        Trow = [rng.choice(K32.OPTS) for _ in range(16)]
        Tcol = [rng.choice(K32.OPTS) for _ in range(16)]
        r_, c_ = K32.extension_config(Trow, Tcol, sym)
        rand_rej += bool(K32.coverage_defects(r_, c_))
    const_ok = all(not K32.coverage_defects(*K32.constant_config(U, sym)) for U in ALLU)
    check("K4_planted_nonconstant_assignments_rejected", fault_total == 610 and fault_rejected == 610 and rand_rej == 200 and const_ok,
          {"single_vertex_faults": fault_total, "rejected": fault_rejected, "random_assignments_rejected": rand_rej,
           "all_62_constant_configurations_fully_covered": const_ok})

    # ------------------------------------------------------------------ K5
    systems = {}
    grad = {}
    ok5 = True
    by_size = {}
    for U in ALLU:
        rws, cls = K32.constant_config(U, sym)
        S = System(rws, cls)
        S.build_equations()
        g = psi_grading(S)
        unsat = len(S.unsatisfiable_diagonal())
        good = g["solvable"] and g["scale"] == 1 and g["verify_violations"] == 0 and unsat == 0 and g["rank"] == S.nvars - 63
        ok5 &= good
        d = by_size.setdefault(len(U), {"configs": 0, "n_vars": S.nvars, "n_equations": len(S.eqs), "n_constraints": g["n_constraints"],
                                        "rank": g["rank"], "nu_values": set()})
        d["configs"] += 1
        d["nu_values"] |= set(g.get("nu", []))
        if len(U) <= 3 and U in ((0,), (0, 1), (0, 1, 2)) or U in ((0, 1, 2, 3), (0, 1, 2, 3, 4)):
            systems[U] = S
            grad[U] = g
    for d in by_size.values():
        d["nu_values"] = sorted(d["nu_values"])
    check("K5_psi_grading_certificates_all_62", ok5 and sum(d["configs"] for d in by_size.values()) == 62,
          {"by_size_of_U": by_size, "statement": "unique integer grading modulo gauge (rank = n_vars - 63), N(x_v^6) = 0, N(prod x) = 1"})

    # ------------------------------------------------------------------ K6
    dual_ok = 0
    for U in ALLU:
        rws, cls = K32.constant_config(U, sym)
        Uc = tuple(sorted(K32.FULL - set(U)))
        rws2, cls2 = K32.constant_config(Uc, sym)
        dual_ok += isomorphic_by_translation([neg_type(K) for K in cls], [neg_type(R) for R in rws], rws2, cls2)
    check("K6_duality_U_vs_complement", dual_ok == 62, {"configs_whose_transposed_dual_is_the_complement_configuration": dual_ok})

    # ------------------------------------------------------------------ K7
    reps = [(0,), (0, 1), (0, 1, 2), (0, 1, 2, 3), (0, 1, 2, 3, 4)]
    detail7 = {}
    ok7 = True
    w01, pair01 = K32.n2_direction((0, 1), sym)
    rngp = random.Random(20270102)
    for p in PRIMES:
        R = Fp(p)
        psin = R.conv(PSI)
        F = dwork_F(R, PSI)
        alpha = K32.kummer_alpha(p)
        n_tensor_ok = 0
        for U in ALLU:
            A, B = K32.tensor_solution(U, p, psin, sym, alpha)
            n_tensor_ok += check_mf(R, A, B, F)[0]
        ok7 &= n_tensor_ok == 62
        dp = {"tensor_products_AB_eq_F_I32": n_tensor_ok, "members": {}}
        members = []
        for U in reps:
            members.append((f"tensor_U{len(U)}", U, K32.tensor_solution(U, p, psin, sym, alpha)))
        members.append(("jacobian_koszul_U1", (0,), K32.jacobian_koszul_solution(0, p, psin, sym, alpha)))
        for tau in (2, 3):
            A, B, ne, ng = K32.n2_family_solution((0, 1), tau, p, psin, sym, alpha, w01)
            ok7 &= ne == 16 and ng == 16
            members.append((f"nontensor_family_U2_tau{tau}", (0, 1), (A, B)))
        # random member of the 32-parameter orbit for |U| = 1 by forward propagation
        S1 = systems[(0,)]
        Pu = K32.xset(K32.FULL - {0})
        known = {}
        for (i, j) in cells:
            v = sym[i][j]
            if v != 0:
                known[S1.vidx[("A", i, j, K32.mono(v, 3))]] = alpha[(i, j)]
            else:
                known[S1.vidx[("A", i, j, K32.mono(0, 3))]] = rngp.randrange(p)
                known[S1.vidx[("B", j, i, K32.mono(0, 3))]] = rngp.randrange(p)
        for i in range(16):
            known[S1.vidx[("A", i, 16 + i, K32.mono(0, 1))]] = 1
            known[S1.vidx[("A", 16 + i, i, Pu)]] = 1
        pr = propagate(S1, known, p, psin)
        ok7 &= pr["status"] == "solved"
        if pr["status"] == "solved":
            members.append(("random_orbit_member_U1", (0,), S1.matrices(pr["values"], p)))
        for name, U, (A, B) in members:
            S = systems[U]
            g = grad[U]
            rws, cls = S.rows, S.cols
            mf, _ = check_mf(R, A, B, F)
            vals = S.values_from_matrices(A, B, p)
            res = S.residuals(vals, p, psin)
            fam = True
            for t in (2, 5, 7):
                v2 = apply_grading(vals, g["nu"], 1, t, p)
                fam &= S.residuals(v2, p, (psin * t) % p) == 0 and S.residuals(v2, p, psin) != 0
            d = first_order_deformation(R, A, B, G_PROD, rws, cls)
            autd, uni = K32.automorphism_dimension(rws, cls)
            P = kl_class(p, F, A, B)
            lam = lam_psi(R, P, PSI)
            extra = 1 if len(U) in (2, 4) else 0
            good = mf and res == 0 and fam and d["solvable"] and d["tangent_dim"] == autd + extra and lam == 0 and len(P) == 0
            ok7 &= good
            dp["members"][name] = {"AB_eq_BA_eq_F_I32": mf, "system_residuals": res, "moves_in_psi_family": fam,
                                   "first_order_psi_deformable": d["solvable"], "tangent_dim": d["tangent_dim"], "automorphism_dim": autd,
                                   "unipotent_generators": uni, "n_unknowns": d["n_unknowns"], "KL_support": len(P), "lam_5_3": lam}
        detail7[f"p{p}"] = dp
    check("K7_explicit_solutions_rigidity_gate_and_lam", ok7, detail7)

    # ------------------------------------------------------------------ K8
    rect = K32.rectangles(sym)
    gl = K32.gauge_lattice(sym)
    inv_all = K32.snf_invariants([r[0] for r in rect])
    gauge_rank = len(K32.snf_invariants(gl))
    ok8 = len(inv_all) == 65 and sorted(x for x in inv_all if x != 1) == [2] and gauge_rank == 31
    n2 = {}
    for U in itertools.combinations(range(NV), 2):
        inv = K32.snf_invariants([r[0] for r in rect if r[1] != frozenset(U)])
        n2[str(U)] = [len(inv), [x for x in inv if x != 1]]
        ok8 &= len(inv) == 64 and all(x == 1 for x in inv)
    n1 = {}
    for u in range(NV):
        keep = [t for t, c in enumerate(cells) if sym[c[0]][c[1]] != u]
        inv = K32.snf_invariants([[r[0][t] for t in keep] for r in rect if u not in r[1]])
        grk = len(K32.snf_invariants([[row[t] for t in keep] for row in gl]))
        n1[str(u)] = [len(inv), [x for x in inv if x != 1], len(keep), grk]
        ok8 &= len(inv) == 49 and all(x == 1 for x in inv) and len(keep) == 80 and grk == 31
    # two-term shape of the rectangle equations and single-term unit equations in the three systems
    shape = {}
    for U in ((0,), (0, 1), (0, 1, 2)):
        S = systems[U]
        two_term = other = 0
        for (v, kind, (i, k, j, jpp)) in rect:
            a, b = sorted(kind)
            M = tuple(3 if t in (a, b) else 0 for t in range(NV))
            forced = (len(U) == 3) or (len(U) == 2 and kind != frozenset(U)) or (len(U) == 1 and U[0] not in kind)
            for key in (("AB", i, k, M), ("AB", k, i, M)):
                nt = len(S.eqs.get(key, []))
                if forced:
                    two_term += nt == 2
                else:
                    other += nt == 3
        unit_P = sum(1 for i in range(32) for tag in ("AB", "BA") if len(S.eqs[(tag, i, i, (1,) * NV)]) == 1)
        shape[str(U)] = {"forced_rectangle_equations_with_two_terms": two_term, "U_type_rectangle_equations_with_three_terms": other,
                         "diagonal_prodx_equations_with_one_term": unit_P}
        n_forced = 2 * (120 if len(U) == 3 else (112 if len(U) == 2 else 80))
        ok8 &= two_term == n_forced and other == 2 * (120 - n_forced // 2) and unit_P == 64
    prop = {}
    for p in PRIMES:
        psin = Fp(p).conv(PSI)
        alpha = K32.kummer_alpha(p)
        # |U| = 3: both classes, all 20 subsets at the first prime, one subset at the second
        n3 = 0
        subs3 = [U for U in ALLU if len(U) == 3] if p == PRIMES[0] else [(0, 1, 2)]
        for U in subs3:
            S = systems.get(U)
            if S is None:
                S = System(*K32.constant_config(U, sym))
                S.build_equations()
            Uc = tuple(sorted(K32.FULL - set(U)))
            for conj in (False, True):
                known = {S.vidx[("A", i, j, K32.mono(sym[i][j], 3))]: (pow(alpha[(i, j)], p - 2, p) if conj else alpha[(i, j)]) for (i, j) in cells}
                for i in range(16):
                    known[S.vidx[("A", i, 16 + i, K32.xset(U))]] = 1
                    known[S.vidx[("A", 16 + i, i, K32.xset(Uc))]] = 1
                n3 += propagate(S, known, p, psin)["status"] == "solved"
        ok8 &= n3 == 2 * len(subs3)
        # |U| = 2: every tau
        S = systems[(0, 1)]
        n2ok = 0
        for tau in range(1, p):
            known = {S.vidx[("A", i, j, K32.mono(sym[i][j], 3))]: alpha[(i, j)] * pow(tau, w01[cidx[(i, j)]] % (p - 1), p) % p for (i, j) in cells}
            for i in range(16):
                known[S.vidx[("A", i, 16 + i, K32.xset((0, 1)))]] = 1
                known[S.vidx[("A", 16 + i, i, K32.xset((2, 3, 4, 5)))]] = 1
            n2ok += propagate(S, known, p, psin)["status"] == "solved"
        ok8 &= n2ok == p - 1
        # |U| = 1: zero, Kummer, random values of the 32 u-cells
        S = systems[(0,)]
        Pu = K32.xset(K32.FULL - {0})
        n1ok = 0
        rr = random.Random(20270103 + p)
        for trial in range(12):
            known = {}
            for (i, j) in cells:
                v = sym[i][j]
                if v != 0:
                    known[S.vidx[("A", i, j, K32.mono(v, 3))]] = alpha[(i, j)]
                else:
                    av, bv = (0, 0) if trial == 0 else ((alpha[(i, j)], pow(alpha[(i, j)], p - 2, p)) if trial == 1 else (rr.randrange(p), rr.randrange(p)))
                    known[S.vidx[("A", i, j, K32.mono(0, 3))]] = av
                    known[S.vidx[("B", j, i, K32.mono(0, 3))]] = bv
            for i in range(16):
                known[S.vidx[("A", i, 16 + i, K32.mono(0, 1))]] = 1
                known[S.vidx[("A", 16 + i, i, Pu)]] = 1
            n1ok += propagate(S, known, p, psin)["status"] == "solved"
        ok8 &= n1ok == 12
        # tau = -1 is the conjugate Kummer class
        R = Fp(p)
        al_m1 = {c: alpha[c] * pow(p - 1, w01[cidx[c]] % (p - 1), p) % p for c in cells}
        A16, B16 = kummer16(p, alpha=al_m1)
        F0 = dwork_F(R, 0)
        okm1 = check_mf(R, A16, B16, F0)[0]
        lam_m1 = lam_psi(R, kl_class(p, F0, A16, B16), 0)
        lam_Q = lam_psi(R, kl_class(p, F0, *kummer16(p)), 0)
        ok8 &= okm1 and (lam_m1 + lam_Q) % p == 0 and lam_Q != 0
        prop[f"p{p}"] = {"U3_unique_completions": n3, "U3_cases": 2 * len(subs3), "U2_tau_values_solved": n2ok, "U2_tau_values": p - 1,
                         "U1_parameter_points_solved": n1ok, "U1_parameter_points": 12, "tau_minus_1_block_is_fermat_mf": okm1,
                         "lam0_at_tau_minus_1": lam_m1, "lam0_Q": lam_Q}
    check("K8_solution_sets", ok8,
          {"all_rectangles_rank_and_torsion": [len(inv_all), [x for x in inv_all if x != 1]], "gauge_lattice_rank": gauge_rank,
           "U2_non_U_rectangles_rank_torsion": n2, "U1_rectangles_avoiding_u_rank_torsion_cells_gauge": n1,
           "direction_pairing_with_U_rectangles": pair01, "equation_shapes": shape, "propagation": prop,
           "conclusion": "|U|=3: two isolated classes Q(x)L, Qbar(x)L; |U|=2,4: one G_m family through both; |U|=1,5: one 32-dimensional orbit"})

    # ------------------------------------------------------------------ K9
    d9 = {}
    ok9 = True
    S16 = System(rows16, cols16)
    S16.build_equations()
    unsat16 = len(S16.unsatisfiable_diagonal())
    ok9 &= unsat16 == 32 and len(S16.unsatisfiable_diagonal(False)) == 0
    d9["kummer16_unsatisfiable_prodx_equations_for_psi_nonzero"] = unsat16
    for p in PRIMES:
        R = Fp(p)
        F0 = dwork_F(R, 0)
        A, B = kummer16(p)
        mf = check_mf(R, A, B, F0)[0]
        dd = first_order_deformation(R, A, B, G_PROD, rows16, cols16)
        lam = lam_psi(R, kl_class(p, F0, A, B), 0)
        Ab, Bb = kummer16(p, conj=True)
        lamb = lam_psi(R, kl_class(p, F0, Ab, Bb), 0)
        autd, _ = K32.automorphism_dimension(rows16, cols16)
        good = mf and not dd["solvable"] and dd["tangent_dim"] == 31 == autd and lam != 0 and (lam + lamb) % p == 0
        ok9 &= good
        d9[f"kummer16_p{p}"] = {"mf_ok": mf, "first_order_psi_deformable": dd["solvable"], "tangent_dim": dd["tangent_dim"],
                                "automorphism_dim": autd, "lam_0": lam, "lam_0_conjugate": lamb}
    ok9 &= d9["kummer16_p61"]["lam_0"] == 19 and d9["kummer16_p73"]["lam_0"] == 61
    kz_rows = [(-2 * len(Sx), canon([1 if i in Sx else 0 for i in range(NV)])) for k in range(0, 7, 2) for Sx in itertools.combinations(range(NV), k)]
    kz_cols = [(-2 * len(Sx) - 3, canon([1 if i in Sx else 0 for i in range(NV)])) for k in range(1, 7, 2) for Sx in itertools.combinations(range(NV), k)]
    SK = System(kz_rows, kz_cols)
    SK.build_equations()
    gK = psi_grading(SK)
    ok9 &= gK["solvable"] and gK["verify_violations"] == 0 and len(SK.unsatisfiable_diagonal()) == 0
    d9["koszul32"] = {"n_vars": SK.nvars, "gradable": gK["solvable"], "verify_violations": gK.get("verify_violations"), "scale": gK.get("scale")}
    # toy: rank 1 factorisation (a x + a' y)(b x + b' y) of x^2 + y^2 - 2 psi x y; variables a, a', b, b'
    toy = [({0: Fraction(1), 2: Fraction(1)}, Fraction(0)), ({1: Fraction(1), 3: Fraction(1)}, Fraction(0)),
           ({0: Fraction(1), 3: Fraction(1)}, Fraction(1)), ({1: Fraction(1), 2: Fraction(1)}, Fraction(1))]
    toy_ok = _solve_sparse(toy, 4)[0]
    ok9 &= not toy_ok
    d9["toy_x2_y2_2psixy_gradable"] = toy_ok
    check("K9_positive_controls", ok9, d9)

    # ------------------------------------------------------------------ K10
    d10 = {}
    ok10 = True
    U = (0, 1)
    S = systems[U]
    g = grad[U]
    nu_bad = list(g["nu"])
    t_a = S.vidx[("A", 0, 16, K32.xset(U))]
    nu_bad[t_a] += 1
    v1 = verify_grading(S, nu_bad, 1)
    nu_zero = [0] * S.nvars
    v2 = verify_grading(S, nu_zero, 1)
    ok10 &= v1 > 0 and v2 > 0
    d10["corrupted_grading_violations"] = v1
    d10["zero_grading_violations"] = v2
    p = 61
    R = Fp(p)
    psin = R.conv(PSI)
    F = dwork_F(R, PSI)
    A, B = K32.tensor_solution(U, p, psin, sym)
    Abad = [row[:] for row in A]
    Abad[3][5] = {m: (c * 2) % p for m, c in A[3][5].items()} if A[3][5] else {K32.mono(0, 3): 1}
    f1 = not check_mf(R, Abad, B, F)[0]
    try:
        f2 = S.residuals(S.values_from_matrices(Abad, B, p), p, psin) > 0
    except ValueError:
        f2 = True
    vals = S.values_from_matrices(A, B, p)
    f3 = S.residuals(vals, p, (psin + 1) % p) > 0
    f4 = S.residuals(apply_grading(vals, g["nu"], 1, 3, p), p, psin) > 0
    Aout = [row[:] for row in A]
    Aout[0][16] = {K32.mono(0, 2): 1}
    try:
        S.values_from_matrices(Aout, B, p)
        f5 = False
    except ValueError:
        f5 = True
    # a wrong Kummer block (one fourth root flipped) cannot be completed
    alpha = K32.kummer_alpha(p)
    S3 = systems[(0, 1, 2)]
    known = {S3.vidx[("A", i, j, K32.mono(sym[i][j], 3))]: alpha[(i, j)] for (i, j) in cells}
    c0 = cells[7]
    known[S3.vidx[("A", c0[0], c0[1], K32.mono(sym[c0[0]][c0[1]], 3))]] = (alpha[c0] * 2) % p
    for i in range(16):
        known[S3.vidx[("A", i, 16 + i, K32.xset((0, 1, 2)))]] = 1
        known[S3.vidx[("A", 16 + i, i, K32.xset((3, 4, 5)))]] = 1
    f6 = propagate(S3, known, p, psin)["status"] == "contradiction"
    ok10 &= f1 and f2 and f3 and f4 and f5 and f6
    d10.update({"corrupted_solution_rejected_by_check_mf": f1, "corrupted_solution_rejected_by_system": f2, "wrong_psi_rejected": f3,
                "graded_rescaling_without_moving_psi_rejected": f4, "entry_outside_isotypic_component_rejected": f5,
                "corrupted_kummer_block_has_no_completion": f6})
    check("K10_planted_faults", ok10, d10)

    rec["theorem"] = ("Every rank-32 G_D-equivariant extension of the Kummer biplane has one of the 62 constant type configurations "
                      "T = U, T' = U^c; each of them carries an integer psi-grading, so every factorisation on these types moves in "
                      "an algebraic psi-family, fails the rigidity gate and has lam_psi = 0.  No rank-32 Kummer extension carries "
                      "the Guillera class at psi = 5/3.")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_kummer32_ext.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
