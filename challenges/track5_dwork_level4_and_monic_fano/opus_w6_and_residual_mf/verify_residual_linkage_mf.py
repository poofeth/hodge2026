#!/usr/bin/env python3
"""verify_residual_linkage_mf.py: Part 2(a) mechanism verifier (config A4 over F_251).

Z_1 = V(u) (type (2,2,2)) and Z_2 = V(u') (type (2,2,3)) are disjoint surfaces on the smooth sextic
X = V(F).  Since I_1 + I_2 is m-primary, F = u^T M u'.  With w = M^T u, D = det M (quintic):
  R1  F = u^T M u' = w . u' and adj(M^T) M^T = D I (exact polynomial identities);
  R2  the Eisenbud matrix factorization built from the length-3 resolution of S/(w, D) is a reduced
      rank-7 MF (entries of degree 1..5, no unit entries: non-Koszul, Betti numbers 1, 4, 6, 3), with
      d1 d2 = 0 and d2 d3 = 0 read off from its blocks;
  R3  the eps-family A(eps) B(eps) = (F + eps D b) I_7: A affine and B quadratic in eps (finite
      differences), A0 B0 = F I, A0 B1 + A1 B0 = D b I, A0 B2 + A1 B1 = 0, A1 B2 = 0 (orders 0..3,
      so second- and third-order lifting hold exactly, in fact to all orders);
  R4  F + D b lies in I_R = (w, D) but not in I_{Z_1} or I_{Z_2};
  R5  the 6 excess directions are D S_1: ker(H_1 + H_2) = (J_1 cap J_2) + D S_1 modulo Jac (240 = 234 + 6);
  R6  stored classes: P_R = P_1 + P_2 in R(F)_12, rank H_{P_R} = 186 on X and on the smooth X_1.
Negative controls: a random sextic direction is not in (w, D); a corrupted MF entry breaks A B = F I;
the off-special coupling 2 H_1 + H_2 has rank 192 != 186.
"""
from __future__ import annotations

import hashlib
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))
from hlib import (check_mf, from_json_poly, ideal_degree_part, intersect_rowspaces, left_kernel, matmul_poly,  # noqa: E402
                  monomials, padd, pclean, pdeg, pmul, pscale, rand_form, rank_mod, read_hdump, row_space, vec_of)
from exp_coupled import solve_rep  # noqa: E402
from residual_mf import adj3, det3  # noqa: E402

RESULTS = []
T0 = time.time()


def check(name, cond, detail=""):
    RESULTS.append({"check": name, "pass": bool(cond), "detail": str(detail)[:400]})
    print(("PASS " if cond else "FAIL ") + name + " | " + str(detail)[:220], flush=True)
    return bool(cond)


def mats(entry):
    return ([[from_json_poly(f) for f in r] for r in entry["A"]], [[from_json_poly(f) for f in r] for r in entry["B"]])


def msub(X, Y, p, cy=1):
    return [[padd(X[i][j], Y[i][j], p, (-cy) % p) for j in range(len(X[0]))] for i in range(len(X))]


def mscale(X, c, p):
    return [[pscale(f, c, p) for f in r] for r in X]


def is_zero(X, p):
    return all(not pclean(f, p) for r in X for f in r)


def is_scalar(X, f, p):
    n = len(X)
    return all(pclean(X[i][j], p) == (pclean(f, p) if i == j else {}) for i in range(n) for j in range(n))


def main():
    p = 251
    cfg = json.loads((HERE / "data" / "coupled_A4_disjoint_222_223_p251.json").read_text())
    res = json.loads((HERE / "data" / "residual_mf_A4_disjoint_222_223_p251.json").read_text())
    cls = json.loads((HERE / "data" / "residual_classes_A4_disjoint_222_223_p251.json").read_text())
    F = from_json_poly(cfg["F"])
    u = [from_json_poly(f) for f in cfg["u1"]]
    up = [from_json_poly(f) for f in cfg["u2"]]
    M = [[from_json_poly(f) for f in r] for r in res["M"]]
    D = from_json_poly(res["D"])
    w = [from_json_poly(f) for f in res["w"]]
    b = from_json_poly(res["b_linear"])
    # R1
    N = [[M[j][i] for j in range(3)] for i in range(3)]
    Fm = {}
    for i in range(3):
        for j in range(3):
            Fm = padd(Fm, pmul(pmul(u[i], M[i][j], p), up[j], p), p)
    wchk = all(pclean(w[j], p) == pclean(sum_poly([pmul(M[i][j], u[i], p) for i in range(3)], p), p) for j in range(3))
    Fw = sum_poly([pmul(w[j], up[j], p) for j in range(3)], p)
    AN = matmul_poly(adj3(N, p), N, p)
    check("R1_bilinear_form_and_adjugate", pclean(Fm, p) == pclean(F, p) and wchk and pclean(Fw, p) == pclean(F, p)
          and pclean(det3(N, p), p) == pclean(D, p) and is_scalar(AN, D, p) and pdeg(D) == 5,
          "F = u^T M u' = w . u', adj(M^T) M^T = D I, deg D = 5")
    # R2
    A0, B0 = mats(res["mf_eps0"])
    ok0 = check_mf(A0, B0, F, p)
    degs = {pdeg(f) for r in A0 + B0 for f in r if pclean(f, p)}
    d1 = [A0[0][0:4]]
    d2 = [row[1:7] for row in B0[0:4]]
    d3 = [row[4:7] for row in A0[1:7]]
    c12 = is_zero(matmul_poly(d1, d2, p), p)
    c23 = is_zero(matmul_poly(d2, d3, p), p)
    gens = [pclean(f, p) for f in d1[0]]
    check("R2_reduced_rank7_nonkoszul_MF", ok0 and len(A0) == 7 and degs <= {1, 2, 3, 4, 5} and c12 and c23
          and gens == [pclean(x, p) for x in w + [D]], f"entry degrees {sorted(degs)}, d1 d2 = 0, d2 d3 = 0, d1 = (w, D)")
    # R3 eps structure
    Ae = {0: A0}
    Be = {0: B0}
    for e in (1, 2, 3):
        Ae[e], Be[e] = mats(res[f"mf_eps{e}"])
    A1 = msub(Ae[1], Ae[0], p)
    affine = is_zero(msub(msub(Ae[2], mscale(Ae[1], 2, p), p), mscale(Ae[0], p - 1, p), p), p) and \
        is_zero(msub(msub(Ae[3], mscale(Ae[1], 3, p), p), mscale(Ae[0], p - 2, p), p), p)
    # B quadratic: third finite difference zero; B(eps) = B0 + eps B1 + eps^2 B2
    d3B = msub(msub(msub(Be[3], mscale(Be[2], 3, p), p), mscale(Be[1], p - 3, p), p), Be[0], p)
    quad = is_zero(d3B, p)
    inv2 = pow(2, p - 2, p)
    B2 = mscale(msub(msub(Be[2], mscale(Be[1], 2, p), p), mscale(Be[0], p - 1, p), p), inv2, p)
    B1 = msub(msub(Be[1], Be[0], p), B2, p)
    Db = pmul(D, b, p)
    o1 = padd_mats(matmul_poly(A0, B1, p), matmul_poly(A1, B0, p), p)
    o2 = padd_mats(matmul_poly(A0, B2, p), matmul_poly(A1, B1, p), p)
    o3 = matmul_poly(A1, B2, p)
    check("R3_eps_family_affine_A_quadratic_B", affine and quad, "finite differences vanish")
    check("R3_order1_A0B1_plus_A1B0_equals_Db", is_scalar(o1, Db, p), "first order")
    check("R3_order2_and_order3_vanish", is_zero(o2, p) and is_zero(o3, p), "A0 B2 + A1 B1 = 0, A1 B2 = 0")
    # R4 membership
    F1 = padd(F, Db, p)
    inR = solve_rep(F1, w + [D], p) is not None
    inZ1 = solve_rep(F1, u, p) is not None
    inZ2 = solve_rep(F1, up, p) is not None
    check("R4_deformed_sextic_contains_R_not_Z1_Z2", inR and not inZ1 and not inZ2 and pclean(F1, p) == pclean(from_json_poly(res["F_eps1"]), p),
          f"in I_R {inR}, in I_Z1 {inZ1}, in I_Z2 {inZ2}")
    # R5 excess directions
    pp, C6, H = read_hdump(str(HERE / "data" / "hdump_A4_disjoint_222_223_p251.bin"))
    to_r6 = lambda S: (S @ C6) % p
    v1 = [from_json_poly(f) for f in cfg["v1"]]
    v2 = [from_json_poly(f) for f in cfg["v2"]]
    J1 = row_space(to_r6(ideal_degree_part(u + v1, 6, p)), p)
    J2 = row_space(to_r6(ideal_degree_part(up + v2, 6, p)), p)
    J12 = intersect_rowspaces(J1, J2, p)
    DS1 = to_r6(np.array([vec_of(pmul(D, {m: 1}, p), 6, p) for m in monomials(1)], dtype=np.int64))
    span = row_space(np.vstack([J12, DS1]), p)
    Kt = left_kernel((H[0] + H[1]) % p, p)
    same = span.shape[0] == Kt.shape[0] and rank_mod(np.vstack([span, Kt]), p) == Kt.shape[0]
    check("R5_excess_directions_are_D_times_S1", same and J12.shape[0] == 234 and Kt.shape[0] == 240, f"dim J12 {J12.shape[0]}, dim ker {Kt.shape[0]}, dim span {span.shape[0]}")
    r2 = rank_mod((2 * H[0] + H[1]) % p, p)
    check("N_off_special_coupling_rank_differs", r2 == 192 and 426 - Kt.shape[0] == 186, f"rank(2 H1 + H2) = {r2}, rank(H1 + H2) = {426 - Kt.shape[0]}")
    # R6 stored classes
    check("R6_stored_classes_and_ranks", cls["P_R_equals_s_times_P1_plus_P2"] == 1 and cls["rank_H_PR_on_X"] == 186
          and cls["rank_H_PR1_on_X1"] == 186 and cls["X1_smooth"] and cls["X1_dims"][25] == 0,
          {k: cls[k] for k in ("P_R_equals_s_times_P1_plus_P2", "rank_H_PR_on_X", "rank_H_PR1_on_X1", "X1_smooth")})
    rp = HERE / "receipts" / "replay_heavy_receipt.json"
    if rp.exists():
        r = json.loads(rp.read_text())
        if "residual_original_kernel" in r:
            rk = r["residual_original_kernel"]
            check("R6_replay_original_kernel_class_and_rank", rk.get("P_R_canonical_equals_P1_plus_P2") is True and rk.get("rank_X1") == 186, rk)
    # negative controls
    G = rand_form(6, p, random.Random(3))
    check("N_random_direction_not_in_I_R", solve_rep(padd(F, G, p), w + [D], p) is None, "F + G not in (w, D)")
    Abad = [row[:] for row in A0]
    Abad[1] = list(Abad[1])
    Abad[1][0] = padd(Abad[1][0], {(1, 0, 0, 0, 0, 0): 1}, p)
    check("N_corrupted_MF_entry_rejected", not check_mf(Abad, B0, F, p), "A B != F I_7")
    passed = sum(x["pass"] for x in RESULTS)
    receipt = {"verifier": "verify_residual_linkage_mf.py", "checks_total": len(RESULTS), "checks_passed": passed,
               "mechanism": "[Z1] + [Z2] = [R] in R(F)_12 with R = V(M^T u, det M) linked to Z1 through V(M^T u) in X; R survives on F + D b",
               "mf_rank": 7, "betti": [1, 4, 6, 3], "excess_dim": 6, "rank_at_special_coupling": 186,
               "data_sha256": {f: hashlib.sha256((HERE / "data" / f).read_bytes()).hexdigest() for f in
                               ("coupled_A4_disjoint_222_223_p251.json", "residual_mf_A4_disjoint_222_223_p251.json", "residual_classes_A4_disjoint_222_223_p251.json")},
               "elapsed_s": round(time.time() - T0, 1), "results": RESULTS}
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "residual_linkage_mf_receipt.json").write_text(json.dumps(receipt, indent=1) + "\n")
    print(f"SUMMARY {passed}/{len(RESULTS)} in {round(time.time() - T0, 1)} s")
    return 0 if passed == len(RESULTS) else 1


def sum_poly(lst, p):
    acc = {}
    for f in lst:
        acc = padd(acc, f, p)
    return acc


def padd_mats(X, Y, p):
    return [[padd(X[i][j], Y[i][j], p) for j in range(len(X[0]))] for i in range(len(X))]


if __name__ == "__main__":
    sys.exit(main())
