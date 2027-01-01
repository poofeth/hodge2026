#!/usr/bin/env python3
"""gd_deform_controls.py: first-order psi-deformation test (lib/gddeform.py) on the two known G_D-equivariant MFs.

  * Kummer rank 16 at psi = 0 (Fermat): expected RIGID along the Dwork direction G = prod x (no equivariant
    first-order deformation), consistent with lam_0 != 0;
  * Euler Koszul rank 32 at psi = 5/3: expected DEFORMABLE (the c_v family), consistent with lam = 0 (P_KL = 0).
Also reports tangent dimensions (including gauge) and the asymmetric Jacobian Koszul family (c_v not all equal)
as a second deformable example with P_KL = 0 and lam = 0, and the exact chain of implications used in the report.
Writes receipts/gd_deform_controls.json.
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from dwork_kl import Fp, check_mf, dwork_F, lam_psi, padd, pscale, pvar  # noqa: E402
from gddeform import first_order_deformation, gauge_dimension, reconstruct_types  # noqa: E402
import gd_equivariant_rank_floor as GF  # noqa: E402
import biplane16_search as BP  # noqa: E402


def kummer_mf(p):
    rec = json.load(open(HERE / "receipts" / "biplane16_search.json"))["biplanes"][0]
    sym = rec["symbols"]
    xs = rec["alpha_exponents_mod_2^s"]
    s = rec["minimal_2_power_for_coefficients"]
    import numpy as np
    N = np.array([[1 if sym[i][j] >= 0 else 0 for j in range(16)] for i in range(16)])
    cells = [(i, j) for i in range(16) for j in range(16) if N[i, j]]
    symd = {(i, j): sym[i][j] for (i, j) in cells}
    x = [xs[i][j] for (i, j) in cells]
    R, A, B, F0, alpha, ok = BP.fermat_mf_over_Fp(N, symd, cells, x, s, p)
    return R, A, B, F0, ok


def asym_koszul(R, psi, cvec):
    """Koszul MF of F = sum x_v (x_v^5 + c_v P_v) with sum c_v = -6 psi"""
    import itertools
    us = [pvar(R, v, 1) for v in range(6)]
    ws = []
    for v in range(6):
        w = pvar(R, v, 5)
        m = [1] * 6
        m[v] = 0
        w = padd(R, w, {tuple(m): R.conv(cvec[v])})
        ws.append(w)
    subsets = [frozenset(s) for k in range(7) for s in itertools.combinations(range(6), k)]
    even = [s for s in subsets if len(s) % 2 == 0]
    odd = [s for s in subsets if len(s) % 2 == 1]
    ie = {s: i for i, s in enumerate(even)}
    io = {s: i for i, s in enumerate(odd)}

    def wedge_sign(v, S):
        return (-1) ** sum(1 for t in S if t < v)

    def dmap(src, dst_index):
        M = [[{} for _ in range(len(src))] for _ in range(len(dst_index))]
        for j, S in enumerate(src):
            for v in range(6):
                if v not in S:
                    T = S | {v}
                    M[dst_index[T]][j] = padd(R, M[dst_index[T]][j], pscale(R, us[v], R.conv(wedge_sign(v, S))))
                else:
                    T = S - {v}
                    M[dst_index[T]][j] = padd(R, M[dst_index[T]][j], pscale(R, ws[v], R.conv(wedge_sign(v, T))))
        return M
    return dmap(odd, ie), dmap(even, io)


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    psi = Fraction(5, 3)
    G = {(1, 1, 1, 1, 1, 1): 1}
    # Kummer at psi = 0
    for p in (13, 61):
        R, A, B, F0, ok = kummer_mf(p)
        Gp = {m: R.conv(c) for m, c in G.items()}
        rows, cols = reconstruct_types(A, B)
        d = first_order_deformation(R, A, B, Gp, rows, cols)
        P = GF.hlab_kl(p, F0, A, B)
        lam = lam_psi(R, P, 0)
        ok_k = ok and (not d["solvable"]) and lam != 0
        rec["checks"][f"kummer16_p{p}"] = {"passed": ok_k, "mf_ok": ok, "first_order_psi_deformable": d["solvable"], "tangent_dim": d["tangent_dim"],
                                           "gauge_dim": gauge_dimension(rows, cols), "n_unknowns": d["n_unknowns"], "lam_0": lam}
        rec["all_passed"] &= ok_k
        print(f"[{'PASS' if ok_k else 'FAIL'}] kummer16 p={p}: {rec['checks'][f'kummer16_p{p}']} ({time.time()-t0:.1f}s)")
    # Koszul at psi = 5/3 (symmetric) and asymmetric
    for p in (13, 31):
        R = Fp(p)
        F = dwork_F(R, psi)
        Gp = {m: R.conv(c) for m, c in G.items()}
        A, B = GF.koszul6_mf(R, psi)
        ok, _ = check_mf(R, A, B, F)
        rows, cols = reconstruct_types(A, B)
        d = first_order_deformation(R, A, B, Gp, rows, cols)
        P = GF.hlab_kl(p, F, A, B)
        lam = lam_psi(R, P, psi)
        cvec = [Fraction(-6) * psi - 5, 1, 1, 1, 1, 1]
        A2, B2 = asym_koszul(R, psi, cvec)
        ok2, _ = check_mf(R, A2, B2, F)
        d2 = first_order_deformation(R, A2, B2, Gp, rows, cols)
        P2 = GF.hlab_kl(p, F, A2, B2)
        lam2 = lam_psi(R, P2, psi)
        okk = ok and d["solvable"] and lam == 0 and len(P) == 0 and ok2 and d2["solvable"] and lam2 == 0 and len(P2) == 0
        rec["checks"][f"koszul32_p{p}"] = {"passed": okk, "mf_ok": ok, "first_order_psi_deformable": d["solvable"], "tangent_dim": d["tangent_dim"],
                                           "gauge_dim": gauge_dimension(rows, cols), "n_unknowns": d["n_unknowns"], "P_KL_monomials": len(P), "lam_5_3": lam,
                                           "asymmetric_mf_ok": ok2, "asymmetric_deformable": d2["solvable"], "asymmetric_tangent_dim": d2["tangent_dim"],
                                           "asymmetric_P_KL_monomials": len(P2), "asymmetric_lam_5_3": lam2}
        rec["all_passed"] &= okk
        print(f"[{'PASS' if okk else 'FAIL'}] koszul32 p={p}: {rec['checks'][f'koszul32_p{p}']} ({time.time()-t0:.1f}s)")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts" / "gd_deform_controls.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
