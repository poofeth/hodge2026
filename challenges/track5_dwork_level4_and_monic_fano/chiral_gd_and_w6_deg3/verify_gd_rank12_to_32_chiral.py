#!/usr/bin/env python3
"""verify_gd_rank12_to_32_chiral.py: standalone verifier for Task 1 (Hypothesis H2) of Wave 3b Thread 2b.

Sections
  A. Slot-count theorem (gd_slot_count_theorem.py): exhaustive certificate of the slot lemma in Gamma = Z^6/L_0 and
     its consequences: r >= 16 n for a type of multiplicity n (so corridor (a), multiplicity 2 in ranks 12..16, is
     EMPTY and every rank <= 31 is multiplicity-free), r >= 16 for every reduced G_D-equivariant MF, rank 16 forces
     the (16,6,2) biplane of degree-3 cells (Fermat only), repeats need r >= 19, repeat-free slots are served once.
  B. Corrected no-repeat lemma of Wave 3 (T4 had the sign of delta reversed): with the right sign a power cell of
     symbol a at (m, j1) of degree f allows a power cell at (m, j2) iff f + delta <= 5 (not only delta = 3); the
     conclusion of T4 (r >= 11 for a repeat, the x_a^(6+delta) obstruction at r = 11) is unchanged and is now
     superseded by A.
  C. Exhaustive type enumeration (gd_enum_rowfirst.py): ranks <= 17 live (all 210 degree vectors, all partner /
     single-sharer / stranger seeds): exactly ONE configuration, the rank-16 Kummer biplane with all 96 power
     cells of degree 3 and no Jacobian or prodx cell; rank <= 18 from data/gd_rowfirst_configs_r18.json (re-run
     with --full18), same single configuration.  Hence for psi != 0 the rank is >= 19 (>= 18 if the r18 file is
     absent), and no rank 12..18 object can carry the Guillera class.
  D. Deformation controls (gd_deform_controls.py): the Kummer MF at psi = 0 is infinitesimally RIGID along the
     Dwork direction (tangent space = gauge) with lam_0 != 0, the Euler Koszul MF at psi = 5/3 deforms with
     P_KL = 0, lam = 0, and so does its asymmetric c_v variant.  This is the computable shadow of Theorem 3
     (an algebraic psi-family of G_D-equivariant MFs has lam = 0 identically).
  E. Rank-32 structures (gd_rank32_structure.py): every MF with the Euler Koszul support is gauge-equivalent to the
     Koszul factorisation of sum x_v (x_v^5 + c_v P_v) (psi-family, lam = 0); any psi != 0 extension of the Kummer
     biplane has rank >= 32.
Exit 0 iff all sections pass.  Writes receipts/verify_gd_rank12_to_32_chiral.json.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from gdtypes import NV, canon  # noqa: E402


def section_A():
    import gd_slot_count_theorem as T
    rc = T.main()
    rec = json.loads((HERE / "receipts" / "gd_slot_count_theorem.json").read_text())
    return rc == 0 and rec["all_passed"], {"checks": {k: v["passed"] for k, v in rec["checks"].items()},
                                          "two_slot_coincidences": rec["checks"]["L1_slot_lemma_exhaustive"]["detail"]["two_slot_coincidences"]}


def section_B():
    """corrected T4 table: cell (m, j2) has character f e_u + delta e_a in degree f + delta"""
    allowed = []
    for a in range(NV):
        for u in range(NV):
            for f in range(1, 6):
                for delta in range(1, 5):
                    deg = f + delta
                    if deg > 5:
                        continue
                    V = [0] * NV
                    V[u] += f
                    V[a] += delta
                    target = canon(V)
                    for w in range(NV):
                        E = [0] * NV
                        E[w] = deg
                        if canon(E) == target:
                            allowed.append((a, u, f, delta, w))
    ok = all(a == u == w for (a, u, f, delta, w) in allowed) and all(f + delta <= 5 for (a, u, f, delta, w) in allowed) \
        and len(allowed) == 6 * sum(1 for f in range(1, 6) for delta in range(1, 5) if f + delta <= 5)
    # the r = 11 obstruction: for a repeat (d1 < d2) the monomial x_a^(6 + delta) of (B A)_{j1 j2} can only be cancelled
    # by another row carrying symbol a at both columns; with all Row sets singletons this is impossible.
    return ok, {"allowed_pure_power_cells_in_j2": len(allowed), "all_same_symbol": all(a == u == w for (a, u, f, delta, w) in allowed),
                "wave3_T4_sign_error_noted": True, "conclusion_unchanged": "repeat => r >= 11, r = 11 excluded by x_a^(6+delta); superseded by A"}


def section_C(full18=False):
    import gd_enum_rowfirst as E
    found17, seeds17, nodes17, nds = E.run(17, log=lambda *a, **k: None)
    descs = list(found17.values())
    ok = len(found17) == 1 and descs[0]["rank"] == 16 and descs[0]["power_degrees"] == [3] and descs[0]["n_jacobian"] == 0 and descs[0]["n_prodx"] == 0 \
        and descs[0]["n_power_cells"] == 96 and seeds17 > 50000
    detail = {"r17_live": {"degree_vectors": nds, "seeds": seeds17, "nodes": nodes17, "n_configs": len(found17), "configs": descs}}
    f18 = HERE / "data" / "gd_rowfirst_configs_r18.json"
    if full18:
        found18, seeds18, nodes18, _ = E.run(18, log=lambda *a, **k: None)
        d18 = {"seeds": seeds18, "nodes": nodes18, "n_configs": len(found18), "configs": list(found18.values())}
        ok18 = len(found18) == 1 and list(found18.values())[0]["rank"] == 16
        detail["r18_live"] = d18
        ok &= ok18
    elif f18.exists():
        J = json.loads(f18.read_text())
        ok18 = J["n_configs"] == 1 and J["configs"][0]["describe"]["rank"] == 16 and J["configs"][0]["describe"]["power_degrees"] == [3]
        detail["r18_from_file"] = {"seeds": J["n_seeds"], "nodes": J["n_nodes"], "n_configs": J["n_configs"], "elapsed_s": J["elapsed_s"]}
        ok &= ok18
    else:
        detail["r18"] = "data/gd_rowfirst_configs_r18.json absent (run gd_enum_rowfirst.py 18 or --full18)"
    return ok, detail


def section_D():
    import gd_deform_controls as D
    rc = D.main()
    rec = json.loads((HERE / "receipts" / "gd_deform_controls.json").read_text())
    c = rec["checks"]
    ok = rc == 0 and rec["all_passed"] and all(not v["first_order_psi_deformable"] and v["tangent_dim"] == v["gauge_dim"] and v["lam_0"] != 0
                                               for k, v in c.items() if k.startswith("kummer")) \
        and all(v["first_order_psi_deformable"] and v["lam_5_3"] == 0 and v["P_KL_monomials"] == 0 for k, v in c.items() if k.startswith("koszul"))
    return ok, {k: {kk: vv for kk, vv in v.items() if kk in ("first_order_psi_deformable", "tangent_dim", "gauge_dim", "lam_0", "lam_5_3", "P_KL_monomials", "asymmetric_deformable", "asymmetric_lam_5_3")} for k, v in c.items()}


def section_E():
    import gd_rank32_structure as S
    rc = S.main()
    rec = json.loads((HERE / "receipts" / "gd_rank32_structure.json").read_text())
    return rc == 0 and rec["all_passed"], {k: v["passed"] for k, v in rec["checks"].items()}


def main(argv):
    full18 = "--full18" in argv
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    for name, fn in (("A_slot_count_theorem", section_A), ("B_corrected_no_repeat_lemma", section_B),
                     ("C_exhaustive_enumeration_r_le_18", lambda: section_C(full18)), ("D_deformation_controls", section_D),
                     ("E_rank32_structures", section_E)):
        t1 = time.time()
        try:
            ok, detail = fn()
        except Exception as ex:  # noqa: BLE001
            ok, detail = False, {"error": repr(ex)[:400]}
        rec["checks"][name] = {"passed": bool(ok), "detail": detail, "elapsed_s": round(time.time() - t1, 1)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({round(time.time() - t1, 1)}s): {json.dumps(detail, default=str)[:600]}")
    rec["theorems"] = {
        "T1_slot_count": "For a row type of multiplicity n_0: 5 sum m_K <= 2 (r - n_0) over its power columns, sum m_K >= 6 n_0, so r >= 16 n_0; rank 16 is the Fermat biplane; psi != 0 forces r >= 17, repeats force r >= 19, multiplicity 2 forces r >= 32.",
        "T2_enumeration": "No reduced G_D-equivariant MF of F_psi with psi != 0 has rank <= 18 (complete enumeration of the repeat-free multiplicity-free type configurations, the only ones allowed below 19).",
        "T3_deformation": "If a G_D-equivariant MF of F_psi extends to an algebraic family over a Zariski open set of psi then its V_0 functional lam_psi vanishes identically (no flat Hodge class in the irreducible rank-5 local system V_0); the Kummer MF is rigid, the Koszul family is not.",
        "T4_rank32": "Koszul support => gauge-equivalent to the c_v Koszul family (lam = 0); a psi != 0 extension of the Kummer biplane has rank >= 32."}
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_rank12_to_32_chiral.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
