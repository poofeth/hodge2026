#!/usr/bin/env python3
"""gd_w3h_homotopy.py: the linear Kapustin-Li homotopy gate of Theorem 23 (Wave 3f) on explicit graded
G_D-equivariant factorisations of F_psi at psi = 5/3 over F_61 and F_73 (Wave 3h, Task 1, second item).

THEOREM 23 (Wave 3f, lib/gdnullhom.py).  If Q h + h Q = P id for an odd h (P = x_0 ... x_5), then P ch(A, B) lies in
the Jacobian ideal J(F_psi), and lam_psi = 0: the factorisation is blind.  The equation is LINEAR in h; with h
supported on the monomials of the cells of Q itself (degree shift 0, no character twist) it is an exact linear system
over F_p.  Solvable means blind; not solvable on the chosen support is not a proof of anything (the gate is one
sided), and the rank-16 Kummer biplane at psi = 0 (lam != 0) is the control on which it must fail.

OBJECTS.  The explicit factorisations available with a P cell in every generator are the tensor products
(3-cycle in x_0, x_1) (x) K_4(kd) of lib/gdtensor.py (rank 48; Wave 3e, 3g) with the coefficient -6 psi of P split
between the admissible sources (the cycle, when deformable, and the Koszul variables of degree 1 or 5).  This driver
enumerates the deformable cycles (dx, fy) with small degrees, the Koszul degree vectors kd with a degree-1 or -5
entry, and the splits, keeps the objects whose type configuration has a Jacobian or prodx cell at every generator,
and runs the gate at both primes; it also records the Wave 3c / sliced gate verdict of every configuration met.

  python3 gd_w3h_homotopy.py [--primes=61,73] [--max-objects=N] [--out=data/gd_w3h_homotopy.json] [--quick]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdnullhom as N  # noqa: E402
import gdtensor as T  # noqa: E402
import gdtypes as GT  # noqa: E402
import gdtwolevel as TW  # noqa: E402
import gdmulti as MU  # noqa: E402
import gdgate as GG  # noqa: E402

P6 = {(1, 1, 1, 1, 1, 1): 1}


def candidate_objects(quick=False):
    """(name, dx, fy, kd, split): 3 x 3 cycles with x_0^(dx_i) on the diagonal and x_1^(fy_i) above it (dx and fy
    compositions of 6), Koszul degree vectors kd with a degree-1 or -5 entry, and the splits of -6 psi P over the
    admissible sources (the Koszul variables of degree 1 or 5, and the cycle when it is deformable)"""
    cycles = [((2, 2, 2), (2, 2, 2)), ((1, 2, 3), (1, 2, 3)), ((1, 1, 4), (1, 1, 4)), ((1, 2, 3), (3, 2, 1)), ((1, 1, 4), (4, 1, 1)),
              ((2, 2, 2), (1, 1, 4)), ((1, 4, 1), (1, 1, 4)), ((2, 1, 3), (1, 2, 3))]
    kds = [(1, 3, 3, 3), (5, 3, 3, 3), (1, 1, 3, 3), (1, 2, 3, 4), (1, 3, 3, 5), (1, 1, 1, 3)]
    if quick:
        cycles, kds = cycles[:2], kds[:1]
    objs = []
    for dx, fy in cycles:
        for kd in kds:
            sources = [v for v in range(2, 6) if kd[v - 2] in (1, 5)] + (["cycle"] if T.cycle3_deformable(dx, fy) else [])
            if not sources:
                continue
            splits = [{sources[0]: 1}]
            if len(sources) > 1:
                splits.append({s: 1 for s in sources})
            for sp in splits:
                name = f"C3({''.join(map(str, dx))};{''.join(map(str, fy))})xK4({''.join(map(str, kd))})_split_{'+'.join(map(str, sp))}"
                objs.append((name, dx, fy, kd, sp))
    return objs


def run_object(name, dx, fy, kd, split, p):
    psi = N.psi_mod(5, 3, p)
    A, B, _, _ = N.rank48(p, dx, fy, kd, 5, 3, split)
    F = N.dwork_form(psi, p)
    rows, cols = N.reconstruct_types6(A, B)
    rd, cd = {R: 1 for R in rows}, {K: 1 for K in cols}
    everywhere = GT.has_prodx_everywhere(rd, cd)[0]
    rec = {"object": name, "p": p, "rank": len(A), "is_mf": bool(N.check_mf(A, B, F, p)), "P_cell_in_every_generator": bool(everywhere),
           "degree3_symbols": sorted(TW.degree3_symbols(rows, cols)), "max_mult": MU.max_mult(rows, cols), "n_repeats": len(MU.repeats(rows, cols))}
    if not everywhere:
        return rec
    sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
    t = time.time()
    sol = N.solve_homotopy(A, B, P6, sup0, sup1, p)
    exact = bool(sol["solvable"] and N.check_homotopy(A, B, sol["h0"], sol["h1"], P6, p))
    rec.update({"solvable": bool(sol["solvable"]), "n_unknowns": sol["n_unknowns"], "n_equations": sol["n_equations"], "rank_homogeneous": sol["rank_homogeneous"],
                "rank_augmented": sol["rank_augmented"], "tangent_dim": sol["tangent_dim"], "exact_Qh_plus_hQ_eq_P_id": exact, "s": round(time.time() - t, 1)})
    rec["blind_by_theorem_23"] = bool(sol["solvable"] and exact)
    return rec


def main(argv):
    primes = tuple(int(x) for x in next((a.split("=", 1)[1] for a in argv if a.startswith("--primes=")), "61,73").split(","))
    quick = "--quick" in argv
    maxo = int(next((a.split("=", 1)[1] for a in argv if a.startswith("--max-objects=")), "0"))
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    objs = candidate_objects(quick)
    if maxo:
        objs = objs[:maxo]
    print(f"{len(objs)} candidate objects, primes {primes}", flush=True)
    results, gates = [], {}
    for name, dx, fy, kd, sp in objs:
        for p in primes:
            rec = run_object(name, dx, fy, kd, sp, p)
            results.append(rec)
            print(json.dumps(rec), flush=True)
            if not rec["P_cell_in_every_generator"]:
                break
        # type-level gate of the configuration (independent of p)
        A, B, rows, cols = N.rank48(primes[0], dx, fy, kd, 5, 3, sp)
        g = GG.python_gate(rows, cols)
        gates[name] = g["verdict"]
    # control: the Kummer biplane at psi = 0 is not null-homotopic
    p = primes[0]
    A, B = N.kummer_biplane(p)
    rows, cols = N.reconstruct_types6(A, B)
    sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
    sol = N.solve_homotopy(A, B, P6, sup0, sup1, p)
    control = {"p": p, "solvable": bool(sol["solvable"]), "rank_homogeneous": sol["rank_homogeneous"], "rank_augmented": sol["rank_augmented"], "n_unknowns": sol["n_unknowns"],
               "not_null_homotopic": (not sol["solvable"]) and sol["rank_augmented"] == sol["rank_homogeneous"] + 1}
    # planted fault: a corrupted entry of A makes the stored solution fail the exact check
    name, dx, fy, kd, sp = objs[0]
    A2, B2, _, _ = N.rank48(p, dx, fy, kd, 5, 3, sp)
    rows, cols = N.reconstruct_types6(A2, B2)
    sup0, sup1 = N.twisted_cells(rows, cols, 0, GT.ZERO)
    sol = N.solve_homotopy(A2, B2, P6, sup0, sup1, p)
    i0 = next(i for i in range(len(A2)) if A2[i][0])
    m0 = next(iter(A2[i0][0]))
    A2[i0][0][m0] = (A2[i0][0][m0] + 1) % p
    fault = bool(sol["solvable"] and not N.check_homotopy(A2, B2, sol["h0"], sol["h1"], P6, p))
    tested = [r for r in results if r.get("P_cell_in_every_generator")]
    summary = {"n_objects": len(objs), "n_with_P_cell_everywhere": len({r["object"] for r in tested}), "n_runs": len(tested),
               "all_solvable_and_exact": all(r.get("blind_by_theorem_23") for r in tested), "primes": list(primes),
               "type_gate_verdicts": dict(sorted(((v, sum(1 for x in gates.values() if x == v)) for v in set(gates.values())))),
               "control_biplane_psi0_not_null_homotopic": control["not_null_homotopic"], "fault_corrupted_entry_detected": fault}
    print(json.dumps(summary))
    if out:
        Path(out).write_text(json.dumps({"summary": summary, "results": results, "type_gates": gates, "control": control}, indent=0))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
