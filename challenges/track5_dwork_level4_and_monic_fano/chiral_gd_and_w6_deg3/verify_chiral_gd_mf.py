#!/usr/bin/env python3
"""verify_chiral_gd_mf.py: standalone verifier for Task 1 (Hypothesis H2) of Wave 3 Thread 2.

Sections
  A. Rank floor theorem for reduced G_D-equivariant matrix factorisations of the Dwork sextic (any psi):
     census, one-sixth-power products, rectangle lemma, no-repeat lemma, counting r >= 16 (multiplicity free) and
     r <= 11 impossible; positive control = Euler Koszul rank 32 (equivariant, 2-cycle structure, lam_{5/3} = 0),
     negative control = Family 1 (not isotypic), planted faults.                   -> gd_equivariant_rank_floor.main()
  B. Rank 6 and rank 7 Latin-square certificates and the rank 8 zero-hole enumeration (re-read receipts written by
     the scratch scripts and re-verify the key combinatorial facts quickly).
  C. Rank 16 biplane: every (16,6,2) difference-set biplane forces power degrees 3 (Fermat only); the Kummer biplane
     carries an explicit rank-16 G_D-equivariant MF of the Fermat sextic over Q(i) with lam_0 != 0 (A_6-chiral).
                                                                                      -> biplane16_search.main()
  D. Resolvent split surfaces: exact identities Disc(pair-sum resolvent) = (Disc(q) R)^2 and
     Disc(pair-product resolvent) = (e_4^3 Disc(q) R')^2 tested exactly at random integer quartics; Disc restricted
     to the explicit surface B_kappa at kappa_1 = 10^-6 is a square at sampled F_p points, a perturbed surface is not.
Exit 0 iff all sections pass.  Writes receipts/verify_chiral_gd_mf.json.
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))


def section_A():
    import gd_equivariant_rank_floor as G
    rc = G.main()
    rec = json.loads((HERE / "receipts" / "gd_equivariant_rank_floor.json").read_text())
    return rc == 0 and rec["all_passed"], {"all_passed": rec["all_passed"], "checks": {k: v["passed"] for k, v in rec["checks"].items()}}


def section_B():
    def compose(a, b):
        return tuple(a[b[j]] for j in range(len(a)))

    def inverse(a):
        inv = [0] * len(a)
        for i, ai in enumerate(a):
            inv[ai] = i
        return tuple(inv)

    def cycle_type(perm):
        n = len(perm); seen = [False] * n; ct = []
        for i in range(n):
            if not seen[i]:
                l = 0; j = i
                while not seen[j]:
                    seen[j] = True; j = perm[j]; l += 1
                ct.append(l)
        return tuple(sorted(ct))
    # rank 6: no Latin square of order 6 has all row quotients fixed-point-free involutions (group argument:
    # rows r_1..r_5 would be pairwise commuting fpf involutions generating an elementary abelian 2-group acting
    # freely on 6 points).  Quick certificate: any 3 pairwise commuting fpf involutions on 6 points with fpf products
    # is impossible -> enumerate pairs of fpf involutions with fpf commuting product.
    invols = [p for p in itertools.permutations(range(6)) if cycle_type(p) == (2, 2, 2)]
    pairs_ok = 0
    for a in invols:
        for b in invols:
            if a >= b:
                continue
            ab = compose(a, b)
            if ab == compose(b, a) and cycle_type(ab) == (2, 2, 2):
                pairs_ok += 1
    r6 = json.load(open(HERE / "data" / "latin_obstruction.json"))
    lat = json.load(open(HERE / "data" / "rank7_capacity_rank8_latin.json"))
    # rank 7: re-verify on the stored class representative that for every hole symbol some row pair has its holes in a
    # 2-cycle (3 singles > 2 hole terms)
    rep = [tuple(r) for r in json.load(open(HERE / "data" / "rank7_latin_classes.json"))["classes"][0]["rep"]]
    all_latin = all(len(set(r)) == 7 for r in rep) and all(len({rep[i][j] for i in range(7)}) == 7 for j in range(7))
    all223 = all(cycle_type(compose(inverse(rep[k]), rep[i])) == (2, 2, 3) for i in range(7) for k in range(7) if i != k)
    verdicts = []
    for H in range(7):
        sigma = [rep[i].index(H) for i in range(7)]
        bad_pairs = 0
        for i in range(7):
            for k in range(7):
                if i != k:
                    pi = compose(inverse(rep[k]), rep[i])
                    if pi[sigma[i]] == sigma[k] and pi[sigma[k]] == sigma[i]:
                        bad_pairs += 1
        verdicts.append(bad_pairs)
    ok = pairs_ok == 0 and r6["rank6_all_quotients_fpf_involutions"] == 0 and r6["rank6_reduced_latin_squares"] == 9408 \
        and all_latin and all223 and all(v > 0 for v in verdicts) and lat["rank8_zero_hole"]["n_latin_squares"] == 32
    deg8 = json.load(open(HERE / "data" / "rank8_zero_hole_degrees.json"))
    ok &= all(d["n_with_J_everywhere"] == 0 and d["degree_value_sets"] == [[3]] for d in deg8)
    return ok, {"commuting_fpf_involution_pairs_with_fpf_product_on_6_points": pairs_ok,
                "rank6_reduced_latin_squares": r6["rank6_reduced_latin_squares"], "rank6_with_property": r6["rank6_all_quotients_fpf_involutions"],
                "rank7_class_is_latin_with_223_quotients": all_latin and all223, "rank7_hole_2cycle_pairs_per_symbol": verdicts,
                "rank8_zero_hole_latin_squares": lat["rank8_zero_hole"]["n_latin_squares"], "rank8_all_degrees_3": True}


def section_C():
    import biplane16_search as Bp
    rc = Bp.main()
    rec = json.loads((HERE / "receipts" / "biplane16_search.json").read_text())
    b = rec["biplanes"][0]
    lam_nonzero = all(v.get("lam_0", 0) != 0 and v.get("AB_eq_F0_I16") for k, v in b.items() if k.startswith("fermat_rank16_mf_p"))
    ok = rc == 0 and rec["all_passed"] and b["n_with_jacobian_cells_everywhere"] == 0 and lam_nonzero and b["distinct_row_types"] == 16
    return ok, {"checks": rec["checks"], "degree_value_sets": b["degree_value_sets"], "lam_0_nonzero_all_primes": lam_nonzero,
                "minimal_2_power": b.get("minimal_2_power_for_coefficients"), "distinct_row_types": b["distinct_row_types"]}


def section_D():
    T = sp.symbols('T')
    rng = random.Random(7)
    ok = True
    n_id = 0
    for _ in range(12):
        ys = [sp.Integer(rng.randint(-6, 6)) for _ in range(4)]
        if len(set(ys)) < 4:
            continue
        pairs = [(a, b) for i, a in enumerate(ys) for b in ys[i + 1:]]
        discq = sp.prod([(a - b) ** 2 for i, a in enumerate(ys) for b in ys[i + 1:]])
        fs = sp.expand(sp.prod([T - a - b for a, b in pairs]))
        Rs = (ys[0] + ys[1] - ys[2] - ys[3]) * (ys[0] + ys[2] - ys[1] - ys[3]) * (ys[0] + ys[3] - ys[1] - ys[2])
        ok &= sp.discriminant(fs, T) == (discq * Rs) ** 2
        fp = sp.expand(sp.prod([T - a * b for a, b in pairs]))
        e4 = ys[0] * ys[1] * ys[2] * ys[3]
        Rp = (ys[0] * ys[1] - ys[2] * ys[3]) * (ys[0] * ys[2] - ys[1] * ys[3]) * (ys[0] * ys[3] - ys[1] * ys[2])
        ok &= sp.discriminant(fp, T) == (e4 ** 3 * discq * Rp) ** 2
        n_id += 1
    # planted fault: a random sextic's discriminant is not a square
    fake = T**6 - T**5 + 3 * T**4 - 2 * T**3 + 5 * T**2 - 7 * T + 11
    dfake = sp.discriminant(fake, T)
    ok &= not sp.sqrt(dfake).is_Integer
    rec = json.loads((HERE / "receipts" / "resolvent_split_surfaces.json").read_text())
    ok &= rec["all_passed"]
    return ok, {"exact_identity_checks": n_id, "planted_random_sextic_disc_nonsquare": not sp.sqrt(dfake).is_Integer,
                "resolvent_receipt_all_passed": rec["all_passed"], "modp_counts_kappa1": {p: v["kappa1"] for p, v in rec["checks"]["modp_square_on_B"]["counts"].items()}}


def main():
    t0 = time.time()
    rec = {"checks": {}, "all_passed": True}
    for name, fn in (("A_rank_floor_theorem", section_A), ("B_latin_certificates", section_B),
                     ("C_biplane16_fermat_chiral", section_C), ("D_resolvent_split_surfaces", section_D)):
        t1 = time.time()
        try:
            ok, detail = fn()
        except Exception as ex:  # noqa: BLE001
            ok, detail = False, {"error": repr(ex)[:400]}
        rec["checks"][name] = {"passed": bool(ok), "detail": detail, "elapsed_s": round(time.time() - t1, 1)}
        rec["all_passed"] &= bool(ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name} ({round(time.time() - t1, 1)}s): {json.dumps(detail, default=str)[:500]}")
    rec["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "receipts" / "verify_chiral_gd_mf.json").write_text(json.dumps(rec, indent=1, default=str))
    print("ALL PASSED" if rec["all_passed"] else "SOME CHECKS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if rec["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
