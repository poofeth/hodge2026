#!/usr/bin/env python3
"""ratio.py: contribution to codimension ratios for non complete intersection atoms.

Wave 3c measured, for a Koszul atom Z of profile (d_1, d_2, d_3) on a smooth sextic,

    contribution  =  dim (R / Ann(P(Z)))_6  =  H_Z(6) - sum_i H_Z(d_i) ,
    codimension   =  codim I_{Z,6}  =  H_Z(6) ,

and found the plane best at 19 / 28 = 0.679.  Since a sextic has to contain every atom, the
codimensions of a disjoint family add to at most 461, so 0.679 x 461 = 313 caps any disjoint
complete intersection family.  Two separate questions follow, and this module measures the first.

  Q1  Do atoms whose ideal is not a complete intersection beat 0.679?  Here the contribution is
      measured as rank(H_{P_a}) for the single atom class, taken straight from the fixture's
      hidden class, and the codimension as 462 - dim I_{Z,6} with I_Z the recovered atom ideal.

  Q2  Can the codimension budget be shared?  gen_incid.py answers that one: incidences between
      planes cut the budget without cutting the contribution.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from hlib import (from_json_poly, ideal_degree_part, monomials, pdeg, rank_mod,  # noqa: E402
                  row_space, run_hlab, to_json_poly)

ROOT = HERE.parent


def hessian_rank_of(F_json, P_json, p: int) -> int | None:
    out = run_hlab("hker", p, {"F_monomials": F_json, "P_list": [P_json], "kernel": False})
    if out.get("status") != "OK":
        return None
    return int(out["results"][0]["rank"])


def ci_hilbert(degs: list[int], d: int) -> int:
    """dim (S / (f_1, f_2, f_3))_d for a regular sequence of the given degrees."""
    def n(k):
        return len(monomials(k)) if k >= 0 else 0
    tot = n(d)
    for i in range(3):
        tot -= n(d - degs[i])
    for i in range(3):
        for j in range(i + 1, 3):
            tot += n(d - degs[i] - degs[j])
    tot -= n(d - sum(degs))
    return tot


def measure(tag: str, which: list[dict]) -> list[dict]:
    """which: [{'name':..., 'gens':[json polys], 'P': json poly}] for one fixture."""
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"].get("p", 251)
    F_json = inst["blind"]["F1"]
    if tag == "qquartic_222_222":
        from qq import zmod, zfrom_json, zto_json
        F_json = zto_json(zmod(zfrom_json(F_json), p))
    rows = []
    for item in which:
        gens = [from_json_poly(g) for g in item["gens"]]
        degs = sorted(pdeg(g) for g in gens)
        I6 = row_space(ideal_degree_part(gens, 6, p), p)
        codim = 462 - int(I6.shape[0])
        contrib = hessian_rank_of(F_json, item["P"], p)
        rows.append({"fixture": tag, "atom": item["name"], "generator_degrees": degs,
                     "complete_intersection": len(gens) == 3,
                     "codimension_deg6": codim, "contribution": contrib,
                     "ratio": (round(contrib / codim, 4) if contrib and codim else None)})
        print(f"  [{tag}/{item['name']}] gen degrees {degs}, codim I_Z,6 = {codim}, "
              f"contribution = {contrib}, ratio = {rows[-1]['ratio']}", flush=True)
    return rows


def main() -> int:
    out = []
    # reference: the complete intersection profiles, predicted in closed form by Wave 3c
    ref = []
    for degs in ([1, 1, 1], [1, 1, 2], [1, 2, 2], [2, 2, 2], [2, 2, 3], [3, 3, 3], [2, 2, 4],
                 [1, 1, 3], [1, 1, 4], [1, 1, 5]):
        h6 = ci_hilbert(degs, 6)
        s = sum(ci_hilbert(degs, d) for d in degs)
        ref.append({"profile": degs, "H_Z(6)": h6, "sum_i H_Z(d_i)": s,
                    "predicted_contribution": h6 - s,
                    "ratio": round((h6 - s) / h6, 4) if h6 else None})
    for r in ref:
        print(f"  CI {r['profile']}: H_Z(6) {r['H_Z(6)']}, predicted contribution "
              f"{r['predicted_contribution']}, ratio {r['ratio']}", flush=True)
    out.append({"closed_form_ci_profiles": ref})

    # the non complete intersection atoms that the existing fixtures carry
    jobs = []
    cr = json.loads((ROOT / "data" / "ciplusres_222_223.json").read_text())
    jobs.append(("ciplusres_222_223",
                 [{"name": "rank 7 determinantal residual V(w, det N)",
                   "gens": cr["hidden"]["w"] + [cr["hidden"]["D_mf"]], "P": cr["hidden"]["P2"]},
                  {"name": "Koszul (2,2,2) control", "gens": cr["hidden"]["u"],
                   "P": cr["hidden"]["P1"]}]))
    qq = json.loads((ROOT / "data" / "qquartic_222_222.json").read_text())
    from qq import zmod, zfrom_json, zto_json
    qp = 251
    jobs.append(("qquartic_222_222",
                 [{"name": "rank 6 Eisenbud residual V(w, D), generators (4,4,4,6)",
                   "gens": [zto_json(zmod(zfrom_json(g), qp)) for g in qq["hidden"]["w"]]
                           + [zto_json(zmod(zfrom_json(qq["hidden"]["D"]), qp))],
                   "P": zto_json(zmod(zfrom_json(qq["blind"]["P_target"]), qp))}]))
    r6 = json.loads((ROOT / "data" / "rank6a_223_123.json").read_text())
    jobs.append(("rank6a_223_123",
                 [{"name": "rank 6 determinantal residual V(w, det N)",
                   "gens": r6["hidden"]["w"] + [r6["hidden"]["D_mf"]],
                   "P": r6["blind"]["P_target"]}]))
    for tag, which in jobs:
        print(f"== {tag} ==", flush=True)
        out.append({"measured": measure(tag, which)})
    (ROOT / "data" / "w3d_ratio.json").write_text(json.dumps(out, default=str, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
