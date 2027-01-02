#!/usr/bin/env python3
"""run_q3.py: exact characteristic zero blind recovery of three (2,2,2) atoms over Q."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from qq import zfrom_json, zto_json, zmod, zdeg
from hlib import to_json_poly, from_json_poly, rank_mod, row_space, ideal_degree_part
import w3c, score

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def run(tag, nprimes=3):
    inst = json.loads((ROOT/"data"/f"{tag}.json").read_text())
    F = zfrom_json(inst["blind"]["F1"]); P = zfrom_json(inst["blind"]["P_target"])
    solve = inst["meta"]["solve_primes"]; ev = inst["meta"]["eval_primes"]
    t0 = time.time()
    rep = w3c.lift_k_atom(F, P, solve[:nprimes], str(SCRATCH), 3,
                          check_prime=solve[nprimes], tag=tag)
    rep["total_seconds"] = round(time.time()-t0, 1)
    print(f"[{tag}] status {rep['status']} ({rep['total_seconds']}s)", flush=True)
    print(f"  mf_identity_over_Q={rep.get('mf_identity_over_Q')} "
          f"class_identity_over_Q={rep.get('class_identity_over_Q')} "
          f"weights={rep.get('weights_over_Q')} check_prime_agrees={rep.get('check_prime_agrees')}",
          flush=True)
    out = {k: v for k, v in rep.items() if k != "atoms"}
    if rep["status"] == "ok":
        # kernel acceptance at the small evaluation primes, from the rational blocks
        # the exact rational weights are known, so the kernel is asked to accept the weighted
        # sum directly; no modular weight fit takes place anywhere in the lift.
        from fractions import Fraction
        from qlift import kernel_accept_mod
        wq = [Fraction(x) for x in rep["weights_over_Q"]]
        out["kernel"] = {}
        for p in ev:
            wm = [(int(x.numerator) * pow(int(x.denominator), p - 2, p)) % p for x in wq]
            blocks = [(a["A"], a["B"], wm[i]) for i, a in enumerate(rep["atoms"])]
            acc = kernel_accept_mod(F, P, blocks, p, cid=f"{tag}_p{p}")
            out["kernel"][str(p)] = acc
            print(f"  kernel at p={p}: {acc}", flush=True)
        # exact ideal match against the planted nets, over Q
        planted = [[zfrom_json(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
        from qq import rref_frac
        from hlib import monomials
        def key(u):
            mons = monomials(2)
            R, piv = rref_frac([[__import__('fractions').Fraction(f.get(m,0)) for m in mons] for f in u])
            return (tuple(piv), tuple(tuple(r) for r in R if any(r)))
        pk = sorted(key(u) for u in planted)
        rk = sorted(key(a["u"]) for a in rep["atoms"])
        out["ideal_match_over_Q"] = bool(pk == rk)
        print(f"  recovered nets equal the planted nets over Q: {out['ideal_match_over_Q']}",
              flush=True)
    (ROOT/"data"/f"{tag}_w3c_qlift.json").write_text(json.dumps(out, default=str, indent=1))
    return out

for t in sys.argv[1:]:
    run(t)
