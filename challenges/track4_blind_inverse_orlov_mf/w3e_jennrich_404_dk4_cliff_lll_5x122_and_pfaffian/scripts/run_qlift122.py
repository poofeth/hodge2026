#!/usr/bin/env python3
"""run_qlift122.py: blind exact Q recovery on data/qk122_lll.json, with kernel acceptance."""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from qlift import kernel_accept_mod        # noqa: E402
from qlift122 import lift                  # noqa: E402
from qq import zfrom_json, zto_json        # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCR = ROOT / ".build_cache" / "scratch"
SCR.mkdir(parents=True, exist_ok=True)
inst = json.loads((ROOT / "data" / "qk122_lll.json").read_text())
F = zfrom_json(inst["blind"]["F_Z"])
Pt = zfrom_json(inst["blind"]["P_target_Z"])
t0 = time.time()
rep = lift(F, Pt, 5, str(SCR), log=lambda s: print(s, flush=True))
atoms = rep.pop("_atoms", [])
if rep.get("status") == "ok":
    from fractions import Fraction
    w = [Fraction(x) for x in rep["weights_over_Q"]]
    rep["kernel_acceptance"] = {}
    for p in (251, 1009):
        blocks = [(a["A"], a["B"], int(wi.numerator * pow(wi.denominator, p - 2, p)) % p)
                  for a, wi in zip(atoms, w)]
        rep["kernel_acceptance"][str(p)] = kernel_accept_mod(F, Pt, blocks, p, cid=f"qk122_{p}")
    rep["recovered_u"] = [[zto_json(f) for f in a["u"]] for a in atoms]
    hidden_u = [json.dumps(at["u"]) for at in inst["hidden"]["atoms"]]
    got_u = [json.dumps(u) for u in rep["recovered_u"]]
    rep["recovered_nets_equal_planted_as_sets"] = sorted(got_u) == sorted(hidden_u)
    perm = [hidden_u.index(g) if g in hidden_u else -1 for g in got_u]
    rep["permutation_recovered_to_planted"] = perm
    planted = [str(inst["hidden"]["weights"][j]) if j >= 0 else None for j in perm]
    rep["weights_equal_planted"] = rep["weights_over_Q"] == planted
rep["wall_seconds"] = round(time.time() - t0, 1)
print(json.dumps({k: v for k, v in rep.items() if k not in ("recovered_u", "per_prime")},
                 default=str)[:1500], flush=True)
(ROOT / "data" / "qk122_lll_w3e_qlift.json").write_text(json.dumps(rep, default=str, indent=1))
