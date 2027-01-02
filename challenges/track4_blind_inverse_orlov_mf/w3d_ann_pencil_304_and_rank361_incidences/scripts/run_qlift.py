#!/usr/bin/env python3
"""run_qlift.py: exact characteristic zero lift of the annihilator pencil on the Z fixtures."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from qq import zfrom_json
from w3d import lift_pencil
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)
PRIMES = [65521, 65519, 65497]
CHECK = 65479

def main(tag, k, gen_degree=2):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    F = zfrom_json(inst["blind"]["F1"]); P = zfrom_json(inst["blind"]["P_target"])
    print(f"== {tag}: exact Q lift of the pencil, k = {k} ==", flush=True)
    t0 = time.time()
    rep = lift_pencil(F, P, PRIMES, str(SCRATCH), k, gen_degree=gen_degree,
                      check_prime=CHECK, tag=f"qp_{tag}")
    rep.pop("atoms", None)
    rep["seconds"] = round(time.time() - t0, 1)
    print(f"  status {rep['status']}", flush=True)
    for key in ("check_prime_agrees", "mf_identity_over_Q", "weights_over_Q",
                "class_identity_over_Q", "seconds"):
        if key in rep: print(f"  {key}: {rep[key]}", flush=True)
    (ROOT / "data" / f"{tag}_w3d_qlift.json").write_text(json.dumps(rep, default=str, indent=1))
    return rep

if __name__ == "__main__":
    args = sys.argv[1:]
    specs = {"q3atom_222x3": 3, "q3atom2_222x3": 3, "qtwoatom_222_222": 2,
             "qtwoatom2_222_222": 2}
    for t in args: main(t, specs.get(t, 3))
