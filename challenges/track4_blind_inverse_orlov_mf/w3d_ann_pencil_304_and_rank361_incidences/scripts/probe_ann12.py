#!/usr/bin/env python3
"""probe_ann12.py: measure dim N' = {Q in R_12 : Ann(P)_6 . Q = 0} on the fixtures."""
import json, subprocess, sys, tempfile, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import HLAB
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

def run(tag, max_gens=12, dump=None):
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    p = inst["blind"]["p"]
    payload = {"F_monomials": inst["blind"]["F1"], "P_list": [inst["blind"]["P_target"]],
               "max_gens": max_gens}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh); ip = fh.name
    t0 = time.time()
    args = [str(HLAB), "ann12", str(p), ip] + ([str(dump)] if dump else [])
    proc = subprocess.run(args, capture_output=True, text=True, timeout=7200)
    Path(ip).unlink()
    try:
        out = json.loads(proc.stdout)
    except Exception:
        print(tag, "PARSE FAIL", proc.stdout[:300], proc.stderr[:300]); return None
    if out.get("status") != "OK":
        print(tag, "FAIL", str(out)[:300]); return None
    print(f"[{tag}] hessian_rank {out['hessian_rank']} ann6(R6) {out['ann6_dim_R6']} r12 {out['r12']} "
          f"cond_rank {out['cond_rank']} gens_used {out['gens_used']} "
          f"dim N' = {out['nprime_dim']}  atoms={inst['meta'].get('atoms')}  ({time.time()-t0:.1f}s)", flush=True)
    return out

if __name__ == "__main__":
    for t in sys.argv[1:]:
        run(t, dump=SCRATCH / f"{t}.ann12")
