#!/usr/bin/env python3
"""check_ladder.py: validate the linkage pair bound against every measured Wave 3b fixture."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import from_json_poly
import ladder

ROOT = Path(__file__).resolve().parent.parent
rows = []
for f in sorted((ROOT / "data").glob("*.json")):
    if f.name.endswith("_w3c_report.json"): continue
    inst = json.loads(f.read_text())
    if "hidden" not in inst or "atoms" not in inst.get("hidden", {}): continue
    m = inst.get("meta", {})
    if m.get("kind") != "katom": continue
    p = inst["blind"]["p"]; F = from_json_poly(inst["blind"]["F1"])
    atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
    t0 = time.time()
    b = ladder.pair_bound(F, atoms, p)
    meas = m.get("hessian_rank")
    rows.append((f.stem, m.get("atom_profiles"), meas, b.get("rank_bound"),
                 b.get("sum_of_single_bounds"), [q["single_bound"] for q in b.get("per_atom",[])],
                 round(time.time()-t0,1)))
    print(f"{f.stem:24s} profiles={m.get('atom_profiles')} measured={meas} bound={b.get('rank_bound')} "
          f"sum_singles={b.get('sum_of_single_bounds')} singles={[q['single_bound'] for q in b.get('per_atom',[])]} "
          f"({time.time()-t0:.1f}s)", flush=True)
print()
exact = sum(1 for r in rows if r[2] == r[3]); print(f"bound equals measured on {exact}/{len(rows)}")
