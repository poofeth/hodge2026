#!/usr/bin/env python3
"""phase_law.py: dim(K_j R_6) after j generic elements of Ann(P)_6, for every fixture.

The law under test: dim(K_j R_6) <= 426 j - C(j, 2) for any j dimensional K_j in R_6, with
dim N' = 1751 - dim(K R_6).  Measured equality for j <= 4 and saturation at 1751 - k for j = 5
means the count is the whole story on these kernels.
Usage: python3 -B scripts/phase_law.py tag [tag ...]
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from w3e import ann12x   # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCR = ROOT / ".build_cache" / "scratch"
path = ROOT / "data" / "w3e_phase_law.json"
out = json.loads(path.read_text()) if path.exists() else {}
for tag in sys.argv[1:]:
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    b = inst["blind"]
    k = int(inst["meta"].get("planes") or inst["meta"].get("atoms"))
    meta = ann12x(b["F1"], b["P_target"], b["p"], str(SCR / f"{tag}.law.ann12"), max_gens=8,
                  stale_limit=3, dump_limit=0)
    prog = meta.get("rank_progress")
    pred = [min(426 * j - j * (j - 1) // 2, 1751 - k) for j in range(1, len(prog) + 1)]
    out[tag] = {"atoms": k, "hessian_rank": meta.get("hessian_rank"),
                "d_K": 426 - int(meta.get("hessian_rank")), "rank_progress": prog,
                "predicted_min_of_count_and_saturation": pred, "nprime_dim": meta.get("nprime_dim"),
                "equal": prog == pred}
    print(tag, out[tag], flush=True)
    path.write_text(json.dumps(out, indent=1))
