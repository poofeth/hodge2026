#!/usr/bin/env python3
"""run_pencil_w3e.py: blind annihilator-ideal pencil from (F, P_target) alone, then scoring.

The solver sees only inst['blind'] = (p, F1, P_target).  The hidden section is opened only after
the cascade has finished, by w3d.score_against_hidden, which compares degree 6 ideal pieces.
Usage: python3 -B scripts/run_pencil_w3e.py <tag> [<tag> ...]
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import to_json_poly          # noqa: E402
from w3d import score_against_hidden   # noqa: E402
from w3e import solve_pencil           # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT / ".build_cache" / "scratch"
SCRATCH.mkdir(parents=True, exist_ok=True)


def main(tag: str) -> dict:
    inst = json.loads((ROOT / "data" / f"{tag}.json").read_text())
    blind = inst["blind"]
    p = blind["p"]
    t0 = time.time()
    print(f"== {tag}: blind input (p, F, P_target) only ==", flush=True)
    out = solve_pencil(blind["F1"], blind["P_target"], p, str(SCRATCH / f"{tag}.w3e.ann12"),
                       cid=f"w3e_{tag}")
    sc = score_against_hidden(out, inst, p)
    out["recovered_generators"] = [[to_json_poly(g) for g in gl] for gl in out.get("_gens", [])]
    out.pop("_blocks", None)
    out.pop("_gens", None)
    out["score"] = sc
    out["wall_seconds"] = round(time.time() - t0, 1)
    print(f"  status {out['status']} kernel {out.get('kernel')}", flush=True)
    print(f"  score matched {sc.get('matched')} of {sc.get('planted_atoms')}, bijection "
          f"{sc.get('bijection')}, {out['wall_seconds']} s", flush=True)
    (ROOT / "data" / f"{tag}_w3e_pencil.json").write_text(json.dumps(out, default=str, indent=1))
    return out


if __name__ == "__main__":
    for t in sys.argv[1:]:
        main(t)
