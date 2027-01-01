#!/usr/bin/env python3
"""verify_all_w3d.py: runs the verifiers of Wave 3d Thread 2d and merges their receipts.

  verify_gd_ss_enum.py      Task 1(a): single-sharer rule (C++ vs Python, faults 6/7, rank-48 controls), equivalence
                            with the Wave 3c enumerator, branching heuristics, data files gd_ss_enum_r22..r24(+),
                            live recomputation (RMAX 22 fully, slices at 23, 24);
  verify_gd_mult2_r32.py    Task 1(b): rank-32 configurations with a multiplicity-2 type (complete enumeration rerun,
                            structure cross-check, planted faults, grading gate: no_P_term);
  verify_w6_w3d.py          Task 2: mirror residual class, room of the adapted-hexahedron family, the structurally
                            singular double hexahedron, the weighted-conic incidence system.
Exit 0 iff all pass.  Receipt receipts/verify_all_w3d.json (with the individual receipts merged).
Options: --only=a.py,b.py (rerun a subset and merge into the existing receipt), --quick (passed to verify_w6_w3d.py),
--threads=N (passed to the enumeration verifiers)."""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIERS = [("verify_gd_ss_enum.py", "receipts/verify_gd_ss_enum.json"), ("verify_gd_mult2_r32.py", "receipts/verify_gd_mult2_r32.json"),
             ("verify_w6_w3d.py", "receipts/verify_w6_w3d.json")]


def main():
    only = None
    extra = []
    for a in sys.argv[1:]:
        if a.startswith("--only="):
            only = set(a.split("=", 1)[1].split(","))
        elif a.startswith("--threads=") or a == "--quick":
            extra.append(a)
    out_path = HERE / "receipts" / "verify_all_w3d.json"
    rec = json.loads(out_path.read_text()) if (only and out_path.exists()) else {"verifiers": {}}
    t0 = time.time()
    all_ok = True
    for script, receipt in VERIFIERS:
        if only and script not in only:
            all_ok &= rec["verifiers"].get(script, {}).get("exit_code") == 0
            continue
        args = [sys.executable, str(HERE / script)]
        args += [a for a in extra if a == "--quick" or a.startswith("--threads=")]
        t1 = time.time()
        print(f"=== {script} ===", flush=True)
        proc = subprocess.run(args, cwd=str(HERE))
        rpath = HERE / receipt
        r = json.loads(rpath.read_text()) if rpath.exists() else {}
        rec["verifiers"][script] = {"exit_code": proc.returncode, "elapsed_s": round(time.time() - t1, 1), "n_checks": len(r.get("checks", {})),
                                    "n_passed": sum(1 for c in r.get("checks", {}).values() if c.get("passed")), "receipt": receipt,
                                    "finished_at": time.strftime("%Y-%m-%d %H:%M:%S"), "checks": {k: v.get("passed") for k, v in r.get("checks", {}).items()}}
        all_ok &= proc.returncode == 0
    rec["all_passed"] = bool(all_ok)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    out_path.parent.mkdir(exist_ok=True)
    out_path.write_text(json.dumps(rec, indent=1))
    print("ALL PASSED" if all_ok else "SOME VERIFIERS FAILED", f"({rec['elapsed_s']}s)")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
