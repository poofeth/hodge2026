#!/usr/bin/env python3
"""verify_all_w3c.py: runs the standalone verifiers and certificates of Wave 3c Thread 2c one after the other and
exits 0 iff every one of them exits 0 with all of its checks passed.  Each script writes its own receipt under
receipts/; this script writes receipts/verify_all_w3c.json with the exit codes, the per-check pass counts, the wall
times and the time each entry was produced.

  verify_kummer32_ext.py        Task 1(a): rank-32 Kummer extensions, psi-grading gate, lam_{5/3}
  gd_koszul_family_grading.py   Task 1(a): psi-grading verdicts for all 210 generalised Koszul configurations
  gd_repeat_rank32_lemma.py     Task 1(b): the repeat lemma (a repeated power symbol forces rank >= 32)
  verify_gd_r19_r20_enum.py     Task 1(b): complete enumeration of the repeat-free configurations at r = 19, 20 (21, 22)
  verify_w6_span6.py            Task 2: the hexahedral W_6 sextics with certified span 6 and 8

Options
  --only=a.py,b.py   rerun only the listed scripts and MERGE their entries into the existing receipt (the other
                     entries keep the results and the time stamps of the run that produced them)
  --quick            forward --quick to verify_w6_span6.py (skips its third prime)
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIERS = [("verify_kummer32_ext.py", "verify_kummer32_ext.json"),
             ("gd_koszul_family_grading.py", "gd_koszul_family_grading.json"),
             ("gd_repeat_rank32_lemma.py", "gd_repeat_rank32_lemma.json"),
             ("verify_gd_r19_r20_enum.py", "verify_gd_r19_r20_enum.json"),
             ("verify_w6_span6.py", "verify_w6_span6.json")]


def run_one(script, receipt):
    t1 = time.time()
    extra = ["--quick"] if ("--quick" in sys.argv and script == "verify_w6_span6.py") else []
    proc = subprocess.run([sys.executable, str(HERE / script)] + extra, capture_output=True, text=True)
    tail = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
    checks = {}
    rpath = HERE / "receipts" / receipt
    if rpath.exists():
        try:
            rec = json.loads(rpath.read_text())
            checks = {k: bool(v.get("passed")) for k, v in rec.get("checks", {}).items() if isinstance(v, dict)}
        except Exception as ex:  # noqa: BLE001
            checks = {"receipt_unreadable": str(ex)[:200]}
    ok = proc.returncode == 0 and bool(checks) and all(v is True for v in checks.values())
    return {"exit_code": proc.returncode, "last_line": tail, "n_checks": len(checks), "n_passed": sum(1 for v in checks.values() if v is True),
            "passed": bool(ok), "elapsed_s": round(time.time() - t1, 1), "finished_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}


def main():
    t0 = time.time()
    only = None
    for a in sys.argv[1:]:
        if a.startswith("--only="):
            only = [x for x in a.split("=", 1)[1].split(",") if x]
    out_path = HERE / "receipts" / "verify_all_w3c.json"
    out = {"verifiers": {}}
    if only is not None:
        known = {s for s, _ in VERIFIERS}
        bad = [x for x in only if x not in known]
        if bad:
            print("unknown script(s):", bad)
            return 2
        if out_path.exists():
            out = json.loads(out_path.read_text())
            out.setdefault("verifiers", {})
    for script, receipt in VERIFIERS:
        if only is not None and script not in only:
            ent = out["verifiers"].get(script)
            if ent is not None:
                ent.setdefault("passed", ent.get("exit_code") == 0 and ent.get("n_checks", 0) > 0 and ent.get("n_passed") == ent.get("n_checks"))
                if "finished_at_utc" not in ent:
                    rp = HERE / "receipts" / receipt
                    if rp.exists():
                        ent["finished_at_utc"] = datetime.fromtimestamp(rp.stat().st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") + " (receipt file time)"
                print(f"[KEPT] {script}: exit {ent['exit_code']}, {ent['n_passed']}/{ent['n_checks']} checks, from the run finished at {ent.get('finished_at_utc')}")
            else:
                print(f"[MISSING] {script}: no entry in the existing receipt")
            continue
        ent = run_one(script, receipt)
        out["verifiers"][script] = ent
        print(f"[{'PASS' if ent['passed'] else 'FAIL'}] {script}: exit {ent['exit_code']}, {ent['n_passed']}/{ent['n_checks']} checks, {ent['elapsed_s']}s: {ent['last_line']}", flush=True)
    out["all_passed"] = all(s in out["verifiers"] and out["verifiers"][s].get("passed") for s, _ in VERIFIERS)
    out["elapsed_s_of_last_invocation"] = round(time.time() - t0, 1)
    out["last_invocation"] = "full" if only is None else "--only=" + ",".join(only)
    (HERE / "receipts").mkdir(exist_ok=True)
    out_path.write_text(json.dumps(out, indent=1))
    print("ALL PASSED" if out["all_passed"] else "SOME VERIFIERS FAILED OR MISSING", f"({out['elapsed_s_of_last_invocation']}s)")
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
