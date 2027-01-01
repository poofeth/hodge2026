#!/usr/bin/env python3
"""verify_all_w3f.py: runs the three verifiers of Wave 3f Thread 2f and merges their receipts.

  verify_gd_levels_w3f.py          Task 1: Theorem 18 (level decomposition), the level rule, the closed corridor
                                   below rank 32, five-symbol ranks 17..23, seeded searches, the rank-40
                                   configurations and the new tensor families with their gates (L1..L13)
  verify_gd_nullhomotopy_w3f.py    Task 1: the Kapustin-Li boundary-bulk null-homotopy theorem over F_p with the
                                   lam != 0 control (psi = 0 biplane) and lam = 0 controls (psi = 5/3)
  verify_w6_twoquadric_w3f.py      Task 2: grids on several even quadrics on smooth integer x_5-even sextics,
                                   certified span in R(F)_12^{tau = +1}
and adds the hygiene checks of the brief:
  H1  no em dash or en dash character in any deliverable text file of this directory;
  H2  no IPv4 address, login string or relay host name in any script or JSON file, and the host values and the
      remote workspace path of the workspace manifest (read at run time, if the manifest is reachable) occur
      nowhere in this directory;
  H3  no word of a short list of promotional words in REPORT_W3F.md; the evidence tags [T1]..[T4] are used.
Every verifier has positive controls and planted faults of its own (a planted fault passes when it is detected).

Options: --quick (passes --quick to every verifier; target below 60 s on an idle machine), --only=a.py,b.py,
--threads=N (passed to the enumeration verifier).  Receipts: receipts/verify_all_w3f_<mode>.json for the run, a copy
receipts/<verifier>_<mode>.json of every verifier receipt, and receipts/verify_all_w3f.json, which holds the latest
complete run of each mode.  Exit code 0 iff every verifier exits 0, every merged check passed and the hygiene checks
pass.
"""
from __future__ import annotations

import json
import platform
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIERS = [("verify_gd_levels_w3f.py", "verify_gd_levels_w3f.json"), ("verify_gd_nullhomotopy_w3f.py", "verify_gd_nullhomotopy_w3f.json"),
             ("verify_w6_twoquadric_w3f.py", "verify_w6_twoquadric_w3f.json")]
TEXT_SUFFIXES = {".py", ".md", ".json", ".jsonl", ".cpp", ".h", ".sing", ".log", ".txt", ".sh", ".err", ".out", ""}
SKIP_DIRS = {".git", ".build_cache", "__pycache__"}
SKIP_FILES = {"fable_wave3f.jsonl", "PROMPT.md"}          # session transcript and the brief itself (not deliverables)
PROMO = ["groundbreaking", "revolutionary", "game-changing", "game changer", "paradigm", "synergy", "cutting-edge", "state-of-the-art", "seamless",
         "breakthrough", "unprecedented", "world-class", "next-generation", "holistic", "disruptive", "supercharge", "unlock", "leverage"]


def deliverable_files():
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or any(part in SKIP_DIRS for part in path.relative_to(HERE).parts) or path.name in SKIP_FILES:
            continue
        if path.suffix.lower() in TEXT_SUFFIXES or path.parent.name == "tools":
            yield path


def manifest_values():
    d = HERE
    while d != d.parent:
        m = d / "sniper_journal" / "validation_hardware.json"
        if m.exists():
            try:
                js = json.loads(m.read_text())
                return [str(js[k]) for k in ("ssh_host", "relay_ssh_host", "remote_workspace") if js.get(k)]
            except Exception:  # noqa: BLE001
                return []
        d = d.parent
    return []


def hygiene():
    dash_hits, addr_hits, host_hits = [], [], []
    ipv4 = re.compile(r"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])")
    login = re.compile(r"\b[A-Za-z0-9_-]+@(?:\d{1,3}\.){3}\d{1,3}\b|\bssh\d+\.[a-z0-9.-]+\b")
    hosts = manifest_values()
    n = 0
    for path in deliverable_files():
        try:
            text = path.read_text(errors="replace")
        except Exception:  # noqa: BLE001
            continue
        n += 1
        rel = str(path.relative_to(HERE))
        if "\u2014" in text or "\u2013" in text:
            dash_hits.append(rel)
        if path.suffix.lower() in (".py", ".json", ".cpp", ".sh", ".sing", "") or path.parent.name == "tools":
            for mm in ipv4.findall(text):
                if all(0 <= int(x) <= 255 for x in mm.split(".")) and not mm.startswith(("0.", "1.", "2.", "3.")):      # version-like strings excluded
                    addr_hits.append((rel, mm))
            for mm in login.findall(text):
                addr_hits.append((rel, mm))
        for hname in hosts:
            if hname and hname in text:
                host_hits.append(rel)
    report = HERE / "REPORT_W3F.md"
    rtext = report.read_text() if report.exists() else ""
    promo = [w for w in PROMO if re.search(r"\b" + re.escape(w) + r"\b", rtext, flags=re.I)]
    tags = {t: rtext.count(f"[{t}") for t in ("T1", "T2", "T3", "T4")}
    return {"H1_no_em_or_en_dashes": {"passed": not dash_hits, "detail": {"files_scanned": n, "files_with_dashes": dash_hits[:10]}},
            "H2_no_addresses_or_host_names": {"passed": not addr_hits and not host_hits,
                                              "detail": {"address_like_strings": addr_hits[:10], "files_with_manifest_values": sorted(set(host_hits))[:10], "manifest_reachable": bool(hosts)}},
            "H3_report_plain_prose_and_tags": {"passed": bool(rtext) and not promo and all(v > 0 for v in tags.values()),
                                               "detail": {"report_present": bool(rtext), "promotional_words": promo, "tag_counts": tags}}}


def main(argv):
    t0 = time.time()
    quick = "--quick" in argv
    only = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--only=")), None)
    passthrough = [a for a in argv if a.startswith("--threads=")]
    merged, ok = {}, True
    summary = {}
    for script, receipt in VERIFIERS:
        if only and script not in only:
            prev = HERE / "receipts" / receipt
            if prev.exists():
                r = json.loads(prev.read_text())
                summary[script] = {"reused_receipt": True, "all_passed": r.get("all_passed"), "n_checks": len(r.get("checks", {})), "mode": r.get("mode"), "elapsed_s": r.get("elapsed_s")}
                for k, v in r.get("checks", {}).items():
                    merged[f"{script}:{k}"] = bool(v.get("passed"))
                ok = ok and bool(r.get("all_passed"))
            else:
                summary[script] = {"reused_receipt": False, "all_passed": False, "note": "no receipt"}
                ok = False
            continue
        t1 = time.time()
        if not (HERE / script).exists():
            summary[script] = {"exit_code": None, "all_passed": False, "note": "verifier missing"}
            ok = False
            print(f"=== {script}: MISSING", flush=True)
            continue
        args = [sys.executable, str(HERE / script)] + (["--quick"] if quick else []) + (passthrough if script == "verify_gd_levels_w3f.py" else [])
        print(f"=== {script} {' '.join(args[2:])}", flush=True)
        proc = subprocess.run(args, cwd=str(HERE))
        rp = HERE / "receipts" / receipt
        r = json.loads(rp.read_text()) if rp.exists() else {}
        fresh = rp.exists() and rp.stat().st_mtime >= t1 - 1
        good = proc.returncode == 0 and bool(r.get("all_passed")) and fresh
        summary[script] = {"exit_code": proc.returncode, "all_passed": bool(r.get("all_passed")), "receipt_fresh": bool(fresh), "n_checks": len(r.get("checks", {})),
                           "mode": r.get("mode", "quick" if quick else "full"), "elapsed_s": round(time.time() - t1, 1)}
        for k, v in r.get("checks", {}).items():
            merged[f"{script}:{k}"] = bool(v.get("passed"))
        if rp.exists() and fresh:                       # keep one copy per mode
            (HERE / "receipts" / f"{rp.stem}_{'quick' if quick else 'full'}.json").write_text(rp.read_text())
        ok = ok and good
    hyg = hygiene()
    for k, v in hyg.items():
        merged[f"hygiene:{k}"] = bool(v["passed"])
        print(f"[{'PASS' if v['passed'] else 'FAIL'}] {k}: {json.dumps(v['detail'])[:500]}")
        ok = ok and v["passed"]
    ok = ok and all(merged.values())
    rec = {"verifiers": summary, "hygiene": hyg, "checks": merged, "n_checks": len(merged), "n_passed": sum(1 for v in merged.values() if v),
           "platform": f"{platform.system()} {platform.machine()}, python {platform.python_version()}",
           "all_passed": bool(ok), "mode": "quick" if quick else "full", "elapsed_s": round(time.time() - t0, 1)}
    (HERE / "receipts").mkdir(exist_ok=True)
    if not only:
        (HERE / "receipts" / f"verify_all_w3f_{rec['mode']}.json").write_text(json.dumps(rec, indent=1))
    # the main receipt holds the latest complete run of each mode
    runs = {}
    for mode in ("quick", "full"):
        pth = HERE / "receipts" / f"verify_all_w3f_{mode}.json"
        runs[mode] = json.loads(pth.read_text()) if pth.exists() else None
    present = [r for r in runs.values() if r]
    main_rec = {"runs": runs, "latest_mode": rec["mode"], "latest_run_partial": bool(only),
                "all_passed": bool(present) and all(r["all_passed"] for r in present) and (bool(ok) if only else True),
                "n_checks": {m: (r["n_checks"] if r else None) for m, r in runs.items()}, "elapsed_s": {m: (r["elapsed_s"] if r else None) for m, r in runs.items()}}
    (HERE / "receipts" / "verify_all_w3f.json").write_text(json.dumps(main_rec, indent=1))
    print(f"{'ALL PASSED' if ok else 'SOME CHECKS FAILED'}: {rec['n_passed']}/{rec['n_checks']} checks, {rec['elapsed_s']}s ({rec['mode']} mode)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
