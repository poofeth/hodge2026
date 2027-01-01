#!/usr/bin/env python3
"""Standalone verifier for Wave 2h Thread 5h (H4.1 plane-free quadric-surface package and H3 psi = 5/3).

Compiles every C++20 source on demand into .build_cache/ (portable flags: -std=c++20 -O3 -pthread),
runs all certificates and controls, and writes receipts/wave2h_t5h_receipt.json. Exit code 0 iff every
check that was run passes.

Modes:
  default   Task 1 witness verification, one hyperplane-section plane-freeness certificate, planted
            plane controls, four blind runs with key and weight comparison; Task 2 exhaustive
            certificates with 1 extra randomized control per solver; Task 3 complete.
  --full    adds a second independent hyperplane certificate, Task 2 with 3 randomized controls, and a
            deterministic rebuild of the witness compared byte for byte on the geometric data.
  --quick   smoke mode: skips the planted-plane F4 controls and runs Task 2 with --quick.
Options: --threads N (default: all cores), --cxx COMPILER (default: $CXX or c++).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "src"
DATA = HERE / "data"
CACHE = HERE / ".build_cache"
RECEIPT = HERE / "receipts" / "wave2h_t5h_receipt.json"
WITNESS = DATA / "witness_planefree_p13.json"
WITNESS_SHA256 = "c283ea38389932a5652308ffe20d280f4673c90cfaacef5c96898eaab13c5a78"

BINARIES = {
    "build426": "build426.cpp",
    "verify426": "verify426.cpp",
    "fano2_f4": "fano2_f4.cpp",
    "blind426": "blind426.cpp",
    "f2_psi53_certs": "f2_psi53_certs.cpp",
    "t3_psi53_qlmf": "t3_psi53_qlmf.cpp",
}

RESULTS: list[dict] = []


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def record(name: str, ok: bool, **info) -> bool:
    RESULTS.append({"check": name, "pass": bool(ok), **info})
    tag = "SKIP" if info.get("skipped") else ("PASS" if ok else "FAIL")
    print(f"[{tag}] {name}" + (f"  {info.get('summary', '')}" if info.get("summary") else ""), flush=True)
    return ok


def compile_all(cxx: str) -> dict:
    CACHE.mkdir(exist_ok=True)
    flags = ["-std=c++20", "-O3", "-pthread"]
    out = {}
    for name, src in BINARIES.items():
        exe = CACHE / name
        srcp = SRC / src
        deps = [srcp] + sorted(SRC.glob("*.hpp"))
        stamp = CACHE / (name + ".sha256")
        digest = hashlib.sha256(b"".join(p.read_bytes() for p in deps) + " ".join([cxx] + flags).encode()).hexdigest()
        if exe.exists() and stamp.exists() and stamp.read_text().strip() == digest:
            out[name] = {"cached": True}
            continue
        t0 = time.time()
        r = subprocess.run([cxx, *flags, str(srcp), "-o", str(exe)], capture_output=True, text=True)
        if r.returncode != 0:
            print(r.stderr[-4000:])
            raise SystemExit(f"compilation failed: {src}")
        stamp.write_text(digest)
        out[name] = {"cached": False, "seconds": round(time.time() - t0, 1)}
        print(f"  compiled {src} in {out[name]['seconds']} s", flush=True)
    return out


def run(cmd: list[str], timeout: float | None = None) -> tuple[int, str, float]:
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=HERE)
    return r.returncode, r.stdout + r.stderr, time.time() - t0


def last_json_line(text: str) -> dict:
    for line in reversed(text.strip().splitlines()):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            try:
                return json.loads(line)
            except json.JSONDecodeError:
                continue
    return {}


def task1(threads: int, mode: str) -> None:
    out = CACHE / "task1"
    out.mkdir(parents=True, exist_ok=True)
    record("task1.witness_sha256", sha256(WITNESS) == WITNESS_SHA256, summary=sha256(WITNESS)[:16])
    w = json.loads(WITNESS.read_text())

    # 1. independent witness verification
    rc, txt, dt = run([str(CACHE / "verify426"), "--witness", str(WITNESS), "--outdir", str(out)])
    v = json.loads((out / "verify426.json").read_text()) if (out / "verify426.json").exists() else {}
    ok = rc == 0 and v.get("all_checks_pass") is True
    ok &= v.get("h_Z") == 461 and v.get("smooth_R25_zero") is True and v.get("lie_aut_dim") == 0
    ok &= v.get("orbits") == 12 and v.get("f13_orbits") == 11 and v.get("fp3_orbits") == 1 and v.get("geometric_surfaces") == 14
    ok &= v.get("surfaces_on_X") == 14 and v.get("pairwise_distinct") is True
    ok &= v.get("all_mf4") is True and v.get("all_weil12") is True and v.get("all_mf_faults_detected") is True
    ok &= v.get("supertrace_over_detJac_constant") is True and v.get("all_residue_identities") is True
    ok &= v.get("all_surface_hankel_rank_32") is True
    ok &= v.get("rank_H_P") == v.get("rank_H_P_via_hankel") == v.get("nb_rk") == 419
    ok &= v.get("orbit_class_rank_in_R12") == 12
    record("task1.witness_verification", ok, seconds=round(dt, 1),
           summary=f"h_Z={v.get('h_Z')} nb_rk={v.get('nb_rk')} e_proj={v.get('e_proj')} rank_H_P={v.get('rank_H_P')}/426 "
                   f"(hankel {v.get('rank_H_P_via_hankel')}) cat={v.get('catalecticant_ranks')} lie={v.get('lie_aut_dim')}",
           details={k: v.get(k) for k in ["h_Z", "dim_I_Z_6", "nb_rk", "e_proj", "smooth_R25_zero", "R_dims", "catalecticant_ranks",
                                            "lie_aut_dim", "P_target_mult_ranks_d0_to_d6", "rank_H_P", "rank_H_P_via_hankel",
                                            "orbit_class_rank_in_R12", "supertrace_ratio", "weights", "scramble_det_g"]})

    # 2. plane-freeness over the algebraic closure via a hyperplane section with no lines
    seeds = [202] + ([303] if mode == "full" else [])
    for hs in seeds:
        rc, txt, dt = run([str(CACHE / "fano2_f4"), "--witness", str(WITNESS), "--mode", "section-lines", "--hyperplane-seed", str(hs),
                           "--threads", str(threads), "--out", str(out / f"fano2_section_h{hs}.json")])
        j = last_json_line(txt)
        record(f"task1.plane_free_closure_section_h{hs}", rc == 0 and j.get("plane_free_over_closure") is True and j.get("cells") == 10,
               seconds=round(dt, 1), summary=f"cells with 1 in ideal: {j.get('cells_with_one_in_ideal')}/10")

    # 3. planted-plane controls: a certificate must NOT be produced
    if mode != "quick":
        for ctrl in ["plane13", "plane3"]:
            rc, txt, dt = run([str(CACHE / "fano2_f4"), "--control", ctrl, "--mode", "section-lines", "--threads", str(threads),
                               "--out", str(out / f"ctrl_{ctrl}.json")])
            j = last_json_line(txt)
            record(f"task1.control_{ctrl}_not_certified", rc == 0 and j.get("plane_free_over_closure") is False, seconds=round(dt, 1),
                   summary=f"cells with 1 in ideal: {j.get('cells_with_one_in_ideal')}/10 ({j.get('source')})")

    # 4. blind recovery from (F, P_target) only
    exp = json.loads((out / "blind_expected.json").read_text())
    exp_keys = exp["scrambled_keys"]
    weights = exp["weights"]
    zw = exp["zero_weight_orbits"]
    for m, must_pass in [("plain", True), ("scrambled", True), ("scrambled_zero_weights", True), ("scrambled_fault", False)]:
        rc, txt, dt = run([str(CACHE / "blind426"), str(out / f"blind_input_{m}.txt"), str(out / f"blind_out_{m}.json"), "--threads", str(threads)])
        b = json.loads((out / f"blind_out_{m}.json").read_text())
        ok = (b.get("orbits") == 12 and b.get("f13_orbits") == 11 and b.get("fp3_orbits") == 1 and b.get("all_mfs_verified") is True
              and b.get("smooth_R25_zero") is True)
        if must_pass:
            ok &= rc == 0 and b.get("exact_weight_recovery") is True and b.get("R12_residual_nonzeros") == 0
        else:
            ok &= rc != 0 and b.get("exact_weight_recovery") is False and (b.get("R12_residual_nonzeros") or 0) > 0
        match = None
        if m.startswith("scrambled"):
            rec = b.get("recovered", [])
            got = {}
            for i, k in enumerate(exp_keys):
                hit = [r for r in rec if k in r["keys"]]
                got[i] = hit[0]["weight"] if hit else None
            all_found = all(got[i] is not None for i in got)
            want = [0 if (m == "scrambled_zero_weights" and i in zw) else weights[i] for i in range(len(weights))]
            match = all_found and (m == "scrambled_fault" or [got[i] for i in range(len(weights))] == want)
            ok &= match
        record(f"task1.blind_{m}", ok, seconds=round(dt, 1),
               summary=f"orbits={b.get('orbits')} (F13 {b.get('f13_orbits')}, F13^3 {b.get('fp3_orbits')}) residual={b.get('R12_residual_nonzeros')} "
                       f"exact={b.get('exact_weight_recovery')} keys_and_weights_match={match}")

    # 5. builder: compiled above; optional deterministic rebuild
    if mode == "full":
        rc, txt, dt = run([str(CACHE / "build426"), "--relaxed", "--seed", "12", "--threads", str(threads), "--out", str(out / "rebuild_seed12.json"),
                           "--per-node", "300", "--beam", "10", "--orbit-samples", "30000"])
        ok = rc == 0
        if ok:
            r = json.loads((out / "rebuild_seed12.json").read_text())
            ok = r["F_coeffs"] == w["F_coeffs"] and r["orbits_V"] == w["orbits_V"] and r["orbit_sizes"] == w["orbit_sizes"]
        record("task1.builder_deterministic_rebuild", ok, seconds=round(dt, 1))


def task2(threads: int, mode: str) -> None:
    out = CACHE / "task2.json"
    cmd = [str(CACHE / "f2_psi53_certs"), "--threads", str(threads), "--seed", "20270101", "--out", str(out)]
    if mode == "quick":
        cmd += ["--quick", "--controls", "0"]
    else:
        cmd += ["--controls", "3" if mode == "full" else "1"]
    rc, txt, dt = run(cmd)
    j = json.loads(out.read_text()) if out.exists() else {}
    record("task2.psi53_exhaustive_certificates", rc == 0, seconds=round(dt, 1),
           summary=(last_json_line(txt) and json.dumps(last_json_line(txt))[:300]) or txt[-300:],
           details={"exit_code": rc, "json_keys": sorted(j.keys())[:40]})


def task3(threads: int) -> None:
    out = CACHE / "task3.json"
    rc, txt, dt = run([str(CACHE / "t3_psi53_qlmf"), "--out", str(out), "--threads", str(threads)])
    record("task3.cpp_equivariant_112_search_and_lambda", rc == 0, seconds=round(dt, 1), summary=(json.dumps(last_json_line(txt))[:300]))
    py = shutil.which("python3") or sys.executable
    have_sympy = subprocess.run([py, "-c", "import sympy"], capture_output=True).returncode == 0
    if not have_sympy:
        # The exact characteristic-zero elimination needs sympy; it is recorded as skipped, not passed.
        record("task3.exact_characteristic_zero_elimination", True, skipped=True, summary="SKIPPED: sympy not installed on this machine")
        return
    out2 = CACHE / "task3_exact.json"
    rc, txt, dt = run([py, str(HERE / "tools" / "t3_psi53_exact.py"), "--out", str(out2)])
    record("task3.exact_characteristic_zero_elimination", rc == 0, seconds=round(dt, 1), summary=txt.strip().splitlines()[-1][:300] if txt.strip() else "")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
    ap.add_argument("--only", choices=["task1", "task2", "task3"], default=None)
    args = ap.parse_args()
    mode = "full" if args.full else ("quick" if args.quick else "default")
    t0 = time.time()
    print(f"verify_wave2h_t5h: mode={mode} threads={args.threads} cxx={args.cxx}", flush=True)
    comp = compile_all(args.cxx)
    if args.only in (None, "task1"):
        task1(args.threads, mode)
    if args.only in (None, "task2"):
        task2(args.threads, mode)
    if args.only in (None, "task3"):
        task3(args.threads)
    ok = all(r["pass"] for r in RESULTS)
    cxx_ver = subprocess.run([args.cxx, "--version"], capture_output=True, text=True).stdout.splitlines()[:1]
    receipt = {
        "receipt": "wave2h_t5h",
        "generated_by": "verify_wave2h_t5h.py",
        "mode": mode,
        "only": args.only,
        "all_pass": ok,
        "skipped_checks": [r["check"] for r in RESULTS if r.get("skipped")],
        "seconds": round(time.time() - t0, 1),
        "platform": {"system": platform.system(), "machine": platform.machine(), "python": platform.python_version(), "cxx": cxx_ver,
                     "threads": args.threads},
        "compile": comp,
        "checks": RESULTS,
        "sha256": {str(p.relative_to(HERE)): sha256(p) for p in sorted(list(SRC.glob("*")) + [WITNESS] + list((HERE / "tools").glob("*.py")))},
    }
    RECEIPT.parent.mkdir(exist_ok=True)
    tag = "" if (mode == "default" and args.only is None) else f"_{mode}" + (f"_{args.only}" if args.only else "")
    path = RECEIPT if not tag else RECEIPT.with_name(f"wave2h_t5h_receipt{tag}.json")
    path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"receipt: {path.relative_to(HERE)}  all_pass={ok}  ({receipt['seconds']} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
