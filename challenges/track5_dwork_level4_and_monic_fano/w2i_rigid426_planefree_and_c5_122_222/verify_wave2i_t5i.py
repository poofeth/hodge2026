#!/usr/bin/env python3
"""Standalone verifier for Wave 2i Thread 5i (rigid 426/426 plane-free quadric-surface sextic, and C_5/D_5-stable
(1,2,2) and (2,2,2) complete intersections on Guillera's sextic X_{5/3}).

Compiles every C++20 source on demand into .build_cache/ (portable flags: -std=c++20 -O3 -pthread), runs the
certificates and controls, writes receipts/wave2i_t5i_receipt.json (suffixes for non-default modes), and exits 0
iff every check that was run passes.

Modes:
  --quick   smoke mode (target < 90 s with a warm .build_cache): witness SHA-256, quick426 (surfaces on X,
            h_Z = 461 with F spanning (I_Z)_6, nb = 426, exact divisions, residue functionals, rank(H_P) = 426 via
            the residue Hankel form), early-phase schedule bookkeeping, Task 2 quick mode.
  default   adds verify426 (smoothness R(F)_25 = 0, Lie(Aut X) = 0, 4x4 Koszul MFs, Kapustin-Li supertrace,
            residue identities, rank(H_P) = 426 through the Jacobian ring and the soc Hankel matrix), one F4
            hyperplane-section certificate of plane-freeness over F_13-bar, both planted-plane controls, four blind
            runs (plain, dense GL_6(F_13) scramble, planted zero weights, planted non-algebraic fault), Task 2
            default mode.
  --full    adds a second independent hyperplane-section certificate, a deterministic resume-rebuild of the last
            builder levels from the saved checkpoint, and Task 2 full mode.
Options: --threads N (default: all cores), --cxx COMPILER (default: $CXX or c++), --only task1|task2.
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
RECEIPT = HERE / "receipts" / "wave2i_t5i_receipt.json"
WITNESS = DATA / "witness_rigid426_planefree_p13.json"
WITNESS_META = DATA / "witness_rigid426_meta.json"
TASK2 = HERE / "task2"

BINARIES = {
    "quick426": ("src/quick426.cpp", ["src"]),
    "explore_early": ("src/explore_early.cpp", ["src"]),
    "build426r": ("src/build426r.cpp", ["src"]),
    "verify426": ("src/verify426.cpp", ["src"]),
    "fano2_f4": ("src/fano2_f4.cpp", ["src"]),
    "blind426": ("src/blind426.cpp", ["src"]),
}
QUICK_BINARIES = ["quick426", "explore_early"]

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


def compile_one(cxx: str, name: str, src: str, incdirs: list[str], out_dir: Path) -> dict:
    flags = ["-std=c++20", "-O3", "-pthread"]
    out_dir.mkdir(parents=True, exist_ok=True)
    exe = out_dir / name
    srcp = HERE / src
    deps = [srcp] + sorted(p for d in incdirs for p in (HERE / d).glob("*.hpp"))
    stamp = out_dir / (name + ".sha256")
    digest = hashlib.sha256(b"".join(p.read_bytes() for p in deps) + " ".join([cxx] + flags).encode()).hexdigest()
    if exe.exists() and stamp.exists() and stamp.read_text().strip() == digest:
        return {"cached": True}
    t0 = time.time()
    cmd = [cxx, *flags] + [f"-I{HERE / d}" for d in incdirs] + [str(srcp), "-o", str(exe)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stderr[-4000:])
        raise SystemExit(f"compilation failed: {src}")
    stamp.write_text(digest)
    info = {"cached": False, "seconds": round(time.time() - t0, 1)}
    print(f"  compiled {src} in {info['seconds']} s", flush=True)
    return info


def compile_all(cxx: str, names: list[str]) -> dict:
    return {n: compile_one(cxx, n, *BINARIES[n], CACHE) for n in names}


def run(cmd: list[str], timeout: float | None = None, cwd: Path = HERE, stdout_only: bool = False) -> tuple[int, str, float]:
    t0 = time.time()
    env = dict(os.environ, PYTHONWARNINGS="ignore")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=cwd, env=env)
    return r.returncode, (r.stdout if stdout_only else r.stdout + r.stderr), time.time() - t0


def last_json_line(text: str) -> dict:
    for line in reversed(text.strip().splitlines()):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            try:
                return json.loads(line)
            except json.JSONDecodeError:
                continue
    return {}


# ------------------------------------------------------------------------------------------------------------
# Task 1
# ------------------------------------------------------------------------------------------------------------
def task1_quick(threads: int) -> None:
    out = CACHE / "task1"
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads(WITNESS_META.read_text())
    record("task1.witness_sha256", sha256(WITNESS) == meta["witness_sha256"], summary=sha256(WITNESS)[:16])
    rc, txt, dt = run([str(CACHE / "quick426"), "--witness", str(WITNESS), "--out", str(out / "quick426.json")])
    q = json.loads((out / "quick426.json").read_text()) if (out / "quick426.json").exists() else {}
    ok = rc == 0 and q.get("all_checks_pass") is True and q.get("surfaces") == 14 and q.get("all_f13_rational") is True
    ok &= q.get("h_Z") == 461 and q.get("F_spans_I_Z_6") is True and q.get("nb_rk") == 426 and q.get("e_proj") == 0
    ok &= q.get("surface_hankel_ranks") == [32] * 14 and q.get("rank_H_P_residue_class") == 426
    record("task1.quick_certificate", ok, seconds=round(dt, 1),
           summary=f"h_Z={q.get('h_Z')} nb={q.get('nb_rk')} e_proj={q.get('e_proj')} rank(H_P)={q.get('rank_H_P_residue_class')}/426",
           details={k: q.get(k) for k in ["h_Z", "nb_rk", "e_proj", "surface_hankel_ranks", "residue_hankel_rank_S6", "rank_H_P_residue_class"]})
    # early-phase bookkeeping (exact values measured on random realizations; seeds fixed)
    expect = {
        "F,F": {"I2": 4},
        "F,F,B12": {"I2": 1, "E": 4},
        "F,F,L1": {"I2": 0, "E": 10},
        "F,L1,B12": {"I2": 3, "E": -2},
        "F,L1,B12,B12": {"I2": 1, "E": 3},
        "F,L1,O12,C123": {"I2": 3, "E": -3},
        "F,L1,B12,P23:1,P14:2": {"I2": 0, "E": 5},
    }
    allok = True
    summ = []
    for sched, want in expect.items():
        rc, txt, dt = run([str(CACHE / "explore_early"), "--schedule", sched, "--trials", "2", "--seed", "11"])
        finals = [l for l in txt.splitlines() if l.strip().startswith("final")]
        got = [f for f in finals if "bad" not in f]
        good = False
        for f in got:
            fields = dict(kv.split("=") for kv in f.split("[")[1].split("]")[0].split() if "=" in kv)
            if all(int(fields[k]) == v for k, v in want.items()):
                good = True
        allok &= good
        summ.append(f"{sched}:{'ok' if good else 'MISMATCH'}")
    record("task1.early_phase_bookkeeping", allok, summary=" ".join(summ))


def task1_default(threads: int, mode: str) -> None:
    out = CACHE / "task1"
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads(WITNESS_META.read_text())
    # 1. independent witness verification (Jacobian ring, MFs, residues, rank(H_P))
    rc, txt, dt = run([str(CACHE / "verify426"), "--witness", str(WITNESS), "--outdir", str(out)])
    v = json.loads((out / "verify426.json").read_text()) if (out / "verify426.json").exists() else {}
    ok = rc == 0 and v.get("all_checks_pass") is True
    ok &= v.get("h_Z") == 461 and v.get("smooth_R25_zero") is True and v.get("lie_aut_dim") == 0
    ok &= v.get("orbits") == 14 and v.get("f13_orbits") == 14 and v.get("fp3_orbits") == 0 and v.get("geometric_surfaces") == 14
    ok &= v.get("surfaces_on_X") == 14 and v.get("pairwise_distinct") is True
    ok &= v.get("all_mf4") is True and v.get("all_mf_faults_detected") is True
    ok &= v.get("supertrace_over_detJac_constant") is True and v.get("all_residue_identities") is True
    ok &= v.get("all_surface_hankel_rank_32") is True
    ok &= v.get("rank_H_P") == v.get("rank_H_P_via_hankel") == v.get("nb_rk") == 426
    ok &= v.get("orbit_class_rank_in_R12") == 14
    record("task1.witness_verification", ok, seconds=round(dt, 1),
           summary=f"h_Z={v.get('h_Z')} nb_rk={v.get('nb_rk')} e_proj={v.get('e_proj')} rank_H_P={v.get('rank_H_P')}/426 "
                   f"(hankel {v.get('rank_H_P_via_hankel')}) R25=0:{v.get('smooth_R25_zero')} cat={v.get('catalecticant_ranks')} lie={v.get('lie_aut_dim')}",
           details={k: v.get(k) for k in ["h_Z", "dim_I_Z_6", "nb_rk", "e_proj", "smooth_R25_zero", "R_dims", "catalecticant_ranks",
                                            "lie_aut_dim", "P_target_mult_ranks_d0_to_d6", "rank_H_P", "rank_H_P_via_hankel",
                                            "orbit_class_rank_in_R12", "supertrace_ratio", "weights", "scramble_det_g"]})
    # 2. plane-freeness over F_13-bar: a hyperplane section with no lines (F4 unit-ideal certificates)
    seeds = meta["certifying_hyperplane_seeds"][: (2 if mode == "full" else 1)]
    for hs in seeds:
        rc, txt, dt = run([str(CACHE / "fano2_f4"), "--witness", str(WITNESS), "--mode", "section-lines", "--hyperplane-seed", str(hs),
                           "--threads", str(threads), "--out", str(out / f"fano2_section_h{hs}.json")])
        j = last_json_line(txt)
        record(f"task1.plane_free_closure_section_h{hs}", rc == 0 and j.get("plane_free_over_closure") is True and j.get("cells") == 10,
               seconds=round(dt, 1), summary=f"cells with 1 in ideal: {j.get('cells_with_one_in_ideal')}/10")
    # 3. planted-plane controls: no certificate may be produced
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
    zw = [z for z in exp["zero_weight_orbits"] if z >= 0]
    for m, must_pass in [("plain", True), ("scrambled", True), ("scrambled_zero_weights", True), ("scrambled_fault", False)]:
        rc, txt, dt = run([str(CACHE / "blind426"), str(out / f"blind_input_{m}.txt"), str(out / f"blind_out_{m}.json"), "--threads", str(threads)])
        b = json.loads((out / f"blind_out_{m}.json").read_text()) if (out / f"blind_out_{m}.json").exists() else {}
        ok = b.get("orbits", 0) >= 14 and b.get("all_mfs_verified") is True and b.get("smooth_R25_zero") is True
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
            extra = [r["weight"] for r in rec if not any(k in r["keys"] for k in exp_keys)]
            match = all_found and (m == "scrambled_fault" or ([got[i] for i in range(len(weights))] == want and all(x == 0 for x in extra)))
            ok &= match
        record(f"task1.blind_{m}", ok, seconds=round(dt, 1),
               summary=f"orbits={b.get('orbits')} (F13 {b.get('f13_orbits')}, F13^3 {b.get('fp3_orbits')}) residual={b.get('R12_residual_nonzeros')} "
                       f"exact={b.get('exact_weight_recovery')} keys_and_weights_match={match}")
    # 5. full mode: deterministic resume-rebuild of the last builder levels from the saved checkpoint
    if mode == "full":
        ck = DATA / meta["checkpoint_file"]
        rc, txt, dt = run([str(CACHE / "build426r"), "--resume", str(ck), *meta["resume_args"], "--threads", str(threads),
                           "--out", str(out / "rebuild.json")])
        ok = rc == 0 and (out / "rebuild.json").exists()
        same = False
        if ok:
            r = json.loads((out / "rebuild.json").read_text())
            w = json.loads((HERE / meta["resume_expected_witness"]).read_text())
            same = r["F_coeffs"] == w["F_coeffs"] and r["orbits_V"] == w["orbits_V"]
            ok = same and r.get("h_Z") == 461 and r.get("nb_rk") == 426 and r.get("e_proj") == 0
        record("task1.builder_resume_rebuild", ok, seconds=round(dt, 1),
               summary=f"resume from {meta['checkpoint_file']} reproduces {meta['resume_expected_witness']}: {same}")


# ------------------------------------------------------------------------------------------------------------
# Task 2 (sub-thread package under task2/)
# ------------------------------------------------------------------------------------------------------------
def task2(threads: int, mode: str, cxx: str) -> None:
    cfg_path = TASK2 / "task2_entry.json"
    if not cfg_path.exists():
        record("task2.package_present", False, summary="task2/task2_entry.json missing")
        return
    cfg = json.loads(cfg_path.read_text())
    comp = {}
    for name, spec in cfg["binaries"].items():
        comp[name] = compile_one(cxx, name, "task2/" + spec["src"], ["task2/" + d for d in spec.get("incdirs", ["src"])], TASK2 / ".build_cache")
    for chk in cfg["checks"][mode]:
        cmd = [x.replace("{threads}", str(min(threads, 6))).replace("{cache}", str(TASK2 / ".build_cache")).replace("{task2}", str(TASK2))
               for x in chk["cmd"]]
        if cmd[0] == "python3":
            cmd[0] = sys.executable
        if chk.get("needs_sympy"):
            cand = chk.get("python")
            py = cand if (cand and Path(cand).exists()) else sys.executable
            if subprocess.run([py, "-c", "import sympy"], capture_output=True).returncode != 0:
                record(chk["name"], True, skipped=True, summary="SKIPPED: sympy not available")
                continue
            cmd[0] = py
        if chk.get("needs_singular") and not shutil.which("Singular"):
            record(chk["name"], True, skipped=True, summary="SKIPPED: Singular not installed")
            continue
        rc, txt, dt = run(cmd, cwd=TASK2, stdout_only=True)
        ok = rc == 0
        js = {}
        if chk.get("json"):
            jp = TASK2 / chk["json"]
            if jp.exists():
                js = json.loads(jp.read_text())
                ok &= js.get("all_checks_pass", True) is True
        record(chk["name"], ok, seconds=round(dt, 1), summary=(json.dumps(last_json_line(txt))[:300] if last_json_line(txt) else txt.strip()[-300:]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
    ap.add_argument("--only", choices=["task1", "task2"], default=None)
    args = ap.parse_args()
    mode = "full" if args.full else ("quick" if args.quick else "default")
    t0 = time.time()
    print(f"verify_wave2i_t5i: mode={mode} threads={args.threads} cxx={args.cxx}", flush=True)
    comp = {}
    if args.only in (None, "task1"):
        comp = compile_all(args.cxx, QUICK_BINARIES if mode == "quick" else list(BINARIES))
        task1_quick(args.threads)
        if mode != "quick":
            task1_default(args.threads, mode)
    if args.only in (None, "task2"):
        task2(args.threads, mode, args.cxx)
    ok = all(r["pass"] for r in RESULTS)
    cxx_ver = subprocess.run([args.cxx, "--version"], capture_output=True, text=True).stdout.splitlines()[:1]
    shas = {}
    hashed = list(SRC.glob("*")) + [WITNESS, WITNESS_META, HERE / "verify_wave2i_t5i.py"]
    hashed += list((DATA / "alt_witnesses").glob("*.json")) + list((DATA / "checkpoints").glob("*.txt"))
    for sub in ["src", "tools"]:
        if (TASK2 / sub).exists():
            hashed += list((TASK2 / sub).glob("*"))
    hashed += [TASK2 / "task2_entry.json"]
    for p in sorted(hashed):
        if p.is_file():
            shas[str(p.relative_to(HERE))] = sha256(p)
    receipt = {
        "receipt": "wave2i_t5i",
        "generated_by": "verify_wave2i_t5i.py",
        "mode": mode,
        "only": args.only,
        "all_pass": ok,
        "skipped_checks": [r["check"] for r in RESULTS if r.get("skipped")],
        "seconds": round(time.time() - t0, 1),
        "platform": {"system": platform.system(), "machine": platform.machine(), "python": platform.python_version(), "cxx": cxx_ver,
                     "threads": args.threads},
        "compile": comp,
        "checks": RESULTS,
        "sha256": shas,
    }
    RECEIPT.parent.mkdir(exist_ok=True)
    tag = "" if (mode == "default" and args.only is None) else f"_{mode}" + (f"_{args.only}" if args.only else "")
    path = RECEIPT if not tag else RECEIPT.with_name(f"wave2i_t5i_receipt{tag}.json")
    path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"receipt: {path.relative_to(HERE)}  all_pass={ok}  ({receipt['seconds']} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
