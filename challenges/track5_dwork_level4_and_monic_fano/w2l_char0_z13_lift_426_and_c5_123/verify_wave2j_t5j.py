#!/usr/bin/env python3
"""Standalone verifier for Wave 2j Thread 5j.

Recomputes every claim of REPORT.md from the sources in src/ and the data in data/, compiling the
portable C++20 programs on demand into .build_cache/ and writing receipts/wave2j_t5j_receipt.json.
Exits 0 if and only if every check in the selected mode passes.

    python3 verify_wave2j_t5j.py --quick     smoke mode, target under 60 s with a warm build cache
    python3 verify_wave2j_t5j.py             default mode
    python3 verify_wave2j_t5j.py --full      adds the plane free certificates and the wide Task 2 runs

Options: --threads N, --cxx PATH, --only task1|task2, --keep-going, --receipt PATH.
No interpreter or compiler path is hardcoded: the C++ compiler comes from --cxx or the CXX
environment variable or the name "c++" on PATH, and any Python helper is run with sys.executable.
"""

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.join(ROOT, ".build_cache")
WITNESS = os.path.join("data", "witness_rigid426_planefree_p13.json")
WITNESS_SHA = "79c2315a7dbc38578fa836caae59264d9a12036c6e27f409eeea9b7c4be285d4"

# tag -> (source, extra header dependencies)
HEADERS_T1 = ["src/zlift.hpp", "src/incdata.hpp", "src/incextract.hpp", "src/select.hpp",
              "src/gauge.hpp", "src/kl_lift.hpp", "src/ff13.hpp"]
HEADERS_SEED = ["src/ff13.hpp", "src/quadsurf.hpp", "src/jacring.hpp", "src/kl426.hpp"]
PROGRAMS = {
    "inc_jac":   ("src/inc_jac.cpp", HEADERS_T1),
    "cech_h0":   ("src/cech_h0.cpp", HEADERS_T1),
    "hensel13":  ("src/hensel13.cpp", HEADERS_T1),
    "quick426":  ("src/quick426.cpp", HEADERS_SEED),
    "verify426": ("src/verify426.cpp", HEADERS_SEED),
    "fano2_f4":  ("src/fano2_f4.cpp", HEADERS_SEED),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def find_cxx(arg):
    for cand in [arg, os.environ.get("CXX"), "c++", "g++", "clang++"]:
        if cand and shutil.which(cand):
            return shutil.which(cand)
    raise SystemExit("no C++ compiler found; pass --cxx")


class Runner:
    def __init__(self, args):
        self.args = args
        self.cxx = find_cxx(args.cxx)
        self.checks = []
        self.builds = []
        os.makedirs(BUILD, exist_ok=True)
        os.makedirs(os.path.join(ROOT, "receipts"), exist_ok=True)

    # ---- building ---------------------------------------------------------------------
    def build(self, tag, src, deps, outdir=BUILD, workdir=ROOT):
        out = os.path.join(outdir, tag)
        srcp = os.path.join(workdir, src)
        newest = os.path.getmtime(srcp)
        for d in deps:
            dp = os.path.join(workdir, d)
            if os.path.exists(dp):
                newest = max(newest, os.path.getmtime(dp))
        if os.path.exists(out) and os.path.getmtime(out) >= newest:
            self.builds.append({"tag": tag, "source": src, "status": "cached"})
            return out
        os.makedirs(outdir, exist_ok=True)
        cmd = [self.cxx, "-std=c++20", "-O3", "-pthread", "-o", out, srcp]
        t0 = time.time()
        p = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
        dt = time.time() - t0
        if p.returncode != 0:
            self.builds.append({"tag": tag, "source": src, "status": "failed",
                                "stderr": p.stderr[-4000:], "seconds": round(dt, 2)})
            raise SystemExit("compilation of %s failed:\n%s" % (src, p.stderr[-4000:]))
        self.builds.append({"tag": tag, "source": src, "status": "built", "seconds": round(dt, 2)})
        return out

    # Build using a command supplied by a sub-package, with the compiler name replaced.
    def build_cmd(self, pkg, b, deps, workdir):
        out = os.path.join(workdir, b["out"])
        newest = os.path.getmtime(os.path.join(workdir, b["src"]))
        for dep in deps:
            dp = os.path.join(workdir, dep)
            if os.path.exists(dp):
                newest = max(newest, os.path.getmtime(dp))
        if os.path.exists(out) and os.path.getmtime(out) >= newest:
            self.builds.append({"tag": "%s/%s" % (pkg, b["tag"]), "source": b["src"], "status": "cached"})
            return out
        os.makedirs(os.path.dirname(out), exist_ok=True)
        cmd = list(b["cmd"])
        if cmd and cmd[0] in ("c++", "g++", "clang++", "cc"):
            cmd[0] = self.cxx
        t0 = time.time()
        p = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
        dt = time.time() - t0
        status = "built" if p.returncode == 0 else "failed"
        rec = {"tag": "%s/%s" % (pkg, b["tag"]), "source": b["src"], "status": status, "seconds": round(dt, 2)}
        if p.returncode != 0:
            rec["stderr"] = p.stderr[-4000:]
            self.builds.append(rec)
            raise SystemExit("compilation of %s failed:\n%s" % (b["src"], p.stderr[-4000:]))
        self.builds.append(rec)
        return out

    # ---- checks -----------------------------------------------------------------------
    def record(self, name, ok, detail, seconds, mode, extra=None):
        rec = {"name": name, "pass": bool(ok), "detail": detail, "seconds": round(seconds, 2), "mode": mode}
        if extra:
            rec.update(extra)
        self.checks.append(rec)
        flag = "pass" if ok else "FAIL"
        print("[%s] %-44s %7.2fs  %s" % (flag, name, seconds, detail), flush=True)
        if not ok and not self.args.keep_going:
            self.finish(abort=True)
        return ok

    def run_cmd(self, cmd, cwd=ROOT, timeout=None):
        t0 = time.time()
        try:
            p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
            return p.returncode, p.stdout, p.stderr, time.time() - t0
        except subprocess.TimeoutExpired:
            return 124, "", "timeout", time.time() - t0

    def json_check(self, name, cmd, jpath, want, mode, timeout=None, cwd=ROOT):
        rc, out, err, dt = self.run_cmd(cmd, cwd=cwd, timeout=timeout)
        if rc != 0:
            return self.record(name, False, "exit %d: %s" % (rc, (err or out)[-300:]), dt, mode)
        try:
            with open(os.path.join(cwd, jpath)) as f:
                js = json.load(f)
        except Exception as ex:                                   # noqa: BLE001
            return self.record(name, False, "unreadable json %s (%s)" % (jpath, ex), dt, mode)
        bad = []
        for k, v in want.items():
            got = js.get(k, "<missing>")
            if got != v:
                bad.append("%s=%r want %r" % (k, got, v))
        detail = "; ".join("%s=%r" % (k, js.get(k)) for k in want) if not bad else "MISMATCH " + "; ".join(bad)
        return self.record(name, not bad, detail, dt, mode, {"json": jpath})

    def finish(self, abort=False):
        total = sum(c["seconds"] for c in self.checks)
        npass = sum(1 for c in self.checks if c["pass"])
        files = {}
        for rel in sorted(set(list(HEADERS_T1) + list(HEADERS_SEED) +
                              [s for s, _ in PROGRAMS.values()] +
                              ["src/t2_indep.cpp", "tools/ratrec.py", "tools/indep_sym_check.py",
                               "notes/task1_notes.md",
                               "verify_wave2j_t5j.py", WITNESS, "data/witness_rigid426_meta.json"])):
            p = os.path.join(ROOT, rel)
            if os.path.exists(p):
                files[rel] = sha256(p)
        for pkg in ("task2_p", "task2_123"):
            d = os.path.join(ROOT, pkg)
            if not os.path.isdir(d):
                continue
            for base, _dirs, fs in os.walk(d):
                if ".build_cache" in base:
                    continue
                for fn in sorted(fs):
                    p = os.path.join(base, fn)
                    rel = os.path.relpath(p, ROOT)
                    if rel.endswith((".cpp", ".hpp", ".inc", ".py", ".json", ".md")):
                        files[rel] = sha256(p)
        receipt = {
            "thread": "w2j_t5j_opus56_char0_z13_hensel_lift_426_planefree_and_p11_3109_psi53",
            "mode": self.args.mode,
            "checks_total": len(self.checks),
            "checks_passed": npass,
            "all_pass": npass == len(self.checks) and len(self.checks) > 0,
            "seconds_total": round(total, 2),
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "platform": {"system": platform.system(), "release": platform.release(),
                         "machine": platform.machine(), "python": platform.python_version(),
                         "cxx": self.cxx, "cpu_count": os.cpu_count(),
                         "load_average": list(os.getloadavg()) if hasattr(os, "getloadavg") else None},
            "threads": self.args.threads,
            "builds": self.builds,
            "checks": self.checks,
            "sha256": files,
        }
        path = self.args.receipt or os.path.join(ROOT, "receipts", "wave2j_t5j_receipt%s.json" %
                                                 ("" if self.args.mode == "default" else "_" + self.args.mode))
        with open(path, "w") as f:
            json.dump(receipt, f, indent=2, sort_keys=False)
            f.write("\n")
        print("\n%d of %d checks pass, %.1f s total, receipt %s" %
              (npass, len(self.checks), total, os.path.relpath(path, ROOT)), flush=True)
        sys.exit(0 if receipt["all_pass"] and not abort else 1)


def task1(R, mode):
    th = str(R.args.threads)
    # 0. witness integrity
    t0 = time.time()
    got = sha256(os.path.join(ROOT, WITNESS))
    R.record("witness sha256", got == WITNESS_SHA, got, time.time() - t0, "quick")

    inc = R.build("inc_jac", *PROGRAMS["inc_jac"])
    cech = R.build("cech_h0", *PROGRAMS["cech_h0"])
    hen = R.build("hensel13", *PROGRAMS["hensel13"])
    q426 = R.build("quick426", *PROGRAMS["quick426"])

    # 1. inherited F_13 certificate (fast form)
    rc, out, err, dt = R.run_cmd([q426, "--witness", WITNESS])
    okq = rc == 0 and '"all_checks_pass":true' in out and '"h_Z":461' in out and '"rank_H_P":426' in out
    R.record("inherited F_13 certificate (quick426)", okq, out.strip().splitlines()[-1][:160] if out else "no output", dt, "quick")

    # 2. Task 1.1 incidence scheme and Jacobian
    R.json_check("Task 1.1 incidence scheme and Jacobian",
                 [inc, "--witness", WITNESS, "--json", "data/t1_inc_jac.json"],
                 "data/t1_inc_jac.json",
                 {"shared_lines": 22, "intersection_degree": 71, "conjugate_pairs": 14,
                  "equations_nonzero_at_witness": 0, "nvar_inc": 664, "neq_inc": 531, "rank_inc": 531,
                  "nvar_incplus": 1125, "neq_incplus": 1217, "rank_incplus": 992, "kernel_incplus": 133,
                  "gauge_rank": 133, "gauge_rank_cfg": 133, "gauge_annihilated": 1,
                  "total_overlap_rank": 225, "selected_sextic_equations": 461,
                  "selected_total": 992, "rank_selected": 992, "selected_full_row_rank": 1,
                  "lemma_matrices_invertible": 1, "control_drop_line_kernel": 139,
                  "control_drop_point_kernel": 134, "all_pass": 1}, "quick")

    # 3. Task 1.2 Cech computation of h^0(O_Z(6))
    R.json_check("Task 1.2 h^0(O_Z(6)) by the Cech complex",
                 [cech, "--witness", WITNESS, "--json", "data/t1_cech_h0.json", "--control"],
                 "data/t1_cech_h0.json",
                 {"shared_line_pairs": 22, "intersection_degree": 71, "cech_target_dim": 225,
                  "pair_dim_mismatches": 0, "triples": 364, "triples_nonempty": 0,
                  "brute_multi_points": 351, "brute_max_surfaces_per_point": 2, "brute_offline_points": 43,
                  "rank_delta": 225, "delta_surjective": 1, "h0_OZ6": 461, "h1_OZ6": 0,
                  "h_Z": 461, "dim_IZ6": 1, "restriction_surjective": 1, "greedy_ok": 1,
                  "control_h0_after_planted_fault": 462, "all_pass": 1}, "quick")

    # 4. Task 1.3 the 13-adic lift through k = 8
    R.json_check("Task 1.3 Hensel lift modulo 13^8 and 8x8 factorisations",
                 [hen, "--witness", WITNESS, "--K", "8", "--json", "data/t1_hensel_k8.json",
                  "--dump", "data/lift_13adic_k8.json", "--controls"],
                 "data/t1_hensel_k8.json",
                 {"K": 8, "modulus": 815730721, "neq_cfg": 531, "pivot_variables": 531,
                  "gauge_slice_dim": 133, "constant_lift_residual_valuation": 1,
                  "stageA_residual_valuation": 8, "stageA_reduces_to_witness": 1, "frozen_moved": 0,
                  "sextic_unknowns": 461, "sextic_equations_nonzero": 0, "sextic_equations_total": 686,
                  "F_reduces_to_witness": 1, "condition_matrix_rank_mod13": 461,
                  "divisions_ok": 14, "mf8_ok": 14, "control_F_fault_division_refused": 1,
                  "all_pass": 1}, "quick")

    if mode == "quick":
        return

    # 5. the lift at the deeper precision 13^16
    R.json_check("Task 1.3 Hensel lift modulo 13^16",
                 [hen, "--witness", WITNESS, "--K", "16", "--json", "data/t1_hensel_k16.json",
                  "--dump", "data/lift_13adic_k16.json", "--controls"],
                 "data/t1_hensel_k16.json",
                 {"K": 16, "stageA_residual_valuation": 16, "frozen_moved": 0,
                  "sextic_equations_nonzero": 0, "F_reduces_to_witness": 1,
                  "divisions_ok": 14, "mf8_ok": 14, "all_pass": 1}, "default")

    # 6. prefix rigidity, every sub-configuration of the build order
    prefix_rows = []
    t0 = time.time()
    okp = True
    for n in range(4, 15):
        jp = "data/prefix/t1_inc_jac_n%d.json" % n
        os.makedirs(os.path.join(ROOT, "data", "prefix"), exist_ok=True)
        rc, out, err, _dt = R.run_cmd([inc, "--witness", WITNESS, "--surfaces", str(n), "--json", jp])
        if rc != 0:
            okp = False
            break
        with open(os.path.join(ROOT, jp)) as f:
            js = json.load(f)
        prefix_rows.append({"n": n, "lines": js["shared_lines"], "degree": js["intersection_degree"],
                            "nvar": js["nvar_inc"], "neq": js["neq_inc"], "rank": js["rank_inc"],
                            "kernel": js["nvar_inc"] - js["rank_inc"], "gauge": js["gauge_rank_cfg"]})
        if js["rank_inc"] != js["neq_inc"]:
            okp = False
        if js["gauge_rank_cfg"] != 7 * n + 35:
            okp = False
        if (js["nvar_inc"] - js["rank_inc"]) - js["gauge_rank_cfg"] != \
                17 * n - 6 * js["shared_lines"] - js["intersection_degree"] - 35:
            okp = False
    rigid = [r["n"] for r in prefix_rows if r["kernel"] == r["gauge"]]
    excess = [r["kernel"] - r["gauge"] for r in prefix_rows]
    builder_E = [5, 5, 4, 4, 3, 1, 0, 0, 0, 0]          # the Wave 2i build log, n = 5 .. 14
    okp = okp and rigid == [11, 12, 13, 14] and excess[1:] == builder_E
    R.record("prefix rigidity and the excess identity, n = 4..14", okp,
             "full row rank and gauge rank 7n+35 at every n, excess %s, rigid for n in %s, "
             "excess matches the builder E for n = 5..14" % (excess, rigid),
             time.time() - t0, "default", {"prefixes": prefix_rows, "excess": excess})

    # 7. rational reconstruction: the lift is not a rational point of small height
    rc, out, err, dt = R.run_cmd([sys.executable, "-I", "tools/ratrec.py",
                                  "--shallow", "data/lift_13adic_k8.json",
                                  "--deep", "data/lift_13adic_k16.json",
                                  "--json", "data/t1_ratrec.json"])
    okr = False
    if rc == 0:
        with open(os.path.join(ROOT, "data/t1_ratrec.json")) as f:
            rj = json.load(f)
        okr = (rj["all_rational_small_height"] is False) and rj["confirmed"] == rj["integers"]
        det = "%d of %d coordinates rational below height %d, all of them the frozen integers" % (
            rj["confirmed"], rj["coordinates"], rj["bound"])
    else:
        det = (err or out)[-200:]
    R.record("the lift is not rational of small height", okr, det, dt, "default")

    # 8. inherited full F_13 certificate
    v426 = R.build("verify426", *PROGRAMS["verify426"])
    rc, out, err, dt = R.run_cmd([v426, "--witness", WITNESS, "--outdir", "data/inherited",
                                  "--threads", th])
    last = out.strip().splitlines()[-1] if out.strip() else ""
    okv = rc == 0 and '"all_checks_pass":true' in last and '"smooth":true' in last
    R.record("inherited F_13 certificate (verify426)", okv, last[:200], dt, "default")

    if mode != "full":
        return

    # 9. plane freeness over the algebraic closure, two independent hyperplanes, and the controls
    f4 = R.build("fano2_f4", *PROGRAMS["fano2_f4"])
    for seed in (202, 303):
        rc, out, err, dt = R.run_cmd([f4, "--witness", WITNESS, "--mode", "section-lines",
                                      "--hyperplane-seed", str(seed), "--threads", th,
                                      "--out", "data/inherited/fano2_seed%d.json" % seed])
        ok = rc == 0 and '"plane_free_over_closure":true' in out and '"cells_with_one_in_ideal":10' in out
        R.record("plane free certificate, hyperplane seed %d" % seed, ok, out.strip()[:200], dt, "full")
    for ctrl, want_cells in (("plane13", 9), ("plane3", 8)):
        rc, out, err, dt = R.run_cmd([f4, "--control", ctrl, "--mode", "section-lines", "--threads", th,
                                      "--out", "data/inherited/fano2_ctrl_%s.json" % ctrl])
        ok = rc == 0 and '"plane_free_over_closure":false' in out
        R.record("planted plane control %s is not certified" % ctrl, ok, out.strip()[:200], dt, "full")


def task2_independent(R, mode):
    """Cross-checks of the Task 2 results written by this thread, sharing no code with the packages."""
    ind = R.build("t2_indep", "src/t2_indep.cpp", ["src/ff13.hpp"])
    L = "3*010000 + %d*100000"
    Q = "3*020000 + 1*001001 + 1*000110"
    C = "%d*030000 + %d*011001 + %d*010110 + 1*002010 + 1*001200 + 1*000102 + 1*000021"
    cases = [(41, [6, 37], 5), (61, [22, 41], 23)]
    t0 = time.time()
    ok = True
    detail = []
    for p, lams, bad in cases:
        for lam in lams + [bad]:
            cmd = [ind, "--p", str(p), "--gen", L % ((-5) % p), "--gen", Q,
                   "--gen", C % ((2 - 25 * lam) % p, (-3) % p, (-3) % p)]
            rc, out, err, _dt = R.run_cmd(cmd)
            want = 0 if lam in lams else 1
            if rc != want:
                ok = False
            detail.append("p=%d lam=%d %s" % (p, lam, "member" if rc == 0 else "not a member"))
    # the checker's own controls: F lies in the irrelevant ideal and not in (x5, u0)
    rc, _o, _e, _d = R.run_cmd([ind, "--p", "41"] + sum([["--gen", "1*%s" % m] for m in
                               ("100000", "010000", "001000", "000100", "000010", "000001")], []))
    ok = ok and rc == 0
    rc, _o, _e, _d = R.run_cmd([ind, "--p", "41", "--gen", "1*100000", "--gen", "1*010000"])
    ok = ok and rc == 1
    R.record("independent check of the (1,2,3) witness", ok, "; ".join(detail), time.time() - t0, "default")

    if mode != "quick":
        rc, out, err, dt = R.run_cmd([sys.executable, "-I", "tools/indep_sym_check.py"])
        okc = rc == 0 and "PASS" in out
        line = [l for l in out.splitlines() if "integral quadratic" in l or "discriminant" in l]
        R.record("independent symbolic check in the invariant ring", okc, " | ".join(line)[:180] or out[-160:], dt, "default")


def task2(R, mode):
    order = {"quick": 0, "default": 1, "full": 2}
    for pkg in ("task2_p", "task2_123"):
        d = os.path.join(ROOT, pkg)
        entry = os.path.join(d, "entry.json")
        if not os.path.exists(entry):
            R.record("%s package present" % pkg, False, "entry.json missing", 0.0, "quick")
            continue
        with open(entry) as f:
            spec = json.load(f)
        build_failed = False
        for b in spec.get("builds", []):
            try:
                if b.get("cmd"):
                    R.build_cmd(pkg, b, spec.get("sources", []), d)
                else:
                    R.build(os.path.basename(b["out"]), b["src"], spec.get("sources", []),
                            outdir=os.path.join(d, os.path.dirname(b["out"])), workdir=d)
            except SystemExit as ex:
                build_failed = True
                R.record("%s: build %s" % (pkg, b.get("tag", b["src"])), False, str(ex)[-300:], 0.0, "quick")
        if build_failed:
            continue
        for chk in spec.get("checks", []):
            cm = chk.get("mode", "default")
            if order.get(cm, 1) > order[mode]:
                continue
            cmd = list(chk["cmd"])
            if cmd[0] in ("python3", "python"):
                cmd[0] = sys.executable                      # never a hardcoded interpreter path
            else:
                cmd[0] = os.path.join(d, cmd[0])
            rc, out, err, dt = R.run_cmd(cmd, cwd=d, timeout=chk.get("timeout_s"))
            want = chk.get("expect_exit", 0)
            ok = rc == want
            detail = (out.strip().splitlines()[-1][:180] if out.strip() else "") or (err.strip()[-180:])
            R.record("%s: %s" % (pkg, chk["name"]), ok, detail, dt, cm)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--threads", type=int, default=max(1, min(8, (os.cpu_count() or 4))))
    ap.add_argument("--cxx", default=None)
    ap.add_argument("--only", choices=["task1", "task2"], default=None)
    ap.add_argument("--keep-going", action="store_true")
    ap.add_argument("--receipt", default=None)
    args = ap.parse_args()
    args.mode = "quick" if args.quick else ("full" if args.full else "default")
    R = Runner(args)
    print("mode %s, compiler %s, threads %d, python %s" % (args.mode, R.cxx, args.threads, platform.python_version()))
    if args.only != "task2":
        task1(R, args.mode)
    if args.only != "task1":
        task2_independent(R, args.mode)
        task2(R, args.mode)
    R.finish()


if __name__ == "__main__":
    main()
