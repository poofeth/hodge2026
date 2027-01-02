#!/usr/bin/env python3
"""Standalone verifier for Wave 2q Thread 5q.

Modes:
  --quick    smoke mode: both compilations, the joint lift at 13^64 against the Wave 2p dump, the
             certified lattice sweep to degree 8 with three algebraic controls, the Task 1.1 catalogue
             and chain rule identity, and both Task 2 decisions
  (default)  adds the lift to 13^256, the planted fault control, a degree 16 lattice sweep, and the
             reproduction of rank 426 at p = 13 from the Wave 2j amnesia matrix
  --full     adds the degree 32 lattice sweep with nine algebraic controls and a random control, and
             the line freeness certificates of the Task 1.1 candidate

No interpreter or compiler path is hardcoded: the compiler comes from --cxx, then CXX, then c++ on
PATH, and every Python helper runs under sys.executable -I. The C++ sources are compiled on demand into
.build_cache/ with -std=c++20 -O3 -pthread. All seed inputs are local copies under data/seed/. The
receipt records every check, its timing, the platform, the load average and the SHA-256 of every source
and input file.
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
DATA = os.path.join(ROOT, "data")
SEED = os.path.join(DATA, "seed")
WITNESS = os.path.join(SEED, "witness_rigid426_planefree_p13.json")
W2P_LIFT = os.path.join(SEED, "w2p_joint_lift_k64.json")
DESIGN = os.path.join(DATA, "witness_q426_design.json")
AMNESIA_N = "6,8,1,5;6,8,8,10;2,7,2,4;6,11,3,12"

PROGRAMS = {"lift256": "src/lift256.cpp", "q426": "src/q426.cpp"}
SOURCES = ["src/zp.hpp", "src/poly6.hpp", "src/surf.hpp", "src/f13.hpp", "src/jsonmin.hpp",
           "src/lift256.cpp", "src/q426.cpp",
           "tools/lll_cert.py", "tools/q426_general.py", "tools/q426_design.py",
           "tools/chain_rule_check.py", "tools/psi53_223_decide.py", "tools/psi53_parity.py",
           "tools/search_N.py", "tools/search_over.py", "verify_wave2q_t5q.py"]
INPUTS = [WITNESS, W2P_LIFT, os.path.join(SEED, "w2p_t1b_lift_k64.json"),
          os.path.join(SEED, "lift_13adic_k16.json"), DESIGN]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def find_cxx(explicit):
    for cand in (explicit, os.environ.get("CXX"), "c++"):
        if cand and shutil.which(cand):
            return shutil.which(cand)
    return None


class Runner:
    def __init__(self, args):
        self.args = args
        self.checks = []
        self.failed = 0
        self.cxx = find_cxx(args.cxx)
        os.makedirs(BUILD, exist_ok=True)
        os.makedirs(DATA, exist_ok=True)

    def build(self, name):
        src = os.path.join(ROOT, PROGRAMS[name])
        exe = os.path.join(BUILD, name)
        newest = max(os.path.getmtime(os.path.join(ROOT, s)) for s in SOURCES if s.startswith("src/"))
        if os.path.exists(exe) and os.path.getmtime(exe) > newest:
            return exe
        if self.cxx is None:
            raise RuntimeError("no C++ compiler found; pass --cxx")
        cmd = [self.cxx, "-std=c++20", "-O3", "-pthread", "-o", exe, src]
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.record("build:" + name, p.returncode == 0, time.time() - t0,
                    {"compiler": self.cxx, "stderr": p.stderr[-2000:] if p.returncode else ""})
        if p.returncode:
            raise RuntimeError("build failed for " + name)
        return exe

    def record(self, name, ok, secs, detail=None):
        self.checks.append({"check": name, "pass": bool(ok), "seconds": round(secs, 3),
                            "detail": detail if detail is not None else {}})
        if not ok:
            self.failed += 1
        print("[%s] %s  %.2fs" % ("PASS" if ok else "FAIL", name, secs), flush=True)
        if not ok and not self.args.keep_going:
            print("  detail:", json.dumps(detail)[:1200], flush=True)

    def run(self, name, cmd, checker):
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
        secs = time.time() - t0
        out = p.stdout
        try:
            js = json.loads(out[out.index("{"): out.rindex("}") + 1])
        except Exception:
            js = None
        try:
            ok, detail = checker(js, out, p.returncode)
        except Exception as e:
            ok, detail = False, {"checker_error": str(e)[:300], "stderr": p.stderr[-500:]}
        self.record(name, ok, secs, detail)
        return js


def jget(js, path, default=None):
    cur = js
    for k in path.split("."):
        if cur is None:
            return default
        if isinstance(cur, list):
            try:
                cur = cur[int(k)]
                continue
            except Exception:
                return default
        cur = cur.get(k) if isinstance(cur, dict) else default
    return cur if cur is not None else default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--cxx", default=None)
    ap.add_argument("--keep-going", action="store_true")
    ap.add_argument("--only", default="", help="task1|task2")
    ap.add_argument("--receipt", default=None)
    args = ap.parse_args()
    mode = "quick" if args.quick else ("full" if args.full else "default")
    R = Runner(args)
    py = [sys.executable, "-I"]
    t_start = time.time()
    want1 = args.only in ("", "task1")
    want2 = args.only in ("", "task2")

    if want1:
        lf = R.build("lift256")
        q4 = R.build("q426")

        # ---- Task 1.2: the joint lift to Z / 13^256 -------------------------------------------
        R.run("t1.2.lift.k64.compare_wave2p",
              [lf, "--K", "64", "--witness", WITNESS, "--compare", W2P_LIFT,
               "--out", "data/t12_lift_k64.json", "--dump", "data/joint_lift_k64.json"],
              lambda js, out, rc: (
                  jget(js, "lift.ok") is True and jget(js, "jacobian.rank_mod13") == 664 and
                  jget(js, "jacobian.kernel") == 133 and jget(js, "reduces_to_witness") is True and
                  jget(js, "compare.agree") is True and jget(js, "shared_ruling_incidences") == 44 and
                  jget(js, "intersection_point_incidences") == 86 and jget(js, "cross_ratio_count") == 40,
                  {"rank": jget(js, "jacobian.rank_mod13"), "kernel": jget(js, "jacobian.kernel"),
                   "compare": jget(js, "compare"), "schedule": jget(js, "schedule.phaseC_eight_digit_steps"),
                   "kappa": jget(js, "cross_ratio_count")}))
        if mode != "quick":
            R.run("t1.2.lift.k256",
                  [lf, "--K", "256", "--witness", WITNESS, "--compare", W2P_LIFT,
                   "--out", "data/t12_lift_k256.json", "--dump", "data/joint_lift_k256.json"],
                  lambda js, out, rc: (
                      jget(js, "lift.ok") is True and jget(js, "compare.agree") is True and
                      jget(js, "reduces_to_witness") is True and
                      jget(js, "schedule.phaseC_eight_digit_steps") == 31 and
                      jget(js, "lift.final_nonzero_equations") == 0 and
                      jget(js, "cross_ratio_count") == 40,
                      {"steps": jget(js, "lift.steps"), "compare": jget(js, "compare"),
                       "nonzero": jget(js, "lift.final_nonzero_equations")}))
            R.run("t1.2.ctrl.planted_fault_refused",
                  [lf, "--K", "32", "--fault", "1", "--witness", WITNESS,
                   "--out", "data/t12_lift_fault1.json"],
                  lambda js, out, rc: (
                      jget(js, "lift.ok") is False and jget(js, "lift.final_nonzero_equations") == 686 and
                      jget(js, "jacobian.kernel") == 111,
                      {"ok": jget(js, "lift.ok"), "nonzero": jget(js, "lift.final_nonzero_equations"),
                       "kernel": jget(js, "jacobian.kernel")}))

        # ---- Task 1.2: certified lattice bounds -----------------------------------------------
        lift_for_lll = "data/t12_lift_k256.json" if mode != "quick" else "data/t12_lift_k64.json"
        if mode == "quick":
            degs, cnt, ctrls, extra = "1-8", 2, "2,4,8", []
        elif mode == "default":
            degs, cnt, ctrls, extra = "1-16", 3, "2,8,16", []
        else:
            degs, cnt, ctrls, extra = "1-32", 5, "2,4,8,12,16,20,24,28,32", ["--random-control"]
        R.run("t1.2.lll_certificate",
              py + [os.path.join(ROOT, "tools", "lll_cert.py"), "--lift", lift_for_lll,
                    "--degrees", degs, "--count", str(cnt), "--controls", ctrls,
                    "--out", "data/t12_lll_%s.json" % mode] + extra,
              lambda js, out, rc: (lambda full: (
                  full["summary"]["all_certificates_valid"] is True and
                  full["summary"]["controls_recovered"] is True and
                  all(t["certified_height_lower_bound"] > 10 ** 3
                      for c in full["cases"] for t in c["tests"]) and
                  all(t["certificate"]["index_is_N"] and t["certificate"]["members_ok"]
                      for c in full["cases"] for t in c["tests"]),
                  {"degrees": degs, "cross_ratios": len(full["cases"]),
                   "min_bound_log10": full["summary"]["min_certified_height_bound_log10_by_degree"],
                   "controls": [{"kind": c["kind"], "degree": c.get("degree"),
                                 "recovered": c.get("recovered_exactly_at_its_degree"),
                                 "nothing_found": c.get("nothing_found")} for c in full["controls"]]}))(
                  json.load(open(os.path.join(DATA, "t12_lll_%s.json" % mode)))))

        # ---- Task 1.1: the Q-rational surface network -----------------------------------------
        R.run("t1.1.design_catalogue",
              [q4, "--mode", "probe", "--design", DESIGN, "--out", "data/t11_probe_design.json"],
              lambda js, out, rc: (
                  jget(js, "hilbert_matches_smooth_expectation") is True and
                  jget(js, "design_identities_ok") is True and
                  jget(js, "dim_R6") == 426 and jget(js, "dim_R12") == 1751 and
                  jget(js, "dim_R18") == 426 and jget(js, "design_surfaces") == 34 and
                  jget(js, "probe_best_rank") == 252,
                  {"hilbert": jget(js, "hilbert_Q4"), "surfaces": jget(js, "design_surfaces"),
                   "rank": jget(js, "probe_best_rank")}))
        R.run("t1.1.chain_rule_identity",
              py + [os.path.join(ROOT, "tools", "chain_rule_check.py"), "--design", DESIGN,
                    "--pairings", "3" if mode == "quick" else "6", "--out", "data/t11_chain.json"],
              lambda js, out, rc: (
                  js["chain_rule_holds_everywhere_checked"] is True and js["D_degree"] == 6 and
                  js["D_nonzero"] is True and js["bound_on_unsplit_class_span"] == 56,
                  {"D_terms": js["D_terms"], "pairings": len(js["chain_rule_checks"]),
                   "bound": js["bound_on_unsplit_class_span"]}))
        if mode != "quick":
            R.run("t1.1.rank426_at_p13_amnesia_matrix",
                  [q4, "--mode", "probe", "--prime", "13", "--N", AMNESIA_N,
                   "--out", "data/t11_probe_p13.json"],
                  lambda js, out, rc: (
                      jget(js, "probe_best_rank") == 426 and
                      jget(js, "hilbert_matches_smooth_expectation") is True and
                      jget(js, "plane_alarm_branches") == 0,
                      {"rank": jget(js, "probe_best_rank"),
                       "catalogue": jget(js, "catalogue_size"),
                       "two_splits": jget(js, "branches_with_two_splits")}))
            R.run("t1.1.ceiling_over_Q_is_not_426",
                  [q4, "--mode", "probe", "--N", AMNESIA_N, "--out", "data/t11_probe_bigp.json"],
                  lambda js, out, rc: (
                      jget(js, "probe_best_rank") < 426 and
                      jget(js, "branches_with_two_splits") == 0,
                      {"rank": jget(js, "probe_best_rank"),
                       "two_splits": jget(js, "branches_with_two_splits"),
                       "note": "over Q the rank two elements of the pairing spans do not factor"}))
        if mode == "full":
            R.run("t1.1.plane_freeness_partial",
                  [q4, "--mode", "nolines", "--design", DESIGN, "--out", "data/t11_nolines.json"],
                  lambda js, out, rc: (
                      isinstance(jget(js, "nolines.charts"), list) and
                      len(jget(js, "nolines.charts")) == 6 and
                      sum(1 for c in jget(js, "nolines.charts") if c["certified"]) == 3,
                      {"charts": jget(js, "nolines.charts"),
                       "all_certified": jget(js, "nolines.all_charts_certified"),
                       "note": "three of six Schubert charts certified at degree 7; the statement is"
                               " recorded as open, not as proved"}))

    if want2:
        # ---- Task 2.1: all C_5-stable (2,2,3) weight types -------------------------------------
        R.run("t2.1.c5_223_closed_over_Qbar",
              py + [os.path.join(ROOT, "tools", "psi53_223_decide.py"), "--out", "data/t21_223_decide.json"],
              lambda js, out, rc: (
                  js["all_weight_zero"] and js["three_space_matches_f0_plus_2l_u5"] and
                  js["each_line_is_a_single_monomial"] and js["weight_zero_plane_nonzero"] and
                  js["223_survivors_previous_wave_count"] == 17 and
                  len(js["five_orbits"]) == 5 and js["all_five_orbits_closed"] and
                  js["223_closed"] and js["control_123_type_000_passes_N_k"] and
                  js["negative_control_without_u5_term"]["equals_previous_wave_count"] and
                  js["negative_control_degree5_cofactor"]["all_17_survive"],
                  {"previous_survivors": js["223_survivors_previous_wave_count"],
                   "after_three_space": js["223_survivors_three_space_only_count"],
                   "after_all_three": len(js["223_survivors_all_three"]),
                   "orbits": [o["representative"] for o in js["five_orbits"]],
                   "shapes_closed": js["shapes_closed_by_the_three_obstructions"],
                   "controls": {"123_passes": js["control_123_type_000_passes_N_k"],
                                "no_u5_term": js["negative_control_without_u5_term"]["survivors"],
                                "degree5_cofactor": js["negative_control_degree5_cofactor"]["survivors_among_the_17"]}}))

        # ---- Task 2.2: the stabiliser parity criterion -----------------------------------------
        cmd = py + [os.path.join(ROOT, "tools", "psi53_parity.py"), "--out", "data/t22_parity_%s.json" % mode]
        if mode == "quick":
            cmd.append("--quick")
        R.run("t2.2.stabiliser_parity",
              cmd,
              lambda js, out, rc: (
                  js["determinant_examples_ok"] and js["no_alternating_invariant_below_degree_10"] and
                  js["alternating_dimensions_agree_where_checked"] and
                  js["vandermonde_degree"] == 10 and
                  js["pair_parity"]["all_generators_have_trivial_parity"] and
                  js["pair_parity"]["products_cover_the_parity_zero_part"] and
                  js["pair_parity"]["F_monomials_all_trivial_parity"] and
                  js["pair_parity"]["degree3_trivial_parity_monomials"] == 0,
                  {"vandermonde_degree": js["vandermonde_degree"],
                   "pair_parity_degree6": js["pair_parity"]["degree6_trivial_parity_monomials"],
                   "shapes": [s["shape"] for s in js["shape_table"]]}))

    total = time.time() - t_start
    try:
        load = os.getloadavg()
    except Exception:
        load = None
    receipt = {
        "thread": "w2q_t5q_opus56_q_planefree426_z13_256_and_c5_223_qbar_psi53",
        "mode": mode,
        "all_checks_pass": R.failed == 0,
        "checks_total": len(R.checks),
        "checks_failed": R.failed,
        "seconds_total": round(total, 2),
        "platform": {"system": platform.system(), "release": platform.release(),
                     "machine": platform.machine(), "python": platform.python_version(),
                     "compiler": R.cxx, "loadavg": load, "cpu_count": os.cpu_count()},
        "checks": R.checks,
        "sha256": {s: sha256(os.path.join(ROOT, s)) for s in SOURCES
                   if os.path.exists(os.path.join(ROOT, s))},
        "inputs_sha256": {os.path.relpath(p, ROOT): sha256(p) for p in INPUTS if os.path.exists(p)},
    }
    out = args.receipt or os.path.join(ROOT, "receipts", "wave2q_t5q_receipt%s.json"
                                       % ("" if mode == "default" else "_" + mode))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        json.dump(receipt, f, indent=1)
    print("\n%d checks, %d failed, %.1f s, receipt %s"
          % (len(R.checks), R.failed, total, os.path.relpath(out, ROOT)))
    return 0 if R.failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
