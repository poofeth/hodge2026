#!/usr/bin/env python3
"""Standalone verifier for Wave 2p Thread 5p.

Modes:
  --quick   smoke mode, under 60 s of checks with a warm build cache
  (default)  adds the 13^16 blind run, the 13^16 and 13^32 joint lifts, the cross check against the
             Wave 2j incidence lift, the full rational evaluation of lambda_{5/3}, and a wider lattice
             sweep
  --full    adds every planted fault control and the degree 12 lattice sweep on five cross ratios

No interpreter or compiler path is hardcoded: the compiler comes from --cxx, then CXX, then c++ on
PATH, and every Python helper runs under sys.executable -I. Sources are compiled on demand into
.build_cache/ with -std=c++20 -O3 -pthread. The receipt records every check, its timing, the platform,
the load average and the SHA-256 of every source and data file.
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
_LOCAL_SEED = DATA if os.path.exists(os.path.join(DATA, "witness_rigid426_planefree_p13.json")) else None
SEED = _LOCAL_SEED or os.path.normpath(os.path.join(
    ROOT, "..", "w2j_t5j_opus56_char0_z13_hensel_lift_426_planefree_and_p11_3109_psi53", "data"))
WITNESS = os.path.join(SEED, "witness_rigid426_planefree_p13.json")
LIFT8 = os.path.join(SEED, "lift_13adic_k8.json")
LIFT16 = os.path.join(SEED, "lift_13adic_k16.json")

PROGRAMS = {"blind_orlov": "src/blind_orlov.cpp", "lift64": "src/lift64.cpp"}
SOURCES = ["src/zp.hpp", "src/poly6.hpp", "src/surf.hpp", "src/f13.hpp", "src/blind_recover.hpp",
           "src/jsonmin.hpp", "src/blind_orlov.cpp", "src/lift64.cpp",
           "tools/lll_minpoly.py", "tools/lambda53_detjac.py", "tools/psi53_fourier.py",
           "tools/psi53_tower.py", "tools/psi53_123_closure.py", "tools/psi53_223_chiral.py",
           "verify_wave2p_t5p.py"]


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
            print("  detail:", json.dumps(detail)[:1500], flush=True)

    def run(self, name, cmd, checker, expect_rc=None):
        t0 = time.time()
        p = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
        secs = time.time() - t0
        out = p.stdout
        try:
            body = out[out.index("{"): out.rindex("}") + 1]
            js = json.loads(body)
        except Exception:
            js = None
        ok, detail = checker(js, out, p.returncode)
        if expect_rc is not None:
            ok = ok and p.returncode == expect_rc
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
        bo = R.build("blind_orlov")
        lf = R.build("lift64")

        # ---- Task 1.1: the blind 13-adic inverse Orlov solver ---------------------------------
        Ks = [8] if mode == "quick" else [8, 16]
        for K in Ks:
            lift = LIFT8 if K == 8 else LIFT16
            R.run("t1.1.scramble.K%d" % K,
                  [bo, "--phase", "scramble", "--K", str(K), "--witness", WITNESS, "--lift", lift,
                   "--blind", "data/blind_input_k%d.json" % K, "--truth", "data/hidden_truth_k%d.json" % K,
                   "--out", "data/t1_scramble_k%d.json" % K],
                  lambda js, out, rc: (
                      jget(js, "input_lift_surfaces_on_X") == 14 and
                      jget(js, "scrambled_surfaces_on_Xp") == 14 and
                      jget(js, "weight_hankel_rank_mod13") == 426,
                      {"lift_surfaces": jget(js, "input_lift_surfaces_on_X"),
                       "scrambled": jget(js, "scrambled_surfaces_on_Xp"),
                       "weight_attempt": jget(js, "weight_attempt")}))
            js = R.run("t1.1.solve.K%d" % K,
                       [bo, "--phase", "solve", "--K", str(K),
                        "--blind", "data/blind_input_k%d.json" % K,
                        "--out", "data/t1_solve_k%d.json" % K],
                       lambda js, out, rc: (jget(js, "all_checks_pass") is True, {
                           "surfaces": jget(js, "recover.surfaces"),
                           "lines": jget(js, "recover.lines"),
                           "hankel_unit_rank": jget(js, "hankel.unit_rank"),
                           "weight_residual": jget(js, "weights.degree12_residual_terms"),
                           "phi_annihilates_J12": jget(js, "residues.phi_annihilates_J12"),
                           "per_surface_hankel_rank_32": jget(js, "residues.per_surface_hankel_rank_32")}))
            # audit against the hidden truth: the solver never read it
            try:
                truth = json.load(open(os.path.join(DATA, "hidden_truth_k%d.json" % K)))
                rec = js["recovered_surface_keys"]
                perm = [truth["surface_keys"].index(k) for k in rec]
                wr = js["weights"]["values_mod13"]
                ok = (sorted(perm) == list(range(14)) and
                      wr == [truth["weights"][i] for i in perm])
                R.record("t1.1.audit.K%d" % K, ok, 0.0,
                         {"permutation": perm, "recovered_weights": wr,
                          "hidden_weights_permuted": [truth["weights"][i] for i in perm]})
            except Exception as e:
                R.record("t1.1.audit.K%d" % K, False, 0.0, {"error": str(e)})

        # ---- Task 1.2: the joint lift to 13^64 and the cross ratios ----------------------------
        Ls = [8, 64] if mode == "quick" else ([8, 16, 32, 64] if mode == "default" else [8, 16, 32, 64])
        for K in Ls:
            R.run("t1.2.lift.K%d" % K,
                  [lf, "--K", str(K), "--witness", WITNESS,
                   "--out", "data/t1b_lift_k%d.json" % K, "--dump", "data/joint_lift_k%d.json" % K],
                  lambda js, out, rc: (
                      jget(js, "lift.ok") is True and jget(js, "jacobian.kernel") == 133 and
                      jget(js, "jacobian.rank_mod13") == 664 and jget(js, "reduces_to_witness") is True and
                      jget(js, "shared_ruling_incidences") == 44 and
                      jget(js, "intersection_point_incidences") == 86 and
                      jget(js, "cross_ratio_count") > 0,
                      {"rank": jget(js, "jacobian.rank_mod13"), "kernel": jget(js, "jacobian.kernel"),
                       "row_defect": jget(js, "jacobian.row_defect"),
                       "shared": jget(js, "shared_ruling_incidences"),
                       "points": jget(js, "intersection_point_incidences"),
                       "kappa": jget(js, "cross_ratio_count")}))
        if mode != "quick":
            R.run("t1.2.crosscheck.wave2j.K16",
                  [lf, "--K", "16", "--witness", WITNESS, "--extlift", LIFT16,
                   "--out", "data/t1b_extlift_k16.json"],
                  lambda js, out, rc: (jget(js, "cross_ratio_count") > 0, {}))
            try:
                a = json.load(open(os.path.join(DATA, "t1b_lift_k16.json")))
                b = json.load(open(os.path.join(DATA, "t1b_extlift_k16.json")))
                ka = [(c["surface"], c["factor"], tuple(c["kappa"])) for c in a["cross_ratios"]]
                kb = [(c["surface"], c["factor"], tuple(c["kappa"])) for c in b["cross_ratios"]]
                R.record("t1.2.crossratios_match_wave2j", ka == kb and len(ka) > 0, 0.0,
                         {"count": len(ka), "identical": ka == kb})
            except Exception as e:
                R.record("t1.2.crossratios_match_wave2j", False, 0.0, {"error": str(e)})

        dmax, cnt = (4, 1) if mode == "quick" else ((6, 2) if mode == "default" else (12, 5))
        R.run("t1.2.lll.minpoly",
              py + [os.path.join(ROOT, "tools", "lll_minpoly.py"), "--lift", "data/t1b_lift_k64.json",
                    "--dmax", str(dmax), "--count", str(cnt), "--control",
                    "--out", "data/t1b_lll_k64.json"],
              lambda js, out, rc: (
                  # the two controls must be detected, the cross ratios must not be
                  jget(js, "control_rational_7_over_11.0.height") == 11 and
                  jget(js, "control_sqrt3.1.height") == 3 and
                  all(t["height"] > t["threshold"] // 8
                      for c in js["cases"] for t in c["tests"]),
                  {"rational_control_height": jget(js, "control_rational_7_over_11.0.height"),
                   "sqrt3_control_height_deg2": jget(js, "control_sqrt3.1.height"),
                   "min_height_ratio": min(round(t["height"] / t["threshold"], 4)
                                           for c in js["cases"] for t in c["tests"]) if js else None,
                   "degrees_ruled_out": dmax}))

        if mode == "full":
            # planted fault controls
            R.run("t1.ctrl.fault2.singular_g",
                  [bo, "--phase", "scramble", "--K", "8", "--fault", "2", "--witness", WITNESS,
                   "--lift", LIFT8, "--blind", "data/blind_input_f2.json",
                   "--truth", "data/hidden_truth_f2.json", "--out", "data/t1_scramble_f2.json"],
                  lambda js, out, rc: (jget(js, "scramble_refused") is True,
                                       {"pack_code": jget(js, "pack_code")}))
            for ft, what in ((1, "perturbed_sextic"), (4, "zero_weights")):
                R.run("t1.ctrl.fault%d.scramble" % ft,
                      [bo, "--phase", "scramble", "--K", "8", "--fault", str(ft), "--witness", WITNESS,
                       "--lift", LIFT8, "--blind", "data/blind_input_f%d.json" % ft,
                       "--truth", "data/hidden_truth_f%d.json" % ft,
                       "--out", "data/t1_scramble_f%d.json" % ft],
                      lambda js, out, rc: (js is not None, {}))
            R.run("t1.ctrl.fault1.lift_refused",
                  [bo, "--phase", "solve", "--K", "8", "--blind", "data/blind_input_f1.json",
                   "--out", "data/t1_solve_f1.json"],
                  lambda js, out, rc: (jget(js, "recover.surfaces") == 14 and
                                       all(l["ok"] is False for l in js["lifts"]),
                                       {"surfaces": jget(js, "recover.surfaces"),
                                        "lifted": sum(1 for l in js["lifts"] if l["ok"])}))
            R.run("t1.ctrl.fault4.zero_weights",
                  [bo, "--phase", "solve", "--K", "8", "--blind", "data/blind_input_f4.json",
                   "--out", "data/t1_solve_f4.json"],
                  lambda js, out, rc: (jget(js, "recover.surfaces") == 14 and
                                       jget(js, "weights.solved") is True and
                                       jget(js, "weights.degree12_residual_terms") == 0 and
                                       all(w == 0 for w in jget(js, "weights.values_mod13", [1])) and
                                       jget(js, "hankel.unit_rank") == 0,
                                       {"weights": jget(js, "weights.values_mod13"),
                                        "hankel": jget(js, "hankel.unit_rank")}))
            R.run("t1.ctrl.fault3.perturbed_surface",
                  [bo, "--phase", "solve", "--K", "8", "--fault", "3",
                   "--blind", "data/blind_input_k8.json", "--out", "data/t1_solve_f3.json"],
                  lambda js, out, rc: (sum(1 for l in js["lifts"] if l["ok"]) == 13 and
                                       jget(js, "weights.solved") is not True,
                                       {"lifted": sum(1 for l in js["lifts"] if l["ok"])}))

    if want2:
        # ---- Task 2.1: lambda_{5/3} on det Jac of the (1,2,3) pair -----------------------------
        lam_cmd = py + [os.path.join(ROOT, "tools", "lambda53_detjac.py"),
                        "--out", "data/t2_lambda_%s.json" % mode]
        if mode == "quick":
            lam_cmd.append("--quick")
        R.run("t2.1.lambda53_detjac", lam_cmd,
              lambda js, out, rc: (
                  js["koszul_identity_exact"] and js["all_six_forms_S5_invariant"] and
                  js["every_v0_monomial_fixed_by_a_transposition"] and js["all_v0_coordinates_vanish"] and
                  js["lambda_5_3_detjac_norm_A"] == ["0", "0"] and
                  js["lambda_5_3_detjac_norm_B"] == ["0", "0"] and
                  js["lambda_annihilates_jacobian"]["failures"] == 0 and
                  js["planted_wrong_psi_control"]["failures"] > 0 and
                  js["designed_v0_positive_control"]["agree_with_full_determinant"] and
                  js["designed_v0_positive_control"]["lambda_is_nonzero"] and
                  js["extraction_selfcheck"]["agree_on_all_28"] and
                  js["linked_residual"]["all_v0_coordinates_vanish"],
                  {"cofactor_terms": js.get("cofactor_terms"),
                   "lambda_A": js.get("lambda_5_3_detjac_norm_A"),
                   "lambda_B": js.get("lambda_5_3_detjac_norm_B"),
                   "wrong_psi_failures": js["planted_wrong_psi_control"]["failures"],
                   "positive_control_lambda": js["designed_v0_positive_control"]["lambda_norm_B"]}))

        # ---- Task 2.2: the Fourier form and the Qbar closure ----------------------------------
        R.run("t2.2.fourier_selfcheck", py + [os.path.join(ROOT, "tools", "psi53_fourier.py")],
              lambda js, out, rc: (js["all_weight_zero"] and js["Phi_matches_2200000"] and
                                   js["plane_matches_published"],
                                   {"Phi": js.get("Phi_v6_coefficient"), "plane": js.get("plane_v_u1_u2")}))
        R.run("t2.2.qbar_closure",
              py + [os.path.join(ROOT, "tools", "psi53_123_closure.py"), "--out", "data/t2_123_closure.json"],
              lambda js, out, rc: (
                  js["Phi_nonzero_in_char_zero"] and js["eliminant_is_quartic_times_s_minus_2_squared"] and
                  js["quartic_has_no_rational_root"] and js["quartic_vanishes_in_R"] and
                  js["g_relation_vanishes_in_R"] and js["h_relation_vanishes_in_R"] and
                  js["condition_five_is_a_zero_divisor"] and js["branch_closed_over_Qbar"] and
                  js["positive_control_solves_all_levels"] and js["planted_wrong_lambda_refused"],
                  {"eliminant": js.get("branch_i_equals_one_over_g_eliminant"),
                   "cofactor": js.get("eliminant_over_published_quartic"),
                   "branch_lift": [{"assignment": e["assignment"], "status": e.get("status"),
                                    "level": e.get("level"), "quotient_dimension": e.get("quotient_dimension")}
                                   for e in js.get("branch_lift", [])]}))

        # ---- Task 2.3: chiral (2,2,3) weight types and liaison ---------------------------------
        R.run("t2.3.chiral_223",
              py + [os.path.join(ROOT, "tools", "psi53_223_chiral.py"), "--out", "data/t2_223_chiral.json"],
              lambda js, out, rc: (
                  js["part_a_weight_types"]["weight_zero_plane_nonzero"] and
                  js["part_a_weight_types"]["all_survivors_have_a_zero_weight"] and
                  js["part_a_weight_types"]["survivor_count"] == 17 and
                  js["part_a_weight_types"]["orbit_count"] == 5 and
                  # the calibration must show the count is not an obstruction
                  all(c["expected_dimension"] < 0 for c in js["part_a_weight_types"]["calibration_on_123"]) and
                  js["part_a_weight_types"]["count_is_predictive"] is False,
                  {"survivors": js["part_a_weight_types"]["survivor_count"],
                   "orbits": js["part_a_weight_types"]["orbit_count"],
                   "expected_dimensions": [e["expected_dimension"] for e in js["part_a_weight_types"]["parameter_balance"]],
                   "calibration_123": [e["expected_dimension"] for e in js["part_a_weight_types"]["calibration_on_123"]],
                   "lines": js["part_a_weight_types"]["line_restrictions"]}))

    total = time.time() - t_start
    try:
        load = os.getloadavg()
    except Exception:
        load = None
    receipt = {
        "thread": "w2p_t5p_opus56_char0_z13_blind_gl6_and_c5_123_223_chiral_psi53",
        "mode": mode,
        "all_checks_pass": R.failed == 0,
        "checks_total": len(R.checks),
        "checks_failed": R.failed,
        "seconds_total": round(total, 2),
        "platform": {"system": platform.system(), "release": platform.release(),
                     "machine": platform.machine(), "python": platform.python_version(),
                     "compiler": R.cxx, "loadavg": load, "cpu_count": os.cpu_count()},
        "checks": R.checks,
        "sha256": {s: sha256(os.path.join(ROOT, s)) for s in SOURCES if os.path.exists(os.path.join(ROOT, s))},
        "inputs_sha256": {os.path.relpath(p, ROOT): sha256(p) for p in (WITNESS, LIFT8, LIFT16)
                          if os.path.exists(p)},
    }
    out = args.receipt or os.path.join(ROOT, "receipts", "wave2p_t5p_receipt%s.json"
                                      % ("" if mode == "default" else "_" + mode))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        json.dump(receipt, f, indent=1)
    print("\n%d checks, %d failed, %.1f s, receipt %s"
          % (len(R.checks), R.failed, total, os.path.relpath(out, ROOT)))
    return 0 if R.failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
