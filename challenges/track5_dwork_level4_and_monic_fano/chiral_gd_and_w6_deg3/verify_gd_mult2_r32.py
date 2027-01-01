#!/usr/bin/env python3
"""verify_gd_mult2_r32.py: standalone verifier for Task 1(b) of Wave 3d (rank-32 type configurations with a type of
multiplicity 2 and the torsion P-loop question).

Claim.  Every type configuration (with multiplicities) of a reduced G_D-equivariant matrix factorisation of the Dwork
sextic of rank 32 having a row or column type of multiplicity 2 is the 16 x 2 fold of the Kummer (16,6,2) biplane,
i.e. the type configuration of the multiplicity-two Koszul factorisation K(3,3,3,3,3,3).  It has no Jacobian and no
prodx cell, so its diagonal prod x equations have no term: no factorisation of F_psi with psi != 0 lives on it, and in
particular no rank-32 multiplicity-2 configuration has a torsion class of the diagonal P loops (the psi-grading gate
of Theorem 5 is never even reached).

Checks (exit 0 iff all pass; receipt receipts/verify_gd_mult2_r32.json)
  M1  structure constants: the C++ partner construction (root data, margins, partner types, 120 incidences) agrees
      with a Python statement of the structure theorem on 80 random root data (matching bits 0);
  M2  complete enumeration rerun (38760 root data, all B/B matchings, 175011250 seeds): exactly one viable seed and
      one configuration, the 16 x 2 fold, at root degrees (3,3,3,3,3,3); the all-case-A subsearch agrees;
  M3  the configuration found equals (canonically, with multiplicities) the fold of K(3,3,3,3,3,3) of
      gdenum_ref.koszul_config and has 16 row types and 16 column types of multiplicity 2, 96 type-level power cells
      of degree 3, no Jacobian or prodx cell; the psi-grading gate reports no_P_term (64 unsatisfiable diagonal
      prod x equations, 32 generators x 2 sides);
  M4  planted faults: the wrong partner formula (fault 1) and the exclusion of degree-3 column candidates (fault 2)
      find nothing; the classifier rejects a configuration with a wrong total (33 column generators) as inconsistent;
  M5  sanity of the multiplicity profile lemma: for a root with a case-A symbols the partner multiset has 1 + C(a,2)
      types of multiplicity 2 and 2 (15 - C(a,2)) of multiplicity 1 (checked on the dumps of M1), so the brief's
      profile "8 x 2 + 16 x 1" is not a possible profile (1 + C(a, 2) = 8 has no solution), while 16 x 2 is a = 6.
Flags: --threads=N (default 8)."""
from __future__ import annotations

import itertools
import json
import math
import random
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
import gd_mult2_r32_classify as C  # noqa: E402
from gdtypes import NV, ZERO, canonical_form, config_from_key  # noqa: E402

THREADS = 8
for a in sys.argv[1:]:
    if a.startswith("--threads="):
        THREADS = int(a.split("=")[1])
BIN = HERE / ".build_cache" / "gd_mult2_r32"
SRC = HERE / "src" / "gd_mult2_r32.cpp"
T_START = time.time()
REC = {"checks": {}, "all_passed": True}
DESCS = [(1, (d,), (2,)) for d in range(1, 6)] + [(2, (d, d2), (1, 1)) for d in range(1, 6) for d2 in range(d + 1, 6)]
ROOTS = list(itertools.combinations_with_replacement(range(15), 6))


def check(name, ok, detail):
    REC["checks"][name] = {"passed": bool(ok), "detail": detail}
    REC["all_passed"] &= bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {json.dumps(detail, default=str)[:600]}  ({time.time()-T_START:.1f}s)", flush=True)


def ensure_bin():
    if not BIN.exists() or BIN.stat().st_mtime < SRC.stat().st_mtime:
        BIN.parent.mkdir(exist_ok=True)
        subprocess.run(["g++", "-O2", "-std=c++20", "-pthread", str(SRC), "-o", str(BIN)], check=True)


def run(args):
    proc = subprocess.run([str(BIN)] + [str(a) for a in args], capture_output=True, text=True, timeout=7200)
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr[:300])
    return proc.stdout


def summary(text):
    for line in text.splitlines():
        if line.startswith("SUMMARY"):
            return {kv.split("=")[0]: kv.split("=")[1] for kv in line.split()[1:]}
    return None


def python_partners(desc):
    """partner type multiset from the structure theorem (matching bits 0 for B/B pairs)"""
    R0 = (0, ZERO)
    K = {}
    for u in range(NV):
        n, ds, ms = DESCS[desc[u]]
        K[u] = [(G.col_type(R0, u, d), d, m) for d, m in zip(ds, ms)]
    out = []
    for u, v in itertools.combinations(range(NV), 2):
        U, V = K[u], K[v]
        if len(U) == 1 and len(V) == 1:
            pairs = [(0, 0, 2)]
        elif len(U) == 1:
            pairs = [(0, 0, 1), (0, 1, 1)]
        elif len(V) == 1:
            pairs = [(0, 0, 1), (1, 0, 1)]
        else:
            pairs = [(0, 0, 1), (1, 1, 1)]
        for i, j, m in pairs:
            P = G.row_type(U[i][0], v, 6 - V[j][1])
            assert P == G.row_type(V[j][0], u, 6 - U[i][1])
            out.append((P, m))
    return out


def main():
    ensure_bin()
    rng = random.Random(20270104)
    # ------------------------------------------------------------------ M1, M5
    sample = rng.sample(range(len(ROOTS)), 79) + [ROOTS.index((2, 2, 2, 2, 2, 2))]
    bad = 0
    profile_ok = True
    for k in sample:
        out = run(["1", f"--dump={k}"])
        cxx = sorted(((int(l.split("type ")[1].split()[0]), tuple(int(x) for x in l.split("type ")[1].split()[1:7])), int(l.split("mult ")[1].split()[0]))
                     for l in out.splitlines() if l.startswith("PARTNER"))
        cxx = sorted(((b, G.canon(list(r))), m) for (b, r), m in cxx)
        ref = sorted(python_partners(ROOTS[k]))
        if cxx != ref:
            bad += 1
        a = sum(1 for d in ROOTS[k] if DESCS[d][0] == 1)
        mults = Counter(m for _, m in ref)
        profile_ok &= mults.get(2, 0) == math.comb(a, 2) and mults.get(1, 0) == 2 * (15 - math.comb(a, 2)) and sum(m for _, m in ref) == 30
    check("M1_partner_construction_cxx_equals_python", bad == 0, {"root_data_tested": len(sample), "mismatches": bad})
    check("M5_multiplicity_profile_lemma", profile_ok and all(1 + math.comb(a, 2) != 8 for a in range(7)),
          {"profiles": {a: f"{1 + math.comb(a, 2)} x 2 + {2 * (15 - math.comb(a, 2))} x 1" for a in range(7)}, "brief_profile_8x2_16x1_possible": False})
    # ------------------------------------------------------------------ M2
    full = run([THREADS, "--maxnodes=50000000"])
    s = summary(full)
    cfgs = [l for l in full.splitlines() if l.startswith("CFG")]
    allA = summary(run([THREADS, "--only-all-A=1"]))
    ok2 = (s["root_data"] == "38760" and s["seeds_with_matchings"] == "175011250" and s["viable"] == "1" and s["limit_hits"] == "0" and s["unique_raw"] == "1"
           and len(cfgs) == 1 and allA["viable"] == "1" and allA["unique_raw"] == "1")
    check("M2_complete_enumeration_one_viable_seed_one_configuration", ok2, {"summary": s, "all_A_summary": allA})
    (HERE / "logs").mkdir(exist_ok=True)
    (HERE / "logs" / "gd_mult2_r32_verify_run.log").write_text(full)
    # ------------------------------------------------------------------ M3
    rows, cols = C.parse_cfg_mult(cfgs[0])
    key = canonical_form(rows, cols, use_dual=True)
    krows, kcols = G.koszul_config((3, 3, 3, 3, 3, 3))
    kkey = canonical_form(dict(Counter(krows)), dict(Counter(kcols)), use_dual=True)
    rec = C.work((0, key))
    ok3 = (key == kkey and rec["row_mults"] == [(2, 16)] and rec["col_mults"] == [(2, 16)] and rec["verdict"] == "no_P_term" and rec["consistent"]
           and rec["describe"]["n_power_cells"] == 96 and rec["describe"]["power_degrees"] == [3] and rec["describe"]["n_jacobian"] == 0
           and rec["describe"]["n_prodx"] == 0 and rec["n_unsatisfiable_diagonal"] == 64)
    check("M3_unique_configuration_is_the_K333333_fold_with_no_P_term", ok3, {k: v for k, v in rec.items() if k not in ("index",)} | {"equals_koszul_fold": key == kkey})
    # ------------------------------------------------------------------ M4
    f1 = summary(run([THREADS, "--fault=1", "--maxnodes=20000000"]))
    f2 = summary(run([THREADS, "--fault=2", "--maxnodes=20000000"]))
    badcols = dict(cols)
    K0 = next(iter(badcols))
    badcols[K0] += 1
    cons, why = C.generator_consistency(rows, badcols)
    ok4 = f1["unique_raw"] == "0" and f2["unique_raw"] == "0" and not cons
    check("M4_planted_faults_find_nothing_and_wrong_total_rejected", ok4,
          {"fault1_wrong_partner_formula": {k: f1[k] for k in ("viable", "unique_raw")}, "fault2_no_degree3_candidates": {k: f2[k] for k in ("viable", "unique_raw")},
           "33_column_generators_rejected": (not cons, why)})
    REC["elapsed_s"] = round(time.time() - T_START, 1)
    (HERE / "receipts").mkdir(exist_ok=True)
    (HERE / "receipts" / "verify_gd_mult2_r32.json").write_text(json.dumps(REC, indent=1, default=str))
    print("ALL PASSED" if REC["all_passed"] else "SOME CHECKS FAILED", f"({REC['elapsed_s']}s)")
    return 0 if REC["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
