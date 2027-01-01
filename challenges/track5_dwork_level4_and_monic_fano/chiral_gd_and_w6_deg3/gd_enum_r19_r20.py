#!/usr/bin/env python3
"""gd_enum_r19_r20.py: driver for the complete type enumeration of reduced G_D-equivariant matrix factorisations
of the Dwork sextic at rank bounds 19 and 20 (and 21), Wave 3c Task 1(b).

By gd_no_repeat_r21_lemma.py every rank <= 21 is repeat-free, and by the stronger gd_repeat_rank32_lemma.py every
rank <= 31 (and multiplicity-free by the Wave 3b slot-count theorem), so a type configuration is a pair (Rows, Cols) in Gamma with exactly one power column per symbol in every
row and one power row per symbol in every column.  The C++ enumerator src/gd_enum_rf.cpp is run in two independent
organisations which must agree:
    seeds / w3b   the Wave 3b row-first seeds (root degree vector d, absent-partner set M, single-sharer degrees)
                  completed by the Wave 3b first-deficit DFS (node-exact mirror of the Wave 3b Python code);
    msets / full  root + present partners, single-sharers left open, budget rule for every row and column,
                  look-ahead on forced strangers, branching on the most constrained deficit.
Subcommands
    run RMAX [--threads N] [--orbits]      run both organisations locally, write data/gd_rowfirst_configs_r<RMAX>.json
    ingest RMAX [--seeds-log F] --msets-log G [--seeds-orbits-log H] [--msets-orbits-log I] [--seeds-local-log J]
           [--msets-local-log K] [--host NAME] [--first-build METHOD,...] [--pending TEXT]... [--no-mirror]
                                           build the data file from existing logs (e.g. fetched from the remote node);
                                           without --seeds-log a PARTIAL file is written (second organisation only)
    remote RMAX [--threads N]              print the exact remote commands used for the heavy runs
    make-eval-states [N]                   regenerate data/gd_enum_eval_states.json (random partial states for the
                                           C++ / Python cross-check of the verifier)
    analyse FILE                           Jacobian / prodx coverage and single-sharer cancellation analysis of the
                                           configurations stored in a data file
The data files keep the schema of data/gd_rowfirst_configs_r18.json (rmax, n_degree_vectors, n_seeds, n_nodes,
n_configs, configs[key, describe], elapsed_s) and add threads, host, both methods with their per-|M| statistics,
log files with checksums, and the analysis of every configuration found.
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
from gdtypes import (NV, col_type, describe, dual_config, has_prodx_everywhere, jacobian_cells, power_cells,  # noqa: E402
                     prodx_cells, row_type)

REMOTE = "ssh <validation-host>"
REMOTE_DIR = "/root/hodge2026_validation/w3c_task1b"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def expected_seed_counts(rmax):
    """closed form of the Wave 3b seed counts: 210 degree vectors, C(15, m) absent sets, 4^(2m) single-sharers"""
    per_m = {m: 210 * math.comb(15, m) * 16 ** m for m in range(0, rmax - 16 + 1)}
    return per_m, sum(per_m.values())


def expected_case_counts(rmax):
    per_m = {m: 210 * math.comb(15, m) for m in range(0, rmax - 16 + 1)}
    return per_m, sum(per_m.values())


# ----------------------------------------------------------------------------------------------------------
# analysis of a configuration (psi != 0 necessary condition, single-sharer cancellation)
# ----------------------------------------------------------------------------------------------------------
def single_sharer_analysis(rows, cols):
    """For every ordered pair of rows (R, R') sharing exactly ONE power column K (R - K = d e_u, R' - K = f e_v,
    u != v) the monomial x_u^d x_v^(6-f) of (A B)_{R R'} has a nonzero coefficient in a repeat-free configuration
    (both power coefficients are units) and must be cancelled by another column K'' = R - i e_u - j e_v with
    0 <= i <= d, 0 <= j <= 6 - f.  In a repeat-free configuration the possibilities are
        alpha: i = 0, 0 < j < 6 - f      (the v-column of R has degree j < 6 - f),
        beta : j = 6 - f, 0 < i < d      (the u-column of R' has degree 6 + i - d > 6 - d),
        gamma: 0 < i < d, 0 < j < 6 - f  (a column that is a power column of neither row).
    Returns the list of single-sharing ordered pairs with the available cancellation types."""
    links = G.state_links(rows, cols)
    rsym, csym = links
    colset = set(cols)
    out = []
    for R in rows:
        for Rp in rows:
            if R == Rp:
                continue
            common = set(rsym[R].values()) & set(rsym[Rp].values())
            if len(common) != 1:
                continue
            K = next(iter(common))
            u = G.power_symbol(R, K)
            v = G.power_symbol(Rp, K)
            d = R[0] - K[0]
            f = Rp[0] - K[0]
            kinds = []
            for i in range(0, d + 1):
                for j in range(0, 6 - f + 1):
                    if (i, j) in ((0, 0), (d, 0), (d, 6 - f), (0, 6 - f)):
                        continue
                    Kpp = G.add_e(G.add_e(R, u, -i), v, -j)
                    if Kpp in colset:
                        if i == 0:
                            kinds.append("alpha")
                        elif j == 6 - f:
                            kinds.append("beta")
                        elif i == d or j == 0:
                            kinds.append("repeat")
                        else:
                            kinds.append("gamma")
            out.append({"R": [R[0], list(R[1])], "Rp": [Rp[0], list(Rp[1])], "K": [K[0], list(K[1])], "u": u, "d": d, "v": v, "f": f,
                        "cancellation_types": sorted(set(kinds)), "cancellable_at_type_level": bool(kinds)})
    return out


def analyse_config(rows, cols):
    rd = {R: 1 for R in rows}
    cd = {K: 1 for K in cols}
    pc = power_cells(rd, cd)
    jc = jacobian_cells(rd, cd)
    px = prodx_cells(rd, cd)
    ok, rowsok, colsok = has_prodx_everywhere(rd, cd)
    ss_rows = single_sharer_analysis(rows, cols)
    drows, dcols = dual_config(rd, cd)
    ss_cols = single_sharer_analysis(list(drows), list(dcols))
    ev = G.state_eval_ref(rows, cols)
    deg_hist = {}
    for (_, _, _, e) in pc:
        deg_hist[e] = deg_hist.get(e, 0) + 1
    return {"rank": len(rows), "power_degree_histogram": dict(sorted(deg_hist.items())), "n_jacobian_cells": len(jc), "n_prodx_cells": len(px),
            "rows_without_jacobian_or_prodx_cell": sum(1 for v in rowsok.values() if not v),
            "cols_without_jacobian_or_prodx_cell": sum(1 for v in colsok.values() if not v),
            "psi_nonzero_necessary_condition": bool(ok),
            "absent_partners_per_row": sorted(e["D"] for e in ev["rows"].values()), "strangers_per_row": sorted(e["s0"] for e in ev["rows"].values()),
            "absent_partners_per_col": sorted(e["D"] for e in ev["cols"].values()), "strangers_per_col": sorted(e["s0"] for e in ev["cols"].values()),
            "single_sharing_ordered_row_pairs": len(ss_rows), "single_sharing_ordered_col_pairs": len(ss_cols),
            "single_sharing_row_pairs_not_cancellable": sum(1 for x in ss_rows if not x["cancellable_at_type_level"]),
            "single_sharing_col_pairs_not_cancellable": sum(1 for x in ss_cols if not x["cancellable_at_type_level"]),
            "single_sharer_details_rows": ss_rows[:40], "single_sharer_details_cols": ss_cols[:40]}


# ----------------------------------------------------------------------------------------------------------
# data files
# ----------------------------------------------------------------------------------------------------------
def canonical_configs(raw_configs):
    """dict canonical key -> (rows, cols) for a list of raw configurations"""
    out = {}
    seen_raw = set()
    for rows, cols in raw_configs:
        rk = (tuple(sorted(rows)), tuple(sorted(cols)))
        if rk in seen_raw:
            continue
        seen_raw.add(rk)
        assert G.is_complete_repeatfree(rows, cols), "the enumerator returned an incomplete configuration"
        out.setdefault(G.canon_key(rows, cols), (rows, cols))
    return out


def method_record(text, log_path=None, host=None):
    p = G.parse_enum_output(text)
    rec = {"summary": p["summary"], "per_m": {str(k): v for k, v in sorted(p["per_m"].items())}, "prune": p["prune"],
           "n_raw_configs": len(p["configs"]), "host": host}
    if log_path is not None:
        rec["log"] = str(Path(log_path).relative_to(HERE)) if Path(log_path).is_relative_to(HERE) else str(log_path)
        rec["log_sha256"] = sha256(log_path)
    return rec, p


FIRST_BUILD = ("first build of src/gd_enum_rf.cpp (sha256 254d10101e3a54702d8e0de68d054e624a7fe55cd2e0b8eea1dc83e8ab0c5cd9, file not kept); the search code "
               "is identical to the final source, which only added the orbit option and the weighted counters")


def build_data(rmax, seeds_text, msets_text, seeds_log=None, msets_log=None, host=None, extra=None, first_build=(), in_progress=(), no_mirror=False):
    """seeds_text = None writes a PARTIAL file (second organisation only, mirror cross-check not available)."""
    biplane_key = G.canon_key(*G.biplane_config())
    mrec, mp = method_record(msets_text, msets_log, host)
    cm = canonical_configs(mp["configs"])
    methods = {"msets_full": mrec}
    partial = seeds_text is None
    if not partial:
        srec, sp = method_record(seeds_text, seeds_log, host)
        cs = canonical_configs(sp["configs"])
        methods = {"seeds_w3b": srec, "msets_full": mrec}
        agree = set(cs) == set(cm)
    else:
        cs = cm
        agree = True
    for name, (text, log, h) in (extra or {}).items():
        rec, p = method_record(text, log, h)
        rec["canonical_configs_equal_to_primary"] = set(canonical_configs(p["configs"])) == set(cs)
        agree &= rec["canonical_configs_equal_to_primary"]
        methods[name] = rec
    for name, rec in methods.items():
        rec["build"] = FIRST_BUILD if name in first_build else "final source"
    configs = []
    for cf, (rows, cols) in sorted(cs.items(), key=lambda kv: (len(kv[1][0]), kv[0])):
        configs.append({"key": G.key_to_json(cf), "describe": describe({R: 1 for R in rows}, {K: 1 for K in cols}),
                        "is_kummer_biplane": cf == biplane_key, "analysis": analyse_config(rows, cols)})
    per_m, tot = expected_seed_counts(rmax)
    non_biplane = [c for c in configs if not c["is_kummer_biplane"]]
    s = mrec["summary"] if partial else methods["seeds_w3b"]["summary"]
    # an orbit-reduced run processes one representative per Stab(d)-orbit of absent sets; its weighted seed count
    # (orbit sizes) is the number of Wave 3b seeds covered
    n_seeds = None if partial else (s["wseeds"] if s.get("orbits") else s["seeds"])
    claim = (f"every reduced G_D-equivariant matrix factorisation of the Dwork sextic of rank <= {rmax} has the type configuration of the "
             f"Kummer (16,6,2) biplane (rank 16, all power degrees 3, psi = 0); for psi != 0 the rank is >= {rmax + 1}")
    if non_biplane:
        statement = f"{len(non_biplane)} configuration(s) other than the Kummer biplane of rank <= {rmax}: see configs"
    elif partial and no_mirror:
        statement = "SECOND ORGANISATION ONLY (no mirror run at this rank bound; a one-organisation result): " + claim
    elif partial:
        statement = "SECOND ORGANISATION ONLY (mirror cross-check in progress, not a two-method result yet): " + claim
    else:
        statement = claim
    out = {"rmax": rmax, "n_degree_vectors": 210, "n_seeds": n_seeds, "n_nodes": s["nodes"], "n_configs": len(configs), "configs": configs,
           "elapsed_s": s["wall_s"], "threads": s["threads"], "host": host or platform.node(),
           "mirror_cross_check": ("not run" if no_mirror else "in progress") if partial else "complete",
           "seeds_run_orbit_reduced": (None if partial else bool(s.get("orbits"))), "n_seeds_processed": (None if partial else s["seeds"]),
           "expected_seeds_closed_form": tot, "seed_count_matches_closed_form": (None if partial else n_seeds == tot),
           "methods": methods, "both_methods_agree": (None if partial else bool(agree)), "all_available_logs_agree": bool(agree),
           "n_non_biplane_configs": len(non_biplane), "in_progress": list(in_progress),
           "source": "src/gd_enum_rf.cpp", "source_sha256": sha256(HERE / "src" / "gd_enum_rf.cpp"),
           "repeat_free_by": ("gd_no_repeat_r21_lemma.py (a repeated power symbol forces rank >= 22); superseded by the stronger "
                              "gd_repeat_rank32_lemma.py of the parent thread (a repeat forces rank >= 32)"),
           "statement": statement}
    path = HERE / "data" / f"gd_rowfirst_configs_r{rmax}.json"
    path.write_text(json.dumps(out, default=str))
    return out, path


# ----------------------------------------------------------------------------------------------------------
# random partial states for the evaluation cross-check
# ----------------------------------------------------------------------------------------------------------
def random_state(rng, max_steps=12):
    """a Wave 3b seed with some rows removed, followed by a short random walk of exact-feasible additions, and
    sometimes a forbidden partner of the root"""
    d = rng.choice(G.DEGREE_VECTORS) if rng.random() < 0.7 else (3,) * 6
    m = rng.randrange(0, 5)
    M = tuple(sorted(rng.sample(G.PAIRS, m)))
    fs = []
    for (u, v) in M:
        fs.append(rng.choice([f for f in range(1, 6) if f != 6 - d[v]]))
        fs.append(rng.choice([f for f in range(1, 6) if f != 6 - d[u]]))
    rows, cols = G.seed_from(d, M, tuple(fs))
    rows = [rows[0]] + [R for R in rows[1:] if rng.random() < 0.85]
    for _ in range(rng.randrange(0, max_steps + 1)):
        defs = [dd for dd in G.feasible_candidates_ref(rows, cols, 40) if dd[3]]
        if not defs:
            break
        kind, idx, sym, cands = rng.choice(defs)
        T = rng.choice(cands)[0]
        if kind == "col":
            rows = rows + [T]
        else:
            cols = cols + [T]
    forb = []
    if rng.random() < 0.3:
        u, v = rng.choice(G.PAIRS)
        K = [col_type(rows[0], w, d[w]) for w in range(NV)]
        P = row_type(K[u], v, 6 - d[v])
        if P not in rows:
            forb.append(P)
    return rows, cols, forb


def make_eval_states(n=300, seed=20270101):
    rng = random.Random(seed)
    states = []
    for _ in range(n):
        rows, cols, forb = random_state(rng)
        rmax = rng.choice([16, 17, 18, 19, 20, 21, 24, 40])
        states.append({"rmax": rmax, "rows": [[R[0], list(R[1])] for R in rows], "cols": [[K[0], list(K[1])] for K in cols],
                       "forbidden": [[P[0], list(P[1])] for P in forb]})
    path = HERE / "data" / "gd_enum_eval_states.json"
    path.write_text(json.dumps({"seed": seed, "n": n, "states": states}))
    return path


# ----------------------------------------------------------------------------------------------------------
def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    cmd = argv[1]

    def opt(name, default=None):
        for i, a in enumerate(argv):
            if a == name and i + 1 < len(argv):
                return argv[i + 1]
        return default

    if cmd == "run":
        rmax = int(argv[2])
        threads = int(opt("--threads", "8"))
        (HERE / "logs").mkdir(exist_ok=True)
        extra = {}
        t0 = time.time()
        stext = G.run_cxx(["seeds", rmax, threads])
        slog = HERE / "logs" / f"task1b_seeds_w3b_r{rmax}_local.log"
        slog.write_text(stext)
        mtext = G.run_cxx(["msets", rmax, threads])
        mlog = HERE / "logs" / f"task1b_msets_full_r{rmax}_local.log"
        mlog.write_text(mtext)
        if "--orbits" in argv:
            otext = G.run_cxx(["seeds", rmax, threads, "--orbits=1"])
            olog = HERE / "logs" / f"task1b_seeds_w3b_orbits_r{rmax}_local.log"
            olog.write_text(otext)
            extra["seeds_w3b_orbits"] = (otext, olog, platform.node())
        out, path = build_data(rmax, stext, mtext, slog, mlog, platform.node(), extra)
        print(f"rmax {rmax}: seeds {out['n_seeds']}, nodes {out['n_nodes']}, configurations {out['n_configs']} (non-biplane {out['n_non_biplane_configs']}), "
              f"methods agree {out['both_methods_agree']}; wrote {path.name} ({time.time() - t0:.0f}s)")
        return 0
    if cmd == "ingest":
        rmax = int(argv[2])
        slog = Path(opt("--seeds-log")).resolve() if opt("--seeds-log") else None
        mlog = Path(opt("--msets-log")).resolve()
        host = opt("--host", "unknown")
        extra = {}
        for key, flag in (("seeds_w3b_orbits", "--seeds-orbits-log"), ("msets_full_orbits", "--msets-orbits-log"), ("msets_full_local", "--msets-local-log"),
                          ("seeds_w3b_local", "--seeds-local-log")):
            if opt(flag):
                lp = Path(opt(flag)).resolve()
                extra[key] = (lp.read_text(), lp, platform.node() if "local" in key else host)
        first_build = tuple(x for x in (opt("--first-build", "") or "").split(",") if x)
        pending = [argv[i + 1] for i, a in enumerate(argv) if a == "--pending" and i + 1 < len(argv)]
        out, path = build_data(rmax, slog.read_text() if slog else None, mlog.read_text(), slog, mlog, host, extra, first_build, pending,
                               no_mirror="--no-mirror" in argv)
        print(f"rmax {rmax}: seeds {out['n_seeds']}, nodes {out['n_nodes']}, configurations {out['n_configs']} (non-biplane {out['n_non_biplane_configs']}), "
              f"mirror cross-check {out['mirror_cross_check']}, logs agree {out['all_available_logs_agree']}, closed-form seed count ok {out['seed_count_matches_closed_form']}; "
              f"wrote {path.name}")
        return 0
    if cmd == "remote":
        rmax = int(argv[2])
        threads = int(opt("--threads", "24"))
        print("# exact commands used for the heavy runs (validation node, strictly inside the tag directory)")
        print(f"{REMOTE} 'mkdir -p {REMOTE_DIR}/src {REMOTE_DIR}/bin {REMOTE_DIR}/logs'")
        print(f"scp src/gd_enum_rf.cpp <validation-host>:{REMOTE_DIR}/src/")
        print(f"{REMOTE} 'cd {REMOTE_DIR} && g++ -O2 -std=c++20 -pthread src/gd_enum_rf.cpp -o bin/gd_enum_rf'")
        print(f"{REMOTE} 'cd {REMOTE_DIR} && nice -n 5 ./bin/gd_enum_rf seeds {rmax} {threads} > logs/seeds_w3b_r{rmax}.log'")
        print(f"{REMOTE} 'cd {REMOTE_DIR} && nice -n 5 ./bin/gd_enum_rf msets {rmax} {threads} > logs/msets_full_r{rmax}.log'")
        print(f"scp <validation-host>:{REMOTE_DIR}/logs/seeds_w3b_r{rmax}.log logs/task1b_seeds_w3b_r{rmax}_epyc.log")
        print(f"scp <validation-host>:{REMOTE_DIR}/logs/msets_full_r{rmax}.log logs/task1b_msets_full_r{rmax}_epyc.log")
        print(f"python3 gd_enum_r19_r20.py ingest {rmax} --seeds-log logs/task1b_seeds_w3b_r{rmax}_epyc.log --msets-log logs/task1b_msets_full_r{rmax}_epyc.log --host epyc9655")
        return 0
    if cmd == "make-eval-states":
        n = int(argv[2]) if len(argv) > 2 else 300
        print("wrote", make_eval_states(n))
        return 0
    if cmd == "analyse":
        data = json.loads(Path(argv[2]).read_text())
        for c in data["configs"]:
            cf = G.key_from_json(c["key"])
            rows = [T for T, _ in cf[0]]
            cols = [T for T, _ in cf[1]]
            a = analyse_config(rows, cols)
            a.pop("single_sharer_details_rows")
            a.pop("single_sharer_details_cols")
            print(json.dumps(a))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
