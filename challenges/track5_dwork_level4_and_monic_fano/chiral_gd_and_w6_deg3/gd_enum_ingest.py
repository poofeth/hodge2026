#!/usr/bin/env python3
"""gd_enum_ingest.py: ingest the logs of src/gd_enum_ss.cpp runs (second organisation with the single-sharer rule and
a choice of branching heuristic) into data/gd_ss_enum_r<RMAX>.json, checking that every configuration found is
complete and repeat-free by recomputation (lib/gdtypes.py) and canonically equal to the Kummer biplane of
data/gd_rowfirst_configs_r18.json.

Usage: python3 gd_enum_ingest.py RMAX LOG [LOG ...] [--host=NAME]
Each log is one complete run (a SUMMARY line); several logs for the same RMAX (different branchings or ss flags) are
recorded as independent methods that must agree on the set of configurations.  The weighted totals of orbit-reduced
runs are checked against the closed forms 210 * sum_m C(15, m) (cases) used by Wave 3c."""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
from gdtypes import canonical_form, config_from_key, describe  # noqa: E402

SRC = HERE / "src" / "gd_enum_ss.cpp"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def expected_case_count(rmax):
    return 210 * sum(math.comb(15, m) for m in range(0, rmax - 16 + 1))


def canon_key(rows, cols):
    return canonical_form({R: 1 for R in rows}, {K: 1 for K in cols})


def main(argv):
    rmax = int(argv[1])
    logs = [a for a in argv[2:] if not a.startswith("--")]
    host = next((a.split("=")[1] for a in argv if a.startswith("--host=")), "epyc9655")
    biplane_rows, biplane_cols = G.biplane_config()
    bkey = canon_key(biplane_rows, biplane_cols)
    methods = []
    all_keys = set()
    ok = True
    for lg in logs:
        text = Path(lg).read_text()
        parsed = G.parse_enum_output(text)
        s = parsed["summary"]
        if s is None or s.get("rmax") != rmax:
            raise SystemExit(f"{lg}: no SUMMARY line for rmax {rmax}")
        cfgs = parsed["configs"]
        keys = []
        for rows, cols in cfgs:
            assert G.is_complete_repeatfree(rows, cols), "stored configuration is not complete repeat-free"
            keys.append(canon_key(rows, cols))
        uniq = set(keys)
        all_keys |= uniq
        m = {"log": str(Path(lg).name), "log_sha256": sha256(lg), "summary": s, "prune": parsed["prune"], "per_m": parsed["per_m"],
             "n_configs_raw": len(cfgs), "n_configs_canonical": len(uniq), "all_biplane": all(k == bkey for k in uniq),
             "wcases_matches_closed_form": (s.get("wcases") == expected_case_count(rmax)) if s.get("orbits") else (s.get("cases") == expected_case_count(rmax)),
             "heaviest_degree_vector": max(parsed["per_d"], key=lambda r: r["nodes"]) if parsed["per_d"] else None, "host": host}
        ok &= m["all_biplane"] and m["wcases_matches_closed_form"] and len(uniq) == 1
        methods.append(m)
        print(f"{Path(lg).name}: nodes={s['nodes']} wall={s.get('wall_s')}s ss={s.get('ss')} branch={s.get('branch')} configs={len(uniq)} biplane={m['all_biplane']} closed_form={m['wcases_matches_closed_form']}")
    agree = len({tuple(sorted(json.dumps(k, default=str) for k in [kk])) for kk in all_keys}) <= 1
    data = {"rmax": rmax, "source": "src/gd_enum_ss.cpp", "source_sha256": sha256(SRC), "n_methods": len(methods), "methods": methods,
            "methods_agree": bool(len(all_keys) == 1 and all(m["n_configs_canonical"] == 1 for m in methods)),
            "n_configs": len(all_keys), "configs": [{"key": G.key_to_json(k), "is_kummer_biplane": k == bkey, "describe": describe(*config_from_key(k))} for k in all_keys],
            "repeat_free_by": "gd_repeat_rank32_lemma.py (Wave 3c Theorem 7: a repeat forces rank >= 32), so ranks <= 31 are repeat-free and multiplicity-free",
            "statement": (f"every reduced G_D-equivariant matrix factorisation of the Dwork sextic of rank <= {rmax} has the type configuration of the Kummer (16,6,2) biplane "
                          f"(rank 16, all power degrees 3, psi = 0); for psi != 0 the rank is >= {rmax + 1}") if ok else "NOT ESTABLISHED: see methods",
            "all_ok": bool(ok and len(all_keys) == 1), "ingested_at": time.strftime("%Y-%m-%d %H:%M:%S")}
    out = HERE / "data" / f"gd_ss_enum_r{rmax}.json"
    out.write_text(json.dumps(data, indent=1, default=str))
    print("wrote", out.name, "all_ok =", data["all_ok"], "methods_agree =", data["methods_agree"], "agree_flag", agree)
    return 0 if data["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
