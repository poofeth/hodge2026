#!/usr/bin/env python3
"""gd_enum_ingest_w3e.py: ingest complete runs of the repeat-free enumerator (src/gd_enum_ss.cpp of Wave 3d, or
src/gd_enum_md.cpp of Wave 3e) into data/gd_ss_enum_r<RMAX>.json.

For every log: the SUMMARY line must be present and carry the right RMAX; the weighted number of cases of an
orbit-reduced run must equal the closed form 210 * sum_{m <= RMAX - 16} C(15, m); every configuration found is
re-verified from the definitions (complete, repeat-free: lib/gdenum_ref.py) and compared canonically (S_6, base
point and duality: lib/gdtypes.py) with the Kummer (16, 6, 2) biplane of data/gd_rowfirst_configs_r18.json.
Host strings: the logs are scanned for host names, addresses and login strings and the ingestion refuses a log
that contains one; the data file records no host name (only the neutral label given with --label=).

Usage: python3 gd_enum_ingest_w3e.py RMAX LOG [LOG ...] [--label=TEXT] [--source=src/<file>.cpp] [--out=<file name in data/>]
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdenum_ref as G  # noqa: E402
from gdtypes import canonical_form, config_from_key, describe  # noqa: E402

# generic patterns only (no provider or machine name is written here): IPv4 addresses, login strings user@host,
# ssh relay names, local host names, absolute home paths
HOST_PATTERNS = [r"\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b", r"[A-Za-z0-9_.-]+@[A-Za-z0-9_.-]+", r"\bssh\d*\b", r"\.local\b", r"/root/", r"/Users/", r"/home/"]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def host_strings(text):
    hits = []
    for pat in HOST_PATTERNS:
        hits += re.findall(pat, text)
    return hits


def expected_case_count(rmax, mmin=0, mmax=None):
    top = rmax - 16 if mmax is None else min(mmax, rmax - 16)
    return 210 * sum(math.comb(15, m) for m in range(mmin, top + 1))


def canon_key(rows, cols):
    return canonical_form({R: 1 for R in rows}, {K: 1 for K in cols})


def ingest(rmax, logs, label="shared validation node (address in the workspace manifest, not recorded here)", source="src/gd_enum_ss.cpp", out_name=None):
    biplane_rows, biplane_cols = G.biplane_config()
    bkey = canon_key(biplane_rows, biplane_cols)
    methods, all_keys, ok = [], set(), True
    for lg in logs:
        text = Path(lg).read_text()
        hs = host_strings(text)
        if hs:
            raise SystemExit(f"{lg}: host strings present ({hs[:3]}); sanitise the log first")
        parsed = G.parse_enum_output(text)
        s = parsed["summary"]
        if s is None or s.get("rmax") != rmax:
            raise SystemExit(f"{lg}: no SUMMARY line for rmax {rmax}")
        keys = []
        for rows, cols in parsed["configs"]:
            assert G.is_complete_repeatfree(rows, cols), "stored configuration is not complete repeat-free"
            keys.append(canon_key(rows, cols))
        uniq = set(keys)
        all_keys |= uniq
        full_range = s.get("dlo", 0) == 0 and s.get("dhi", 210) == 210 and s.get("mmin", 0) == 0 and s.get("mmax", rmax - 16) == rmax - 16
        closed = (s.get("wcases") if s.get("orbits") else s.get("cases")) == expected_case_count(rmax)
        pm_nodes = sum(v.get("nodes", 0) for v in parsed["per_m"].values())
        pd_nodes = sum(r.get("nodes", 0) for r in parsed["per_d"])
        m = {"log": Path(lg).name, "log_sha256": sha256(lg), "summary": s, "prune": parsed["prune"], "per_m": parsed["per_m"],
             "n_configs_raw": len(parsed["configs"]), "n_configs_canonical": len(uniq), "all_biplane": all(k == bkey for k in uniq),
             "complete_range": bool(full_range), "wcases_matches_closed_form": bool(closed),
             "node_totals_consistent": bool(pm_nodes == s.get("nodes") == pd_nodes),
             "heaviest_degree_vector": max(parsed["per_d"], key=lambda r: r["nodes"]) if parsed["per_d"] else None, "run_on": label}
        ok &= m["all_biplane"] and closed and full_range and len(uniq) == 1 and m["node_totals_consistent"]
        methods.append(m)
        print(f"{Path(lg).name}: nodes={s['nodes']} wall={s.get('wall_s')}s ss={s.get('ss')} branch={s.get('branch')} configs={len(uniq)} "
              f"biplane={m['all_biplane']} closed_form={closed} complete_range={full_range} totals_consistent={m['node_totals_consistent']}")
    src = HERE / source
    data = {"rmax": rmax, "source": source, "source_sha256": sha256(src) if src.exists() else None, "n_methods": len(methods), "methods": methods,
            "methods_agree": bool(len(all_keys) == 1 and all(m["n_configs_canonical"] == 1 for m in methods)),
            "n_configs": len(all_keys),
            "configs": [{"key": G.key_to_json(k), "is_kummer_biplane": k == bkey, "describe": describe(*config_from_key(k))} for k in all_keys],
            "repeat_free_by": "Wave 3c Theorem 7 (a repeat forces rank >= 32) and Wave 3b Theorem 1 (multiplicity n forces rank >= 16 n): ranks <= 31 are repeat-free and multiplicity-free",
            "statement": (f"every reduced G_D-equivariant matrix factorisation of the Dwork sextic of rank <= {rmax} has the type configuration of the Kummer (16,6,2) biplane "
                          f"(rank 16, all power degrees 3, psi = 0); for psi != 0 the rank is >= {rmax + 1}") if ok else "NOT ESTABLISHED: see methods",
            "all_ok": bool(ok and len(all_keys) == 1), "ingested_at": time.strftime("%Y-%m-%d %H:%M:%S")}
    out = HERE / "data" / (out_name or f"gd_ss_enum_r{rmax}.json")
    out.write_text(json.dumps(data, indent=1, default=str))
    print("wrote", out.name, "all_ok =", data["all_ok"], "methods_agree =", data["methods_agree"])
    return data


def main(argv):
    rmax = int(argv[1])
    logs = [a for a in argv[2:] if not a.startswith("--")]
    label = next((a.split("=", 1)[1] for a in argv if a.startswith("--label=")), None)
    source = next((a.split("=", 1)[1] for a in argv if a.startswith("--source=")), "src/gd_enum_ss.cpp")
    out_name = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    data = ingest(rmax, logs, **({"label": label} if label else {}), source=source, out_name=out_name)
    return 0 if data["all_ok"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
