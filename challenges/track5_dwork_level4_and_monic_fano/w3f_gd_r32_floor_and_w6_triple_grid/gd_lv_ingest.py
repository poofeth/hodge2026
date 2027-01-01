#!/usr/bin/env python3
"""gd_lv_ingest.py: digests of enumerator logs (Wave 3f) and the merged record data/gd_lv_enum.json.

  python3 gd_lv_ingest.py digest LOG [--out=FILE.json] [--keep-cfg=N]      one log -> one digest record
  python3 gd_lv_ingest.py merge [DIGEST_DIR]                               all digests -> data/gd_lv_enum.json

A digest holds: the SUMMARY, PRUNE and LEVELRULE lines as dictionaries, the per-|M| table, the number of D lines and
the consistency of their node totals with the summary, the number of CFG lines by rank, the sha256 of the sorted
CFG lines (so that two runs can be compared without keeping 40 MB of configurations), the sha256 of the log itself,
up to N configurations per rank verbatim (default: all if there are at most 4 in total, otherwise one per rank),
and for six-symbol logs the verdict "every configuration is the Kummer biplane" (rank 16, degree multiset {3},
all (u, v)-cycles of length 2, and 16 = 8 + 8 in every level decomposition).  A log that contains an IPv4 address,
a login string or a relay host name is refused.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from collections import Counter
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402

BAD = re.compile(r"(?<![\d.])(?:\d{1,3}\.){3}\d{1,3}(?![\d.])|\b[A-Za-z0-9_-]+@[A-Za-z0-9.-]+\b|\bssh\d+\.[a-z0-9.-]+\b|/(?:ro" + "ot|ho" + "me)/")


def kv_line(line):
    out = {}
    for tok in line.split()[1:]:
        if "=" not in tok:
            continue
        k, v = tok.split("=", 1)
        try:
            out[k] = int(v)
        except ValueError:
            try:
                out[k] = float(v)
            except ValueError:
                out[k] = v
    return out


def is_biplane(rows, cols):
    if len(rows) != 16 or not L.is_configuration(rows, cols, range(6)):
        return False
    rl, _ = L.links(rows, cols, range(6))
    if {rl[R][u][1] for R in rows for u in range(6)} != {3}:
        return False
    t = L.check_theorem18(rows, cols, range(6))
    return t["ok"] and set(t["profiles"].values()) == {(8, 8)} and all(set(L.cycle_type(rows, cols, u, v)) == {2} for u in range(6) for v in range(u + 1, 6))


def digest(path, keep=None):
    path = Path(path)
    raw = path.read_bytes()
    text = raw.decode(errors="replace")
    if BAD.search(text):
        raise SystemExit(f"refused: {path.name} contains an address-like string")
    rec = {"log": path.name, "log_sha256": hashlib.sha256(raw).hexdigest(), "summary": None, "prune": None, "levelrule": None, "per_m": {}, "n_d_lines": 0}
    cfg, dnodes, dfound = [], 0, 0
    for line in text.splitlines():
        if line.startswith("CFG "):
            cfg.append(line.strip())
        elif line.startswith("SUMMARY"):
            rec["summary"] = kv_line(line)
        elif line.startswith("PRUNE"):
            rec["prune"] = kv_line(line)
        elif line.startswith("LEVELRULE"):
            rec["levelrule"] = kv_line(line)
        elif line.startswith("M "):
            rec["per_m"][line.split()[1]] = kv_line(" ".join(["M"] + line.split()[2:]))
        elif line.startswith("D "):
            rec["n_d_lines"] += 1
            d = kv_line(" ".join(["D"] + line.split()[8:]))
            dnodes += d.get("nodes", 0)
            dfound += d.get("found", 0)
    s = rec["summary"] or {}
    rec["complete"] = bool(s) and s.get("capped_cases", 0) == 0
    rec["d_lines_consistent"] = bool(s) and dnodes == s.get("nodes") and dfound == s.get("found_raw")
    rec["per_m_consistent"] = bool(s) and sum(v.get("nodes", 0) for v in rec["per_m"].values()) == s.get("nodes")
    ns, rmax = s.get("nsym", 6), s.get("rmax")
    if s and s.get("mode") == "msets" and s.get("orbits") == 1 and s.get("dlo") == 0:
        npairs = ns * (ns - 1) // 2
        nd = comb(ns + 4, 4)                                           # sorted degree vectors in [1, 5]^ns
        mmax = min(rmax - (1 + npairs), npairs)
        rec["closed_form_wcases"] = nd * sum(comb(npairs, m) for m in range(0, mmax + 1))
        rec["wcases_match_closed_form"] = rec["closed_form_wcases"] == s.get("wcases") and s.get("dhi") == nd and s.get("mmax") == mmax
    cfg.sort()
    h = hashlib.sha256()
    for line in cfg:
        h.update((line + "\n").encode())
    rec["n_cfg"] = len(cfg)
    rec["cfg_by_rank"] = {str(r): c for r, c in sorted(Counter(int(x.split()[1]) for x in cfg).items())}
    rec["sorted_cfg_sha256"] = h.hexdigest()
    if keep is None:
        keep = len(cfg) if len(cfg) <= 4 else 1
    kept, seen = [], Counter()
    for line in cfg:
        r = int(line.split()[1])
        if seen[r] < keep:
            kept.append(line)
            seen[r] += 1
    rec["cfg_kept"] = kept
    if ns == 6 and len(cfg) <= 4:
        rec["all_biplane"] = bool(cfg) and all(is_biplane(*L.parse_cfg(x)) for x in cfg)
    return rec


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    if argv[0] == "digest":
        out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
        keep = next((int(a.split("=", 1)[1]) for a in argv if a.startswith("--keep-cfg=")), None)
        rec = digest(argv[1], keep)
        txt = json.dumps(rec, indent=1)
        if out:
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_text(txt)
        s = rec["summary"] or {}
        print(f"{rec['log']}: rmax={s.get('rmax')} nsym={s.get('nsym')} nodes={s.get('nodes')} cfg_by_rank={rec['cfg_by_rank']} complete={rec['complete']} "
              f"closed_form={rec.get('wcases_match_closed_form')} biplane_only={rec.get('all_biplane')}")
        return 0
    if argv[0] == "merge":
        ddir = Path(argv[1]) if len(argv) > 1 else HERE / "logs" / "remote" / "digests"
        recs = {}
        for p in sorted(ddir.glob("*.json")):
            r = json.loads(p.read_text())
            recs[r["log"]] = r
        (HERE / "data").mkdir(exist_ok=True)
        (HERE / "data" / "gd_lv_enum.json").write_text(json.dumps({"digests": recs}, indent=1))
        print(f"merged {len(recs)} digests into data/gd_lv_enum.json")
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
