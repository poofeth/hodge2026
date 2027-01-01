#!/usr/bin/env python3
"""gd_lv_cross.py: compares two class files of gd_lv_classify.py rank by rank (Wave 3f).

  python3 gd_lv_cross.py A.json B.json NSYM RANKS [--out=FILE]

For every rank of the comma separated list RANKS the canonical forms (permutations of the NSYM symbols and
translations) of the class representatives of A and B are recomputed and the two sets are compared.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402


def keys(js, rank, n):
    return {L.canonical_form(*L.parse_cfg(d["rep"]), range(n)) for d in js["ranks"][rank]["items"]}


def main(argv):
    a, b, n = json.loads(Path(argv[0]).read_text()), json.loads(Path(argv[1]).read_text()), int(argv[2])
    out = next((x.split("=", 1)[1] for x in argv if x.startswith("--out=")), None)
    rec = {"a": Path(argv[0]).name, "b": Path(argv[1]).name, "nsym": n, "ranks": {}}
    ok = True
    for rank in argv[3].split(","):
        ka, kb = keys(a, rank, n), keys(b, rank, n)
        rec["ranks"][rank] = {"classes_a": len(ka), "classes_b": len(kb), "common": len(ka & kb), "identical": ka == kb}
        ok = ok and ka == kb
        print(f"rank {rank}: {len(ka)} and {len(kb)} classes, common {len(ka & kb)}, identical {ka == kb}")
    rec["all_identical"] = ok
    if out:
        Path(out).write_text(json.dumps(rec, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
