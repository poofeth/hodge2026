#!/usr/bin/env python3
"""gd_lv_seeds.py: seed files for the mode lvseeds of src/gd_enum_lv.cpp (Wave 3f).

  python3 gd_lv_seeds.py CLASSES.json RANK RMAX OUT [--lock] [--lockspec=z,w,l] [--kind=K] [--not-kind=K1,K2]
                                                     [--connected] [--limit=N] [--prefix=ID]

CLASSES.json is an output of gd_lv_classify.py for four symbols (0..3).  Every class of the given rank (and kind,
if --kind is given) becomes one seed block: its representative, as a sub-configuration of a six-symbol
configuration on the symbols 0..3, to be completed to rank <= RMAX.  With --lock the block carries LOCK 4 5 0: all
types of the seed have level rho_5 - rho_4 = 0, and no further generator of that level may be added, which is the
search for the configurations in which the seed is a whole level of the pair (4, 5).  For three-symbol classes
(symbols 0, 1, 2) completed in four symbols use --lockspec=5,3,0 (z = 5 is not an active symbol, w = 3: the level is
the coordinate T_3 mod 6) and run the enumerator with --nsym=4.

Completeness of the seed list (Theorem 18): in a six-symbol configuration every level of a pair {z, w} is a
configuration in the other four symbols, a level of rank < 16 is connected, and the classes are taken up to
permutations of the four symbols and translations, which extend to symmetries of the six-symbol problem (the
permutations of {0,1,2,3} fix the symbols 4, 5 and hence the level function).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def main(argv):
    if len(argv) < 4:
        print(__doc__)
        return 2
    cls, rank, rmax, out = Path(argv[0]), argv[1], int(argv[2]), Path(argv[3])
    lock = "--lock" in argv
    kind = next((a.split("=", 1)[1] for a in argv if a.startswith("--kind=")), None)
    limit = next((int(a.split("=", 1)[1]) for a in argv if a.startswith("--limit=")), None)
    prefix = next((a.split("=", 1)[1] for a in argv if a.startswith("--prefix=")), f"r{rank}")
    lockspec = next((a.split("=", 1)[1].replace(",", " ") for a in argv if a.startswith("--lockspec=")), "4 5 0")
    kinds_not = next((a.split("=", 1)[1].split(",") for a in argv if a.startswith("--not-kind=")), [])
    connected_only = "--connected" in argv
    items = json.loads(cls.read_text())["ranks"][rank]["items"]
    if kind:
        items = [d for d in items if d["kind"] == kind]
    items = [d for d in items if d["kind"] not in kinds_not and (not connected_only or d["n_components"] == 1)]
    if limit:
        items = items[:limit]
    lines = []
    for i, d in enumerate(items):
        tok = d["rep"].split()
        lines.append(f"SEED {prefix}_{i} RMAX {rmax}" + (f" LOCK {lockspec}" if lock else ""))
        k = 2
        while k < len(tok):
            lines.append(" ".join(tok[k:k + 8]))
            k += 8
        lines.append("END")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n")
    print(f"wrote {out}: {len(items)} seeds of rank {rank}, RMAX {rmax}, lock {lock}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
