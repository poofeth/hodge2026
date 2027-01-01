#!/usr/bin/env python3
"""gd_lv_classify.py: classes of the configurations found by an n-symbol enumeration (Wave 3f).

  python3 gd_lv_classify.py LOG NSYM [--ranks=12,14] [--out=data/file.json] [--max-per-rank=N] [--dual]

Reads the CFG lines of an enumerator log (src/gd_enum_w3e.cpp or src/gd_enum_lv.cpp, msets mode, symbols
0..NSYM-1), groups them by rank, and for every rank computes the classes under permutations of the NSYM symbols
and translations (and the duality rows <-> columns with --dual), with for every class: one representative, the
number of raw configurations, the (u, v)-cycle types, the level profiles of Theorem 18 for every symbol w (levels
T_w mod 6, i.e. z an inactive symbol), the number of connected components, and a recognition of the tensor shapes
  K_n(d)                      (rank 2^(n-1)),
  C_k (x) K_(n-2)             (one pair of symbols carries k-cycles only, all other pairs 2-cycles),
  X (x) K_1                   (some symbol w has exactly two levels of equal rank that are translates of each
                               other by the w-cells, all w-degrees equal on the rows of one level).
Every representative is re-verified to be a complete repeat-free configuration, and Theorem 18 is checked on it.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402


def tensor_k1_symbols(rows, cols, syms):
    """symbols w such that the configuration is X (x) K_1(d) with the rank-one factor in the symbol w:
    two levels of equal rank, all rows of one level have the same w-degree d and the rows of the other 6 - d"""
    out = []
    rl, cl = L.links(rows, cols, syms)
    zi = next(z for z in range(L.NV) if z not in syms)
    for w in syms:
        dec = L.level_decomposition(rows, cols, zi, w)
        if len(dec) != 2:
            continue
        (la, (ra, ca)), (lb, (rb, cb)) = sorted(dec.items())
        if len(ra) != len(rb):
            continue
        da = {rl[R][w][1] for R in ra}
        db = {rl[R][w][1] for R in rb}
        if len(da) == 1 and len(db) == 1 and next(iter(da)) + next(iter(db)) == 6:
            out.append((w, next(iter(da))))
    return out


def describe(rows, cols, syms):
    syms = tuple(sorted(syms))
    n = len(syms)
    rl, cl = L.links(rows, cols, syms)
    cyc = {f"{u}{v}": list(L.cycle_type(rows, cols, u, v, (rl, cl))) for u, v in itertools.combinations(syms, 2)}
    long_pairs = [k for k, v in cyc.items() if any(x > 2 for x in v)]
    t18 = L.check_theorem18(rows, cols, syms)
    zi = next((z for z in range(L.NV) if z not in syms), None)
    prof = {str(w): list(t18["profiles"][(zi, w)]) for w in syms} if zi is not None else {}
    comps = L.components(rows, cols, syms)
    kind = "other"
    if not long_pairs and len(rows) == 2 ** (n - 1):
        kind = "koszul"
    elif len(long_pairs) == 1 and len(set(cyc[long_pairs[0]])) == 1 and len(rows) == cyc[long_pairs[0]][0] * 2 ** (n - 2):
        kind = f"cycle{cyc[long_pairs[0]][0]}_tensor_koszul"
    k1 = tensor_k1_symbols(rows, cols, syms) if zi is not None else []
    lcm = L.row_cycle_lengths(rows, cols, syms, (rl, cl))
    defect = Counter(sum(1 for x in lcm[R].values() if x > 2) for R in rows)
    return {"rank": len(rows), "kind": kind, "cycle_types": cyc, "long_pairs": long_pairs, "level_profiles": prof, "theorem18_ok": bool(t18["ok"]),
            "n_components": len(comps), "tensor_K1": [[w, d] for w, d in k1],
            "row_defects": sorted(defect.items()), "degree_multiset": sorted(Counter(rl[R][u][1] for R in rows for u in syms).items())}


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    log, n = Path(argv[0]), int(argv[1])
    ranks = next(([int(x) for x in a.split("=", 1)[1].split(",")] for a in argv if a.startswith("--ranks=")), None)
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    cap = next((int(a.split("=", 1)[1]) for a in argv if a.startswith("--max-per-rank=")), None)
    use_dual = "--dual" in argv
    syms = tuple(range(n))
    t0 = time.time()
    by_rank = defaultdict(list)
    h = hashlib.sha256()
    lines = []
    with open(log) as f:
        for line in f:
            if line.startswith("CFG "):
                lines.append(line.strip())
    for line in sorted(lines):
        h.update((line + "\n").encode())
        r = int(line.split()[1])
        if ranks is None or r in ranks:
            by_rank[r].append(line)
    rec = {"log": log.name, "nsym": n, "raw_configurations": len(lines), "sorted_cfg_sha256": h.hexdigest(),
           "raw_by_rank": {str(r): c for r, c in sorted(Counter(int(x.split()[1]) for x in lines).items())}, "dual_identified": use_dual, "ranks": {}}
    for r in sorted(by_rank):
        classes = {}
        todo = by_rank[r] if cap is None else by_rank[r][:cap]
        for line in todo:
            rows, cols = L.parse_cfg(line)
            key = L.canonical_form(rows, cols, syms, use_dual=use_dual)
            if key not in classes:
                classes[key] = {"raw": 0, "rep": line}
            classes[key]["raw"] += 1
        items = []
        for key, v in sorted(classes.items()):
            rows, cols = L.parse_cfg(v["rep"])
            assert L.is_configuration(rows, cols, syms) and not L.has_foreign_cells(rows, cols, syms)
            d = describe(rows, cols, syms)
            d["raw"] = v["raw"]
            d["rep"] = v["rep"]
            items.append(d)
        kinds = Counter(d["kind"] for d in items)
        rec["ranks"][str(r)] = {"raw": len(by_rank[r]), "classified_raw": len(todo), "classes": len(items), "kinds": dict(kinds),
                                "tensor_K1_classes": sum(1 for d in items if d["tensor_K1"]),
                                "level_profile_census": Counter(json.dumps(sorted(d["level_profiles"].values())) for d in items).most_common(),
                                "long_pair_count_census": sorted(Counter(len(d["long_pairs"]) for d in items).items()),
                                "theorem18_all_ok": all(d["theorem18_ok"] for d in items), "items": items}
        print(f"rank {r}: raw {len(by_rank[r])}, classes {len(items)}, kinds {dict(kinds)}, X(x)K_1 classes {rec['ranks'][str(r)]['tensor_K1_classes']}, "
              f"profiles {rec['ranks'][str(r)]['level_profile_census'][:6]}, t18 {rec['ranks'][str(r)]['theorem18_all_ok']}  [{time.time() - t0:.1f}s]", flush=True)
    rec["elapsed_s"] = round(time.time() - t0, 1)
    if out:
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        Path(out).write_text(json.dumps(rec, indent=1))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
