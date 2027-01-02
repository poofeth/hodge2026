#!/usr/bin/env python3
"""gd_ms_seeds.py: seed files for src/gd_ms_enum.cpp (multiset enumerator, Wave 3h) and the digest of its output.

  python3 gd_ms_seeds.py double NSYM RMAX OUT          DOUBLE-ROW seeds: the row ZERO with multiplicity two and, for
                                                       every active symbol u, two column copies on the u-line of ZERO at
                                                       degrees d_u <= d'_u (15 pairs per symbol; the 6-tuple of pairs is
                                                       non-decreasing, S_n symmetry).  Complete for every multiset
                                                       RA-configuration with a double row: both copies of the double row
                                                       are matched on every line to two column copies in [-5, -1].
  python3 gd_ms_seeds.py root NSYM RMAX OUT            root seeds of Wave 3g (one row, one column per symbol)
  python3 gd_ms_seeds.py repeat NSYM RMAX OUT          repeat seeds of Wave 3g (two columns of symbol 0)
  python3 gd_ms_seeds.py msuperset RMAX CFGFILE OUT [--maxmult=2]
                                                       superset seeds of every configuration (one CFG line per line of
                                                       CFGFILE): the configuration plus one further generator copy joined
                                                       to it by a power cell (a new type, or a second copy of a type of
                                                       multiplicity one).  Every RA-configuration X that contains Y
                                                       properly with rank(X) < rank(Y) + 16 contains one of them.
  python3 gd_ms_seeds.py digest LOG [--out=FILE] [--nsym=N] [--shift=0|1] [--transpose=0|1]
                                                       validity (N1 with multiplicity), classes under permutations of the
                                                       active symbols and translations (optionally the shift and the
                                                       transposition), recognition of the doubled biplane, statistics
"""
from __future__ import annotations

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402
import gdmulti as MU  # noqa: E402


def fmt(tag, T):
    return f"{tag} {T[0]} " + " ".join(str(x) for x in T[1])


PAIRS = [(d1, d2) for d1 in range(1, 6) for d2 in range(d1, 6)]          # 15 pairs d <= d'


def double_seeds(ns, rmax):
    out = []
    for combo in itertools.combinations_with_replacement(range(len(PAIRS)), ns):
        name = "dbl_" + "_".join(f"{PAIRS[i][0]}{PAIRS[i][1]}" for i in combo)
        lines = [f"SEED {name} RMAX {rmax} NSYM {ns}", fmt("R", G.ZERO), fmt("R", G.ZERO)]
        for u, i in enumerate(combo):
            d1, d2 = PAIRS[i]
            lines.append(fmt("C", G.add_e(G.ZERO, u, -d1)))
            lines.append(fmt("C", G.add_e(G.ZERO, u, -d2)))
        lines.append("END")
        out.append("\n".join(lines))
    return out


def root_seeds(ns, rmax):
    out = []
    for d in itertools.combinations_with_replacement(range(1, 6), ns):
        lines = [f"SEED root_{''.join(map(str, d))} RMAX {rmax} NSYM {ns}", fmt("R", G.ZERO)]
        for u in range(ns):
            lines.append(fmt("C", G.add_e(G.ZERO, u, -d[u])))
        lines.append("END")
        out.append("\n".join(lines))
    return out


def repeat_seeds(ns, rmax):
    out = []
    for d1 in range(1, 5):
        for d2 in range(d1 + 1, 6):
            for d in itertools.combinations_with_replacement(range(1, 6), ns - 1):
                lines = [f"SEED rep_{d1}{d2}_{''.join(map(str, d))} RMAX {rmax} NSYM {ns}", fmt("R", G.ZERO),
                         fmt("C", G.add_e(G.ZERO, 0, -d1)), fmt("C", G.add_e(G.ZERO, 0, -d2))]
                for i, u in enumerate(range(1, ns)):
                    lines.append(fmt("C", G.add_e(G.ZERO, u, -d[i])))
                lines.append("END")
                out.append("\n".join(lines))
    return out


def superset_seeds(rows, cols, rmax, tag, maxmult=2, ns=6):
    """Y plus one further generator copy joined to Y by a power cell: a new row type K + f e_u (K a column of Y) or a
    new column type R - d e_u, or a second copy of a present type of multiplicity one (which has power cells with Y
    already).  Complete for the supersets X of Y with rank(X) < rank(Y) + 16: if no copy of X outside Y had a power
    cell with a generator of Y, the copies outside Y would be matched among themselves on every line, so X - Y would be
    an RA-configuration, of rank >= 16."""
    rc, cc = Counter(rows), Counter(cols)
    out = []
    base = [fmt("R", T) for T in sorted(rows)] + [fmt("C", T) for T in sorted(cols)]
    seen_r, seen_c = set(), set()
    for K in sorted(cc):
        for u in range(ns):
            for f in range(1, 6):
                R = G.add_e(K, u, f)
                if rc.get(R, 0) < maxmult and R not in seen_r:
                    seen_r.add(R)
                    out.append("\n".join([f"SEED {tag}_xr{len(seen_r)} RMAX {rmax} NSYM {ns}"] + base + [fmt("R", R), "END"]))
    for R in sorted(rc):
        for u in range(ns):
            for d in range(1, 6):
                K = G.add_e(R, u, -d)
                if cc.get(K, 0) < maxmult and K not in seen_c:
                    seen_c.add(K)
                    out.append("\n".join([f"SEED {tag}_xc{len(seen_c)} RMAX {rmax} NSYM {ns}"] + base + [fmt("C", K), "END"]))
    return out


def digest(path, ns=6, use_shift=False, use_transpose=False):
    results, cfgs, summary = [], [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith("RESULT"):
            results.append(dict(x.split("=", 1) for x in line.split()[1:]))
        elif line.startswith("SEEDCFG"):
            cfgs.append((line.split()[1], G.parse_cfg(line)))
        elif line.startswith("SUMMARY"):
            summary = dict(x.split("=", 1) for x in line.split()[1:])
    syms = range(ns)
    dbl_key = MU.canonical_form(*MU.doubled_biplane(), syms=range(6), use_shift=use_shift, use_transpose=use_transpose) if ns == 6 else None
    by_rank, classes, raw = Counter(), {}, set()
    for sid, (rows, cols) in cfgs:
        assert G.is_ra_configuration(rows, cols, syms), f"not an RA-configuration: {sid}"
        r = len(rows)
        by_rank[r] += 1
        raw.add((tuple(sorted(rows)), tuple(sorted(cols))))
        key = MU.canonical_form(rows, cols, syms, use_shift, use_transpose)
        c = classes.setdefault((r, key), {"count": 0, "rep": MU.cfg_line(rows, cols), "max_mult": MU.max_mult(rows, cols),
                                          "repeats": len(MU.repeats(rows, cols, syms)), "seeds": set(), "name": "doubled biplane" if key == dbl_key else ""})
        c["count"] += 1
        c["seeds"].add(sid)
    rec = {"n_seeds": len(results), "nodes": sum(int(x["nodes"]) for x in results), "capped": sum(int(x["capped"]) for x in results),
           "complete": summary is not None and int(summary["seeds"]) == len(results), "summary": summary,
           "raw_by_rank": dict(sorted(by_rank.items())), "distinct_raw": len(raw),
           "classes_by_rank": dict(sorted(Counter(r for (r, _k) in classes).items())),
           "classes_with_double_by_rank": dict(sorted(Counter(r for (r, _k), c in classes.items() if c["max_mult"] >= 2).items())),
           "heaviest": max(((int(x["nodes"]), x["id"]) for x in results), default=None),
           "classes": [{"rank": r, "count": c["count"], "max_mult": c["max_mult"], "repeats": c["repeats"], "n_seeds": len(c["seeds"]), "name": c["name"], "rep": c["rep"]}
                       for (r, _k), c in sorted(classes.items(), key=lambda kv: (kv[0][0], kv[1]["rep"]))]}
    return rec


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    opt = lambda name, default: next((x.split("=", 1)[1] for x in argv if x.startswith(f"--{name}=")), default)  # noqa: E731
    if argv[0] in ("double", "root", "repeat"):
        ns, rmax, out = int(argv[1]), int(argv[2]), argv[3]
        seeds = {"double": double_seeds, "root": root_seeds, "repeat": repeat_seeds}[argv[0]](ns, rmax)
        Path(out).write_text("\n".join(seeds) + "\n")
        print(f"{len(seeds)} seeds -> {out}")
        return 0
    if argv[0] == "msuperset":
        rmax, cfgfile, out = int(argv[1]), argv[2], argv[3]
        maxmult = int(opt("maxmult", "2"))
        seeds = []
        n = 0
        for line in Path(cfgfile).read_text().splitlines():
            if "CFG" not in line:
                continue
            rows, cols = G.parse_cfg(line)
            seeds += superset_seeds(rows, cols, rmax, f"c{n}", maxmult)
            n += 1
        Path(out).write_text("\n".join(seeds) + "\n")
        print(f"{n} configurations, {len(seeds)} seeds -> {out}")
        return 0
    if argv[0] == "digest":
        rec = digest(argv[1], int(opt("nsym", "6")), opt("shift", "0") == "1", opt("transpose", "0") == "1")
        print(json.dumps({k: v for k, v in rec.items() if k != "classes"}))
        for c in rec["classes"][:40]:
            print(json.dumps({k: v for k, v in c.items() if k != "rep"}))
        out = opt("out", None)
        if out:
            Path(out).write_text(json.dumps(rec, indent=0))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
