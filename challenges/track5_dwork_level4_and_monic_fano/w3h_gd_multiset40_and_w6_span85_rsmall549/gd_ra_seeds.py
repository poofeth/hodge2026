#!/usr/bin/env python3
"""gd_ra_seeds.py: seed files for src/gd_ra_enum.cpp (generic completion search for RA-configurations) and the
digest of its output (Wave 3g, Task 1a).

  python3 gd_ra_seeds.py root NSYM RMAX OUT            root rows with one column per symbol, sorted degree vectors
                                                       (repeat-free roots; the completions may contain repeats)
  python3 gd_ra_seeds.py repeat NSYM RMAX OUT          root rows with TWO columns of the symbol 0 (degrees d1 < d2)
                                                       and one column of every other active symbol (sorted degrees)
  python3 gd_ra_seeds.py superset RMAX OUT             K(1,3^5) and K(2,3^5) with one further generator joined by a
                                                       power cell (for the configurations of rank 33..47 that contain
                                                       one of them properly)
  python3 gd_ra_seeds.py supersetfile RMAX REF OUT     the same for every class found by the root seeds at the rank
                                                       bound REF (read from data/gd_w3g_ra_roots.json)
  python3 gd_ra_seeds.py digest LOG [--out=FILE] [--nsym=N] [--dual=0|1]
                                                       configurations of a log: validity (N1), classes under the
                                                       permutations of the active symbols, translations (and duality)

The seeds are complete for their purpose: every RA-configuration with a row repeat contains, after a permutation of
the symbols and a translation, the repeat root with a = 0, two of its 0-columns, and one u-column for every other
active symbol with non-decreasing degrees.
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


def fmt(tag, T):
    return f"{tag} {T[0]} " + " ".join(str(x) for x in T[1])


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


def superset_seeds(rows, cols, rmax, tag):
    """seeds Y + one further generator joined to Y by a power cell: every RA-configuration X that contains the
    RA-configuration Y properly and has rank < rank(Y) + 16 contains one of them (the generators of X outside Y
    cannot all be free of power cells with Y: on every line the rows and columns of X - Y are then matched among
    themselves, so X - Y would be an RA-configuration, of rank >= 16)"""
    rset, cset = set(rows), set(cols)
    out, seen_r, seen_c = [], set(), set()
    base = [fmt("R", T) for T in sorted(rows)] + [fmt("C", T) for T in sorted(cols)]
    for K in sorted(cset):
        for u in range(G.NV):
            for f in range(1, 6):
                R = G.add_e(K, u, f)
                if R not in rset and R not in seen_r:
                    seen_r.add(R)
                    out.append("\n".join([f"SEED {tag}_xr{len(seen_r)} RMAX {rmax} NSYM 6"] + base + [fmt("R", R), "END"]))
    for R in sorted(rset):
        for u in range(G.NV):
            for d in range(1, 6):
                K = G.add_e(R, u, -d)
                if K not in cset and K not in seen_c:
                    seen_c.add(K)
                    out.append("\n".join([f"SEED {tag}_xc{len(seen_c)} RMAX {rmax} NSYM 6"] + base + [fmt("C", K), "END"]))
    return out


def canonical_form_n(rows, cols, ns, use_dual=False):
    """classes under permutations of the active symbols 0..ns-1 and translations (base rows of minimal signature)"""
    best = None
    variants = [(list(rows), list(cols))]
    if use_dual:
        variants.append(G.dual(rows, cols))
    syms = range(ns)
    for rws, cls in variants:
        cset = set(cls)
        sig = {R: tuple(sorted(tuple(d for d, _ in G.power_columns(R, cset, u)) for u in syms)) for R in rws}
        smin = min(sig.values())
        for B in [R for R in rws if sig[R] == smin]:
            tr = [G.sub_types(T, B) for T in rws]
            tc = [G.sub_types(T, B) for T in cls]
            tcs = set(tc)
            base_sig = [tuple(d for d, _ in G.power_columns(G.ZERO, tcs, u)) for u in syms]
            for pm in itertools.permutations(syms):
                ps = [None] * ns
                for u in syms:
                    ps[pm[u]] = base_sig[u]
                if ps != sorted(ps):
                    continue
                perm = list(pm) + list(range(ns, G.NV))
                key = (smin, tuple(sorted(G.perm_type(T, perm) for T in tr)), tuple(sorted(G.perm_type(T, perm) for T in tc)))
                if best is None or key < best:
                    best = key
    return best


def digest(path, ns=6, use_dual=False):
    results, cfgs, summary = [], [], None
    for line in Path(path).read_text().splitlines():
        if line.startswith("RESULT"):
            kv = dict(x.split("=") for x in line.split()[1:])
            results.append(kv)
        elif line.startswith("SEEDCFG"):
            sid = line.split()[1]
            cfgs.append((sid, G.parse_cfg(line)))
        elif line.startswith("SUMMARY"):
            summary = dict(x.split("=") for x in line.split()[1:])
    by_rank = Counter()
    classes = {}
    raw = set()
    for sid, (rows, cols) in cfgs:
        assert G.is_ra_configuration(rows, cols, range(ns)), f"not an RA-configuration: {sid}"
        assert len(set(rows)) == len(rows) and len(set(cols)) == len(cols)
        r = len(rows)
        by_rank[r] += 1
        raw.add((tuple(sorted(rows)), tuple(sorted(cols))))
        key = canonical_form_n(rows, cols, ns, use_dual)
        c = classes.setdefault((r, key), {"count": 0, "rep": G.cfg_line(rows, cols), "repeats": len(G.repeats(rows, cols, range(ns))), "seeds": set()})
        c["count"] += 1
        c["seeds"].add(sid)
    cls_by_rank = Counter(r for (r, _k) in classes)
    rep_by_rank = Counter(r for (r, _k), c in classes.items() if c["repeats"])
    rec = {"n_seeds": len(results), "nodes": sum(int(x["nodes"]) for x in results), "capped": sum(int(x["capped"]) for x in results),
           "summary": summary, "raw_by_rank": dict(sorted(by_rank.items())), "distinct_raw": len(raw),
           "classes_by_rank": dict(sorted(cls_by_rank.items())), "classes_with_repeats_by_rank": dict(sorted(rep_by_rank.items())),
           "classes": [{"rank": r, "count": c["count"], "repeats": c["repeats"], "n_seeds": len(c["seeds"]), "rep": c["rep"]} for (r, _k), c in sorted(classes.items(), key=lambda kv: (kv[0][0], kv[1]["rep"]))]}
    return rec


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    opt = lambda name, default: next((x.split("=", 1)[1] for x in argv if x.startswith(f"--{name}=")), default)  # noqa: E731
    if argv[0] in ("root", "repeat"):
        ns, rmax, out = int(argv[1]), int(argv[2]), argv[3]
        seeds = root_seeds(ns, rmax) if argv[0] == "root" else repeat_seeds(ns, rmax)
        Path(out).write_text("\n".join(seeds) + "\n")
        print(f"{len(seeds)} seeds -> {out}")
        return 0
    if argv[0] == "superset":
        rmax, out = int(argv[1]), argv[2]
        seeds = []
        for x in (1, 2):
            rows, cols = G.koszul_config((x, 3, 3, 3, 3, 3))
            seeds += superset_seeds(rows, cols, rmax, f"K{x}")
        Path(out).write_text("\n".join(seeds) + "\n")
        print(f"{len(seeds)} seeds -> {out}")
        return 0
    if argv[0] == "supersetfile":
        # supersets of every class found by the root seeds at the rank bound REF (data/gd_w3g_ra_roots.json)
        rmax, ref, out = int(argv[1]), argv[2], argv[3]
        reps = json.loads((HERE / "data" / "gd_w3g_ra_roots.json").read_text())[ref]["class_reps"]
        seeds = []
        for i, (name, rank, rep) in enumerate(reps):
            rows, cols = G.parse_cfg(rep)
            seeds += superset_seeds(rows, cols, rmax, f"c{i}")
        Path(out).write_text("\n".join(seeds) + "\n")
        print(f"{len(reps)} classes, {len(seeds)} seeds -> {out}")
        return 0
    if argv[0] == "digest":
        rec = digest(argv[1], int(opt("nsym", "6")), opt("dual", "0") == "1")
        short = {k: v for k, v in rec.items() if k != "classes"}
        print(json.dumps(short))
        out = opt("out", None)
        if out:
            Path(out).write_text(json.dumps(rec, indent=0))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
