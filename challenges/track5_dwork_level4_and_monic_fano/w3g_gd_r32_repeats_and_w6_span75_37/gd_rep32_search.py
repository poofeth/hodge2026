#!/usr/bin/env python3
"""gd_rep32_search.py: complete search for the multiplicity-free RA-configurations of rank 32 that contain a row
with a repeated power symbol (Wave 3g, Task 1a; the second equality case of Theorem 7).

STRUCTURE (Theorem 29, proved in REPORT_W3G.md from the slot lemma and the counting of Theorem 7).  Let X be a
multiplicity-free RA-configuration of rank 32 and R_0 a row with two a-columns K_1 = R_0 - d_1 e_a,
K_2 = R_0 - d_2 e_a (d_1 < d_2).  Then R_0 has exactly one u-column K_u = R_0 - d_u e_u for every u != a and no
third a-column; the a-line of R_0 carries exactly one more row R_1 = R_0 + s e_a (0 < |s| <= 4) and exactly the
columns K_1, K_2; R_1 has exactly one u-column K'_u = R_1 - d'_u e_u for every u != a; and the 32 rows are
        R_0, R_1,
        T_(i,u) = K_i + f_(i,u) e_u          (i = 1, 2; u != a; the servers of the slots (K_i, u)),
        P_uv  = K_u + (6 - d_v) e_v          (u < v, both != a; the 2-cycle partners at R_0),
        P'_uv = K'_u + (6 - d'_v) e_v        (the 2-cycle partners at R_1).
So X is determined by the PARAMETERS (d_1, d_2, s; d_u, d'_u, f_(1,u), f_(2,u) for the five u != a) and by its 20
columns other than K_1, K_2, K_u, K'_u.

SEARCH.  a = 0 (symmetry).  The five FIBRES t_u = (d_u, d'_u, f_(1,u), f_(2,u)) are chosen in non-decreasing
lexicographic order (the symmetric group of the five symbols u != a permutes the fibres and fixes everything
else).  At every node the following necessary conditions are tested on the rows and columns known so far, with
FUT = the set of all types that a row of a not yet chosen fibre can have:
  [D]  the known rows are pairwise different, and so are the known columns (multiplicity-free);
  [L]  the level rule for RA-configurations (Theorem 28): for each of the 15 pairs {z, w} the numbers
       m_lam = max(#rows, #columns of level lam) are dominated by one of the four level profiles of rank 32,
       (16, 16), (16, 8, 8), (8, 8, 8, 8), (12, 12, 8);
  [C]  every known column has, on each of its six lines, a row of (known rows + FUT) at distance 1..5 above it;
  [R]  every known row has, for each symbol, a known column at distance 1..5 below it, or a VIABLE candidate
       column there (a type all of whose six lines carry a row of (known rows + FUT) at distance 1..5 above).
At a leaf all 32 rows are known ([L] then asks for equality with a profile), and the columns are found by an
exact search: lines are closed one after the other, and for the chosen line every set of additional columns that
completes the sorted matching of (N1) is tried; a column may only be added while all its lines are open.  Every
completion is therefore produced exactly once.

Nothing in the tests uses the hand analysis of the fibres (which fibre types can occur); the fibre types come out
of the search.  Options switch single rules off (--no-levels, --no-dead), which gives different trees that must
return the same configurations, and plant faults (--fault=..).

Usage:  python3 gd_rep32_search.py run [--threads=N] [--out=FILE] [--no-levels] [--no-dead] [--fault=K] [--only=d1,d2,s]
                                          [--nsym=3|6] [--all-s]
        python3 gd_rep32_search.py classify FILE [--out=FILE]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402

NV = 6
M = 6 ** 5
OFF = 512
NS = 6                      # number of active symbols (6, or 3 for the control of the structure theorem in three symbols)


# ---------------------------------------------------------------------------------------------------------
# integer encoding of Gamma: t = (b + OFF) * 6^5 + code(rho_1..rho_5)
# ---------------------------------------------------------------------------------------------------------
def _code(rho):
    c = 0
    for x in rho[1:]:
        c = c * 6 + x
    return c


def _decode(c):
    out = []
    for _ in range(5):
        out.append(c % 6)
        c //= 6
    return (0,) + tuple(reversed(out))


TAB = [[[0] * M for _ in range(6)] for _ in range(NV)]
LEVTAB = {}
for _c in range(M):
    _rho = _decode(_c)
    for _u in range(NV):
        for _k in range(6):
            _r = list(_rho)
            _r[_u] += _k
            TAB[_u][_k][_c] = _code(G.canon(_r))
for _z in range(NV):
    for _w in range(_z + 1, NV):
        LEVTAB[(_z, _w)] = [(_decode(_c)[_w] - _decode(_c)[_z]) % 6 for _c in range(M)]
PAIRS = sorted(LEVTAB)


def enc(T):
    return (T[0] + OFF) * M + _code(T[1])


def dec(t):
    return (t // M - OFF, _decode(t % M))


def add(t, u, d):
    c = t % M
    return t - c + d * M + TAB[u][d % 6][c]


PROFILES = [(16, 16), (16, 8, 8), (8, 8, 8, 8), (12, 12, 8)]
LEVEL_PAIRS = [(pr, PROFILES) for pr in PAIRS]       # (pair, admissible level profiles); reset by set_ns


def struct_rank(ns):
    """number of rows of the structure theorem in ns symbols: 2 + 2 (ns - 1) + 2 C(ns - 1, 2)"""
    return ns * ns - ns + 2


def set_ns(ns):
    """active symbols 0..ns-1; the level pairs are the active pairs (levels: configurations in ns - 2 symbols) and,
    for ns < 6, the pairs (w, inactive symbol) (levels: ns - 1 symbols); the profiles are all multisets of parts of
    the a priori rank sets with sum struct_rank(ns) and no part above half of it"""
    global NS, LEVEL_PAIRS
    NS = ns
    r = struct_rank(ns)
    S = G.S_sets(5, r)
    LEVEL_PAIRS = []
    for w in range(ns):
        for z in range(w):
            if ns - 2 >= 1:
                LEVEL_PAIRS.append(((z, w), [tuple(sorted(p, reverse=True)) for p in G.rank_set_profiles(S[ns - 2], r)]))
        if ns < NV:
            LEVEL_PAIRS.append(((w, ns), [tuple(sorted(p, reverse=True)) for p in G.rank_set_profiles(S[ns - 1], r)]))
    if ns == NV:
        assert sorted(LEVEL_PAIRS[0][1]) == sorted(tuple(sorted(p, reverse=True)) for p in PROFILES)


def level_rule(rows, cols, exact=False, profiles=None):
    for pr, profs in LEVEL_PAIRS:
        if profiles is not None:
            profs = profiles
        tab = LEVTAB[pr]
        cr = [0] * 6
        cc = [0] * 6
        for t in rows:
            cr[tab[t % M]] += 1
        for t in cols:
            cc[tab[t % M]] += 1
        ms = sorted((max(x, y) for x, y in zip(cr, cc) if x or y), reverse=True)
        ok = False
        for p in profs:
            if len(ms) <= len(p) and all(m <= q for m, q in zip(ms, p)):
                if exact and (sorted(x for x in cr if x) != sorted(p)):
                    continue
                ok = True
                break
        if not ok:
            return False
    return True


def has_row_above(c, rowset, fut):
    """every line (of an active symbol) of the column type c carries a row of rowset or fut at distance 1..5 above"""
    for w in range(NS):
        for e in range(1, 6):
            x = add(c, w, e)
            if x in rowset or x in fut:
                break
        else:
            return False
    return True


# ---------------------------------------------------------------------------------------------------------
# exact column search at a leaf
# ---------------------------------------------------------------------------------------------------------
def line_id(t, u):
    b = t // M - OFF
    return (u, add(t, u, -b))


def sorted_match(rp, cp):
    return len(rp) == len(cp) and all(1 <= r - c <= 5 for r, c in zip(rp, cp))


def solve_columns(rows, known_cols, max_solutions=None, stats=None):
    """all sets C of columns containing known_cols such that (rows, C) is an RA-configuration"""
    rowset = set(rows)
    empty = frozenset()
    cand = set()
    for t in rows:
        for w in range(NS):
            for e in range(1, 6):
                c = add(t, w, -e)
                if c not in cand and has_row_above(c, rowset, empty):
                    cand.add(c)
    for c in known_cols:
        if c not in cand:
            return []
    line_rows = {}
    for t in rows:
        for u in range(NS):
            line_rows.setdefault(line_id(t, u), []).append(t // M - OFF)
    for v in line_rows.values():
        v.sort()
    cand_lines = {c: [line_id(c, u) for u in range(NS)] for c in cand}
    line_cands = {}
    for c, ls in cand_lines.items():
        for L in ls:
            line_cands.setdefault(L, []).append(c)
    chosen = set()
    line_cols = {L: [] for L in line_rows}
    closed = set()
    sols = []

    def put(c):
        chosen.add(c)
        for L in cand_lines[c]:
            line_cols[L].append(c // M - OFF)

    def unput(c):
        chosen.discard(c)
        for L in cand_lines[c]:
            line_cols[L].remove(c // M - OFF)

    for c in known_cols:
        put(c)

    def options(L):
        rp = line_rows[L]
        have = sorted(line_cols[L])
        need = len(rp) - len(have)
        if need < 0:
            return None
        if need == 0:
            return [()] if sorted_match(rp, have) else None
        avail = [c for c in line_cands.get(L, ()) if c not in chosen and not any(L2 in closed for L2 in cand_lines[c])]
        out = []
        for comb in itertools.combinations(avail, need):
            cp = sorted(have + [c // M - OFF for c in comb])
            if sorted_match(rp, cp):
                out.append(comb)
        return out if out else None

    def rec():
        if stats is not None:
            stats["col_nodes"] = stats.get("col_nodes", 0) + 1
        if max_solutions is not None and len(sols) >= max_solutions:
            return
        best, bopt = None, None
        for L in line_rows:
            if L in closed:
                continue
            op = options(L)
            if op is None:
                return
            if bopt is None or len(op) < len(bopt):
                best, bopt = L, op
                if len(op) == 1:
                    break
        if best is None:
            sols.append(sorted(chosen))
            return
        closed.add(best)
        for comb in bopt:
            for c in comb:
                put(c)
            rec()
            for c in comb:
                unput(c)
        closed.discard(best)

    rec()
    return sols


# ---------------------------------------------------------------------------------------------------------
# the fibre search
# ---------------------------------------------------------------------------------------------------------
class Search:
    def __init__(self, use_levels=True, use_dead=True, fault=0, sym=True):
        self.use_levels, self.use_dead, self.fault, self.sym = use_levels, use_dead, fault, sym
        self.stats = Counter()
        self.found = []
        self.fibre_types = Counter()

    def future(self, R0, R1, K, assigned):
        """all types that a row of a not yet chosen fibre can have (a = 0, K = [K_1, K_2], assigned: {u: (Ku, K'u)})"""
        U = [u for u in range(1, NS) if u not in assigned]
        fut = set()
        for u in U:
            for Ki in K:
                for f in range(1, 6):
                    fut.add(add(Ki, u, f))
            for v, (Kv, Kpv) in assigned.items():
                for e in range(1, 6):
                    fut.add(add(Kv, u, e))
                    fut.add(add(Kpv, u, e))
            for v in U:
                if v == u:
                    continue
                for du in range(1, 6):
                    for e in range(1, 6):
                        fut.add(add(add(R0, u, -du), v, e))
                        fut.add(add(add(R1, u, -du), v, e))
        return fut

    def run_case(self, d1, d2, s):
        a = 0
        R0 = enc(G.ZERO)
        R1 = add(R0, a, s)
        K = [add(R0, a, -d1), add(R0, a, -d2)]
        rows0 = [R0, R1]
        cols0 = list(K)
        self.case = (d1, d2, s)
        self.dfs(1, None, R0, R1, K, rows0, cols0, {}, {})

    def dfs(self, u, prev, R0, R1, K, rows, cols, assigned, par):
        self.stats["nodes"] += 1
        if u == NS:
            self.leaf(R0, R1, K, rows, cols, par)
            return
        for t in itertools.product(range(1, 6), repeat=4):
            if self.sym and prev is not None and t < prev:
                continue
            du, dpu, f1, f2 = t
            Ku, Kpu = add(R0, u, -du), add(R1, u, -dpu)
            new_rows = [add(K[0], u, f1), add(K[1], u, f2)]
            for v, (Kv, Kpv) in assigned.items():
                new_rows.append(add(Kv, u, 6 - du))          # P_vu = K_v + (6 - d_u) e_u
                new_rows.append(add(Kpv, u, 6 - dpu))        # P'_vu
            nr = rows + new_rows
            nc = cols + [Ku, Kpu]
            self.stats["tried"] += 1
            if len(set(nr)) != len(nr) or len(set(nc)) != len(nc):
                self.stats["prune_D"] += 1
                continue
            if self.use_levels and not level_rule(nr, nc):
                self.stats["prune_L"] += 1
                continue
            na = dict(assigned)
            na[u] = (Ku, Kpu)
            if self.use_dead:
                fut = self.future(R0, R1, K, na)
                rs = set(nr)
                if self.fault == 3:
                    fut = set()                                   # planted fault: future rows ignored
                if not all(has_row_above(c, rs, fut) for c in nc):
                    self.stats["prune_C"] += 1
                    continue
                cs = set(nc)
                dead = False
                for r in nr:
                    for w in range(NS):
                        for e in range(1, 6):
                            c = add(r, w, -e)
                            if c in cs or has_row_above(c, rs, fut):
                                break
                        else:
                            dead = True
                            break
                    if dead:
                        break
                if dead:
                    self.stats["prune_R"] += 1
                    continue
            np_ = dict(par)
            np_[u] = t
            self.dfs(u + 1, t, R0, R1, K, nr, nc, na, np_)

    def leaf(self, R0, R1, K, rows, cols, par):
        self.stats["leaves"] += 1
        assert len(rows) == struct_rank(NS) and len(set(rows)) == len(rows) and len(cols) == 2 * NS
        profiles = None if self.fault != 1 else [(16, 16), (16, 8, 8), (12, 12, 8)]   # fault 1: a profile missing
        if self.use_levels and not level_rule(rows, cols, exact=True, profiles=profiles):
            self.stats["leaf_prune_L"] += 1
            return
        self.stats["leaves_solved"] += 1
        sols = solve_columns(rows, cols, stats=self.stats)
        for C in sols:
            self.stats["solutions"] += 1
            self.found.append({"case": self.case, "fibres": {str(u): list(t) for u, t in par.items()},
                               "rows": sorted(rows), "cols": sorted(C)})
            d1, d2, s = self.case
            for u, (du, dpu, f1, f2) in par.items():
                kind = "E" if (du == dpu and f1 == f2 == 6 - du) else ("D1" if (f1 == 6 - du and f2 == 6 - dpu) else ("D2" if (f2 == 6 - du and f1 == 6 - dpu) else "other"))
                self.fibre_types[kind] += 1


def cases():
    out = []
    for d1 in range(1, 5):
        for d2 in range(d1 + 1, 6):
            for s in range(-4, 5):
                if s == 0:
                    continue
                # sorted matching on the a-line of R_0: rows {0, s}, columns {-d2, -d1}
                rp = sorted([0, s])
                cp = [-d2, -d1]
                if sorted_match(rp, cp):
                    out.append((d1, d2, s))
    return out


def run_one(args):
    (d1, d2, s), use_levels, use_dead, fault, ns = args
    set_ns(ns)
    S = Search(use_levels=use_levels, use_dead=use_dead, fault=fault)
    t0 = time.time()
    S.run_case(d1, d2, s)
    return {"case": [d1, d2, s], "stats": dict(S.stats), "found": S.found, "fibre_types": dict(S.fibre_types), "elapsed_s": round(time.time() - t0, 1)}


def cfg_of(sol):
    rows = [dec(t) for t in sol["rows"]]
    cols = [dec(t) for t in sol["cols"]]
    return rows, cols


def main(argv):
    if not argv or argv[0] not in ("run", "classify"):
        print(__doc__)
        return 2
    opt = lambda name, default: next((x.split("=", 1)[1] for x in argv if x.startswith(f"--{name}=")), default)  # noqa: E731
    if argv[0] == "run":
        threads = int(opt("threads", "1"))
        out = opt("out", None)
        fault = int(opt("fault", "0"))
        use_levels, use_dead = "--no-levels" not in argv, "--no-dead" not in argv
        cs = cases()
        only = opt("only", None)
        if only:
            cs = [tuple(int(x) for x in only.split(","))]
        ns = int(opt("nsym", "6"))
        if "--all-s" in argv:                 # every shift 0 < |s| <= 4, not only those allowed on the line of R_0
            cs = [(d1, d2, s) for d1 in range(1, 5) for d2 in range(d1 + 1, 6) for s in range(-4, 5) if s]
        jobs = [(c, use_levels, use_dead, fault, ns) for c in cs]
        t0 = time.time()
        if threads > 1:
            import multiprocessing as mp
            with mp.Pool(threads) as pool:
                res = []
                for r in pool.imap_unordered(run_one, jobs):
                    res.append(r)
                    print(f"  case {r['case']}: {r['stats']} found={len(r['found'])} [{r['elapsed_s']}s]", flush=True)
        else:
            res = []
            for j in jobs:
                r = run_one(j)
                res.append(r)
                print(f"  case {r['case']}: {r['stats']} found={len(r['found'])} [{r['elapsed_s']}s]", flush=True)
        res.sort(key=lambda r: r["case"])
        tot = Counter()
        ft = Counter()
        for r in res:
            tot.update(r["stats"])
            ft.update(r["fibre_types"])
        nfound = sum(len(r["found"]) for r in res)
        print(f"TOTAL cases={len(res)} stats={dict(tot)} found={nfound} fibre_types={dict(ft)} [{time.time() - t0:.1f}s]", flush=True)
        if out:
            rec = {"options": {"levels": use_levels, "dead": use_dead, "fault": fault, "nsym": ns, "all_s": "--all-s" in argv}, "cases": [r["case"] for r in res],
                   "per_case": [{"case": r["case"], "stats": r["stats"], "found": len(r["found"]), "elapsed_s": r["elapsed_s"]} for r in res],
                   "total": dict(tot), "fibre_types": dict(ft), "n_found": nfound,
                   "configs": [{"case": list(f["case"]), "fibres": f["fibres"], "cfg": G.cfg_line(*cfg_of(f))} for r in res for f in r["found"]],
                   "elapsed_s": round(time.time() - t0, 1)}
            Path(out).write_text(json.dumps(rec, indent=0))
            print("wrote", out)
        return 0
    # classify
    src = json.loads(Path(argv[1]).read_text())
    out = opt("out", None)
    classes = {}
    t0 = time.time()
    for i, c in enumerate(src["configs"]):
        rows, cols = G.parse_cfg(c["cfg"])
        assert G.is_ra_configuration(rows, cols), "not an RA-configuration"
        key = G.canonical_form(rows, cols, use_dual=True)
        k = json.dumps(key)
        classes.setdefault(k, {"count": 0, "rep": c["cfg"], "cases": Counter(), "key": key})
        classes[k]["count"] += 1
        classes[k]["cases"][tuple(c["case"])] += 1
    print(f"{len(src['configs'])} raw configurations, {len(classes)} classes under S_6, translation and duality [{time.time() - t0:.1f}s]")
    items = []
    for k, v in classes.items():
        rows, cols = G.parse_cfg(v["rep"])
        d = G.describe(rows, cols)
        lt = G.check_level_theorem(rows, cols)
        items.append({"count": v["count"], "cases": {str(list(a)): b for a, b in sorted(v["cases"].items())}, "rep": v["rep"], "describe": d,
                      "level_theorem_ok": lt["ok"], "profiles": {f"{a}{b}": list(p) for (a, b), p in sorted(lt["profiles"].items())}})
        print(" class:", v["count"], d, Counter(lt["profiles"].values()))
    if out:
        Path(out).write_text(json.dumps({"n_raw": len(src["configs"]), "n_classes": len(classes), "classes": items}, indent=0))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
