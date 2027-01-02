#!/usr/bin/env python3
"""gdenum_ref.py: slow, independent Python reference for the repeat-free type enumeration of Wave 3c Task 1(b),
and the glue around the C++ enumerator src/gd_enum_rf.cpp.

Contents
  * seeds_for_d, RefEnumerator: a re-implementation (inside this directory) of the Wave 3b row-first
    enumeration: root row R_0 = (0, 0) with sorted degree vector d, columns K_u = R_0 - d_u e_u, absent-partner
    set M (|M| <= RMAX - 16), single-sharers K_u + f e_v (f != 6 - d_v) for the two slots of every absent pair,
    first-deficit DFS with the Wave 3b rules.  The C++ mode "seeds --rules=w3b" mirrors it node for node.
  * state_eval_ref: the derived quantities of a partial state computed straight from the definitions with
    lib/gdtypes.py (links, missing symbols, definitely-absent partner counts D_known of rows and columns,
    stranger counts of complete rows and columns); used to cross-check the C++ "state EVAL" output.
  * cxx_bin, run_cxx, parse_cfg_lines, canonical helpers, known configurations (Kummer biplane from the Wave 3b
    data file, generalised Koszul configurations K(d) of rank 32).
Only the standard library and lib/gdtypes.py are used.
"""
from __future__ import annotations

import itertools
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from gdtypes import (NV, ZERO, cadd, canon, canonical_form, col_type, csub, describe, e_vec, row_type)  # noqa: E402

PAIRS = list(itertools.combinations(range(NV), 2))
DEGREE_VECTORS = list(itertools.combinations_with_replacement(range(1, 6), NV))


# ----------------------------------------------------------------------------------------------------------
# Gamma helpers
# ----------------------------------------------------------------------------------------------------------
def power_symbol(R, K):
    """symbol u of the power cell (R, K) (R - K = e e_u, 1 <= e <= 5), or None"""
    e = R[0] - K[0]
    if 1 <= e <= 5:
        chi = csub(R[1], K[1])
        for u in range(NV):
            if chi == e_vec(u, e):
                return u
    return None


def add_e(T, u, d):
    """T + d e_u in Gamma (d any integer)"""
    v = [0] * NV
    v[u] = d
    return (T[0] + d, cadd(T[1], canon(v)))


# ----------------------------------------------------------------------------------------------------------
# Wave 3b row-first enumeration (reference implementation)
# ----------------------------------------------------------------------------------------------------------
def seeds_for_d(d, rmax, mmin=0, mmax=None):
    """yields (M, fs, rows, cols) for all seeds of the root degree vector d"""
    R0 = (0, ZERO)
    K = [col_type(R0, u, d[u]) for u in range(NV)]
    top = rmax - 16 if mmax is None else min(mmax, rmax - 16)
    for nM in range(mmin, top + 1):
        for M in itertools.combinations(PAIRS, nM):
            partners = [row_type(K[u], v, 6 - d[v]) for (u, v) in PAIRS if (u, v) not in M]
            slots = []
            for (u, v) in M:
                slots.append((u, v))
                slots.append((v, u))
            fchoices = [[f for f in range(1, 6) if f != 6 - d[v]] for (u, v) in slots]
            for fs in itertools.product(*fchoices):
                singles = [row_type(K[u], v, f) for (u, v), f in zip(slots, fs)]
                rows = [R0] + partners + singles
                if len(set(rows)) != len(rows):
                    continue
                yield M, fs, rows, list(K)


def seed_from(d, M, fs):
    R0 = (0, ZERO)
    K = [col_type(R0, u, d[u]) for u in range(NV)]
    partners = [row_type(K[u], v, 6 - d[v]) for (u, v) in PAIRS if (u, v) not in M]
    slots = []
    for (u, v) in M:
        slots.append((u, v))
        slots.append((v, u))
    singles = [row_type(K[u], v, f) for (u, v), f in zip(slots, fs)]
    return [R0] + partners + singles, list(K)


class RefEnumerator:
    """first-deficit DFS with the Wave 3b rules; the root row is rows[0] of the seed"""

    def __init__(self, rmax):
        self.rmax = rmax
        self.nodes = 0
        self.found = []

    def incidence(self, rows, cols):
        rsym = {R: {} for R in rows}
        csym = {K: {} for K in cols}
        for R in rows:
            for K in cols:
                u = power_symbol(R, K)
                if u is None:
                    continue
                if u in rsym[R] or u in csym[K]:
                    return None, None
                rsym[R][u] = K
                csym[K][u] = R
        return rsym, csym

    def dfs(self, rows, cols):
        self.nodes += 1
        rmax = self.rmax
        s, t = len(rows), len(cols)
        if s > rmax or t > rmax:
            return
        rsym, csym = self.incidence(rows, cols)
        if rsym is None:
            return
        rowcols = {R: set(rsym[R].values()) for R in rows}
        colrows = {K: set(csym[K].values()) for K in cols}
        for A, B in itertools.combinations(rows, 2):
            if len(rowcols[A] & rowcols[B]) > 2:
                return
        for A, B in itertools.combinations(cols, 2):
            if len(colrows[A] & colrows[B]) > 2:
                return
        R0 = rows[0]
        c0 = rowcols[R0]
        s1 = sum(1 for R in rows if R != R0 and len(rowcols[R] & c0) == 1)
        s0 = sum(1 for R in rows if R != R0 and len(rowcols[R] & c0) == 0)
        if s1 > 2 * (rmax - 16) or 2 * s0 + s1 > 2 * (rmax - 16):
            return
        row_missing = {R: [u for u in range(NV) if u not in rsym[R]] for R in rows}
        col_missing = {K: [u for u in range(NV) if u not in csym[K]] for K in cols}
        need_rows = max([len(v) for v in col_missing.values()] + [0])
        need_cols = max([len(v) for v in row_missing.values()] + [0])
        if s + need_rows > rmax or t + need_cols > rmax:
            return
        first = None
        for K in sorted(cols):
            if col_missing[K]:
                first = ("col", K, col_missing[K][0])
                break
        if first is None:
            for R in sorted(rows):
                if row_missing[R]:
                    first = ("row", R, row_missing[R][0])
                    break
        if first is None:
            if s == t:
                self.found.append((tuple(sorted(rows)), tuple(sorted(cols))))
            return
        kind, T, u = first
        if kind == "col":
            for f in range(1, 6):
                R = row_type(T, u, f)
                if R in rows:
                    continue
                seen = set()
                ok = True
                for K in cols:
                    v = power_symbol(R, K)
                    if v is None:
                        continue
                    if v in seen or v in csym[K]:
                        ok = False
                        break
                    seen.add(v)
                if not ok or len(seen) < 6 - (rmax - t):
                    continue
                self.dfs(rows + [R], cols)
        else:
            for dd in range(1, 6):
                K = col_type(T, u, dd)
                if K in cols:
                    continue
                seen = set()
                ok = True
                for R in rows:
                    v = power_symbol(R, K)
                    if v is None:
                        continue
                    if v in seen or v in rsym[R]:
                        ok = False
                        break
                    seen.add(v)
                if not ok or len(seen) < 6 - (rmax - s):
                    continue
                self.dfs(rows, cols + [K])


def ref_run_seed(rmax, rows, cols):
    E = RefEnumerator(rmax)
    E.dfs(list(rows), list(cols))
    return E.nodes, E.found


# ----------------------------------------------------------------------------------------------------------
# independent evaluation of a partial state (definitions only)
# ----------------------------------------------------------------------------------------------------------
def state_links(rows, cols):
    """returns (rsym, csym) or None if the state is not repeat-free / has a duplicate type"""
    if len(set(rows)) != len(rows) or len(set(cols)) != len(cols):
        return None
    rsym = {R: {} for R in rows}
    csym = {K: {} for K in cols}
    for R in rows:
        for K in cols:
            u = power_symbol(R, K)
            if u is None:
                continue
            if u in rsym[R] or u in csym[K]:
                return None
            rsym[R][u] = K
            csym[K][u] = R
    return rsym, csym


def state_eval_ref(rows, cols, forbidden=()):
    """D_known and stranger counts of every row and column, from the definitions.
    Row R, known power columns K_u (degree d_u) and K_v (degree d_v): the 2-cycle partner is
    P = K_u + (6 - d_v) e_v.  It is definitely absent iff the v-row of K_u exists and differs from P, or the
    u-row of K_v exists and differs from P, or P is forbidden.  Strangers of a COMPLETE row: the other rows
    sharing none of its six columns.  Dually for columns (partner column Q = R_v - (6 - f_w) e_w)."""
    links = state_links(rows, cols)
    if links is None:
        return None
    rsym, csym = links
    forb = set(forbidden)
    out = {"rows": {}, "cols": {}}
    for R in rows:
        D = 0
        for u, v in PAIRS:
            if u in rsym[R] and v in rsym[R]:
                Ku, Kv = rsym[R][u], rsym[R][v]
                dv = R[0] - Kv[0]
                P = add_e(Ku, v, 6 - dv)
                du = R[0] - Ku[0]
                assert P == add_e(Kv, u, 6 - du), "partner formula asymmetry"
                absent = (v in csym[Ku] and csym[Ku][v] != P) or (u in csym[Kv] and csym[Kv][u] != P) or P in forb
                D += bool(absent)
        complete = len(rsym[R]) == NV
        s0 = sum(1 for R2 in rows if R2 != R and not (set(rsym[R2].values()) & set(rsym[R].values()))) if complete else -1
        out["rows"][R] = {"miss": NV - len(rsym[R]), "D": D, "s0": s0}
    for K in cols:
        D = 0
        for v, w in PAIRS:
            if v in csym[K] and w in csym[K]:
                Rv, Rw = csym[K][v], csym[K][w]
                fw = Rw[0] - K[0]
                Q = add_e(Rv, w, -(6 - fw))
                fv = Rv[0] - K[0]
                assert Q == add_e(Rw, v, -(6 - fv)), "partner column formula asymmetry"
                absent = (w in rsym[Rv] and rsym[Rv][w] != Q) or (v in rsym[Rw] and rsym[Rw][v] != Q)
                D += bool(absent)
        complete = len(csym[K]) == NV
        s0 = sum(1 for K2 in cols if K2 != K and not (set(csym[K2].values()) & set(csym[K].values()))) if complete else -1
        out["cols"][K] = {"miss": NV - len(csym[K]), "D": D, "s0": s0}
    return out


def feasible_candidates_ref(rows, cols, rmax, forbidden=()):
    """deficits of a partial state with their feasible candidates, from the definitions: a candidate row
    K + f e_v for the deficit (column K, symbol v) is feasible iff it is not forbidden, it sees no symbol twice
    among the current columns, none of the columns it sees already has a row of that symbol, and the number of
    columns plus its unseen symbols does not exceed rmax (and one more row fits); dually for candidate columns."""
    rsym, csym = state_links(rows, cols)
    forb = set(forbidden)
    defs = []
    for j, K in enumerate(cols):
        for v in range(NV):
            if v in csym[K]:
                continue
            cands = []
            if len(rows) + 1 <= rmax:
                for f in range(1, 6):
                    R = row_type(K, v, f)
                    if R in rows or R in forb:
                        continue
                    seen = {}
                    ok = True
                    for K2 in cols:
                        w = power_symbol(R, K2)
                        if w is None:
                            continue
                        if w in seen or w in csym[K2]:
                            ok = False
                            break
                        seen[w] = K2
                    if not ok or len(cols) + (NV - len(seen)) > rmax:
                        continue
                    cands.append((R, set(seen.values())))
            defs.append(("col", j, v, cands))
    for i, R in enumerate(rows):
        for u in range(NV):
            if u in rsym[R]:
                continue
            cands = []
            if len(cols) + 1 <= rmax:
                for d in range(1, 6):
                    K = col_type(R, u, d)
                    if K in cols:
                        continue
                    seen = {}
                    ok = True
                    for R2 in rows:
                        w = power_symbol(R2, K)
                        if w is None:
                            continue
                        if w in seen or w in rsym[R2]:
                            ok = False
                            break
                        seen[w] = R2
                    if not ok or len(rows) + (NV - len(seen)) > rmax:
                        continue
                    cands.append((K, set(seen.values())))
            defs.append(("row", i, u, cands))
    return defs


def full_verdict_ref(rows, cols, rmax, forbidden=()):
    """Python statement of the full rule set of src/gd_enum_rf.cpp (evalFull); returns the number of the first
    rule that prunes the state (0 if it survives):
      1 size; 2 row budget 16 + D_known + strangers(complete rows) > rmax; 3 the same for columns;
      4 counting (no admissible final rank); 5 a deficit without feasible candidate;
      6 forced strangers of a complete row; 7 forced strangers of a complete column."""
    S, T = len(rows), len(cols)
    if S > rmax or T > rmax:
        return 1
    ev = state_eval_ref(rows, cols, forbidden)
    rsym, csym = state_links(rows, cols)
    budget = rmax - 16
    lb = max(S, T)
    verdict = 0
    beta_r, beta_c = {}, {}
    for R in rows:
        e = ev["rows"][R]
        s0 = e["s0"] if e["miss"] == 0 else 0
        if e["D"] + s0 > budget and not verdict:
            verdict = 2
        if e["miss"] == 0:
            beta_r[R] = budget - e["D"] - s0
        lb = max(lb, 16 + e["D"] + s0)
    for K in cols:
        e = ev["cols"][K]
        s0 = e["s0"] if e["miss"] == 0 else 0
        if e["D"] + s0 > budget and not verdict:
            verdict = 3
        if e["miss"] == 0:
            beta_c[K] = budget - e["D"] - s0
        lb = max(lb, 16 + e["D"] + s0)
    if verdict:
        return verdict
    cm = [ev["cols"][K]["miss"] for K in cols]
    rm = [ev["rows"][R]["miss"] for R in rows]
    okr = False
    for r in range(lb, rmax + 1):
        nr, nc = r - S, r - T
        if max(cm + [0]) <= nr and max(rm + [0]) <= nc and sum(cm) <= 6 * nr and sum(rm) <= 6 * nc and 6 * nr - sum(cm) <= nr * nc:
            okr = True
            break
    if not okr:
        return 4
    defs = feasible_candidates_ref(rows, cols, rmax, forbidden)
    if any(not d[3] for d in defs):
        return 5
    for R in rows:
        if R not in beta_r:
            continue
        mine = set(rsym[R].values())
        per_col = {}
        for kind, idx, sym, cands in defs:
            if kind != "col":
                continue
            if all(not (seen & mine) for _, seen in cands):
                per_col[idx] = per_col.get(idx, 0) + 1
        if per_col and max(per_col.values()) > beta_r[R]:
            return 6
    for K in cols:
        if K not in beta_c:
            continue
        mine = set(csym[K].values())
        per_row = {}
        for kind, idx, sym, cands in defs:
            if kind != "row":
                continue
            if all(not (seen & mine) for _, seen in cands):
                per_row[idx] = per_row.get(idx, 0) + 1
        if per_row and max(per_row.values()) > beta_c[K]:
            return 7
    return 0


def is_complete_repeatfree(rows, cols):
    links = state_links(rows, cols)
    if links is None:
        return False
    rsym, csym = links
    return len(rows) == len(cols) and all(len(v) == NV for v in rsym.values()) and all(len(v) == NV for v in csym.values())


# ----------------------------------------------------------------------------------------------------------
# known configurations
# ----------------------------------------------------------------------------------------------------------
def koszul_config(d=(5, 5, 5, 5, 5, 5)):
    """generalised Koszul configuration K(d): the tensor product over v of the rank one factorisations
    (x_v^(d_v), x_v^(6 - d_v)).  Rows: even subsets S, type -sum_{v in S} d_v e_v + 6 (|S| / 2);
    columns: odd subsets S, type -sum_{v in S} d_v e_v + 6 (|S| - 1) / 2.  For d = (5,...,5) this is the Euler
    Koszul configuration of Wave 3 (rows (-2|S|, e_S), columns (-2|S| - 3, e_S)); for d = (3,...,3) rows S and
    S^c coincide and the configuration folds to the Kummer biplane."""
    rows, cols = [], []
    for k in range(NV + 1):
        for S in itertools.combinations(range(NV), k):
            T = (0, ZERO)
            for v in S:
                T = add_e(T, v, -d[v])
            if k % 2 == 0:
                rows.append((T[0] + 6 * (k // 2), T[1]))
            else:
                cols.append((T[0] + 6 * ((k - 1) // 2), T[1]))
    return rows, cols


def biplane_config():
    cf = json.loads((ROOT / "data" / "gd_rowfirst_configs_r18.json").read_text())["configs"][0]["key"]
    rows = [(int(t[0]), tuple(int(x) for x in t[1])) for t in cf[0]]
    cols = [(int(t[0]), tuple(int(x) for x in t[1])) for t in cf[1]]
    return rows, cols


def canon_key(rows, cols):
    return canonical_form({R: 1 for R in rows}, {K: 1 for K in cols})


def key_to_json(cf):
    return [[[T[0], list(T[1]), n] for T, n in cf[0]], [[T[0], list(T[1]), m] for T, m in cf[1]]]


def key_from_json(js):
    return (tuple(((int(t[0]), tuple(int(x) for x in t[1])), int(t[2])) for t in js[0]),
            tuple(((int(t[0]), tuple(int(x) for x in t[1])), int(t[2])) for t in js[1]))


# ----------------------------------------------------------------------------------------------------------
# C++ glue
# ----------------------------------------------------------------------------------------------------------
SRC = ROOT / "src" / "gd_enum_rf.cpp"
BIN = ROOT / ".build_cache" / "gd_enum_rf"


def cxx_bin():
    if BIN.exists() and BIN.stat().st_mtime >= SRC.stat().st_mtime:
        return BIN
    BIN.parent.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    subprocess.run([cxx, "-O2", "-std=c++20", "-pthread", str(SRC), "-o", str(BIN)], check=True)
    return BIN


def run_cxx(args, stdin_text=None, timeout=None):
    proc = subprocess.run([str(cxx_bin())] + [str(a) for a in args], input=stdin_text, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"gd_enum_rf {' '.join(map(str, args))} failed ({proc.returncode}): {proc.stderr[:400]}")
    return proc.stdout


def parse_cfg(line):
    """'CFG r R b r0..r5 ... C b r0..r5 ...' -> (rows, cols)"""
    tok = line.split()
    i = tok.index("CFG")
    rank = int(tok[i + 1])
    rows, cols = [], []
    k = i + 2
    while k < len(tok):
        kind = tok[k]
        b = int(tok[k + 1])
        rho = canon([int(x) for x in tok[k + 2:k + 8]])
        (rows if kind == "R" else cols).append((b, rho))
        k += 8
    assert len(rows) == rank and len(cols) == rank, "bad CFG line"
    return rows, cols


def parse_enum_output(text):
    """summary dict, per-M dict, per-d list and raw configurations of a seeds/msets run"""
    out = {"configs": [], "per_m": {}, "per_d": [], "summary": None, "prune": None}
    for line in text.splitlines():
        if line.startswith("CFG "):
            out["configs"].append(parse_cfg(line))
        elif line.startswith("M "):
            tok = line.split()
            out["per_m"][int(tok[1])] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in tok[2:]}
        elif line.startswith("D "):
            tok = line.split()
            rec = {"index": int(tok[1]), "d": [int(x) for x in tok[2:8]]}
            rec.update({kv.split("=")[0]: int(kv.split("=")[1]) for kv in tok[8:]})
            out["per_d"].append(rec)
        elif line.startswith("PRUNE"):
            out["prune"] = {kv.split("=")[0]: int(kv.split("=")[1]) for kv in line.split()[1:]}
        elif line.startswith("SUMMARY"):
            s = {}
            for kv in line.split()[1:]:
                k, v = kv.split("=")
                try:
                    s[k] = int(v)
                except ValueError:
                    try:
                        s[k] = float(v)
                    except ValueError:
                        s[k] = v
            out["summary"] = s
    return out


def ty_line(prefix, T):
    return f"{prefix} {T[0]} " + " ".join(str(x) for x in T[1])


def state_script(rmax, rules, rows, cols, forbidden=(), cmds=("GO",), fault=0):
    lines = [f"RESET", f"RMAX {rmax}", f"RULES {rules}", f"FAULT {fault}"]
    lines += [ty_line("R", R) for R in rows] + [ty_line("C", K) for K in cols] + [ty_line("F", P) for P in forbidden]
    lines += list(cmds)
    return "\n".join(lines) + "\n"


def parse_state_output(text):
    """list of results in order: ('eval', dict) or ('go', dict)"""
    res = []
    cur = None
    for line in text.splitlines():
        if line.startswith("EVAL invalid"):
            res.append(("eval", {"invalid": True}))
        elif line.startswith("EVAL "):
            cur = {"invalid": False, "rows": {}, "cols": {}, "defs": []}
            for kv in line.split()[1:]:
                k, v = kv.split("=")
                cur[k] = int(v)
        elif line.startswith("ROW ") or line.startswith("COL "):
            tok = line.split()
            T = (int(tok[1]), canon([int(x) for x in tok[2:8]]))
            rec = {}
            for kv in tok[8:11]:
                k, v = kv.split("=")
                rec[k] = int(v)
            rec["links"] = [int(x) for x in tok[12:18]]
            cur["rows" if tok[0] == "ROW" else "cols"][T] = rec
        elif line.startswith("DEF "):
            head, *cands = line.split(" | ")
            tok = head.split()
            cl = []
            for c in cands:
                ct = c.split()
                cl.append((int(ct[0]), canon([int(x) for x in ct[1:7]])))
            cur["defs"].append({"kind": tok[1], "idx": int(tok[2]), "sym": int(tok[3]), "cands": cl})
        elif line.startswith("ENDEVAL"):
            res.append(("eval", cur))
            cur = None
        elif line.startswith("RESULT"):
            cur = {"configs": []}
            for kv in line.split()[1:]:
                k, v = kv.split("=")
                cur[k] = int(v)
        elif line.startswith("CFG ") and cur is not None:
            cur["configs"].append(parse_cfg(line))
        elif line.startswith("ENDRESULT"):
            res.append(("go", cur))
            cur = None
    return res
