#!/usr/bin/env python3
"""gd_w3h_gates.py: the type-level gates on every configuration class met in the Wave 3h windows (Task 1).

For every configuration (one CFG line per input line, multiplicities as repeated types) it records
  * rank, multiplicity, repeats, P cell in every generator (Jacobian or prodx cell at every row and column type),
  * the Wave 3c gate (lib/gdsolve.psi_grading on all coefficient variables): gradable / no_P_term / not gradable,
  * when the Wave 3c gate fails and every generator has a P cell: the sliced gate of Wave 3e (lib/gdslice.sliced_gate,
    modulo unipotent gauge) with its certificate replayed,
  * the verdict: 'no_P_term' (no factorisation with psi != 0 exists), 'gradable' or 'gradable_after_slice' (every
    factorisation lies in an algebraic psi-family, lam_psi = 0: blind), 'sliced_no_P_term', or 'ISOLATED' (a P cell in
    every generator and the sliced gate fails: the configurations the homotopy gate of Theorem 23 is for).

  python3 gd_w3h_gates.py CFGFILE [CFGFILE ...] --out=data/gd_w3h_gates.json [--names=FILE]
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdrep as G  # noqa: E402
import gdmulti as MU  # noqa: E402
import gdtypes as GT  # noqa: E402
import gdgate as GG  # noqa: E402
import gdslice as SL  # noqa: E402


def gate_one(rows, cols):
    rc, cc = Counter(rows), Counter(cols)
    everywhere, rowsok, colsok = GT.has_prodx_everywhere(dict(rc), dict(cc))
    rec = {"rank": len(rows), "max_mult": MU.max_mult(rows, cols), "n_repeats": len(MU.repeats(rows, cols)),
           "P_cell_in_every_generator": bool(everywhere), "generators_without_P_cell": sum(1 for v in rowsok.values() if not v) + sum(1 for v in colsok.values() if not v)}
    g = GG.python_gate(rows, cols)
    rec["gate_w3c"] = {k: v for k, v in g.items() if k in ("n_vars", "n_eqs", "n_terms", "unsat_one", "unsat_psi", "verdict")}
    v = g["verdict"]
    if v == "no_P_term":
        rec["verdict"] = "no_P_term"
    elif v == "gradable":
        rec["verdict"] = "gradable"
    else:
        if not everywhere:
            rec["verdict"] = "not_gradable_but_some_generator_without_P_cell"
        else:
            t = time.time()
            s = SL.sliced_gate(rows, cols)
            rec["sliced"] = {k: s[k] for k in ("n_vars", "n_generators", "n_peeled", "n_discarded", "n_unpeeled", "n_forced_zero", "n_active", "dead_P_equations", "verdict") if k in s}
            if s.get("verdict") == "gradable_after_slice":
                S = SL.System(rows, cols)
                S.build_equations()
                cert = SL.certificate(S, s)
                rep = SL.verify_slice_certificate(rows, cols, cert, S)
                rec["sliced"]["replay_valid"] = bool(rep.get("valid"))
                rec["verdict"] = "gradable_after_slice" if rep.get("valid") else "ISOLATED"
            elif s.get("verdict") == "sliced_no_P_term":
                rec["verdict"] = "sliced_no_P_term"
            else:
                rec["verdict"] = "ISOLATED"
            rec["sliced"]["s"] = round(time.time() - t, 1)
    return rec


def main(argv):
    out = next((a.split("=", 1)[1] for a in argv if a.startswith("--out=")), None)
    files = [a for a in argv if not a.startswith("--")]
    items = []
    for f in files:
        for n, line in enumerate(Path(f).read_text().splitlines()):
            if "CFG" not in line:
                continue
            rows, cols = G.parse_cfg(line)
            t = time.time()
            rec = gate_one(rows, cols)
            rec.update({"source": Path(f).name, "index": n, "rep": MU.cfg_line(rows, cols), "s": round(time.time() - t, 1)})
            items.append(rec)
            print(json.dumps({k: v for k, v in rec.items() if k != "rep"}), flush=True)
    summary = {"n": len(items), "verdicts": dict(Counter(it["verdict"] for it in items)), "by_rank": {}, "isolated": [it["rep"] for it in items if it["verdict"] == "ISOLATED"]}
    for it in items:
        summary["by_rank"].setdefault(str(it["rank"]), Counter())[it["verdict"]] += 1
    summary["by_rank"] = {k: dict(v) for k, v in summary["by_rank"].items()}
    print(json.dumps(summary))
    if out:
        Path(out).write_text(json.dumps({"summary": summary, "items": items}, indent=0))
        print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
