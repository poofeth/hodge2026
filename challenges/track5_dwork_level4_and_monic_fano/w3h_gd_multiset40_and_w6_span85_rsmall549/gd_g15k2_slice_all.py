#!/usr/bin/env python3
"""gd_g15k2_slice_all.py: the gate modulo unipotent gauge (Theorem 14 of Wave 3e) on EVERY in-class configuration
G_15 (x) K_2(d) of rank 60 on which the Wave 3c gate fails (Wave 3g, closing item 4(iv) of REPORT_W3F.md for this
family; Wave 3f had sliced an evenly spaced sample of 240 of the 12930).

  python3 gd_g15k2_slice_all.py run   [--procs=N] [--threads=N] [--out=logs/g15k2_slices.jsonl] [--limit=N]
  python3 gd_g15k2_slice_all.py collect [--in=logs/g15k2_slices.jsonl] [--out=data/gd_w3g_g15k2_sliced.json]

run:     builds the 15360 in-class products (1430 classes of G_15 in the symbols 0..3, 15 sorted degree vectors of
         K_2 in the symbols 4, 5), runs the C++ gate (src/gd_gate.cpp), and applies lib/gdslice.sliced_gate to every
         NOT_GRADABLE configuration.  Every certificate is replayed step by step (gdslice.verify_slice_certificate)
         and hashed.  One JSON line per configuration is appended to the output (the run is resumable: identifiers
         already present are skipped).  Full certificates are kept for the first NOT_GRADABLE configuration of every
         degree vector (logs/g15k2_certs/<id>.json.gz).
collect: merges the lines into one record with the counts, the ranges of the statistics and a digest.
"""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
import gdlevels as L  # noqa: E402

KEEP = set()


def products():
    items = json.loads(gzip.open(HERE / "data" / "gd_lv_classes_n4_r15.json.gz").read())["ranks"]["15"]["items"]
    dvecs = list(itertools.combinations_with_replacement(range(1, 6), 2))
    configs, folded = [], 0
    for ci, d0 in enumerate(items):
        X = L.parse_cfg(d0["rep"])
        for d in dvecs:
            K = L.koszul_config(d, (4, 5))
            rows, cols = L.tensor_config(X, K)
            if len(set(rows)) != len(rows) or len(set(cols)) != len(cols) or not L.is_configuration(rows, cols, range(6)):
                folded += 1
                continue
            configs.append((f"c{ci}_d{''.join(map(str, d))}", rows, cols))
    return len(items), len(dvecs), configs, folded


def slice_one(job):
    import gdslice
    from gdsolve import System
    ident, rows, cols, keep = job
    t1 = time.time()
    S = System(rows, cols)
    S.build_equations()
    sr = gdslice.sliced_gate(rows, cols, S)
    one = {"id": ident, "verdict": sr.get("verdict"), "n_vars": sr.get("n_vars"), "n_generators": sr.get("n_generators"),
           "n_peeled": sr.get("n_peeled"), "n_discarded": sr.get("n_discarded"), "n_forced_zero": sr.get("n_forced_zero"),
           "n_active": sr.get("n_active"), "scale": sr.get("scale"), "nu_min": sr.get("nu_min"), "nu_max": sr.get("nu_max"),
           "dead_P_equations": sr.get("dead_P_equations")}
    if sr.get("verdict") == "gradable_after_slice":
        cert = gdslice.certificate(S, sr)
        rp = gdslice.verify_slice_certificate(rows, cols, cert, S)
        one["replay_valid"] = bool(rp.get("steps_valid") and rp.get("grading_entries_valid") and rp.get("grading_violations") == 0 and rp.get("dead_P_equations") == 0)
        blob = json.dumps(cert, sort_keys=True, default=str).encode()
        one["cert_sha256"] = hashlib.sha256(blob).hexdigest()
        one["cert_bytes"] = len(blob)
        if keep:
            p = HERE / "logs" / "g15k2_certs"
            p.mkdir(parents=True, exist_ok=True)
            with gzip.open(p / f"{ident}.json.gz", "wb") as f:
                f.write(json.dumps({"id": ident, "rows": rows, "cols": cols, "certificate": cert}, default=str).encode())
    one["elapsed_s"] = round(time.time() - t1, 2)
    return one


def run(argv):
    opt = lambda name, default: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), default)  # noqa: E731
    procs, threads = int(opt("procs", "4")), int(opt("threads", "4"))
    out = Path(opt("out", str(HERE / "logs" / "g15k2_slices.jsonl")))
    limit = opt("limit", None)
    t0 = time.time()
    ncls, ndv, configs, folded = products()
    print(f"{ncls} classes x {ndv} degree vectors: {len(configs)} in class, {folded} not in class [{time.time() - t0:.1f}s]", flush=True)
    import gdgate
    res = gdgate.run_gate(configs, threads=threads)
    verd = Counter(r.get("verdict") for r in res)
    print("C++ gate verdicts:", dict(verd), f"[{time.time() - t0:.1f}s]", flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    head = out.with_suffix(".head.json")
    head.write_text(json.dumps({"n_classes": ncls, "n_degree_vectors": ndv, "in_class": len(configs), "not_in_class": folded, "verdicts": dict(verd),
                                "ids": [c[0] for c in configs], "verdict_list": [r.get("verdict") for r in res]}))
    done = set()
    if out.exists():
        for line in out.read_text().splitlines():
            try:
                done.add(json.loads(line)["id"])
            except Exception:
                pass
    ng = [c for c, r in zip(configs, res) if r.get("verdict") == "NOT_GRADABLE"]
    seen_d, jobs = set(), []
    for ident, rows, cols in ng:
        dv = ident.split("_d")[1]
        keep = dv not in seen_d
        seen_d.add(dv)
        if ident not in done:
            jobs.append((ident, rows, cols, keep))
    if limit:
        jobs = jobs[:int(limit)]
    print(f"NOT_GRADABLE: {len(ng)}, already sliced: {len(done)}, to do: {len(jobs)}", flush=True)
    import multiprocessing as mp
    n = 0
    with mp.Pool(procs) as pool, open(out, "a") as f:
        for one in pool.imap_unordered(slice_one, jobs, chunksize=1):
            f.write(json.dumps(one) + "\n")
            f.flush()
            n += 1
            if n % 200 == 0:
                print(f"  {n} / {len(jobs)} [{time.time() - t0:.0f}s]", flush=True)
    print(f"done: {n} sliced [{time.time() - t0:.0f}s]", flush=True)
    return 0


def collect(argv):
    opt = lambda name, default: next((a.split("=", 1)[1] for a in argv if a.startswith(f"--{name}=")), default)  # noqa: E731
    src = Path(opt("in", str(HERE / "logs" / "g15k2_slices.jsonl")))
    out = Path(opt("out", str(HERE / "data" / "gd_w3g_g15k2_sliced.json")))
    head = json.loads(src.with_suffix(".head.json").read_text())
    recs = {}
    for line in src.read_text().splitlines():
        o = json.loads(line)
        recs[o["id"]] = o
    ng_ids = [i for i, v in zip(head["ids"], head["verdict_list"]) if v == "NOT_GRADABLE"]
    missing = [i for i in ng_ids if i not in recs]
    items = [recs[i] for i in ng_ids if i in recs]
    sv = Counter(o["verdict"] for o in items)
    stats = {k: [min(o.get(k) or 0 for o in items), max(o.get(k) or 0 for o in items)] for k in ("n_vars", "n_generators", "n_peeled", "n_discarded", "n_forced_zero", "n_active", "nu_min", "nu_max", "scale")} if items else {}
    by_d = {}
    for o in items:
        by_d.setdefault(o["id"].split("_d")[1], Counter())[o["verdict"]] += 1
    digest = hashlib.sha256("\n".join(f"{o['id']} {o['verdict']} {o.get('cert_sha256', '-')}" for o in items).encode()).hexdigest()
    digest_items = hashlib.sha256("\n".join(f"{o['id']} {o['verdict']} {(o.get('cert_sha256') or '')[:16]}" for o in items).encode()).hexdigest()
    rec = {"family": "G_15 (x) K_2(d), rank 60", "n_classes": head["n_classes"], "n_degree_vectors": head["n_degree_vectors"], "in_class": head["in_class"],
           "not_in_class": head["not_in_class"], "wave3c_gate_verdicts": head["verdicts"], "n_not_gradable": len(ng_ids), "n_sliced": len(items),
           "missing": missing, "slice_verdicts": dict(sv), "slice_verdicts_by_degree_vector": {k: dict(v) for k, v in sorted(by_d.items())},
           "replays_valid": sum(1 for o in items if o.get("replay_valid")), "slice_stats": stats, "cpu_seconds": round(sum(o.get("elapsed_s", 0) for o in items), 1),
           "digest_sha256": digest, "digest_items_sha256": digest_items, "unresolved": [o for o in items if o["verdict"] != "gradable_after_slice"],
           "items": [[o["id"], o["verdict"], o.get("n_vars"), o.get("n_peeled"), o.get("n_forced_zero"), o.get("n_active"), o.get("nu_min"), o.get("nu_max"), bool(o.get("replay_valid")), (o.get("cert_sha256") or "")[:16]] for o in items]}
    out.write_text(json.dumps(rec, indent=0))
    print(json.dumps({k: v for k, v in rec.items() if k not in ("items", "missing")}, indent=1)[:3000])
    print("missing:", len(missing), "wrote", out)
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("run", "collect"):
        print(__doc__)
        sys.exit(2)
    sys.exit(run(sys.argv[2:]) if sys.argv[1] == "run" else collect(sys.argv[2:]))
