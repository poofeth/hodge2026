#!/usr/bin/env python3
"""gd_ms_split_run.py: run src/gd_ms_enum.cpp on a seed file with automatic splitting of the heavy seeds (Wave 3h).

A seed whose search exceeds the node cap is replaced by its exact expansion (--expand=D: the open states at
branching depth D, with their frozen types, plus the configurations reported above depth D); the sub-seeds are run
with the same cap, and capped sub-seeds are expanded again, until nothing is capped.  The merged log has one RESULT
line per fully explored (sub-)seed, every SEEDCFG line found, and a SUMMARY line with the total node count (all
explored nodes, including the nodes of the expansion passes) and capped=0; a PROVENANCE line records the number of
original seeds, the splitting rounds and the cap.  The union of the sub-searches is exactly the original search
(every completion of a seed lies below exactly one open state of depth D or is reported above it), so the merged
log is equivalent to an uncapped run of the original seed file.

  python3 gd_ms_split_run.py SEEDFILE OUTLOG THREADS [--cap=20000000] [--depth=3] [--bin=PATH] [-- enumerator options]
"""
from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(binp, seedfile, threads, opts, log):
    with open(log, "w") as f:
        subprocess.run([str(binp), str(seedfile), str(threads)] + opts, stdout=f, stderr=subprocess.DEVNULL, check=True)


def parse(log):
    res, cfgs, seeds_blocks, summary = [], [], [], None
    lines = Path(log).read_text().splitlines()
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("RESULT"):
            res.append(dict(x.split("=", 1) for x in l.split()[1:]))
        elif l.startswith("SEEDCFG"):
            cfgs.append(l)
        elif l.startswith("SUMMARY"):
            summary = l
        elif l.startswith("SEED "):
            j = i
            while j < len(lines) and lines[j] != "END":
                j += 1
            seeds_blocks.append("\n".join(lines[i:j + 1]))
            i = j
        i += 1
    return res, cfgs, seeds_blocks, summary


def blocks_of(seedfile):
    out, cur = {}, []
    for l in Path(seedfile).read_text().splitlines():
        if l.startswith("SEED "):
            cur = [l]
        elif l == "END":
            cur.append(l)
            out[cur[0].split()[1]] = "\n".join(cur)
            cur = []
        elif cur:
            cur.append(l)
    return out


def main(argv):
    if "--" in argv:
        k = argv.index("--")
        argv, eopts = argv[:k], argv[k + 1:]
    else:
        eopts = []
    seedfile, outlog, threads = Path(argv[0]), Path(argv[1]), int(argv[2])
    cap = int(next((a.split("=", 1)[1] for a in argv if a.startswith("--cap=")), "20000000"))
    depth = int(next((a.split("=", 1)[1] for a in argv if a.startswith("--depth=")), "3"))
    binp = Path(next((a.split("=", 1)[1] for a in argv if a.startswith("--bin=")), str(HERE / ".build_cache" / "gd_ms_enum")))
    work = outlog.parent / (outlog.stem + "_split")
    work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    all_results, all_cfgs, total_nodes, rounds = [], [], 0, 0
    current = seedfile
    n_original = len(blocks_of(seedfile))
    n_split = 0
    while True:
        log = work / f"round{rounds}.log"
        run(binp, current, threads, eopts + [f"--maxnodes={cap}"], log)
        res, cfgs, _, _ = parse(log)
        capped = [r["id"] for r in res if int(r["capped"])]
        done = [r for r in res if not int(r["capped"])]
        all_results += [f"RESULT id={r['id']} rmax={r['rmax']} nsym={r['nsym']} nodes={r['nodes']} found={r['found']} capped=0" for r in done]
        total_nodes += sum(int(r["nodes"]) for r in done)
        done_ids = {r["id"] for r in done}
        all_cfgs += [c for c in cfgs if c.split()[1] in done_ids]
        print(f"round {rounds}: {len(res)} seeds, {len(done)} complete, {len(capped)} capped, nodes so far {total_nodes}, {time.time() - t0:.0f} s", flush=True)
        if not capped:
            break
        blocks = blocks_of(current)
        heavy = work / f"heavy{rounds}.txt"
        heavy.write_text("\n".join(blocks[i] for i in capped) + "\n")
        n_split += len(capped)
        exp = work / f"expand{rounds}.log"
        run(binp, heavy, threads, eopts + [f"--expand={depth}"], exp)
        eres, ecfgs, sub_blocks, _ = parse(exp)
        total_nodes += sum(int(r["nodes"]) for r in eres)
        all_cfgs += ecfgs            # configurations reported above the expansion depth
        nxt = work / f"subseeds{rounds}.txt"
        nxt.write_text("\n".join(sub_blocks) + "\n")
        print(f"  expanded {len(capped)} heavy seeds (depth {depth}) into {len(sub_blocks)} sub-seeds, {len(ecfgs)} configurations above depth", flush=True)
        current = nxt
        rounds += 1
        if not sub_blocks:
            break
    found = len(all_cfgs)
    text = "\n".join(all_results + all_cfgs) + "\n"
    text += f"PROVENANCE original_seeds={n_original} split_seeds={n_split} rounds={rounds} cap={cap} depth={depth} elapsed_s={time.time() - t0:.0f}\n"
    opts = " ".join(eopts)
    extra = ""
    r0 = work / "round0.log"
    for l in r0.read_text().splitlines()[::-1]:
        if l.startswith("SUMMARY"):
            kv = dict(x.split("=", 1) for x in l.split()[1:])
            extra = " " + " ".join(f"{k}={v}" for k, v in kv.items() if k not in ("seeds", "nodes", "found", "capped"))
            break
    text += f"SUMMARY seeds={len(all_results)} nodes={total_nodes} found={found} capped=0 split=1 options={opts.replace(' ', ',') or 'none'}{extra}\n"
    outlog.write_text(text)
    print(f"wrote {outlog}: {len(all_results)} result lines, {found} configurations, {total_nodes} nodes, {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
