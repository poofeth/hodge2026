#!/usr/bin/env python3
"""run_quartic.py: blind (4,4,4,6) recovery over Q, with kernel acceptance and ideal match."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from qq import zfrom_json, zto_json, zmod, zdeg, zcheck_mf
from hlib import to_json_poly, from_json_poly, rank_mod, row_space, ideal_degree_part, pdeg
import w3c, score
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)

# small primes: the support rank drop scan evaluates a minor on a whole p^3 chart grid, so the
# cascade is only affordable for p of a few hundred; the rational block has an 8 bit height so
# a handful of such primes is ample.
LIFT_PRIMES = [251, 241, 239, 233, 229, 227, 223, 211, 199, 197, 193, 191, 181, 179]
CHECK_PRIME = 173
EVAL_PRIMES = [251, 1009]

def run(tag, nprimes=12, max_basis=10):
    inst = json.loads((ROOT/"data"/f"{tag}.json").read_text())
    F = zfrom_json(inst["blind"]["F1"]); P = zfrom_json(inst["blind"]["P_target"])
    t0 = time.time()
    # The rank 6 stratum of the syzygy module is positive dimensional and row reduction surfaces
    # one member per basis of the anchor, so the basis index is scanned.  The matrices come from
    # `multi.fixed_bases`, drawn once over Z, so one and the same index selects one and the same
    # rational member at every prime.
    tried = []
    for bi in range(max_basis):
        probe, pinfo = w3c.quartic_split_mod(F, P, LIFT_PRIMES[0],
                                             str(SCRATCH)+f"/{tag}_{LIFT_PRIMES[0]}.hdump",
                                             basis_index=bi)
        tried.append({"basis_index": bi, "ok": probe is not None, "error": pinfo.get("error")})
        print(f"  basis index {bi}: {'certified' if probe is not None else pinfo.get('error')}",
              flush=True)
        if probe is not None:
            basis_index = bi
            break
    else:
        print(f"[{tag}] no basis index in range produced a certified net space", flush=True)
        (ROOT/"data"/f"{tag}_w3c_quartic.json").write_text(json.dumps(
            {"status": "no certified net space", "basis_scan": tried}, indent=1))
        return
    rep = w3c.lift_quartic(F, P, LIFT_PRIMES[:nprimes], str(SCRATCH), check_prime=CHECK_PRIME,
                           basis_index=basis_index, tag=tag)
    rep["basis_scan"] = tried
    rep["total_seconds"] = round(time.time()-t0, 1)
    print(f"[{tag}] status {rep['status']} ({rep['total_seconds']}s)", flush=True)
    print(f"  commutant_split={rep.get('commutant_split')} check_prime_agrees={rep.get('check_prime_agrees')} "
          f"mf_identity_over_Q={rep.get('mf_identity_over_Q')} eisenbud={rep.get('eisenbud')}", flush=True)
    out = {k: v for k, v in rep.items() if k != "block"}
    if rep["status"] == "ok":
        blk = rep["block"]
        out["kernel"] = {}
        for p in EVAL_PRIMES:
            A = [[zmod(f, p) for f in r] for r in blk["A"]]
            B = [[zmod(f, p) for f in r] for r in blk["B"]]
            aj = [{"A": [[to_json_poly(f) for f in r] for r in A],
                   "B": [[to_json_poly(f) for f in r] for r in B]}]
            acc = score.accept(zto_json(zmod(F, p)), zto_json(zmod(P, p)), aj, p, f"{tag}_p{p}")
            out["kernel"][str(p)] = {k: acc.get(k) for k in ("status","kernel","weights")}
            print(f"  kernel at p={p}: {acc.get('status')} {acc.get('kernel')} weights {acc.get('weights')}", flush=True)
        # exact ideal comparison against the planted residual, modulo a large prime
        pp = 65521
        planted_w = [zfrom_json(t) for t in inst["hidden"]["w"]]
        pw = [zmod(f, pp) for f in planted_w if zdeg(f) == 4]
        rw = [zmod(f, pp) for f in blk["w"]]
        Mp = row_space(np.array([[0]*126], dtype=np.int64), pp)
        from hlib import vec_of
        Rp = row_space(np.array([vec_of(f, 4, pp) for f in pw], dtype=np.int64), pp)
        Rr = row_space(np.array([vec_of(f, 4, pp) for f in rw], dtype=np.int64), pp)
        joint = int(rank_mod(np.vstack([Rp, Rr]), pp))
        out["residual_w_matches_planted"] = bool(joint == Rp.shape[0] == Rr.shape[0] == 3)
        print(f"  recovered degree 4 residual span equals the planted one: "
              f"{out['residual_w_matches_planted']} (dims {Rp.shape[0]}, {Rr.shape[0]}, joint {joint})", flush=True)
        # the two recovered nets against the planted u and up
        for nm in ("u", "up"):
            pl = [zmod(f, pp) for f in (zfrom_json(t) for t in inst["hidden"][nm])]
            Rl = row_space(np.array([vec_of(f, 2, pp) for f in pl], dtype=np.int64), pp)
            for i, nq in enumerate([blk["u"], blk["other"]]):
                Rq = row_space(np.array([vec_of(zmod(f, pp), 2, pp) for f in nq], dtype=np.int64), pp)
                j2 = int(rank_mod(np.vstack([Rl, Rq]), pp))
                if j2 == Rl.shape[0] == Rq.shape[0]:
                    print(f"  recovered net {i} equals the planted {nm}", flush=True)
                    out[f"net{i}_equals"] = nm
    (ROOT/"data"/f"{tag}_w3c_quartic.json").write_text(json.dumps(out, default=str, indent=1))

for t in sys.argv[1:]: run(t)
