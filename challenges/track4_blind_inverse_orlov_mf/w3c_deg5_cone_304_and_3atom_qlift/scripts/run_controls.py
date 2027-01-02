#!/usr/bin/env python3
"""run_controls.py: planted fault negative controls for the Wave 3c cascades."""
import json, random, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from hlib import (NV, from_json_poly, monomials, rand_form, to_json_poly, poly_of, rank_mod,
                  row_space, vec_of, check_mf)
import w3c, score, deg5
from blind2 import graded_annihilator, fingerprint
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"; SCRATCH.mkdir(parents=True, exist_ok=True)
out = {}

def rec(name, detail):
    out[name] = detail
    print(f"  [{name}] {detail}", flush=True)

# N1: a corrupted entry of a recovered block must break A B = F I and the kernel
tag = "k122_k5"
inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
rep = w3c.solve_k122_cone(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                          str(SCRATCH/f"{tag}.hdump"), verbose=False)
assert rep["status"] == "ok", rep["status"]
F = from_json_poly(inst["blind"]["F1"])
A = [[from_json_poly(f) for f in r] for r in rep["atoms"][0]["A"]]
B = [[from_json_poly(f) for f in r] for r in rep["atoms"][0]["B"]]
rec("N1_clean_block_mf", check_mf(A, B, F, p))
Ac = [[dict(f) for f in r] for r in A]
k0 = sorted(Ac[0][1])[0]
Ac[0][1][k0] = (Ac[0][1][k0] + 1) % p
rec("N1_corrupted_block_mf", check_mf(Ac, B, F, p))
atoms_bad = json.loads(json.dumps(rep["atoms"]))
atoms_bad[0]["A"] = [[to_json_poly(f) for f in r] for r in Ac]
acc = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], atoms_bad, p, "N1")
rec("N1_kernel_on_corrupted", acc.get("status"))

# N2: the correct blocks against a random degree 12 class
rng = random.Random(20270118)
Pr = rand_form(12, p, rng)
acc2 = score.accept(inst["blind"]["F1"], to_json_poly(Pr), rep["atoms"], p, "N2")
rec("N2_kernel_random_target", acc2.get("status"))

# N3: the cone mechanism on a random degree 5 subspace of the same dimension
anchor = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p,
                            str(SCRATCH/f"{tag}.hdump"))["a"][5]
rr = np.array([[rng.randrange(p) for _ in range(len(monomials(5)))] for _ in range(anchor.shape[0])],
              dtype=np.int64)
K, n, ir = deg5.cone_tensor(row_space(rr, p), 5, p)
pts = deg5.rank_one_points(K, NV, n, p) if K.shape[0] else {"sym_solution_dim": 0, "points": []}
rec("N3_random_anchor_cone", {"kernel_dim": int(K.shape[0]), "image_rank": ir,
                              "sym_solution_dim": pts["sym_solution_dim"],
                              "rank_one_points": len(pts["points"])})

# N4: one atom alone against the five atom target
acc4 = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"][:1], p, "N4")
rec("N4_kernel_single_atom", acc4.get("status"))

# N5: the fitted weights rotated
accW = score.accept(inst["blind"]["F1"], inst["blind"]["P_target"], rep["atoms"], p, "N5ref")
w = accW["weights"]
from w3lib import kernel_eval
blocks = score.blocks_of(rep["atoms"])
wr = w[1:] + w[:1]
ev = kernel_eval(inst["blind"]["F1"], inst["blind"]["P_target"],
                 [(Ax, Bx, wi) for (Ax, Bx), wi in zip(blocks, wr)], p, cid="N5")
rec("N5_kernel_rotated_weights", ev.get("status"))

# N6: mix4 cascade handed a random degree 5 anchor must refuse
tag4 = "mix4_222_122x3"
inst4 = json.loads((ROOT/"data"/f"{tag4}.json").read_text())
rep4 = w3c.solve_mix_deg5(inst4["blind"]["F1"], to_json_poly(rand_form(12, p, rng)), p,
                          str(SCRATCH/"N6.hdump"), verbose=False)
rec("N6_mix4_random_target", rep4.get("status"))

(ROOT/"data"/"w3c_controls.json").write_text(json.dumps(out, default=str, indent=1))
