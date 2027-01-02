#!/usr/bin/env python3
"""probe_ci2.py: the colon profile tau on the planted generators of ciplusres_222_223."""
import json, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from blind2 import graded_annihilator, fingerprint
from hlib import from_json_poly, monomials, pmul, poly_of, rank_mod, row_space, vec_of
from w3lib import in_span
from probe_ci import colon_dim
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"
tag = "ciplusres_222_223"
inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH/f"{tag}.hdump"))
A = ann["a"]; a3, a4 = A[3], A[4]
hid = inst["hidden"]
def dg(f): return max(sum(m) for m in f)
u  = [from_json_poly(t) for t in hid["u"]]
up = [from_json_poly(t) for t in hid["up"]]
w  = [from_json_poly(t) for t in hid["w"]]
v  = [from_json_poly(t) for t in hid["v"]]
print("degrees u", [dg(f) for f in u], "up", [dg(f) for f in up], "w", [dg(f) for f in w], "v", [dg(f) for f in v])
for name, fs in (("u",u),("up",up),("w",w),("v",v)):
    for i,f in enumerate(fs):
        d = dg(f)
        ins = in_span(A[d], vec_of(f,d,p), p) if d in A and A[d].shape[0] else False
        t = colon_dim(f, a4, p) if d==2 else None
        print(f"  {name}[{i}] deg {d} in a_{d}? {ins}  tau={t}")
# the Segre products
for i,qi in enumerate(u):
    for j,qj in enumerate(up):
        if dg(qi)==2 and dg(qj)==2:
            pr = pmul(qi,qj,p)
            print(f"  Segre u[{i}]*up[{j}] in a_4? {in_span(a4, vec_of(pr,4,p), p)}")
# the net space
net = [f for f in u if dg(f)==2] + [f for f in up if dg(f)==2]
M = np.array([vec_of(f,2,p) for f in net], dtype=np.int64)
print(f"  planted net space dim {rank_mod(M,p)} (expect 5)")
