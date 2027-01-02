#!/usr/bin/env python3
"""probe_mix3.py: are the structured rank 2 syzygies present in the mix3 module at all?"""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from blind2 import graded_annihilator, fingerprint
from hlib import from_json_poly, monomials, pmul, poly_of, rank_mod, row_space, vec_of, pdeg
from multi import graded_syzygies, syzygy_matrix_e
from w3lib import in_span, solve_affine
ROOT = Path(__file__).resolve().parent.parent
SCRATCH = ROOT/".build_cache"/"scratch"
tag = "mix3_222_222_122"
inst = json.loads((ROOT/"data"/f"{tag}.json").read_text()); p = inst["blind"]["p"]
ann = graded_annihilator(inst["blind"]["F1"], inst["blind"]["P_target"], p, str(SCRATCH/f"{tag}.hdump"))
A = ann["a"]; anchor = row_space(A[5], p)
atoms = [[from_json_poly(g) for g in at["gens"]] for at in inst["hidden"]["atoms"]]
q1 = [g for g in atoms[0] if pdeg(g)==2]; q2 = [g for g in atoms[1] if pdeg(g)==2]
l3 = [g for g in atoms[2] if pdeg(g)==1][0]
prods = [pmul(pmul(a,b,p), l3, p) for a in q1 for b in q2]
ins = [in_span(anchor, vec_of(f,5,p), p) for f in prods]
print(f"the 9 products u1_i u2_j l3 lie in a_5: {sum(ins)}/9")
Pr = row_space(np.array([vec_of(f,5,p) for f in prods], dtype=np.int64), p)
print(f"they span {Pr.shape[0]} dimensions of the {anchor.shape[0]} dimensional anchor")
Syz, lab, n = graded_syzygies(anchor, 5, 2, p)
print(f"quadratic syzygy module dim {Syz.shape[0]}")
# express one structured Koszul syzygy in the module and confirm membership
mon2 = monomials(2); idx2 = {m:i for i,m in enumerate(mon2)}
def syz_vector(pairs):
    """pairs: list of (anchor-element-as-form, coefficient quadric); build the lab-indexed vector"""
    v = np.zeros(len(lab), dtype=np.int64)
    for f5, c2 in pairs:
        x, _ = solve_affine(anchor.T % p, vec_of(f5,5,p) % p, p)
        if x is None: return None
        for b in range(n):
            if x[b] % p:
                for m, cv in c2.items():
                    j = lab.index((b, m))
                    v[j] = (v[j] + int(x[b])*int(cv)) % p
    return v
# u1_0 (x) (u1_1 u2_0 l3) - u1_1 (x) (u1_0 u2_0 l3) = 0
f_a = pmul(pmul(q1[1], q2[0], p), l3, p)
f_b = pmul(pmul(q1[0], q2[0], p), l3, p)
v = syz_vector([(f_a, q1[0]), (f_b, {m:(p-c)%p for m,c in q1[1].items()})])
if v is not None:
    print(f"structured Koszul syzygy lies in the module: {in_span(Syz, v, p)}")
    Mx = syzygy_matrix_e(v, lab, n, 2, p)
    print(f"  its rank is {rank_mod(Mx, p)} and its coefficient span has dim {row_space(Mx,p).shape[0]}")
