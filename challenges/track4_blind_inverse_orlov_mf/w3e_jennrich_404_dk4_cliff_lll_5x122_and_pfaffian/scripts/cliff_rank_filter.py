#!/usr/bin/env python3
"""cliff_rank_filter.py: rank(H_Q) inside N'(K_4) on inc20_bilin, the rank filter of the prompt.

Reads the j = 4 dump of run_cliff_w3e.py (H_P, then H_Q for a basis of the 53 dimensional N'(K_4)),
and records the Hessian ranks of random elements of N'(K_4), of random elements of the atom span
recovered by the degree 1 filter, and of single recovered atom classes.
"""
import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from annfilter import solve_deg1      # noqa: E402
from hlib import rank_mod, read_hdump  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
dump = ROOT / ".build_cache" / "scratch" / "inc20_bilin.cliff.g4.ann12"
p, C6, Hs = read_hdump(str(dump))
HP, HQ = Hs[0], Hs[1:]
rng = random.Random(9)


def comb(Hlist, cs):
    H = np.zeros_like(HP)
    for c, M in zip(cs, Hlist):
        if c:
            H = (H + c * M) % p
    return H


generic = [int(rank_mod(comb(HQ, [rng.randrange(p) for _ in HQ]), p)) for _ in range(4)]
rep, data = solve_deg1(str(dump), p, verbose=False)
atomH = [c["H"] for c in data["classes"]]
single = [int(rank_mod(H, p)) for H in atomH[:4]]
span = [int(rank_mod(comb(atomH, [rng.randrange(1, p) for _ in atomH]), p)) for _ in range(2)]
out = {"nprime_dim": len(HQ), "rank_H_P": int(rank_mod(HP, p)),
       "random_in_nprime": generic, "random_in_atom_span": span,
       "single_atom_classes": single, "filter": rep}
print(out)
path = ROOT / "data" / "inc20_bilin_w3e_cliff_rankfilter.json"
path.write_text(json.dumps(out, default=str, indent=1))
