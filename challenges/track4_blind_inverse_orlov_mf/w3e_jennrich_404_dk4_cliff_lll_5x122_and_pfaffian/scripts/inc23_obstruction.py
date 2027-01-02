#!/usr/bin/env python3
"""inc23_obstruction.py: 16 alpha planes plus 7 ruling planes force the quadric into every sextic.

Counting on the quadric Q: the alpha planes impose 28 s - C(s, 2) conditions on H^0(O_Q(6)), which
has dimension 336, and each ruling plane meets Q in a conic through 9 alpha nodes, adding 13 - 9 = 4
more.  For s = 16, e = 7 that is 328 + 28 = 356 > 336, so every sextic through the configuration
vanishes on Q: C_6 = q S_4 cap (sextics through the ruling planes), and every member is reducible.
The check rebuilds the configuration, measures dim C_6, and verifies C_6 inside q S_4.
"""
import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gen_incid_w3e import build_alpha                          # noqa: E402
from hlib import ideal_degree_part, rank_mod, row_space         # noqa: E402
from planegeo import common_sextics, incidence_graph, klein_form  # noqa: E402

P = 251
ROOT = Path(__file__).resolve().parent.parent
rng = random.Random(523023)
Rs, info = build_alpha(16, 7, rng, log=lambda s: None)
inter, nodes, triple = incidence_graph(Rs)
C6, codim = common_sextics(Rs)
# the Klein quadric in Pluecker coordinates: p01 p23 - p02 p13 + p03 p12
q = {(1, 0, 0, 0, 0, 1): 1, (0, 1, 0, 0, 1, 0): P - 1, (0, 0, 1, 1, 0, 0): 1}
QS4 = row_space(ideal_degree_part([q], 6, P), P)
inside = rank_mod(np.vstack([QS4, C6]), P) == QS4.shape[0]
rec = {"alpha_planes": 16, "ruling_planes": 7, "k": len(Rs), "incidences": len(nodes),
       "triple_points": len(triple), "predicted_codim": 28 * len(Rs) - len(nodes),
       "measured_codim": int(codim), "dim_C6": int(C6.shape[0]),
       "quadric_conditions_alpha": 28 * 16 - 120, "quadric_conditions_rulings": 4 * 7,
       "h0_OQ6": 336, "C6_inside_q_S4": bool(inside)}
print(rec)
(ROOT / "data" / "w3e_inc23_obstruction.json").write_text(json.dumps(rec, indent=1))
