#!/usr/bin/env python3
"""proto_elliptic_pencil.py: ruling planes of the quadric pencil through an elliptic quartic.

Thirteen alpha points on E = S_0 cap S_1 in P^3; every quadric of the pencil contains them, so each
split member gives two ruling planes meeting all thirteen alpha planes. Prints how the conditions
these planes impose on sextics grow, alone and with the alpha planes. A prototype outside the
verifier: python3 -B scripts/proto_elliptic_pencil.py
"""
import itertools
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from planegeo import *
p = 251
rng = random.Random(11)
def randsym():
    A = np.array([[rng.randrange(p) for _ in range(4)] for _ in range(4)], dtype=np.int64)
    return (A + A.T) % p
S0, S1 = randsym(), randsym()
pts = []
for a in range(p):
    for b in range(p):
        X = np.array([[1, a, b, c] for c in range(p)], dtype=np.int64)
        q0 = np.einsum('ij,jk,ik->i', X, S0, X) % p
        q1 = np.einsum('ij,jk,ik->i', X, S1, X) % p
        for c in np.nonzero((q0 == 0) & (q1 == 0))[0]:
            pts.append(X[c])
V = [pts[i] for i in rng.sample(range(len(pts)), 13)]
A = [alpha_plane(v) for v in V]
ruling = []
lams = list(range(p)); rng.shuffle(lams)
for lam in lams:
    rp = ruling_planes((S0 + lam * S1) % p, rng)
    if rp is None:
        continue
    for R in rp:
        trial = A + ruling + [R]
        inter, nodes, triple = incidence_graph(trial)
        if triple or any(v > 1 for v in inter.values()):
            continue
        ruling.append(R)
    if len(ruling) >= 24:
        break
M_alpha = np.vstack([restriction_rows(R) for R in A]) % p
print('ruling planes available', len(ruling))
for e in range(0, 25, 2):
    sub = ruling[:e]
    Mr = np.vstack([restriction_rows(R) for R in sub]) % p if e else np.zeros((0, 462), dtype=np.int64)
    cod_r = rank_mod(Mr, p) if e else 0
    cod = rank_mod(np.vstack([M_alpha, Mr]), p)
    print('e', e, 'ruling alone codim', cod_r, '(28e', 28 * e, ')  with 13 alpha codim', cod, 'dimC6', 462 - cod)
