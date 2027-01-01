#!/usr/bin/env python3
"""class of the mirror residual R_v = V(M g, D) on the span-8 sextic (hexa8) at p = 251: is it independent of the
eight planted classes?  F = u^T M g + D h = g^T M^T u + D h, so the builder with (u, M, g) -> (g, M^T, u) gives the
Eisenbud factorisation of (M g, D)."""
import json, sys, time
sys.path.insert(0, "lib")
import numpy as np
from hlib import check_mf, from_json_poly, koszul_4x4, minimize_mf, pclean, pdeg, rank_mod
from resmf import build_rank7_mf
import w6classes as WC
import w6hexa as H
p = int(sys.argv[1]) if len(sys.argv) > 1 else 251
t0 = time.time()
Q8 = json.load(open("data/w6_hexa8_construction_Q.json"))
J = H.from_json
rp = lambda f: H.reduce_mod(f, p)
u = [rp(J(f)) for f in Q8["u"]]; M = [[rp(J(f)) for f in r] for r in Q8["M"]]; g = [rp(J(f)) for f in Q8["g"]]; h = rp(J(Q8["h"])); F = rp(J(Q8["F"]))
MT = [[M[j][i] for j in range(3)] for i in range(3)]
blocks = {}
for cd in Q8["ci_data"]:
    gens = [rp(J(cd["l"])), rp(J(cd["lam"])), rp(J(cd["Q0"]))]
    rep = WC.ideal_rep(F, gens, p); assert rep is not None
    A, B = koszul_4x4(gens, rep, p); assert check_mf(A, B, F, p)
    blocks[cd["name"]] = (A, B)
A7, B7, w_, D_, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
Am, Bm, canc = minimize_mf(A7, B7, p); assert check_mf(Am, Bm, F, p)
blocks["R"] = (Am, Bm)
print("R:", info["mf_ok"], "cancelled", canc, "rank", len(Am), f"({time.time()-t0:.1f}s)", flush=True)
A7v, B7v, wv, Dv, infov = build_rank7_mf(g, None, MT, F, p, g=u, h=h)
Amv, Bmv, cancv = minimize_mf(A7v, B7v, p); assert check_mf(Amv, Bmv, F, p)
blocks["Rv"] = (Amv, Bmv)
degs = sorted({pdeg(f) for r in Amv for f in r if pclean(f, p)} | {pdeg(f) for r in Bmv for f in r if pclean(f, p)})
print("R_v:", infov["mf_ok"], "cancelled", cancv, "rank", len(Amv), "degrees", degs, "w_v degrees", [pdeg(f) for f in wv], f"({time.time()-t0:.1f}s)", flush=True)
classes = WC.kl_classes(p, F, blocks)
basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
names = list(blocks)
print("supports:", {n: int(np.count_nonzero(vecs[n] % p)) for n in names}, f"({time.time()-t0:.1f}s)")
print("odd parity all:", all(np.count_nonzero(vecs[n][even_idx] % p) == 0 for n in names))
eight = [n for n in names if n != "Rv"]
print("rank(8 planted):", WC.span_rank(vecs, eight, p), " rank(8 + R_v):", WC.span_rank(vecs, names, p), " rank(faces + R_v):", WC.span_rank(vecs, [n for n in names if n.startswith('face')] + ["Rv"], p), " rank(R, R_v):", WC.span_rank(vecs, ["R", "Rv"], p))
phi, res = WC.socle_table(p, F)
Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
G = WC.gram(vecs, names, odd_idx, Godd, p)
off = int(G[0, 1]); k0 = off * pow((-20 * pow(3, p - 2, p)) % p, p - 2, p) % p; k0i = pow(k0, p - 2, p)
def small(x):
    x %= p; return x if x <= p // 2 else x - p
iv = names.index("Rv"); ir = names.index("R")
print("3 x <Rv', S_t'> / kappa0 for the 8 CIs:", [small(3 * int(G[iv, i]) * k0i) for i in range(8)])
print("<Rv', R'>/kappa0:", small(int(G[iv, ir]) * k0i), " <Rv',Rv'>/kappa0:", small(int(G[iv, iv]) * k0i), " <R',R'>/kappa0:", small(int(G[ir, ir]) * k0i))
print("3 x <R', S_t'>/kappa0:", [small(3 * int(G[ir, i]) * k0i) for i in range(8)])
print(f"done {time.time()-t0:.1f}s")
