#!/usr/bin/env python3
"""variants of the double hexahedron: exact kernel of the full planting system (T_0 target c prod lam, T_1 target
c' l q mu_4 mu_5 mu_6) for (a) shared face, mu = lam; (b) shared face, mu random; (c) no shared face, mu = lam;
(d) no shared face, mu random.  Reports kernel dimension, freeness of c, c', and the x_5^6 functional."""
import sys, random, json, time
from fractions import Fraction
sys.path.insert(0, "lib"); sys.path.insert(0, "."); sys.path.insert(0, "scratch")
import numpy as np
import w6hexa as H, w6_hexa_build as WB
import t2_double_hexa_explore as T
from hlib import rank_mod

Z5 = (0,0,0,0,0,2)
p = 251

def full_kernel(w, D, l, Q0, lams, lam1, A1, q, mus):
    t0 = H.T0(l, Q0, None)
    t1 = H.T0(lam1, A1, None)
    basis, labels, rows0 = H.hexa_system(w, D, t0, lams, None)
    tgt1 = t1.restrict(H.gmul(H.gmul(l, q), H.gprod(mus)), 3)
    rows1 = [t1.vec(t1.restrict(f, 3), 6) for f in basis]
    rows1.append([-c for c in t1.vec(tgt1, 6)])
    nb = len(basis)
    full = [list(rows0[k]) + list(rows1[k]) for k in range(nb)]
    full.append(list(rows0[nb]) + [0] * len(rows1[0]))
    full.append([0] * len(rows0[0]) + list(rows1[nb]))
    rk, K = H.left_kernel_Q(full)
    c0free = any(v[nb] != 0 for v in K); c1free = any(v[nb + 1] != 0 for v in K)
    both = [v for v in K if v[nb] != 0 and v[nb + 1] != 0]
    x56 = [f.get((0,0,0,0,0,6), 0) for f in basis]
    # x5^6 functional restricted to kernel vectors with both c nonzero: is it nonzero on the kernel?
    x56_on_K = [sum(v[k] * x56[k] for k in range(nb)) for v in K]
    # effective dimension: rank of the member sextics mod p
    mon6 = H.even_monomials(6); idx = {m: i for i, m in enumerate(mon6)}
    rowsF = []
    for v in K:
        F = {}
        for k in range(nb):
            if v[k]:
                F = H.gadd(F, H.gscale(basis[k], v[k]))
        r = [0] * len(mon6)
        for m, c in F.items():
            r[idx[m]] = c % p
        rowsF.append(r)
    eff = int(rank_mod(np.array(rowsF, dtype=np.int64), p)) if rowsF else 0
    return {"rank": rk, "kernel": len(K), "effective_mod_p": eff, "c_T0_free": c0free, "c_T1_free": c1free, "n_both": len(both),
            "x5^6_nonzero_on_kernel": any(x != 0 for x in x56_on_K),
            "x5^6_nonzero_with_both_c": any(sum(v[k] * x56[k] for k in range(nb)) != 0 for v in both)}

def main():
    rng = random.Random(7)
    con, u, M, w, D = WB.load_datum()
    fr = WB.adapted_frame(M, D)
    l, lam1, e5 = fr["l"], fr["lam1"], fr["QD"][Z5]
    dec = T.conic_decomposition(Fraction(-1), fr, rng)
    frame = T.build_frame(dec, fr, rng)
    lams456 = [WB.rand_lin(rng) for _ in range(3)]
    lams = [lam1, frame["lam2"], frame["lam3"]] + lams456
    mus = [WB.rand_lin(rng) for _ in range(3)]
    out = {}
    t = time.time()
    out["a_shared_mu_eq_lam"] = full_kernel(w, D, l, frame["Q0_int"], lams, lam1, frame["A1_int"], frame["q_int"], lams456)
    print("(a) shared face, mu = lam:", out["a_shared_mu_eq_lam"], f"({time.time()-t:.1f}s)", flush=True)
    out["b_shared_mu_random"] = full_kernel(w, D, l, frame["Q0_int"], lams, lam1, frame["A1_int"], frame["q_int"], mus)
    print("(b) shared face, mu random:", out["b_shared_mu_random"], f"({time.time()-t:.1f}s)", flush=True)
    # mixed: one mu equal to a lam, two random
    out["b2_shared_mu_one_shared"] = full_kernel(w, D, l, frame["Q0_int"], lams, lam1, frame["A1_int"], frame["q_int"], [lams456[0]] + mus[:2])
    print("(b2) shared face, mu = (lam4, random, random):", out["b2_shared_mu_one_shared"], f"({time.time()-t:.1f}s)", flush=True)
    # (c), (d): no shared face: random nu_2, nu_3, kappa2 = 1, e' = -4 ; Q_0 with random lam2, lam3, kappa = 1
    lam2r, lam3r = WB.rand_lin(rng), WB.rand_lin(rng)
    Q0r = H.gadd(fr["QD"], H.gmul(lam2r, lam3r))
    lamsr = [lam1, lam2r, lam3r] + lams456
    nu2r, nu3r = WB.rand_lin(rng), WB.rand_lin(rng)
    qr = H.gadd(H.gmul(nu2r, nu3r), {Z5: -4})
    A1r = H.gadd(fr["AD"], qr)
    out["c_noshared_mu_eq_lam"] = full_kernel(w, D, l, Q0r, lamsr, lam1, A1r, qr, lams456)
    print("(c) no shared face, mu = lam:", out["c_noshared_mu_eq_lam"], f"({time.time()-t:.1f}s)", flush=True)
    out["d_noshared_mu_random"] = full_kernel(w, D, l, Q0r, lamsr, lam1, A1r, qr, mus)
    print("(d) no shared face, mu random:", out["d_noshared_mu_random"], f"({time.time()-t:.1f}s)", flush=True)
    # (e): shared face but hexahedron 2 planes mu_t = lam_t + a_t l (same lines on Pi, different planes)
    mus_e = [H.gadd(x, H.gscale(l, rng.choice([1, -1, 2]))) for x in lams456]
    out["e_shared_mu_lam_plus_l"] = full_kernel(w, D, l, frame["Q0_int"], lams, lam1, frame["A1_int"], frame["q_int"], mus_e)
    print("(e) shared face, mu = lam + a l:", out["e_shared_mu_lam_plus_l"], f"({time.time()-t:.1f}s)", flush=True)
    json.dump(out, open("logs/t2_dhexa_variants.json", "w"), indent=1, default=str)

main()
