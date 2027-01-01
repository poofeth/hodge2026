#!/usr/bin/env python3
"""t2_profile_counts.py: how many further planted surfaces of the listed profiles the 55-parameter adapted-hexahedron
family (effective 52) of data/w6_hexa6_construction_Q.json can carry, mod p = 251.  Profiles:
    CS(t)    weighted CI sharing a conic with face t (base plane through a line of the face plane, quadric equal to
             Q_0 on that plane): 17 conditions in Wave 3c;
    GEN(s,t) general CI V(l', mu', Q_0 + eps lam_s lam_t) whose four points on T_0 lie on faces s and t: 23 conditions;
    BPL(t)   base plane through a line of face plane t, generic quadric: 22 or 23 conditions.
For each combination the rank of the conditions on the 55 parameters, the kernel, the effective number of sextics,
whether c0 (the prod lam coefficient) is free and whether the x_5^6 functional is nonzero on the kernel (P_5 off X)
are recorded; a combination is usable only if the kernel has a member with c0 != 0 and x_5^6 != 0.
Output: logs/t2_profile_counts.json"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "lib"))
from hlib import left_kernel, rank_mod  # noqa: E402
import w6hexa as H  # noqa: E402
import w6_hexa_build as WB  # noqa: E402

p = 251
rng = random.Random(20270113)
con, u, M, w, D = WB.load_datum()
fr = WB.adapted_frame(M, D)
l = fr["l"]
base = json.loads((HERE / "data" / "w6_hexa6_construction_Q.json").read_text())
lams = [H.from_json(x) for x in base["hexa"]["lam"]]
kappa = base["hexa"]["kappa"]
Q0 = H.from_json(base["hexa"]["Q0"])
units = WB.unit_params()
Funit = [WB.explicit_member(w, D, fr, lams, kappa, q)["F"] for q in units]
i_c0 = next(i for i, q in enumerate(units) if q["c0"])
i_ap0 = next(i for i, q in enumerate(units) if q["ap"][0])
mon6 = H.even_monomials(6)
idx6 = {m: i for i, m in enumerate(mon6)}
FU = np.zeros((len(Funit), len(mon6)), dtype=np.int64)
for k, f in enumerate(Funit):
    for m, c in f.items():
        FU[k, idx6[m]] = c % p
x56 = np.array([f.get((0, 0, 0, 0, 0, 6), 0) % p for f in Funit], dtype=np.int64)


def general_ci(s, t):
    """base plane spanned by three random integer points (P_0 != 0 direction), quadric Q_0 + eps lam_s lam_t"""
    while True:
        pts = [[rng.randint(-2, 2) for _ in range(5)] for _ in range(3)]
        if rank_mod(np.array(pts, dtype=np.int64) % p, p) == 3:
            break
    eps = rng.choice([1, -1, 2, -2])
    Q = H.gadd(Q0, H.gscale(H.gmul(lams[s], lams[t]), eps))
    return WB.ParamCI(pts, Q)


def base_plane_through_face_line(t):
    """base plane through a line of the face plane {l = lam_t = 0}, generic quadric with x_5^2 coefficient e5"""
    basis = WB.int_kernel([H.lin_coeffs(l)[:5], H.lin_coeffs(lams[t])[:5]])
    while True:
        P = []
        for _ in range(2):
            co = [rng.randint(-2, 2) for _ in basis]
            P.append([sum(c * b[i] for c, b in zip(co, basis)) for i in range(5)])
        G = [rng.randint(-2, 2) for _ in range(5)]
        if rank_mod(np.array(P + [G], dtype=np.int64) % p, p) == 3:
            break
    Q = H.gadd({(0, 0, 0, 0, 0, 2): Q0[(0, 0, 0, 0, 0, 2)]}, H.gclean({m: rng.randint(-2, 2) for m in H.monomials_n(2, range(5))}))
    return WB.ParamCI(P + [G], Q)


def cols_of(S):
    return np.array([[int(x) % p for x in S.vec(S.restrict(f))] for f in Funit], dtype=np.int64)


def stat(Cs):
    C = np.hstack(Cs) if Cs else np.zeros((len(Funit), 0), dtype=np.int64)
    K = left_kernel(C, p) if C.shape[1] else np.eye(len(Funit), dtype=np.int64)
    eff = int(rank_mod((K @ FU) % p, p)) if K.shape[0] else 0
    return {"conditions": int(C.shape[1]), "rank": int(rank_mod(C, p)) if C.shape[1] else 0, "kernel": int(K.shape[0]), "effective_sextics": eff,
            "c0_free": bool(np.any(K[:, i_c0] % p)) if K.shape[0] else False, "x5^6_nonzero_on_kernel": bool(np.any((K @ x56) % p)) if K.shape[0] else False}


def main():
    t0 = time.time()
    out = {"p": p, "family": "55 explicit parameters (effective 52) of the six-face sextic data/w6_hexa6_construction_Q.json"}
    out["none"] = stat([])
    profiles = {}
    # single profiles (two random draws each)
    for name, make in [("CS4", lambda: WB.conic_sharing_ci(l, lams, Q0, 3, rng, (p,))), ("CS5", lambda: WB.conic_sharing_ci(l, lams, Q0, 4, rng, (p,))),
                       ("CS6", lambda: WB.conic_sharing_ci(l, lams, Q0, 5, rng, (p,))), ("GEN16", lambda: general_ci(0, 5)), ("GEN23", lambda: general_ci(1, 2)),
                       ("GEN45", lambda: general_ci(3, 4)), ("BPL2", lambda: base_plane_through_face_line(1)), ("BPL3", lambda: base_plane_through_face_line(2)),
                       ("BPL4", lambda: base_plane_through_face_line(3))]:
        profiles[name] = [stat([cols_of(make())]) for _ in range(2)]
        print(name, profiles[name], f"({time.time()-t0:.1f}s)", flush=True)
    out["single"] = profiles
    # combinations: the usable pairs and all triples of usable profiles (two draws each)
    makers = {"CS4": lambda: WB.conic_sharing_ci(l, lams, Q0, 3, rng, (p,)), "CS5": lambda: WB.conic_sharing_ci(l, lams, Q0, 4, rng, (p,)),
              "CS6": lambda: WB.conic_sharing_ci(l, lams, Q0, 5, rng, (p,)), "GEN16": lambda: general_ci(0, 5), "GEN23": lambda: general_ci(1, 2),
              "BPL2": lambda: base_plane_through_face_line(1), "BPL3": lambda: base_plane_through_face_line(2)}
    combos = {}
    for k in (2, 3):
        for names in itertools.combinations(makers, k):
            res = [stat([cols_of(makers[n]()) for n in names]) for _ in range(2)]
            combos["+".join(names)] = res
            usable = any(r["c0_free"] and r["x5^6_nonzero_on_kernel"] for r in res)
            print("+".join(names), "usable" if usable else "dead", res[0], f"({time.time()-t0:.1f}s)", flush=True)
    out["combos"] = combos
    out["max_extra_surfaces_usable"] = max([len(n.split("+")) for n, res in combos.items() if any(r["c0_free"] and r["x5^6_nonzero_on_kernel"] for r in res)] + [0])
    out["elapsed_s"] = round(time.time() - t0, 1)
    (HERE / "logs" / "t2_profile_counts.json").write_text(json.dumps(out, indent=1))
    print("max number of extra planted surfaces with a usable member:", out["max_extra_surfaces_usable"])


if __name__ == "__main__":
    main()
