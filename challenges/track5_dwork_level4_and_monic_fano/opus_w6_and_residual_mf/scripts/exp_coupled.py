#!/usr/bin/env python3
"""exp_coupled.py: Part 2(a) coupled two-class Hodge-locus experiment.

For a smooth sextic X = V(F) containing two Koszul complete-intersection surfaces Z_1, Z_2 in
four intersection configurations, compute over F_p:
  * K_i = ker(H_{P_i} : R_6 -> R_18) and the CI tangent spaces J_i = (u^(i), v^(i))_6 mod Jac,
  * the full pencil ker(c1 H_1 + c2 H_2) for every (c1 : c2), locating all special ratios,
  * the excess E(c) = ker(c1 H1 + c2 H2) / (K_1 cap K_2) and whether it is explained by a union CI.
Writes data/coupled_<config>_p<p>.json (witness data) and receipts/coupled_pencil_p<p>.json.
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlib import *  # noqa: E402,F401,F403

ROOT = Path(__file__).resolve().parent.parent


def solve_rep(F: dict, u: list[dict], p: int) -> list[dict] | None:
    """Find v_i with sum u_i v_i = F (degree 6)."""
    cols = []
    labels = []
    for i, ui in enumerate(u):
        d = pdeg(ui)
        for m in monomials(6 - d):
            cols.append(vec_of(pmul(ui, {m: 1}, p), 6, p))
            labels.append((i, m))
    A = np.array(cols, dtype=np.int64).T  # 462 x n
    b = vec_of(F, 6, p)
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    n = A.shape[1]
    if n in piv:
        return None
    x = np.zeros(n, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, n]
    v = [dict() for _ in u]
    for val, (i, m) in zip(x, labels):
        if val % p:
            v[i][m] = int(val) % p
    return v


def build_config(name: str, p: int, seed: int) -> dict:
    rng = random.Random(seed)
    R = lambda d: rand_form(d, p, rng)
    if name == "A_disjoint":
        u1 = [R(2), R(2), R(3)]
        u2 = [R(1), R(2), R(3)]
        union = None
    elif name == "T_transversal_control":
        u1 = [R(1), R(2), R(2)]
        u2 = [R(1), R(1), R(3)]
        union = None
    elif name == "A2_disjoint_233_223":
        u1 = [R(2), R(3), R(3)]
        u2 = [R(2), R(2), R(3)]
        union = None
    elif name == "A4_disjoint_222_223":
        u1 = [R(2), R(2), R(2)]
        u2 = [R(2), R(2), R(3)]
        union = None
    elif name == "B_points_common_hyperplane":
        l = R(1)
        u1 = [l, R(2), R(3)]
        u2 = [l, R(2), R(3)]
        union = None
    elif name == "D_shared_threefold_union_CI":
        l, q = R(1), R(2)
        c, m = R(3), R(1)
        u1 = [l, q, c]
        u2 = [l, q, m]
        union = [l, q, pmul(c, m, p)]
    elif name == "E_complementary_residual":
        # Z1 = V(l, q, c), Z2 = V(l, q, c') with deg c + deg c' = 6 - 2 ... here deg(c c') = 4 via quadrics
        l, q = R(1), R(2)
        c, c2 = R(2), R(2)
        u1 = [l, q, c]
        u2 = [l, q, c2]
        union = [l, q, pmul(c, c2, p)]
    else:
        raise ValueError(name)
    I1 = ideal_degree_part(u1, 6, p)
    I2 = ideal_degree_part(u2, 6, p)
    if union is not None:
        IU = ideal_degree_part(union, 6, p)
        space = intersect_rowspaces(intersect_rowspaces(I1, I2, p), IU, p)
    else:
        space = intersect_rowspaces(I1, I2, p)
    coeffs = np.array([rng.randrange(p) for _ in range(space.shape[0])], dtype=np.int64)
    Fv = (coeffs @ space) % p
    F = poly_of(Fv, 6, p)
    v1 = solve_rep(F, u1, p)
    v2 = solve_rep(F, u2, p)
    vU = solve_rep(F, union, p) if union is not None else None
    assert v1 is not None and v2 is not None
    return {"name": name, "p": p, "seed": seed, "F": F, "u1": u1, "v1": v1, "u2": u2, "v2": v2,
            "union": union, "vU": vU, "dim_space": int(space.shape[0])}


def kl_class(F: dict, u: list[dict], v: list[dict], p: int) -> list:
    A, B = koszul_4x4(u, v, p)
    assert check_mf(A, B, F, p)
    res = run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": [mf_block_json(A, B)]})
    assert res["status"] == "OK", res
    return res["P_KL_monomials"]


def pencil_special_values(H1: np.ndarray, H2: np.ndarray, p: int, rng: random.Random, tries: int = 2):
    """Special t in F_p-bar where rank(t H1 + H2) drops below the generic rank.
    Returns generic rank, the gcd polynomial of candidate special values, its degree profile and F_p roots
    with exact rank at each root, plus rank at t = infinity (H1) and t = 0 (H2)."""
    t_gen = rng.randrange(1, p)
    M = (t_gen * H1 + H2) % p
    r_gen = rank_mod(M, p)
    polys = []
    for _ in range(tries):
        t0 = rng.randrange(1, p)
        M0 = (t0 * H1 + H2) % p
        _, pr = rref(M0, p)          # pivot columns
        _, prr = rref(M0.T.copy(), p)  # pivot rows
        I, J = prr[:r_gen], pr[:r_gen]
        if len(I) < r_gen or len(J) < r_gen:
            continue
        M0s = M0[np.ix_(I, J)]
        if det_mod(M0s, p) == 0:
            continue
        H1s = H1[np.ix_(I, J)] % p
        X = (inv_mod(M0s, p) @ H1s) % p
        # det(M(t)) = det(M0) det(I + (t - t0) X); roots t with (t - t0) mu = -1 for eigenvalues mu of X
        cp = charpoly_mod(X, p)  # det(x I - X), low to high, degree r_gen
        # polynomial in s = t - t0: det(I + s X) = s^n det((1/s) I + X) = s^n * (-1)^n cp(-1/s)
        n = len(cp) - 1
        # q(s) = sum_k cp[k] (-1)^k ... build q(s) = (-1)^n sum_k cp[k] (-1/s)^k s^n = (-1)^n sum_k cp[k] (-1)^k s^(n-k)
        q_s = [0] * (n + 1)
        for k, c in enumerate(cp):
            q_s[n - k] = (c * (-1) ** (n + k)) % p
        # substitute s = t - t0 -> polynomial in t
        q_t = [0]
        powt = [1]
        for k, c in enumerate(q_s):
            if k:
                powt = upoly_mul(powt, [(-t0) % p, 1], p)
            if c:
                term = [(c * x) % p for x in powt]
                q_t = [((q_t[i] if i < len(q_t) else 0) + (term[i] if i < len(term) else 0)) % p for i in range(max(len(q_t), len(term)))]
        polys.append(ptrim(q_t))
    g = polys[0]
    for q in polys[1:]:
        g = upoly_gcd(g, q, p)
    g = ptrim(g)
    # F_p roots by brute force (p small)
    roots = []
    for t in range(p):
        val = 0
        for c in reversed(g):
            val = (val * t + c) % p
        if val == 0 and len(g) > 1:
            roots.append(t)
    root_info = []
    for t in roots:
        rk = rank_mod((t * H1 + H2) % p, p)
        root_info.append({"t": int(t), "rank": int(rk), "drop": int(r_gen - rk)})
    mult, cof = fp_root_multiplicities(g, p) if len(g) > 1 else ({}, 0)
    return {"generic_rank": int(r_gen), "special_poly_degree": len(g) - 1, "Fp_root_multiplicities": mult,
            "cofactor_degree_without_Fp_roots": int(cof),
            "Fp_roots": root_info, "rank_t_inf_H1": int(rank_mod(H1, p)), "rank_t0_H2": int(rank_mod(H2, p))}


def analyse(cfg: dict, H: list[np.ndarray], C6: np.ndarray, p: int, rng: random.Random) -> dict:
    to_r6 = lambda S: (S @ C6) % p if S.shape[0] else S.reshape(0, C6.shape[1])
    K = [left_kernel(Hi, p) for Hi in H]
    J1 = row_space(to_r6(ideal_degree_part(cfg["u1"] + cfg["v1"], 6, p)), p)
    J2 = row_space(to_r6(ideal_degree_part(cfg["u2"] + cfg["v2"], 6, p)), p)
    res = {"rank_H1": 426 - K[0].shape[0], "rank_H2": 426 - K[1].shape[0],
           "dim_J1_mod_jac": int(J1.shape[0]), "dim_J2_mod_jac": int(J2.shape[0])}
    res["K1_equals_J1"] = bool(K[0].shape[0] == J1.shape[0] and rank_mod(np.vstack([K[0], J1]), p) == J1.shape[0])
    res["K2_equals_J2"] = bool(K[1].shape[0] == J2.shape[0] and rank_mod(np.vstack([K[1], J2]), p) == J2.shape[0])
    K12 = intersect_rowspaces(K[0], K[1], p)
    J12 = intersect_rowspaces(J1, J2, p)
    res["dim_K1_cap_K2"] = int(K12.shape[0])
    res["dim_J1_cap_J2"] = int(J12.shape[0])
    res["dim_K1_plus_K2"] = int(rank_mod(np.vstack([K[0], K[1]]), p))
    res["transversal_K1_plus_K2_is_R6"] = res["dim_K1_plus_K2"] == 426
    pen = pencil_special_values(H[0], H[1], p, rng)
    res["pencil"] = pen
    # excess at each F_p special root: kernel of t H1 + H2 versus K12 and union CI space
    JU = None
    if cfg["union"] is not None and cfg["vU"] is not None:
        JU = row_space(to_r6(ideal_degree_part(cfg["union"] + cfg["vU"], 6, p)), p)
        res["dim_JU_mod_jac"] = int(JU.shape[0])
        KU = left_kernel(H[2], p)
        res["rank_HU"] = 426 - KU.shape[0]
        res["KU_equals_JU"] = bool(KU.shape[0] == JU.shape[0] and rank_mod(np.vstack([KU, JU]), p) == JU.shape[0])
    for info in pen["Fp_roots"]:
        t = info["t"]
        Kt = left_kernel((t * H[0] + H[1]) % p, p)
        info["dim_kernel"] = int(Kt.shape[0])
        info["excess_over_K1capK2"] = int(rank_mod(np.vstack([Kt, K12]), p) - K12.shape[0]) if K12.shape[0] else int(Kt.shape[0])
        if JU is not None:
            info["kernel_equals_JU"] = bool(Kt.shape[0] == JU.shape[0] and rank_mod(np.vstack([Kt, JU]), p) == JU.shape[0])
    return res


def run(p: int, configs: list[str], seed0: int = 20261231) -> dict:
    rng = random.Random(seed0 + p)
    out = {"p": p, "configs": {}}
    jobs = []
    for k, name in enumerate(configs):
        cfg = build_config(name, p, seed0 + 17 * k + p)
        for retry in range(1, 6):
            tw = run_hlab("tower", p, {"F_monomials": to_json_poly(cfg["F"])})
            if tw.get("smooth"):
                break
            cfg = build_config(name, p, seed0 + 17 * k + p + 1000 * retry)
        cfg["smooth_retry_seed"] = cfg["seed"]
        P1 = kl_class(cfg["F"], cfg["u1"], cfg["v1"], p)
        P2 = kl_class(cfg["F"], cfg["u2"], cfg["v2"], p)
        Plist = [P1, P2]
        if cfg["union"] is not None:
            PU = kl_class(cfg["F"], cfg["union"], cfg["vU"], p)
            Plist.append(PU)
        cfg["P_list"] = Plist
        dump = str(ROOT / "data" / f"hdump_{name}_p{p}.bin")
        payload = {"F_monomials": to_json_poly(cfg["F"]), "P_list": Plist, "kernel": False}
        inp = ROOT / "data" / f"hdump_{name}_p{p}_in.json"
        inp.write_text(json.dumps(payload))
        proc = subprocess.Popen([str(HLAB), "hdump", str(p), str(inp), dump], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        jobs.append((name, cfg, proc, dump))
    for name, cfg, proc, dump in jobs:
        so, se = proc.communicate(timeout=7200)
        meta = json.loads(so)
        assert meta["status"] == "OK" and meta["smooth"], meta
        pp, C6, H = read_hdump(dump)
        t = time.time()
        ana = analyse(cfg, H, C6, p, rng)
        ana["hlab_ranks"] = [r["rank"] for r in meta["results"]]
        ana["smooth"] = meta["smooth"]
        ana["analysis_s"] = round(time.time() - t, 1)
        ana["dim_F_space"] = cfg["dim_space"]
        # additivity of KL classes for union configurations: P_U == P_1 + P_2 or P_1 - P_2 in R_12?
        if cfg["union"] is not None:
            nf = run_hlab("nf", p, {"F_monomials": to_json_poly(cfg["F"]), "maxdeg": 18,
                                     "polys": [{"deg": 12, "monomials": P} for P in cfg["P_list"]]})
            a, b, c = (np.array(x, dtype=np.int64) for x in nf["nf"])
            rel = {}
            for s1 in range(p):
                if np.all((c - (a + s1 * b)) % p == 0):
                    rel["P_U = P_1 + s P_2, s"] = s1
            ana["union_class_relation"] = rel
        out["configs"][name] = ana
        data = {k: (v if k not in ("F", "u1", "v1", "u2", "v2", "union", "vU") else None) for k, v in cfg.items()}
        data["F"] = to_json_poly(cfg["F"])
        for key in ("u1", "v1", "u2", "v2"):
            data[key] = [to_json_poly(f) for f in cfg[key]]
        if cfg["union"] is not None:
            data["union"] = [to_json_poly(f) for f in cfg["union"]]
            data["vU"] = [to_json_poly(f) for f in cfg["vU"]]
        (ROOT / "data" / f"coupled_{name}_p{p}.json").write_text(json.dumps(data))
        print(name, json.dumps(ana)[:1500], flush=True)
    return out


if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 251
    names = sys.argv[2].split(",") if len(sys.argv) > 2 else ["A_disjoint", "B_points_common_hyperplane", "D_shared_threefold_union_CI", "E_complementary_residual"]
    res = run(p, names)
    (ROOT / "receipts").mkdir(exist_ok=True)
    (ROOT / "data" / f"coupled_pencil_raw_p{p}.json").write_text(json.dumps(res, indent=1))
