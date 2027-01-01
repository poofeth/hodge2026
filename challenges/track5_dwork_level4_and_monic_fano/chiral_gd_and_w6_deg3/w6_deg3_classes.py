#!/usr/bin/env python3
"""w6_deg3_classes.py: Kapustin-Li classes and span growth for a determinantal sextic X = V(F), F = w . g + D h,
with planted weighted complete intersections, built by w6_deg3_build.py (or any construction JSON of that format).

Computes over F_p:
  (a) the four reflection-orbit weighted CI surfaces V(l_1^{+-}, l_2^{+-}, x_5^2 - q) with rank-4 Koszul MFs;
  (b) the residual surface R = V(w_0, w_1, w_2, D) with its rank-7 Eisenbud MF (resmf.build_rank7_mf), reduced check;
  (c) the mirror residual R_2 = V(v_0, v_1, v_2, D) with v = M g (F = u . v + D h), rank-7 MF;
  (d) non-Koszul diagnostics: F not in (u), F not in (w), F not in (v), D h not in (w);
  (e) Kapustin-Li classes via hlab kl, normal forms in R(F)_12 via hlab nf, x_5-parity supports, and the ranks of the
      spans: CI orbit; CI + [R]; CI + [R] + [R_2]; all inside R(F)_12^{tau = +1} (x_5-odd monomials);
  (f) the independent C++ kernel check (blind_mf_eval_kernel --eval) of the rank-7 block against its own KL class.
Writes data/<stem>_classes.json.
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
from hlib import (KERNEL, check_mf, from_json_poly, koszul_4x4, mf_block_json, minimize_mf, padd, pclean, pdeg,  # noqa: E402
                  pmul, rank_mod, run_hlab, to_json_poly, monomials, vec_of, rref)
from resmf import build_rank7_mf  # noqa: E402


def ideal_rep(F, gens, p):
    cols, labels = [], []
    for i, gi in enumerate(gens):
        d = pdeg(gi)
        for m in monomials(6 - d):
            cols.append(vec_of(pmul(gi, {m: 1}, p), 6, p))
            labels.append((i, m))
    A = np.array(cols, dtype=np.int64).T
    b = vec_of(F, 6, p)
    aug = np.hstack([A, b.reshape(-1, 1)]) % p
    R, piv = rref(aug, p)
    nc = A.shape[1]
    if nc in piv:
        return None
    x = np.zeros(nc, dtype=np.int64)
    for i, c in enumerate(piv):
        x[c] = R[i, nc]
    v = [dict() for _ in gens]
    for val, (i, m) in zip(x, labels):
        if val % p:
            v[i][m] = int(val) % p
    return v


def reflect(f, var, p):
    return pclean({m: ((p - 1) * c if m[var] % 2 else c) % p for m, c in f.items()}, p)


def kernel_eval(p, F, A, B, P_target, tag):
    """blind_mf_eval_kernel --eval: checks the block and compares its KL class with P_target mod Jac(F)_12."""
    chal = {"challenges": [{"challenge_id": tag, "p": p, "F_monomials": to_json_poly(F), "P_target_monomials": P_target}]}
    sol = {"blocks": [mf_block_json(A, B)]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fc, tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fs:
        json.dump(chal, fc)
        json.dump(sol, fs)
        cpath, spath = fc.name, fs.name
    out = subprocess.run([str(KERNEL), "--eval", cpath, tag, spath], capture_output=True, text=True, timeout=3600)
    try:
        return json.loads(out.stdout)
    except Exception:
        return {"status": "FAIL", "raw": out.stdout[:500], "err": out.stderr[:500]}


def main(path, log=print):
    t0 = time.time()
    con = json.loads(Path(path).read_text())
    p = con["p"]
    F = from_json_poly(con["F"])
    u = [from_json_poly(f) for f in con["u"]]
    M = [[from_json_poly(f) for f in r] for r in con["M"]]
    g = [from_json_poly(f) for f in con["g"]]
    h = from_json_poly(con["h"])
    w = [from_json_poly(f) for f in con["w"]]
    D = from_json_poly(con["D"])
    ci_data = con["ci_data"] if "ci_data" in con else [con["ci_datum"]]
    out = {"p": p, "source": str(path), "deg_u": [pdeg(f) for f in u], "deg_w": [pdeg(f) for f in w], "deg_D": pdeg(D),
           "deg_h": pdeg(h) if h else None, "h_nonzero": bool(pclean(h, p))}
    # mirror data v = M g  (F = u . v + D h)
    v = [dict() for _ in range(3)]
    for i in range(3):
        for j in range(3):
            v[i] = padd(v[i], pmul(M[i][j], g[j], p), p)
    Fchk = {}
    for i in range(3):
        Fchk = padd(Fchk, pmul(u[i], v[i], p), p)
    Fchk = padd(Fchk, pmul(D, h, p), p)
    out["F_eq_u_dot_v_plus_Dh"] = pclean(Fchk, p) == pclean(F, p)
    # (d) non-Koszul diagnostics
    out["F_in_u"] = ideal_rep(F, u, p) is not None
    out["F_in_w"] = ideal_rep(F, w, p) is not None
    out["F_in_v"] = ideal_rep(F, v, p) is not None
    out["Dh_in_w"] = ideal_rep(pmul(D, h, p), w, p) is not None if pclean(h, p) else None
    log("non-Koszul diagnostics:", {k: out[k] for k in ("F_in_u", "F_in_w", "F_in_v", "Dh_in_w", "h_nonzero")})
    # (a) planted weighted complete intersections (and their reflection orbit if the data is 3-reflection even)
    blocks = {}
    even_vars = tuple(con.get("even_vars", (3, 4, 5)))
    refl = [(s3, s4) for s3 in ((0, 1) if 3 in even_vars else (0,)) for s4 in ((0, 1) if 4 in even_vars else (0,))]
    for t, cd in enumerate(ci_data):
        l1 = from_json_poly(cd["l1"]); l2 = from_json_poly(cd["l2"]); q = from_json_poly(cd["q"])
        wq = padd({(0, 0, 0, 0, 0, 2): 1}, q, p, p - 1)
        for (s3, s4) in refl:
            a = l1 if s3 == 0 else reflect(l1, 3, p)
            b = l2 if s4 == 0 else reflect(l2, 4, p)
            gens = [a, b, wq]
            rep = ideal_rep(F, gens, p)
            assert rep is not None, f"CI {t}/{s3}{s4} not on X"
            A, B = koszul_4x4(gens, rep, p)
            assert check_mf(A, B, F, p)
            blocks[f"ci_{t}_{s3}{s4}"] = (A, B)
    log(f"planted CIs: {len(blocks)} Koszul MFs verified ({time.time()-t0:.1f}s)")
    # (b) residual R
    A7, B7, w_chk, D_chk, info = build_rank7_mf(u, None, M, F, p, g=g, h=h)
    assert info["mf_ok"], info
    Amin, Bmin, cancelled = minimize_mf(A7, B7, p)
    assert check_mf(Amin, Bmin, F, p), "minimised MF of R fails"
    out["rank7_R"] = {"info": info, "cancelled_units": int(cancelled), "reduced_rank": len(Amin),
                      "degA_eisenbud": sorted({pdeg(f) for r in A7 for f in r if pclean(f, p)}),
                      "degB_eisenbud": sorted({pdeg(f) for r in B7 for f in r if pclean(f, p)}),
                      "degA_reduced": sorted({pdeg(f) for r in Amin for f in r if pclean(f, p)}),
                      "degB_reduced": sorted({pdeg(f) for r in Bmin for f in r if pclean(f, p)})}
    blocks["residual_R"] = (Amin, Bmin)
    A7, B7 = Amin, Bmin
    log(f"rank-7 MF of R: {out['rank7_R']} ({time.time()-t0:.1f}s)")
    # (c) mirror residual R_2 = V(v, D): F = sum_i u_i v_i + D h with v = M g; roles: "u" -> g, "M" -> M^T
    MT = [[M[j][i] for j in range(3)] for i in range(3)]
    try:
        A7b, B7b, v_chk, D2, info2 = build_rank7_mf(g, None, MT, F, p, g=u, h=h)
        assert info2["mf_ok"], info2
        A7b, B7b, cancelled2 = minimize_mf(A7b, B7b, p)
        assert check_mf(A7b, B7b, F, p), "minimised MF of R_2 fails"
        out["rank7_R2"] = {"info": info2, "cancelled_units": int(cancelled2), "reduced_rank": len(A7b),
                           "D2_eq_D": pclean(D2, p) == pclean(D, p), "v_eq_Mg": all(pclean(v_chk[i], p) == pclean(v[i], p) for i in range(3))}
        blocks["mirror_R2"] = (A7b, B7b)
        log(f"rank-7 MF of R_2: {out['rank7_R2']} ({time.time()-t0:.1f}s)")
    except Exception as ex:  # noqa: BLE001
        out["rank7_R2"] = {"error": str(ex)[:300]}
        log("mirror residual failed:", str(ex)[:300])
    # (e) KL classes and normal forms
    classes = {}
    for name, (A, B) in blocks.items():
        res = run_hlab("kl", p, {"F_monomials": to_json_poly(F), "blocks": [mf_block_json(A, B)]})
        assert res["status"] == "OK", res
        classes[name] = res["P_KL_monomials"]
        log(f"  KL {name}: rank {len(A)}, support {len(res['P_KL_monomials'])} ({time.time()-t0:.1f}s)")
    names = list(classes)
    nf = run_hlab("nf", p, {"F_monomials": to_json_poly(F), "maxdeg": 18,
                            "polys": [{"deg": 12, "monomials": classes[n]} for n in names]})
    assert nf["status"] == "OK", nf
    basis12 = nf["basis"]["12"]
    vecs = {n: np.array(vv, dtype=np.int64) for n, vv in zip(names, nf["nf"])}
    odd_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 1]
    even_idx = [i for i, m in enumerate(basis12) if m[5] % 2 == 0]
    out["dim_R12"] = len(basis12)
    out["dim_R12_x5_odd"] = len(odd_idx)
    out["dim_R12_x5_even"] = len(even_idx)
    out["smooth"] = bool(nf.get("smooth"))
    supp = {}
    for n in names:
        vv = vecs[n]
        supp[n] = {"nonzero": int(np.count_nonzero(vv % p)), "x5_odd": int(np.count_nonzero(vv[odd_idx] % p)),
                   "x5_even": int(np.count_nonzero(vv[even_idx] % p))}
    out["support"] = supp
    ci = [n for n in names if n.startswith("ci_")]
    def rk(ns):
        return int(rank_mod(np.array([vecs[n] for n in ns], dtype=np.int64), p))
    out["rank_ci"] = rk(ci)
    out["rank_ci_R"] = rk(ci + ["residual_R"])
    out["rank_ci_R_R2"] = rk(ci + ["residual_R", "mirror_R2"]) if "mirror_R2" in names else None
    out["rank_R_R2"] = rk(["residual_R", "mirror_R2"]) if "mirror_R2" in names else None
    out["rank_all"] = rk(names)
    log("dim R12 =", len(basis12), "x5-odd", len(odd_idx), "| supports", supp)
    log("ranks: CI", out["rank_ci"], "CI+R", out["rank_ci_R"], "CI+R+R2", out["rank_ci_R_R2"], "R,R2", out["rank_R_R2"])
    # (f) independent kernel check of the rank-7 block against its own class
    kev = kernel_eval(p, F, A7, B7, classes["residual_R"], "w6_deg3_residual")
    out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
    log("kernel --eval:", out["kernel_eval_R"])
    out["classes"] = classes
    out["nf_vectors"] = {n: [int(x) for x in vecs[n]] for n in names}
    out["v"] = [to_json_poly(f) for f in v]
    out["elapsed_s"] = round(time.time() - t0, 1)
    stem = Path(path).stem
    (HERE / "data" / f"{stem}_classes.json").write_text(json.dumps(out))
    log("WROTE", f"data/{stem}_classes.json", "elapsed", out["elapsed_s"])
    return out


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(HERE / "data" / "w6_deg3_construction_p251.json"))
