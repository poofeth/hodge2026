#!/usr/bin/env python3
"""w6_quad_build.py: four-quadric plantings on smooth integer x_5-even sextics (Wave 3g, Task 2).

Constructions (statements and exact identities in lib/w6quad.py):
  g144      F = c_a prod a_i + prod b_j + Q_1 Q_2 Q_3 = c_a prod a_i + prod c_m + E W with Q_k = E - beta_k and the
            twelve-plane identity prod b - prod c = beta_1 beta_2 beta_3: a triple grid (108 surfaces) and a second
            complete grid with six new columns on the fourth quadric E (36 surfaces); predicted span 75.
  grid16r   the determinantal member grid16tt of Wave 3f with a ruled fourth quadric on its two complete rows, next to
            the non-Koszul residual R (see lib/w6quad.py, second half).

Modes
  python3 w6_quad_build.py G144 [seed] [tag]      integer g144 sextic -> data/w6_g144<tag>_construction_Q.json (+ _p<prime>.json)
  python3 w6_quad_build.py R16R [seed] [tag]      integer grid16r sextic -> data/w6_ruledR<tag>_construction_Q.json (+ reductions)
  python3 w6_quad_build.py classes <reduction json> [--no-pairing]
                                                  Kapustin-Li classes, spans, line sums, residue pairing -> <stem>_classes.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
from hlib import (check_mf, from_json_poly, koszul_4x4, minimize_mf, pclean, pdeg, pmul, rank_mod, to_json_poly)  # noqa: E402
from resmf import build_rank7_mf  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
import w6_tri_build as TB  # noqa: E402

PRIMES = (251, 1009)
DATA = HERE / "data"
J = H.to_json
P5 = (0, 0, 0, 0, 0, 6)


# ---------------------------------------------------------------------------------------------------------
# modular filter: singular points of X over a list of points of P^4 (all values of x_5^2 in F_p)
# ---------------------------------------------------------------------------------------------------------
def y_coefficients(G, X, p):
    """for an x_5-even form G and points X (N x 5, integers mod p): array C (4 x N) with G(pt, x_5^2 = Y) = sum_e C[e] Y^e"""
    N = X.shape[0]
    pw = np.ones((5, 7, N), dtype=np.int64)
    for i in range(5):
        for e in range(1, 7):
            pw[i, e] = (pw[i, e - 1] * X[:, i]) % p
    C = np.zeros((4, N), dtype=np.int64)
    for mm, c in G.items():
        t = np.full(N, c % p, dtype=np.int64)
        for i in range(5):
            if mm[i]:
                t = (t * pw[i, mm[i]]) % p
        C[mm[5] // 2] = (C[mm[5] // 2] + t) % p
    return C


def singular_over_points_all_y(F, pts, p):
    """number of pairs (point of the list, Y in F_p) such that X is singular modulo p at (point, x_5^2 = Y) (for Y a
    nonzero non-square the two points are conjugate over F_(p^2); they are counted as well).  A pure filter."""
    X = np.array(pts, dtype=np.int64) % p
    parts = WT.gradient_parts(F)
    Ys = np.arange(p, dtype=np.int64)
    Ypow = np.stack([np.ones(p, dtype=np.int64), Ys, (Ys * Ys) % p, (Ys * Ys % p) * Ys % p])          # 4 x p

    def values(G):
        C = y_coefficients(G, X, p)                                                                  # 4 x N
        return (C.T @ Ypow) % p                                                                      # N x p
    ok = values(F) == 0
    for j in range(5):
        if not ok.any():
            return 0
        ok &= values(parts[j]) == 0
    ok &= (Ys[None, :] == 0) | (values(parts[5]) == 0)
    return int(ok.sum())


# ---------------------------------------------------------------------------------------------------------
# g144 over Z
# ---------------------------------------------------------------------------------------------------------
def build_G144(seed=20270401, tag="", kappa=(-1, 1, 1), primes=PRIMES, tries=100000, log=print):
    t_start = time.time()
    WQ.set_kappa(list(kappa))
    rng = random.Random(seed)
    stats = {"general_position": 0, "singular_over_special_points_modulo_a_prime": 0, "tower_not_smooth": 0}
    stem = f"w6_g144{tag}_construction_Q"
    for attempt in range(tries):
        if attempt and attempt % 200 == 0:
            log(f"   {attempt} attempts, rejected: {stats} ({time.time()-t_start:.0f}s)")
        con = WQ.make_g144(rng.randrange(10 ** 9))
        F = con["F"]
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        pts, bad = WQ.g144_special_points(con)
        if bad:
            stats["general_position"] += 1
            continue
        plist = list(pts.values())
        if any(singular_over_points_all_y(F, plist, p) for p in primes):
            stats["singular_over_special_points_modulo_a_prime"] += 1
            continue
        if WQ.g144_general(con):
            stats["general_position"] += 1
            continue
        forms = {**con["A"], **con["B"], **con["C"]}
        log(f"   attempt {attempt}: passes the exact general position and modular special point tests (rejected so far: {stats}); max |coeff| {max(abs(c) for c in F.values())}")
        reds, ok = {}, True
        for p in primes:
            Fp = TB.rp(F, p)
            r = {"deg_F": pdeg(Fp), "F_at_P5": Fp.get(P5, 0)}
            if r["deg_F"] == 6 and r["F_at_P5"]:
                t1 = time.time()
                r.update(TB.tower(Fp, p))
                r["tower_s"] = round(time.time() - t1, 1)
                r["ok"] = bool(r["smooth"]) and r["x5_odd_dim_R12"] == 730
            else:
                r["ok"] = False
            log(f"   attempt {attempt} p={p}: { {k: v for k, v in r.items() if k not in ('tower_dims', 'parity_dims')} }")
            reds[p] = r
            if not r["ok"]:
                ok = False
                stats["tower_not_smooth"] += 1
                break
        if not ok:
            continue
        surfaces = []
        for (name, a, c, qk) in WQ.g144_surfaces():
            WQ.g144_cofactors(con, a, c, qk)                    # asserts the identity over Z
            surfaces.append({"name": name, "a": a, "b": c, "q": qk})
        quads = {f"Q{k+1}": J(con["Qs"][k]) for k in range(3)}
        quads["E"] = J(con["E"])
        out = {"kind": "g144", "seed": seed, "attempt": attempt, "design_seed": con["seed"], "primes": list(primes),
               "profile": "triple grid on Q_k = E - kappa_k beta_k with columns b_1..b_6 and a second complete grid with the six new columns c_1..c_6 "
                          "on the fourth quadric E (twelve-plane identity prod b - prod c = beta_1 beta_2 beta_3): 144 weighted CIs",
               "forms": {k: J(v) for k, v in forms.items()}, "quads": quads, "betas": [J(b) for b in con["betas"]], "Y": [J(y) for y in con["Y"]],
               "ca": con["ca"], "cb": con["cb"], "cq": 1, "kappa": con["kappa"], "W": J(con["W"]), "kmap": WQ.KMAP,
               "F": J(F), "F_content": 1, "F_max_abs_coeff": max(abs(c) for c in F.values()), "F_monomials": len(F), "F_at_P5": F.get(P5, 0),
               "surfaces": surfaces, "n_surfaces": len(surfaces), "reductions": {str(p): reds[p] for p in primes}, "even_vars": [5],
               "search_rejections": dict(stats), "elapsed_s": round(time.time() - t_start, 1)}
        (DATA / f"{stem}.json").write_text(json.dumps(out))
        for p in primes:
            TB.write_reduction(out, p, reds[p], stem)
        log(f"WROTE {stem}.json: max |coeff| {out['F_max_abs_coeff']}, {len(F)} monomials, F(P5) = {out['F_at_P5']} ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit("no smooth g144 construction found")


# ---------------------------------------------------------------------------------------------------------
# classes, spans, pairing (one prime) for the constructions of this wave
# ---------------------------------------------------------------------------------------------------------
def surface_cofactors(con, s, p):
    P = from_json_poly
    if "cof" in s:
        return [P(c) for c in s["cof"]]
    assert con["kind"] == "g144"

    def prod(keys, src, c):
        out = {(0,) * 6: c % p}
        for k in keys:
            out = pmul(out, P(src[k]), p)
        return out
    Pa = prod([k for k in WQ.AKEYS if k != s["a"]], con["forms"], con["ca"])
    if s["q"] == "E":
        return [Pa, prod([k for k in WQ.CKEYS if k != s["b"]], con["forms"], con["cb"]), P(con["W"])]
    return [Pa, prod([k for k in WQ.BKEYS if k != s["b"]], con["forms"], con["cb"]), prod([k for k in WQ.QKEYS if k != s["q"]], con["quads"], 1)]


def build_blocks(con, p, with_R=True):
    P = from_json_poly
    F = P(con["F"])
    blocks = {}
    for s in con["surfaces"]:
        gens = [P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), P(con["quads"][s["q"]])]
        A, B = koszul_4x4(gens, surface_cofactors(con, s, p), p)
        assert check_mf(A, B, F, p), f"Koszul block of {s['name']} fails"
        blocks[s["name"]] = (A, B)
    info = {}
    if with_R and "u" in con:
        u, M, g, h = [P(f) for f in con["u"]], [[P(f) for f in r] for r in con["M"]], [P(f) for f in con["g"]], P(con["h"])
        A7, B7, _, _, inf = build_rank7_mf(u, None, M, F, p, g=g, h=h)
        assert inf["mf_ok"], inf
        Am, Bm, canc = minimize_mf(A7, B7, p)
        assert check_mf(Am, Bm, F, p), "minimised MF of R fails"
        blocks["R"] = (Am, Bm)
        info["R"] = {"eisenbud": inf, "units_cancelled": int(canc), "reduced_rank": len(Am),
                     "entry_degrees": sorted({pdeg(f) for r in Am for f in r if pclean(f, p)} | {pdeg(f) for r in Bm for f in r if pclean(f, p)})}
    return F, blocks, info


def predicted_for(con):
    triples = [(s["a"], s["b"], s["q"]) for s in con["surfaces"]]
    if con.get("kind") == "g144":
        return WQ.predicted_gram_g144(triples)
    return WQ.predicted_gram_16r(triples, con["match"])


def lines_for(con):
    if con.get("kind") == "g144":
        return WQ.g144_lines(con["surfaces"])
    return WQ.lines_16r(con["surfaces"])


def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    con = json.loads(Path(path).read_text())
    p = con["p"]
    F, blocks, info = build_blocks(con, p)
    log(f"blocks: {len(blocks)} ({'with R: ' + str(info['R']['reduced_rank']) if 'R' in info else 'no R'}) ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    log(f"KL classes done ({time.time()-t_start:.1f}s)")
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    surf = [n for n in names if n != "R"]
    out = {"p": p, "kind": con.get("kind"), "source": str(Path(path).name), "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx),
           "names": names, "x5_even_components_zero": bool(all(not np.any(vecs[n][even_idx] % p) for n in names)),
           "rank_surfaces": WC.span_rank(vecs, surf, p), "rank_all": WC.span_rank(vecs, names, p), "R_info": info.get("R")}
    if "R" in names:
        out["rank_R"] = WC.span_rank(vecs, ["R"], p)
    rel = {}
    for label, memb in lines_for(con).items():
        rel[label] = bool(not np.any(sum(vecs[n] for n in memb) % p))
    out["line_sums_zero"] = rel
    out["n_lines"] = len(rel)
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    out["rank_by_quadric"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
    out["rank_by_quadric_pair"] = {f"{q}+{q2}": WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] in (q, q2)], p) for q, q2 in itertools.combinations(qkeys, 2)}
    out["rank_without"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] != q], p) for q in qkeys}
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; rank(surfaces) = {out['rank_surfaces']}, rank(all) = {out['rank_all']}; "
        f"lines summing to zero: {sum(rel.values())}/{len(rel)}; by quadric {out['rank_by_quadric']}, by pair {out['rank_by_quadric_pair']} ({time.time()-t_start:.1f}s)")
    if "R" in names:
        kev = WC.kernel_eval(p, F, blocks["R"][0], blocks["R"][1], classes["R"], "w6_ruled_residual")
        out["kernel_eval_R"] = {k: kev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches", "num_blocks")}
        log(f"kernel --eval (R): {out['kernel_eval_R']} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        G = TB.gram_int64(vecs, names, odd_idx, Godd, p)
        pred = predicted_for(con)
        ns = len(surf)
        k = int(G[0, 1]) * pow(pred[0][1] % p, p - 2, p) % p
        mism = [(i, j) for i in range(ns) for j in range(ns) if (int(G[i, j]) - k * pred[i][j]) % p]
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": G.tolist(),
                          "scale_k": int(k), "surface_block_matches_prediction": bool(not mism and k != 0), "n_mismatches": len(mism),
                          "first_mismatches": [[names[i], names[j], TB.small(int(G[i, j]) * pow(k, p - 2, p), p) if k else None, pred[i][j]] for i, j in mism[:12]],
                          "rank_predicted_gram_over_Q": WT.rank_int(pred)}
        if "R" in names and k:
            r = names.index("R")
            kinv = pow(k, p - 2, p)
            out["pairing"]["three_times_R_dot_surfaces_over_k"] = [TB.small(int(G[r, i]) * kinv, p) for i in range(ns)]
            out["pairing"]["three_times_R_dot_R_over_k_mod_p"] = int(int(G[r, r]) * kinv % p)
        out["pairing"]["rank_gram_all"] = int(rank_mod(G, p))
        log(f"pairing: scale {k}, surface block matches the predicted intersection matrix: {out['pairing']['surface_block_matches_prediction']} "
            f"({len(mism)} mismatches), rank of the predicted matrix over Q {out['pairing']['rank_predicted_gram_over_Q']}, "
            f"rank of the full Gram matrix {out['pairing']['rank_gram_all']} ({time.time()-t_start:.1f}s)")
        for row in out["pairing"]["first_mismatches"]:
            log(f"      mismatch {row}")
    out["nf_odd"] = {n: [int(vecs[n][i]) for i in odd_idx] for n in names}
    out["odd_idx"] = [int(i) for i in odd_idx]
    out["elapsed_s"] = round(time.time() - t_start, 1)
    stem = Path(path).stem
    (DATA / f"{stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{stem}_classes.json ({out['elapsed_s']}s)")
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "G144":
        build_G144(int(sys.argv[2]) if len(sys.argv) > 2 else 20270401, tag=(sys.argv[3] if len(sys.argv) > 3 else ""),
                   kappa=tuple(int(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 else (-1, 1, 1))
    elif mode == "R16R":
        import w6_quad_det as QD
        QD.build_R16R(int(sys.argv[2]) if len(sys.argv) > 2 else 20270411, tag=(sys.argv[3] if len(sys.argv) > 3 else ""))
    elif mode == "classes":
        classes_main(sys.argv[2], with_pairing="--no-pairing" not in sys.argv)
    else:
        raise SystemExit(__doc__)
