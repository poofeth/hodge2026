#!/usr/bin/env python3
"""w6_five_build.py: the two-node planting of Theorem 37 on smooth integer x_5-even sextics (Wave 3h, Task 2a).

Construction (statements and exact identities in lib/w6five.py): the g144 sextic F = c_a prod a + G(E) of Wave 3g with the
scaling kappa = (4, 1, -2) (parameter c = 1/2), G(u) = prod (u - kappa_k beta_k) + kappa_1 kappa_2 kappa_3 prod b, together
with the two quadric-factor nodes gamma_1, gamma_3 of Theorem 37: G(gamma_1) = b_1 b_2 c_6 l_1 Q_1, G(gamma_3) = b_1 b_6 c_1 l_3 Q_3.
Planted surfaces: the 144 of g144, the twelve new plane surfaces N_n(a_i) = V(a_i, l_n, E - gamma_n) (type (1,1,2)) and the
twelve quadric-factor surfaces M_n(a_i) = V(a_i, Q_n, E - gamma_n) (type (1,2,2)).  Predicted span of the 156 surfaces of type
(1,1,2): 85 = 5 * 17 (Wave 3g: 75).

Modes
  python3 w6_five_build.py FIVE [seed] [c] [tag]    integer sextic -> data/w6_five<tag>_construction_Q.json (+ _p<prime>.json)
  python3 w6_five_build.py classes <reduction json> [--no-pairing]
                                                    Kapustin-Li classes, spans, line sums, residue pairing -> <stem>_classes.json
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "lib"))
sys.path.insert(0, str(HERE))
from hlib import check_mf, from_json_poly, koszul_4x4, pdeg, pmul, rank_mod  # noqa: E402
import w6hexa as H  # noqa: E402
import w6classes as WC  # noqa: E402
import w6grid as WG  # noqa: E402
import w6tri as WT  # noqa: E402
import w6quad as WQ  # noqa: E402
import w6five as FV  # noqa: E402
import w6_quad_build as QB  # noqa: E402
import w6_tri_build as TB  # noqa: E402

PRIMES = (251, 1009)
DATA = HERE / "data"
P5 = (0, 0, 0, 0, 0, 6)


# ---------------------------------------------------------------------------------------------------------
# the integer sextic
# ---------------------------------------------------------------------------------------------------------
def build_FIVE(seed=20270502, c=FV.DEFAULT_C, tag="", primes=PRIMES, tries=100000, log=print):
    t_start = time.time()
    rng = random.Random(seed)
    stats = {"general_position": 0, "singular_over_special_points_modulo_a_prime": 0, "tower_not_smooth": 0}
    stem = f"w6_five{tag}_construction_Q"
    for attempt in range(tries):
        if attempt and attempt % 200 == 0:
            log(f"   {attempt} attempts, rejected: {stats} ({time.time()-t_start:.0f}s)")
        con = FV.make_five(rng.randrange(10 ** 9), c=c)
        F = con["F"]
        if WG.content(F) != 1 or F.get(P5, 0) == 0:
            continue
        pts, bad = WQ.g144_special_points(con)
        if bad or FV.five_general(con):
            stats["general_position"] += 1
            continue
        plist = list(pts.values())
        if any(QB.singular_over_points_all_y(F, plist, p) for p in primes):
            stats["singular_over_special_points_modulo_a_prime"] += 1
            continue
        log(f"   attempt {attempt}: passes the exact general position and modular special point tests (rejected so far: {stats}); max |coeff| {max(abs(v) for v in F.values())}")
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
        surfaces = FV.five_surfaces(con)                         # asserts all 24 new cofactor identities over Z
        for (name, a, col, qk) in WQ.g144_surfaces():
            WQ.g144_cofactors(con, a, col, qk)                    # asserts the 144 old ones
        out = FV.json_five(con, surfaces, reds, primes, seed, attempt, stats, time.time() - t_start)
        out["node_rows"] = {f"{a}|{FV.EKEY[n]}": FV.node_row_members(con, a, n) for n in FV.NODES for a in FV.AKEYS}
        (DATA / f"{stem}.json").write_text(json.dumps(out))
        for p in primes:
            TB.write_reduction(out, p, reds[p], stem)
            path = DATA / f"{stem}_p{p}.json"
            red = json.loads(path.read_text())
            red["node_rows"] = out["node_rows"]
            red["surface_kinds"] = {s["name"]: s["kind"] for s in surfaces}
            path.write_text(json.dumps(red))
        log(f"WROTE {stem}.json: max |coeff| {out['F_max_abs_coeff']}, {len(F)} monomials, F(P5) = {out['F_at_P5']}, {len(surfaces)} surfaces ({time.time()-t_start:.1f}s)")
        return out
    raise SystemExit("no smooth construction found")


# ---------------------------------------------------------------------------------------------------------
# classes, spans, pairing (one prime)
# ---------------------------------------------------------------------------------------------------------
def surface_cofactors(con, s, p):
    P = from_json_poly
    if "cof" in s:
        return [P(c) for c in s["cof"]]

    def prod(keys, src, c):
        out = {(0,) * 6: c % p}
        for k in keys:
            out = pmul(out, P(src[k]), p)
        return out
    Pa = prod([k for k in WQ.AKEYS if k != s["a"]], con["forms"], con["ca"])
    if s["q"] == "E":
        return [Pa, prod([k for k in WQ.CKEYS if k != s["b"]], con["forms"], con["cb"]), P(con["W"])]
    return [Pa, prod([k for k in WQ.BKEYS if k != s["b"]], con["forms"], con["cb"]), prod([k for k in WQ.QKEYS if k != s["q"]], con["quads"], 1)]


def build_blocks(con, p):
    P = from_json_poly
    F = P(con["F"])
    blocks = {}
    for s in con["surfaces"]:
        gens = [P(con["forms"][s["a"]]), P(con["forms"][s["b"]]), P(con["quads"][s["q"]])]
        A, B = koszul_4x4(gens, surface_cofactors(con, s, p), p)
        assert check_mf(A, B, F, p), f"Koszul block of {s['name']} fails"
        blocks[s["name"]] = (A, B)
    return F, blocks


def classes_main(path, log=print, with_pairing=True):
    t_start = time.time()
    path = Path(path)
    con = json.loads(path.read_text())
    p = con["p"]
    stem = path.stem[:path.stem.index("_p")]
    conQ = json.loads((DATA / f"{stem}.json").read_text())
    kinds = conQ and {s["name"]: s["kind"] for s in conQ["surfaces"]}
    F, blocks = build_blocks(con, p)
    log(f"blocks: {len(blocks)} ({time.time()-t_start:.1f}s)")
    classes = WC.kl_classes(p, F, blocks)
    log(f"KL classes done ({time.time()-t_start:.1f}s)")
    basis12, vecs, even_idx, odd_idx = WC.normal_forms(p, F, classes)
    names = list(blocks)
    s112 = [n for n in names if not kinds[n].startswith("M")]
    old = [n for n in names if kinds[n] in ("S", "T")]
    out = {"p": p, "kind": "five", "source": path.name, "dim_R12": len(basis12), "dim_R12_x5_odd": len(odd_idx), "dim_R12_x5_even": len(even_idx), "names": names,
           "kinds": kinds, "x5_even_components_zero": bool(all(not np.any(vecs[n][even_idx] % p) for n in names)),
           "rank_old_144": WC.span_rank(vecs, old, p), "rank_surfaces_112": WC.span_rank(vecs, s112, p), "rank_all": WC.span_rank(vecs, names, p),
           "rank_old_plus_N1": WC.span_rank(vecs, old + [n for n in names if kinds[n] == "N1"], p),
           "rank_old_plus_N3": WC.span_rank(vecs, old + [n for n in names if kinds[n] == "N3"], p),
           "rank_M_only": WC.span_rank(vecs, [n for n in names if kinds[n].startswith("M")], p)}
    rel = {}
    groups = {}
    for s in con["surfaces"]:
        if s["q"] not in ("E1", "E3"):
            groups.setdefault("row|" + s["a"] + "|" + s["q"], []).append(s["name"])
        groups.setdefault("col|" + s["b"] + "|" + s["q"], []).append(s["name"])
        if s["q"] in WQ.QKEYS:
            groups.setdefault("plane|" + s["a"] + "|" + s["b"], []).append(s["name"])
    groups = {k: v for k, v in groups.items() if (k.startswith(("row", "col")) and len(v) == 6) or (k.startswith("plane") and len(v) == 3)}
    for k, v in con.get("node_rows", {}).items():
        groups["noderow|" + k] = v
    for label, memb in groups.items():
        rel[label] = bool(not np.any(sum(vecs[n] for n in memb) % p))
    out["line_sums_zero"] = rel
    out["n_lines"] = len(rel)
    qkeys = sorted({s["q"] for s in con["surfaces"]})
    out["rank_by_quadric"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] == q], p) for q in qkeys}
    out["rank_by_quadric_112"] = {q: WC.span_rank(vecs, [s["name"] for s in con["surfaces"] if s["q"] == q and not kinds[s["name"]].startswith("M")], p) for q in qkeys}
    log(f"dim R12 = {len(basis12)}, x5-odd {len(odd_idx)}; rank(old 144) = {out['rank_old_144']}, rank(156 of type (1,1,2)) = {out['rank_surfaces_112']}, "
        f"rank(all 168) = {out['rank_all']}; lines summing to zero: {sum(rel.values())}/{len(rel)}; by quadric {out['rank_by_quadric']} ({time.time()-t_start:.1f}s)")
    if with_pairing:
        phi, res = WC.socle_table(p, F)
        Godd = WC.pairing_matrix_on_basis(basis12, odd_idx, phi, p)
        Gm = TB.gram_int64(vecs, names, odd_idx, Godd, p)
        conx = FV.load_five(conQ)
        surfsQ = [s for s in conQ["surfaces"] if not s["kind"].startswith("M")]
        pred = FV.predicted_gram_five(conx, surfsQ)
        idx = [names.index(s["name"]) for s in surfsQ]
        ns = len(surfsQ)
        k = int(Gm[idx[0], idx[1]]) * pow(pred[0][1] % p, p - 2, p) % p
        mism = [(i, j) for i in range(ns) for j in range(ns) if (int(Gm[idx[i], idx[j]]) - k * pred[i][j]) % p]
        out["pairing"] = {"socle_monomial": res.get("socle_monomial"), "rank_on_x5_odd_part": int(rank_mod(Godd, p)), "gram": Gm.tolist(),
                          "scale_k": int(k), "surface_block_matches_prediction": bool(not mism and k != 0), "n_mismatches": len(mism),
                          "first_mismatches": [[surfsQ[i]["name"], surfsQ[j]["name"], TB.small(int(Gm[idx[i], idx[j]]) * pow(k, p - 2, p), p) if k else None, pred[i][j]] for i, j in mism[:12]],
                          "rank_predicted_gram_over_Q": WT.rank_int(pred), "rank_gram_all": int(rank_mod(Gm, p)), "surface_order_112": [s["name"] for s in surfsQ]}
        log(f"pairing: scale {k}, (1,1,2) block matches the predicted intersection matrix: {out['pairing']['surface_block_matches_prediction']} "
            f"({len(mism)} mismatches), rank of the predicted matrix over Q {out['pairing']['rank_predicted_gram_over_Q']}, rank of the full Gram matrix {out['pairing']['rank_gram_all']} ({time.time()-t_start:.1f}s)")
        for row in out["pairing"]["first_mismatches"]:
            log(f"      mismatch {row}")
    out["nf_odd"] = {n: [int(vecs[n][i]) for i in odd_idx] for n in names}
    out["odd_idx"] = [int(i) for i in odd_idx]
    out["elapsed_s"] = round(time.time() - t_start, 1)
    (DATA / f"{path.stem}_classes.json").write_text(json.dumps(out))
    log(f"WROTE data/{path.stem}_classes.json ({out['elapsed_s']}s)")
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "FIVE":
        build_FIVE(int(sys.argv[2]) if len(sys.argv) > 2 else 20270502, c=Fraction(sys.argv[3]) if len(sys.argv) > 3 else FV.DEFAULT_C,
                   tag=(sys.argv[4] if len(sys.argv) > 4 else ""))
    elif mode == "classes":
        classes_main(sys.argv[2], with_pairing="--no-pairing" not in sys.argv)
    else:
        raise SystemExit(__doc__)
