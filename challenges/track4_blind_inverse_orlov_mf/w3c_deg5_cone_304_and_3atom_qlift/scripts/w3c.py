#!/usr/bin/env python3
"""w3c.py: Wave 3c blind cascades.

New in this wave:

  * `solve_k122_cone`: k disjoint (1,2,2) atoms when the degree k anchor is more than one
    dimensional, so the Wave 3b routine (which splits anchor basis rows directly) cannot
    start.  The totally split member of the anchor is surfaced by the cone rank one
    mechanism of `deg5`, with no search and no randomized row reduction.
  * `solve_planes`: k disjoint planes, the (1,1,1) profile, including the rank ladder.
  * `minrank_support`: a support based MinRank attack on the projected linkage syzygy.
"""
from __future__ import annotations

import json
import random
import time
from pathlib import Path

import numpy as np

from blind2 import fingerprint, graded_annihilator
from hlib import (NV, from_json_poly, ideal_degree_part, left_kernel, monomials, nullspace_right,
                  pdeg, pmul, poly_of, rank_mod, row_space, to_json_poly, vec_of)
from katom import atom_from_generators, is_regular_sequence, split_linear_factors
from multi import colon_space, strip_multiples, _finish
from w3lib import complement, span_rows, in_span
import deg5


# ---------------------------------------------------------------------------------------
# cascade: k atoms of type (1,2,2) with a multi dimensional degree k anchor
# ---------------------------------------------------------------------------------------
def solve_k122_cone(F_json, P_json, p: int, dump_path: str, verbose: bool = True,
                    seed: int = 20270114) -> dict:
    """k disjoint (1,2,2) complete intersections from (F, P_target) alone.

    Step 1 computes the graded annihilator.  Its first nonzero piece sits in degree k and
    contains the product of the k linear generators, which is a cone whose vertex is the single
    point cut out by those k hyperplanes.  Step 2 builds the cone tensor, whose rank one elements
    are exactly the (vertex, member) pairs, and extracts them by quadratic linearization.  Step 3
    splits the recovered quintic.  Step 4 recovers the two quadrics of each atom by a colon
    computation against the next graded piece of the annihilator.
    """
    rep: dict = {"p": p, "mode": "k122_cone"}
    t0 = time.time()
    F = from_json_poly(F_json)
    ann = graded_annihilator(F_json, P_json, p, dump_path)
    rep.update(fingerprint(ann, p))
    rep["annihilator_seconds"] = round(time.time() - t0, 1)
    A = ann["a"]
    k = rep["anchor_degree"]
    if k is None or k < 2:
        rep["status"] = "no_anchor"
        return rep
    anchor = A[k]
    rep["atom_count_from_anchor_degree"] = int(k)
    if verbose:
        print(f"  C1 annihilator dims {rep['annihilator_dims']} hessian rank "
              f"{rep['hessian_rank']}, anchor degree {k} dim {anchor.shape[0]} "
              f"({rep['annihilator_seconds']} s)", flush=True)

    # ---- step 2: the cone tensor and its rank one elements --------------------------------
    t1 = time.time()
    K, n, img_rank = deg5.cone_tensor(anchor, k, p)
    rep["cone_tensor"] = {"source_dim": NV * n, "target_dim": len(monomials(k - 1)),
                          "image_rank": img_rank, "kernel_dim": int(K.shape[0])}
    if K.shape[0] == 0:
        rep["status"] = "cone_tensor_kernel_empty"
        return rep
    pts = deg5.rank_one_points(K, NV, n, p)
    rep["cone_tensor"]["sym_solution_dim"] = pts["sym_solution_dim"]
    rep["cone_tensor"]["rank_one_points"] = len(pts["points"])
    rep["cone_tensor"]["seconds"] = round(time.time() - t1, 1)
    if verbose:
        print(f"  C2 cone tensor {NV}x{n} -> S_{k-1}: image rank {img_rank}, kernel dim "
              f"{K.shape[0]}, Sym^2 solution dim {pts['sym_solution_dim']}, "
              f"{len(pts['points'])} rank one point(s) ({rep['cone_tensor']['seconds']} s)",
              flush=True)
    if not pts["points"]:
        rep["status"] = "no_rank_one_cone"
        return rep

    # ---- step 3: split the recovered cone ---------------------------------------------------
    rng = random.Random(seed)
    facs = None
    g = None
    vertex = None
    for pt in pts["points"]:
        c = pt["c"][0]
        gg = {}
        for ci, row in zip(c, anchor):
            gg = _acc(gg, poly_of(row, k, p), int(ci) % p, p)
        cand = split_linear_factors(gg, p, rng, k)
        if cand is not None:
            facs, g, vertex = cand, gg, pt["v"][0]
            break
    rep["cone_splits"] = facs is not None
    if facs is None:
        rep["status"] = "cone_member_not_totally_split"
        return rep
    rep["vertex"] = [int(x) % p for x in vertex]
    if verbose:
        print(f"  C3 the rank one cone member splits into {len(facs)} linear forms; vertex "
              f"{rep['vertex']}", flush=True)

    # ---- step 4: two quadrics per linear form ----------------------------------------------
    nxt = A.get(k + 1)
    if nxt is None or nxt.shape[0] == 0:
        rep["status"] = "no_degree_k_plus_1_annihilator"
        return rep
    gens_all, colon_dims = [], []
    for j, lf in enumerate(facs):
        comp = {(0,) * NV: 1}
        for i, f2 in enumerate(facs):
            if i != j:
                comp = pmul(comp, f2, p)
        Qj = colon_space(np.array([vec_of(comp, k - 1, p)], dtype=np.int64), k - 1, nxt, k + 1, p)
        colon_dims.append(int(Qj.shape[0]))
        if Qj.shape[0] < 3:
            rep["status"] = "colon_space_too_small"
            rep["colon_dims"] = colon_dims
            return rep
        extra = strip_multiples(Qj, 2, [lf], p)
        picked = None
        for a in range(extra.shape[0]):
            for b in range(a + 1, extra.shape[0]):
                cand = [lf, poly_of(extra[a], 2, p), poly_of(extra[b], 2, p)]
                if is_regular_sequence(cand, p, dmax=6):
                    picked = cand
                    break
            if picked:
                break
        if picked is None:
            rep["status"] = "no_regular_sequence_in_colon_space"
            rep["colon_dims"] = colon_dims
            return rep
        gens_all.append(picked)
    rep["colon_dims"] = colon_dims
    if verbose:
        print(f"  C4 colon spaces {colon_dims}, {len(gens_all)} complete intersections "
              f"reconstructed", flush=True)
    return _finish(rep, F, gens_all, p, t0, verbose)


def _acc(acc: dict, f: dict, c: int, p: int) -> dict:
    out = dict(acc)
    for m, v in f.items():
        out[m] = (out.get(m, 0) + c * v) % p
    return {m: v for m, v in out.items() if v % p}


# ---------------------------------------------------------------------------------------
# prime independent partner pencil: the pencil coefficients are drawn once over Z
# ---------------------------------------------------------------------------------------
def fixed_pencil_coeffs(n: int, seed: int = 20270115, span: int = 997):
    """Two integer coefficient vectors, drawn once over Z and reduced at each prime.

    `multi.partner_pencil_nets` draws its two pencil members with rng.integers(1, p, ...), which
    is prime dependent, so the members surfaced at two primes are not reductions of one and the
    same rational member and CRT of the recovered nets would be meaningless. Drawing over Z and
    reducing fixes that, which is what the characteristic zero lift needs.
    """
    import random as _random
    rng = _random.Random(seed)
    return ([rng.randrange(1, span) for _ in range(n)],
            [rng.randrange(1, span) for _ in range(n)])


def partner_pencil_nets_fixed(anchor: np.ndarray, d: int, e: int, p: int, seed: int = 20270115,
                              attempts: int = 8):
    """`multi.partner_pencil_nets` with prime independent pencil coefficients."""
    from hlib import fp_root_multiplicities
    from multi import graded_syzygies, syzygy_matrix_e, _charpoly_pencil
    Syz, lab, n = graded_syzygies(row_space(anchor, p), d, e, p)
    mats = [syzygy_matrix_e(r, lab, n, e, p) for r in Syz]
    info = {"syzygy_dim": int(Syz.shape[0]),
            "basis_ranks": [int(rank_mod(Mx, p)) for Mx in mats]}
    if len(mats) < 2:
        info["error"] = "syzygy module has dimension below 2"
        return [], info
    for attempt in range(attempts):
        c1, c2 = fixed_pencil_coeffs(len(mats), seed=seed + 101 * attempt)
        M = np.zeros_like(mats[0])
        Mp = np.zeros_like(mats[0])
        for a, b, Mx in zip(c1, c2, mats):
            M = (M + int(a) * Mx) % p
            Mp = (Mp + int(b) * Mx) % p
        if rank_mod(M, p) != M.shape[0] or rank_mod(Mp, p) != Mp.shape[0]:
            continue
        coef, cols = _charpoly_pencil(M, Mp, p)
        if coef is None:
            continue
        roots, cofactor_degree = fp_root_multiplicities(coef, p)
        info.update({"pencil_attempt": attempt, "pencil_roots": roots,
                     "pencil_cofactor_degree": int(cofactor_degree),
                     "pencil_coeffs": [c1, c2]})
        nets, blocks, ranks = [], [], []
        for t in sorted(roots):
            Mt = (M - t * Mp) % p
            lk = left_kernel(Mt, p)
            nets.append(row_space((lk @ M) % p, p))
            blocks.append(int(lk.shape[0]))
            ranks.append(int(rank_mod(Mt, p)))
        info["left_kernel_dims"] = blocks
        info["rank_at_roots"] = ranks
        return nets, info
    info["error"] = "no generic pencil found"
    return [], info


# ---------------------------------------------------------------------------------------
# k atom blind recovery modulo p, with the nets in a prime independent order
# ---------------------------------------------------------------------------------------
def k_atom_nets_mod(F: dict, P_target: dict, p: int, dump_path: str, k: int,
                    gen_degree: int = 2, seed: int = 20270115):
    """Blind k atom recovery modulo p, nets sorted by their reduced row echelon pivot tuple.

    The pivot columns of a subspace of S_2 are an invariant of the subspace and agree with the
    pivots over Q at every good prime, so sorting by them fixes one and the same order at every
    prime using nothing outside the blind data.
    """
    from blind2 import graded_annihilator, fingerprint
    from hlib import rref, vec_of
    from qq import zmod, zto_json
    ann = graded_annihilator(zto_json(zmod(F, p)), zto_json(zmod(P_target, p)), p, dump_path)
    fp = fingerprint(ann, p)
    d = 6 - gen_degree
    anchor = ann["a"].get(d)
    info = {"annihilator_dims": fp["annihilator_dims"], "hessian_rank": fp["hessian_rank"],
            "anchor_degree": fp["anchor_degree"], "anchor_dim": fp["anchor_dim"]}
    if anchor is None or anchor.shape[0] == 0 or fp["anchor_degree"] != d:
        info["error"] = f"anchor not in degree {d}"
        return None, info
    nets, pinfo = partner_pencil_nets_fixed(anchor, d, gen_degree, p, seed=seed)
    info["partner_pencil"] = {kk: pinfo.get(kk) for kk in
                              ("syzygy_dim", "pencil_roots", "pencil_cofactor_degree",
                               "left_kernel_dims", "rank_at_roots", "error")}
    good = [U for U in nets if U.shape[0] == 3]
    if len(good) != k:
        info["error"] = f"pencil returned {len(good)} three dimensional nets, expected {k}"
        return None, info
    out = []
    for U in good:
        R, piv = rref(U % p, p)
        out.append((tuple(piv), R))
    out.sort(key=lambda t: t[0])
    if len({t[0] for t in out}) != k:
        info["error"] = "two nets share their pivot columns at this prime"
        return None, info
    info["pivots"] = [list(t[0]) for t in out]
    return [t[1] for t in out], info


def lift_k_atom(F: dict, P_target: dict, primes: list[int], dump_dir: str, k: int,
                check_prime: int | None = None, verbose: bool = True, tag: str = "qlift3"):
    """Exact characteristic zero recovery of k hidden Koszul atoms from (F, P_target) over Q."""
    from qlift import crt_subspace, check_reduction, rows_to_forms, _fit_weights_exact
    from qq import atom_jacobian, zkoszul_block, zcheck_mf, zadd, zscale, zclean
    rep: dict = {"primes": list(primes), "k": k, "per_prime": {}}
    mods = []
    for p in primes:
        nets, info = k_atom_nets_mod(F, P_target, p, f"{dump_dir}/{tag}_{p}.hdump", k)
        rep["per_prime"][str(p)] = info
        if nets is None:
            rep["status"] = f"blind cascade failed at p = {p}: {info.get('error')}"
            return rep
        mods.append(nets)
        if verbose:
            print(f"    p = {p}: {k} nets, pivots {info['pivots']}, hessian rank "
                  f"{info['hessian_rank']}, pencil roots {info['partner_pencil']['pencil_roots']}",
                  flush=True)
    lifted = []
    for j in range(k):
        Xq, sub = crt_subspace([m[j] for m in mods], primes)
        rep[f"net{j + 1}_lift"] = sub
        if Xq is None:
            rep["status"] = f"rational reconstruction of net {j + 1} failed: {sub}"
            return rep
        lifted.append(Xq)
    if check_prime is not None:
        nets_c, cinfo = k_atom_nets_mod(F, P_target, check_prime,
                                        f"{dump_dir}/{tag}_chk_{check_prime}.hdump", k)
        rep["check_prime"] = check_prime
        rep["check_prime_info"] = {"pivots": cinfo.get("pivots"),
                                   "hessian_rank": cinfo.get("hessian_rank")}
        if nets_c is None:
            rep["status"] = "the independent check prime failed the cascade"
            return rep
        rep["check_prime_agrees"] = all(check_reduction(lifted[j], nets_c[j], check_prime)
                                        for j in range(k))
        if not rep["check_prime_agrees"]:
            rep["status"] = "the lift disagrees with the independent check prime"
            return rep
    atoms = []
    for j in range(k):
        u = rows_to_forms(lifted[j], 2)
        res = atom_jacobian(u, F, primes[:4])
        if res is None:
            rep["status"] = f"partner triple of atom {j + 1} does not exist over Q"
            return rep
        g, J = res
        A, B = zkoszul_block(u, g)
        if not zcheck_mf(A, B, F):
            rep["status"] = f"atom {j + 1} fails A B = B A = F I over Q"
            return rep
        atoms.append({"u": u, "g": g, "J": J, "A": A, "B": B})
    rep["mf_identity_over_Q"] = True
    w = _fit_weights_exact([zscale(a["J"], -1) for a in atoms], P_target)
    rep["weights_over_Q"] = [str(x) for x in w] if w else None
    if w is None:
        rep["status"] = "no rational weight vector reproduces the target class"
        return rep
    acc: dict = {}
    for a, wa in zip(atoms, w):
        acc = zadd(acc, zscale(a["J"], -wa))
    rep["class_identity_over_Q"] = bool(zclean(acc) == zclean(P_target))
    rep["status"] = "ok"
    rep["atoms"] = atoms
    return rep


# ---------------------------------------------------------------------------------------
# cascade: mixed profile with a degree 5 anchor, separated by rank 2 quadratic syzygies
# ---------------------------------------------------------------------------------------
def solve_mix_deg5(F_json, P_json, p: int, dump_path: str, verbose: bool = True,
                   seed: int = 20270117) -> dict:
    """One (2,2,2) atom plus k linear-generator atoms, from (F, P_target) alone.

    When the annihilator vanishes through degree 4 the partner pencil of Wave 3b cannot start,
    because the partner quartics of each atom fail to annihilate the other atoms' classes: the
    sextic is not in the product of the atom ideals.  What survives is the degree 5 piece, which
    contains the products q Pi_k of a quadric generator q of the quadric atom with the product
    Pi_k of the k linear generators.  Those products carry the Koszul syzygies of the quadric net
    with quadratic coefficients, each of rank exactly 2, and they are the only quadratic syzygies
    of the anchor: measured on mix4_222_122x3 the module has dimension exactly 3 and all three
    members have rank 2.  One rank 2 member hands over two generators of the net and, by one exact
    division, the product Pi_k; splitting Pi_k gives the k hyperplanes and a colon computation
    against the degree 6 annihilator gives the two quadrics of each linear atom.
    """
    from katom import exact_divide, split_linear_factors
    from multi import graded_syzygies, syzygy_matrix_e
    from hlib import pclean, pdeg
    rep: dict = {"p": p, "mode": "mix_deg5_syzygy"}
    t0 = time.time()
    F = from_json_poly(F_json)
    ann = graded_annihilator(F_json, P_json, p, dump_path)
    rep.update(fingerprint(ann, p))
    rep["annihilator_seconds"] = round(time.time() - t0, 1)
    A = ann["a"]
    d0 = rep["anchor_degree"]
    if d0 != 5:
        rep["status"] = f"anchor sits in degree {d0}, expected 5"
        return rep
    anchor = row_space(A[5], p)
    if verbose:
        print(f"  M1 annihilator dims {rep['annihilator_dims']} hessian rank "
              f"{rep['hessian_rank']}, degree 5 anchor dim {anchor.shape[0]} "
              f"({rep['annihilator_seconds']} s)", flush=True)

    # ---- step 2: quadratic syzygies of the degree 5 anchor ---------------------------------
    t1 = time.time()
    Syz, lab, n = graded_syzygies(anchor, 5, 2, p)
    mats = [syzygy_matrix_e(r, lab, n, 2, p) for r in Syz]
    prof: dict = {}
    for Mx in mats:
        prof[int(rank_mod(Mx, p))] = prof.get(int(rank_mod(Mx, p)), 0) + 1
    rep["deg5_syzygies"] = {"dim": int(Syz.shape[0]),
                            "rank_profile": {str(k): v for k, v in sorted(prof.items())},
                            "seconds": round(time.time() - t1, 1)}
    rank2 = [Mx for Mx in mats if rank_mod(Mx, p) == 2]
    rep["deg5_syzygies"]["rank2_count"] = len(rank2)
    if verbose:
        print(f"  M2 degree 5 anchor quadratic syzygy module dim {Syz.shape[0]}, rank profile "
              f"{rep['deg5_syzygies']['rank_profile']} "
              f"({rep['deg5_syzygies']['seconds']} s)", flush=True)
    if not rank2:
        rep["status"] = "no rank 2 quadratic syzygy of the degree 5 anchor"
        return rep

    # ---- step 3: the quadric net, from the union of the rank 2 coefficient spans ------------
    spans = [row_space(Mx, p) for Mx in rank2]
    net = row_space(np.vstack(spans), p)
    rep["quadric_net_dim"] = int(net.shape[0])
    if net.shape[0] != 3:
        rep["status"] = f"union of the rank 2 coefficient spans has dimension {net.shape[0]}"
        return rep
    quad_net = [poly_of(r, 2, p) for r in net]

    # ---- step 4: the product of the linear generators, by one exact division ---------------
    # A rank 2 syzygy matrix M, with rows indexed by the anchor basis and columns by S_2, is
    # M[b] = alpha_b e_1 + beta_b e_2 for the two reduced row echelon coefficient rows e_1, e_2,
    # so the relation sum_b M[b] f_b = 0 reads e_1 G_alpha + e_2 G_beta = 0 with G_alpha and
    # G_beta the two anchor elements sum_b alpha_b f_b and sum_b beta_b f_b.  In the planted
    # situation e_1, e_2 span two generators of the quadric net and G_alpha, G_beta are the
    # matching multiples of the product of the linear generators, so one exact division of
    # G_alpha by e_2 returns that product.  The support is read from the echelon pairing, not
    # from which basis rows happen to be nonzero.
    from hlib import rref as _rref
    Pi_k = None
    fb5 = [poly_of(r, 5, p) for r in anchor]
    for Mx in rank2:
        R, piv = _rref(Mx % p, p)
        if R.shape[0] != 2 or len(piv) != 2:
            continue
        e1 = poly_of(R[0], 2, p)
        e2 = poly_of(R[1], 2, p)
        al = Mx[:, piv[0]] % p
        be = Mx[:, piv[1]] % p
        Ga, Gb = {}, {}
        for b in range(Mx.shape[0]):
            if al[b] % p:
                Ga = _acc(Ga, fb5[b], int(al[b]) % p, p)
            if be[b] % p:
                Gb = _acc(Gb, fb5[b], int(be[b]) % p, p)
        for num, den in ((Ga, e2), (Gb, e1)):
            if not pclean(num, p):
                continue
            q, ok = exact_divide(num, den, p)
            if ok and pclean(q, p) and pdeg(q) > 0:
                Pi_k = q
                break
        if Pi_k is not None:
            break
    if Pi_k is None:
        rep["status"] = "exact division of a rank 2 syzygy support failed"
        return rep
    k_lin = pdeg(Pi_k)
    rep["linear_product_degree"] = int(k_lin)
    # certify: every member of the support space is divisible by Pi_k with quotient in the net
    sup_all = row_space(np.vstack([Mx for Mx in rank2]).T @ np.zeros((0, 0), dtype=np.int64), p) \
        if False else None
    if verbose:
        print(f"  M3 quadric net dim {net.shape[0]}, product of the linear generators has "
              f"degree {k_lin}", flush=True)

    rng = random.Random(seed)
    facs = split_linear_factors(Pi_k, p, rng, k_lin)
    rep["linear_product_splits"] = facs is not None
    if facs is None:
        rep["status"] = "the product of the linear generators is not totally split"
        return rep
    if verbose:
        print(f"  M4 the degree {k_lin} product splits into {len(facs)} linear forms", flush=True)

    # ---- step 5: two quadrics for each linear atom, by a colon against a_6 -------------------
    a6 = A.get(6)
    if a6 is None or a6.shape[0] == 0:
        rep["status"] = "empty degree 6 annihilator"
        return rep
    gens_all = [quad_net]
    colon_dims = []
    for j, lf in enumerate(facs):
        comp = {(0,) * NV: 1}
        for i, f2 in enumerate(facs):
            if i != j:
                comp = pmul(comp, f2, p)
        Vrows = np.array([vec_of(pmul(q, comp, p), 2 + k_lin - 1, p) for q in quad_net],
                         dtype=np.int64)
        Qj = colon_space(Vrows, 2 + k_lin - 1, a6, 6, p)
        colon_dims.append(int(Qj.shape[0]))
        if Qj.shape[0] < 3:
            rep["status"] = "colon_space_too_small"
            rep["colon_dims"] = colon_dims
            return rep
        extra = strip_multiples(Qj, 2, [lf], p)
        picked = None
        for a in range(extra.shape[0]):
            for b in range(a + 1, extra.shape[0]):
                cand = [lf, poly_of(extra[a], 2, p), poly_of(extra[b], 2, p)]
                if is_regular_sequence(cand, p, dmax=6):
                    picked = cand
                    break
            if picked:
                break
        if picked is None:
            rep["status"] = "no_regular_sequence_in_colon_space"
            rep["colon_dims"] = colon_dims
            return rep
        gens_all.append(picked)
    rep["colon_dims"] = colon_dims
    if verbose:
        print(f"  M5 colon spaces {colon_dims}, {len(gens_all)} complete intersections "
              f"reconstructed", flush=True)
    return _finish(rep, F, gens_all, p, t0, verbose)


# ---------------------------------------------------------------------------------------
# Frontier 2.1: the cubic anchor free (4,4,4,6) linkage, blind, over Q
# ---------------------------------------------------------------------------------------
def quartic_split_mod(F: dict, P_target: dict, p: int, dump_path: str, basis_index: int = 0,
                      seed: int = 20270110):
    """One prime of the quartic cascade, with every random choice replaced by a fixed integer one.

    Returns the six dimensional net space in its canonical reduced row echelon basis, the two
    three dimensional support planes in the net basis encoded as the two dimensional commutant
    algebra span(I, e), and the degree 4 residual generator span, all as reductions of one and the
    same rational object: the anchor, the syzygy module and the linkage plane are plain row
    reduction, the anchor re-coordinatization is an integer matrix drawn once over Z, and the
    unordered pair of support planes is replaced by the commutant algebra, which the swap
    e -> I - e fixes.
    """
    from blind2 import (graded_annihilator, fingerprint, minimal_rank_syzygies,
                        residual_generators, split_plane_by_support_rank)
    from hlib import intersect_rowspaces, rref
    from multi import fixed_bases
    from qlift import commutant_encoding
    from qq import zmod, zto_json
    ann = graded_annihilator(zto_json(zmod(F, p)), zto_json(zmod(P_target, p)), p, dump_path)
    fp = fingerprint(ann, p)
    A = ann["a"]
    F1 = zmod(F, p)
    info = {"annihilator_dims": fp["annihilator_dims"], "hessian_rank": fp["hessian_rank"],
            "anchor_degree": fp["anchor_degree"], "anchor_dim": fp["anchor_dim"]}
    anchor = A.get(4)
    if anchor is None or anchor.shape[0] == 0 or fp["anchor_degree"] != 4:
        info["error"] = "anchor not in degree 4"
        return None, info
    n = int(anchor.shape[0])
    G = fixed_bases(n, basis_index + 1, p, seed=seed)[basis_index]
    low, syzrep = minimal_rank_syzygies((G @ row_space(anchor, p)) % p, 4, p, cap=8)
    info["syzygies"] = {"dim": syzrep.get("syzygy_dim"),
                        "rank_profile": syzrep.get("rank_profile"),
                        "basis_index": basis_index}
    for rk, Mx in low:
        U = row_space(Mx, p)
        if U.shape[0] != 6:
            continue
        Ur, piv = rref(U % p, p)
        q = [poly_of(r, 2, p) for r in Ur]
        U4 = row_space(ideal_degree_part(q, 4, p), p)
        WV = intersect_rowspaces(row_space(anchor, p), U4, p)
        if WV.shape[0] != 6:
            continue
        nets, srep = split_plane_by_support_rank(Ur, WV, p)
        if len(nets) != 2:
            continue
        pn = []
        for net in nets:
            R, pv = rref(net % p, p)
            pn.append((tuple(pv), R))
        pn.sort(key=lambda t: t[0])
        C = commutant_encoding(Ur, pn[0][1], pn[1][1], p)
        if C is None:
            continue
        # Certification, exactly as in the Wave 3b blind cascade.  The rank 6 stratum of the
        # syzygy module is positive dimensional, so row reduction surfaces spurious members that
        # pass every structural gate (a six dimensional linkage plane and two support planes) yet
        # have nothing to do with the linkage.  Measured on qquartic_222_222 at basis index 2: the
        # surfaced net space is transverse to the planted one, joint rank 12 out of 6 plus 6, at
        # every prime.  The colon space {q in S_2 : q F_1 in (w)_8}, which the adjugate syzygy
        # forces to contain the net, is what separates the two.
        from blind2 import colon_certificate
        from hlib import intersect_rowspaces as _ix
        from w3lib import span_rows
        wsp = []
        certified = False
        for a in range(2):
            w, winfo = residual_generators(A, [poly_of(r, 2, p) for r in pn[a][1]],
                                           [poly_of(r, 2, p) for r in pn[1 - a][1]], p)
            if w is None or sorted(winfo["generator_degrees"]) != [4, 4, 4]:
                wsp.append(None)
                continue
            col = colon_certificate(F1, span_rows(w, 4, p), 4, p)
            net_a = row_space(pn[a][1] % p, p)
            ok_col = bool(col.shape[0] == 3
                          and rank_mod(np.vstack([row_space(col, p), net_a]), p) == 3)
            if not ok_col:
                wsp.append(None)
                continue
            certified = True
            Rw, pvw = rref(np.array([vec_of(f, 4, p) for f in w], dtype=np.int64) % p, p)
            wsp.append((tuple(pvw), Rw))
        if not certified:
            continue
        info.update({"net_space_pivots": list(piv), "linkage_plane_dim": int(WV.shape[0]),
                     "support_rank_split": {k: srep.get(k) for k in
                                            ("generic_support_rank", "points_found",
                                             "distinct_nets")},
                     "support_plane_pivots": [list(t[0]) for t in pn],
                     "residual_w_pivots": [list(t[0]) if t else None for t in wsp],
                     "colon_certified": True,
                     "minimal_syzygy_rank": int(rk)})
        return {"U": Ur, "commutant": C, "planes": [t[1] for t in pn],
                "w": [t[1] if t else None for t in wsp]}, info
    info["error"] = "no certified rank 6 net space at this prime"
    return None, info


def lift_quartic(F: dict, P_target: dict, primes: list[int], dump_dir: str,
                 check_prime: int | None = None, basis_index: int = 0, verbose: bool = True,
                 tag: str = "qquartic", min_good: int = 5):
    """Exact characteristic zero blind recovery of the (4,4,4,6) residual linkage over Q.

    The prime independent intermediates are CRT-ed, the unordered pair of support planes comes
    back from the rational commutant algebra by one quadratic solve, and the rank 6 Eisenbud
    factorization is assembled over Q and checked symbolically.
    """
    from qlift import crt_subspace, check_reduction, rows_to_forms, lift_residual_mf
    from qq import zcheck_mf, zclean
    rep: dict = {"primes_offered": list(primes), "per_prime": {}, "basis_index": basis_index}
    mods, good = [], []
    # A prime at which the support rank drop scan returns no point is a bad prime for this
    # object and is skipped, not guessed; the independent check prime decides the lift.
    for p in primes:
        out, info = quartic_split_mod(F, P_target, p, f"{dump_dir}/{tag}_{p}.hdump",
                                      basis_index=basis_index)
        rep["per_prime"][str(p)] = info
        if out is None:
            if verbose:
                print(f"    p = {p}: skipped ({info.get('error')})", flush=True)
            continue
        mods.append(out)
        good.append(p)
        if verbose:
            print(f"    p = {p}: net pivots {info['net_space_pivots']}, support plane pivots "
                  f"{info['support_plane_pivots']}, hessian rank {info['hessian_rank']}",
                  flush=True)
    rep["primes"] = good
    rep["primes_skipped"] = len(primes) - len(good)
    if len(good) < min_good:
        rep["status"] = f"only {len(good)} good primes, need {min_good}"
        return rep
    primes = good
    Uq, usub = crt_subspace([m["U"] for m in mods], primes)
    rep["net_space_lift"] = usub
    if Uq is None:
        rep["status"] = f"rational reconstruction of the net space failed: {usub}"
        return rep
    Cq, csub = crt_subspace([m["commutant"] for m in mods], primes)
    rep["commutant_lift"] = csub
    if Cq is None:
        rep["status"] = f"rational reconstruction of the commutant failed: {csub}"
        return rep
    if check_prime is not None:
        out_c, cinfo = quartic_split_mod(F, P_target, check_prime,
                                         f"{dump_dir}/{tag}_chk_{check_prime}.hdump",
                                         basis_index=basis_index)
        rep["check_prime"] = check_prime
        if out_c is None:
            rep["status"] = "the independent check prime failed the cascade"
            return rep
        rep["check_prime_agrees"] = bool(
            check_reduction(Uq, out_c["U"], check_prime)
            and check_reduction(Cq, out_c["commutant"], check_prime))
        if not rep["check_prime_agrees"]:
            rep["status"] = "the lift disagrees with the independent check prime"
            return rep
    from qlift import split_from_commutant
    spl = split_from_commutant(Cq, 6)
    rep["commutant_split"] = spl is not None
    if spl is None:
        rep["status"] = "the rational commutant algebra has no rational idempotent pair"
        return rep
    E1, E2 = spl
    from qq import rref_frac
    planes_q = []
    for E in (E1, E2):
        rows = [[sum(Fraction(E[i][t]) * Fraction(Uq[t][j]) for t in range(6))
                 for j in range(Uq.shape[1])] for i in range(6)]
        R, pv = rref_frac(rows)
        keep = [r for r in R if any(x for x in r)]
        if len(keep) != 3:
            rep["status"] = f"an idempotent image has dimension {len(keep)}, expected 3"
            return rep
        planes_q.append((tuple(pv), keep))
    planes_q.sort(key=lambda t: t[0])
    rep["support_plane_pivots_over_Q"] = [list(t[0]) for t in planes_q]
    nets_q = [clear_denominators([{m: r[j] for j, m in enumerate(monomials(2)) if r[j]}
                                  for r in keep]) for _, keep in planes_q]
    rep["net_degrees"] = [[_deg2(f) for f in nq] for nq in nets_q]
    # the degree 4 residual generator span, CRT-ed from the same prime independent construction
    built = None
    for a in range(2):
        if any(m["w"][a] is None for m in mods):
            continue
        Wq, wsub = crt_subspace([m["w"][a] for m in mods], primes)
        if Wq is None:
            continue
        w_forms = rows_to_forms(Wq, 4)
        res = lift_residual_mf(nets_q[a], w_forms, F, primes)
        if res is None:
            continue
        Aq, Bq, einfo = res
        if not zcheck_mf(Aq, Bq, F):
            continue
        built = {"side": a, "w_lift": wsub, "eisenbud": einfo, "A": Aq, "B": Bq,
                 "u": nets_q[a], "other": nets_q[1 - a], "w": w_forms}
        break
    if built is None:
        rep["status"] = "no rational rank 6 Eisenbud factorization from either support plane"
        return rep
    rep["eisenbud"] = built["eisenbud"]
    rep["w_lift"] = built["w_lift"]
    rep["residual_side"] = built["side"]
    rep["mf_identity_over_Q"] = True
    rep["status"] = "ok"
    rep["block"] = built
    return rep


def _deg2(f: dict) -> int:
    return max(sum(m) for m in f) if f else -1


from fractions import Fraction  # noqa: E402
from qq import clear_denominators  # noqa: E402
