#!/usr/bin/env python3
"""blind2.py: the Wave 3 blind inverse Orlov solver.

Input is the pair (F, P_target) only. Two frontiers are handled.

Two atom decomposition. On a smooth sextic X = V(F) carrying two disjoint Koszul complete
intersection surfaces Z_1 = V(u) and Z_2 = V(u') of type (2,2,2), the ideal sum I_1 + I_2 is
m-primary, so F = u^T M u' with M a matrix of quadrics, and both w = M^T u and v = M u' are
triples of quartics. For a class P = c_1 P(Z_1) + c_2 P(Z_2) the graded annihilator starts in
degree 4 with

    a_4 = span(u_i u'_j)  +  span(w)  +  span(v),      dim 9 + 3 + 3 = 15,

because I_1 cap I_2 = I_1 I_2 kills both atoms and the linkage relation [R] = -([Z_1] + [Z_2])
puts w and v into the annihilator of each atom separately. The nine dimensional Segre piece
span(u_i u'_j) forces a quadratic syzygy of rank exactly 6 whose entry span is the net space
U = span(u) + span(u'), and the multiplication forms beta(q, q') = [q q'] in S_4 / a_4 vanish on
span(u) x span(u'), so the operators self adjoint for every beta span a two dimensional algebra
whose idempotents split U into the two hidden nets. No search anywhere.

Cubic anchor free determinantal linkage. On the deformed sextic X_1 = V(u^T M u' + lambda det M)
neither Koszul surface survives, only the determinantal residual R = V(w, det N). There
a_1 = a_2 = a_3 = 0 and dim a_4 = 15 again, but now the Segre piece is absent: a_4 is
span(w) + span(v) plus a nine dimensional complement. Given the net space U the recovery closes:
a_4 cap (U)_4 is exactly span(w) + span(v), the Koszul invariant support rank of an element of
that six dimensional plane drops from 5 to 3 exactly on span(w) and on span(v), and the colon
space {q in S_2 : q F_1 in (span w)_8} is exactly span(u). See REPORT.md for the exact boundary.
"""
from __future__ import annotations

import json
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from hlib import (HLAB, ideal_degree_part, intersect_rowspaces, left_kernel, mon_index, monomials,
                  nullspace_right, pclean, pdeg, pmul, poly_of, rank_mod, read_hdump,
                  row_space, to_json_poly, vec_of, from_json_poly)
from scan import eval_poly_grid, interpolate_poly, projective_charts, det_mod_small
from w3lib import (build_residual_mf, koszul_block, self_adjoint_space, solve_affine,
                   solve_multipliers, span_rows, in_span, complement)


# ---------------------------------------------------------------------------------------
# graded annihilator of the class, from one Hessian dump plus an exact downward recursion
# ---------------------------------------------------------------------------------------
def graded_annihilator(F_json, P_json, p: int, dump_path: str, dmax: int = 6) -> dict:
    # Wave 3b addition: the Hessian dump is a deterministic function of (F, P, p), so a dump from
    # an earlier run of the same instance is reused when its sidecar records exactly that input.
    # A mismatched or missing sidecar recomputes; nothing is ever reused across instances.
    import hashlib
    payload = {"F_monomials": F_json, "P_list": [P_json], "kernel": False}
    key = hashlib.sha256(json.dumps([F_json, P_json, int(p)], sort_keys=True).encode()).hexdigest()
    side = Path(dump_path + ".key")
    meta = None
    if Path(dump_path).exists() and side.exists():
        try:
            cached = json.loads(side.read_text())
            if cached.get("key") == key:
                meta = cached["meta"]
        except Exception:
            meta = None
    if meta is None:
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
            json.dump(payload, fh)
            inp = fh.name
        try:
            proc = subprocess.run([str(HLAB), "hdump", str(p), inp, dump_path],
                                  capture_output=True, text=True, timeout=7200)
            meta = json.loads(proc.stdout)
        finally:
            Path(inp).unlink()
        if meta.get("status") == "OK":
            side.write_text(json.dumps({"key": key, "meta": meta}))
    if meta.get("status") != "OK" or not meta.get("smooth"):
        raise RuntimeError(f"hlab hdump failed or X not smooth: {str(meta)[:200]}")
    _, C6, Hs = read_hdump(dump_path)
    A = {6: left_kernel((C6 @ Hs[0]) % p, p)}
    for k in range(5, 0, -1):
        Lf = nullspace_right(A[k + 1], p)
        idx = mon_index(k + 1)
        mons = monomials(k)
        blocks = []
        for i in range(6):
            Mi = np.zeros((len(mons), len(monomials(k + 1))), dtype=np.int64)
            for a, m in enumerate(mons):
                mm = list(m)
                mm[i] += 1
                Mi[a, idx[tuple(mm)]] = 1
            blocks.append((Mi @ Lf.T) % p)
        A[k] = left_kernel(np.hstack(blocks), p)
    return {"a": {d: row_space(A[d], p) for d in A}, "hessian_rank": int(meta["results"][0]["rank"]),
            "dims": meta["dims"], "smooth": True}


def fingerprint(ann: dict, p: int) -> dict:
    A = ann["a"]
    dims = {d: int(A[d].shape[0]) for d in sorted(A)}
    nz = [d for d in sorted(dims) if dims[d] > 0]
    return {"annihilator_dims": dims, "hessian_rank": ann["hessian_rank"],
            "anchor_degree": (nz[0] if nz else None),
            "anchor_dim": (dims[nz[0]] if nz else 0),
            "hilbert_of_quotient": {d: int(len(monomials(d)) - dims.get(d, 0))
                                    for d in range(0, 7)}}


# ---------------------------------------------------------------------------------------
# quadratic syzygies of a graded piece, and the minimal rank syzygy
# ---------------------------------------------------------------------------------------
def quadratic_syzygies(rows: np.ndarray, d: int, p: int):
    """Syzygies sum_b c_b f_b = 0 with c_b in S_2 for the forms spanned by rows (degree d)."""
    n = rows.shape[0]
    mon2 = monomials(2)
    fb = [poly_of(r, d, p) for r in rows]
    cols, lab = [], []
    for b in range(n):
        for m in mon2:
            cols.append(vec_of(pmul(fb[b], {m: 1}, p), d + 2, p))
            lab.append((b, m))
    Syz = nullspace_right(np.array(cols, dtype=np.int64).T, p)
    return Syz, lab, n


def syzygy_matrix(row, lab, n: int, p: int) -> np.ndarray:
    mon2 = monomials(2)
    idx2 = {m: i for i, m in enumerate(mon2)}
    Mx = np.zeros((n, len(mon2)), dtype=np.int64)
    for val, (b, m) in zip(row, lab):
        if val % p:
            Mx[b, idx2[m]] = int(val) % p
    return Mx


def minimal_rank_syzygies(rows: np.ndarray, d: int, p: int, cap: int = 8,
                          stale: np.ndarray | None = None):
    """Low rank quadratic syzygies of the anchor, after projecting out its stale part.

    A syzygy is an element t of anchor (x) S_2 killed by multiplication; its rank is the dimension
    of its entry span and its support is the image of S_2^* inside the anchor. When the anchor
    carries a part generated in lower degrees (`stale`, in ambient coordinates) that part produces
    its own low rank syzygies, which say nothing about the linkage. Projecting the anchor onto a
    complement of the stale part kills exactly those and leaves the linkage syzygies intact,
    because the linkage syzygies are supported away from the stale part.
    """
    Syz, lab, n = quadratic_syzygies(rows, d, p)
    mats = [syzygy_matrix(r, lab, n, p) for r in Syz]
    profile: dict = {}
    for Mx in mats:
        rk = rank_mod(Mx, p)
        profile[rk] = profile.get(rk, 0) + 1
    rep = {"syzygy_dim": int(Syz.shape[0]),
           "rank_profile": {str(k): int(v) for k, v in sorted(profile.items())}}
    proj = None
    if stale is not None and stale.size and row_space(stale, p).shape[0] > 0:
        St = row_space(stale, p)
        C = complement(rows, St, p)                      # a complement of the stale part
        rep["stale_dim"] = int(St.shape[0])
        rep["fresh_dim"] = int(C.shape[0])
        if C.shape[0] == 0:
            return [], rep
        basis = np.vstack([St, C]) % p
        # coordinates of the anchor basis in the adapted basis, then drop the stale block
        sol, _ = solve_affine(basis.T % p, rows[0] % p, p)
        cols = []
        for r in rows:
            x, _ = solve_affine(basis.T % p, r % p, p)
            if x is None:
                return [], rep
            cols.append(x[St.shape[0]:])
        proj = np.array(cols, dtype=np.int64) % p         # n x dim(C)
        flat = []
        for Mx in mats:
            flat.append(((proj.T @ Mx) % p).reshape(-1))
        R = row_space(np.array(flat, dtype=np.int64), p)
        rep["projected_syzygy_dim"] = int(R.shape[0])
        mats = [r.reshape(C.shape[0], len(monomials(2))) % p for r in R]
        rows = C
    out = []
    prof2: dict = {}
    for Mx in mats:
        rk = rank_mod(Mx, p)
        prof2[rk] = prof2.get(rk, 0) + 1
        if 0 < rk <= cap:
            out.append((rk, Mx))
    out.sort(key=lambda t: t[0])
    if proj is not None:
        rep["projected_rank_profile"] = {str(k): int(v) for k, v in sorted(prof2.items())}
    rep["low_rank_count"] = len(out)
    return out, rep


# ---------------------------------------------------------------------------------------
# simultaneous block diagonalization of the multiplication forms on the net space
# ---------------------------------------------------------------------------------------
def commutant_split(U: np.ndarray, anchor: np.ndarray, d: int, p: int, want: int = 3):
    """Split U = T_1 (+) T_2 using beta(q, q') = [q q'] in S_d / anchor.

    beta vanishes on span(u) x span(u') because every product u_i u'_j lies in the anchor, so
    every beta component is block diagonal and the self adjoint operators span the identity plus
    the two projections.
    """
    m = U.shape[0]
    L = nullspace_right(anchor, p) if anchor.size else np.eye(len(monomials(d)), dtype=np.int64)
    qs = [poly_of(r, 2, p) for r in U]
    k = L.shape[0]
    blocks = np.zeros((k, m, m), dtype=np.int64)
    for a in range(m):
        for b in range(a, m):
            prod = pmul(qs[a], qs[b], p)
            if pdeg(prod) != d:
                continue
            cc = (L @ vec_of(prod, d, p)) % p
            blocks[:, a, b] = cc
            blocks[:, b, a] = cc
    sa = self_adjoint_space(blocks, p)
    rep = {"net_dim": int(m), "self_adjoint_dim": int(sa.shape[0])}
    cands: list[np.ndarray] = []
    seen = set()
    probes = [b.reshape(m, m) % p for b in sa]
    rng = np.random.default_rng(20270101)
    for _ in range(4):
        c = rng.integers(0, p, size=sa.shape[0])
        Y = np.zeros((m, m), dtype=np.int64)
        for ci, b in zip(c, sa):
            if ci:
                Y = (Y + int(ci) * b.reshape(m, m)) % p
        probes.append(Y)
    Idm = np.eye(m, dtype=np.int64)
    for Y in probes:
        for c in range(p):
            K = nullspace_right((Y - c * Idm) % p, p)
            if K.shape[0] == 0 or K.shape[0] == m:
                continue
            E = row_space(K, p)
            if want is not None and E.shape[0] != want:
                continue
            T = row_space((E @ U) % p, p)             # back to quadric coordinates
            if T.shape[0] != E.shape[0]:
                continue
            key = tuple(T.reshape(-1).tolist())
            if key not in seen:
                seen.add(key)
                cands.append(T)
    rep["candidates"] = len(cands)
    return cands, rep


def segre_certificate(T1: np.ndarray, T2: np.ndarray, anchor: np.ndarray, d: int, p: int) -> bool:
    """Every product of a member of T_1 and a member of T_2 lies in the anchor."""
    q1 = [poly_of(r, 2, p) for r in T1]
    q2 = [poly_of(r, 2, p) for r in T2]
    R = row_space(anchor, p)
    for a in q1:
        for b in q2:
            prod = pmul(a, b, p)
            if pdeg(prod) != d:
                return False
            if not in_span(R, vec_of(prod, d, p), p):
                return False
    return True


# ---------------------------------------------------------------------------------------
# Koszul atoms from a recovered net
# ---------------------------------------------------------------------------------------
def koszul_atom(F: dict, net, p: int):
    """Solve F = sum_i q_i g_i for the net q and return the rank 4 Koszul factorization."""
    q = [poly_of(r, 2, p) for r in net] if isinstance(net, np.ndarray) else list(net)
    if len(q) != 3:
        return None
    g = solve_multipliers(q, F, 6, p)
    if g is None or any(not pclean(f, p) for f in g):
        return None
    A, B = koszul_block(q, g, p)
    return {"net": q, "partner": g, "A": A, "B": B}


def complete_net_with_cubic(partner_net: np.ndarray, short_net: np.ndarray, A5: np.ndarray,
                            F: dict, p: int):
    """Finish a two dimensional quadric net into a (2,2,3) complete intersection.

    For the mixed profile deg u' = (2,2,3) the net space only sees the two quadric generators of
    the second atom. The missing cubic is pinned by u_i t in Ann(P)_5 for every generator u_i of
    the first atom, which holds because u_i t lies in I_1 cap I_2.
    """
    q_other = [poly_of(r, 2, p) for r in partner_net]
    mon3 = monomials(3)
    L = nullspace_right(row_space(A5, p), p)
    rows = []
    for t in mon3:
        col = []
        for qo in q_other:
            col.append((L @ vec_of(pmul(qo, {t: 1}, p), 5, p)) % p)
        rows.append(np.concatenate(col))
    Y = left_kernel(np.array(rows, dtype=np.int64), p)
    if Y.shape[0] == 0:
        return None, {"cubic_space_dim": 0}
    q_short = [poly_of(r, 2, p) for r in short_net]
    base = span_rows([pmul(f, {m: 1}, p) for f in q_short for m in monomials(1)], 3, p)
    extra = complement(Y, base, p)
    info = {"cubic_space_dim": int(Y.shape[0]), "spanned_by_short_net": int(base.shape[0]),
            "new_cubics": int(extra.shape[0])}
    for r in extra:
        cub = poly_of(r, 3, p)
        gens = q_short + [cub]
        mult = solve_multipliers(gens, F, 6, p)
        if mult is None or any(not pclean(f, p) for f in mult):
            continue
        if rank_mod(span_rows(gens[:2], 2, p), p) != 2:
            continue
        return gens, info
    return None, info


# ---------------------------------------------------------------------------------------
# determinantal residual atom from a recovered net
# ---------------------------------------------------------------------------------------
def residual_generators(A: dict, net, other, p: int):
    """The generators of I_R that lie inside the recovered net, degree by degree.

    In degree d the annihilator meets the net ideal in the part generated in lower degrees, the
    Segre piece net . other of the two atom problem, and the genuinely new linkage generators.
    Stripping the first two leaves w.
    """
    q = [poly_of(r, 2, p) for r in net] if isinstance(net, np.ndarray) else list(net)
    qo = ([poly_of(r, 2, p) for r in other] if isinstance(other, np.ndarray)
          else (list(other) if other is not None else []))
    w: list[dict] = []
    info: dict = {}
    for d in (3, 4, 5):
        Ad = A.get(d)
        if Ad is None or Ad.shape[0] == 0:
            continue
        Id = row_space(ideal_degree_part(q, d, p), p)
        if Id.shape[0] == 0:
            continue
        Wd = intersect_rowspaces(row_space(Ad, p), Id, p)
        if Wd.shape[0] == 0:
            continue
        strip = []
        if w:
            strip.append(ideal_degree_part(w, d, p))
        prods = [pmul(a, b, p) for a in q for b in qo]
        prods = [f for f in prods if pclean(f, p) and pdeg(f) == d]
        if prods:
            strip.append(np.array([vec_of(f, d, p) for f in prods], dtype=np.int64))
        base = row_space(np.vstack(strip), p) if strip else np.zeros((0, Wd.shape[1]),
                                                                    dtype=np.int64)
        new = complement(Wd, base, p)
        info[f"deg{d}"] = {"anchor_cap_net": int(Wd.shape[0]), "stripped": int(base.shape[0]),
                           "new": int(new.shape[0])}
        for r in new:
            if len(w) < 3:
                w.append(poly_of(r, d, p))
        if len(w) >= 3:
            break
    info["generator_degrees"] = [pdeg(f) for f in w]
    return (w if len(w) == 3 else None), info


def residual_atom_general(F: dict, A: dict, net, p: int, other=None):
    """Assemble I_R = (w, det N) and its Eisenbud factorization from the recovered net."""
    q = [poly_of(r, 2, p) for r in net] if isinstance(net, np.ndarray) else list(net)
    w, info = residual_generators(A, q, other, p)
    if w is None:
        return None, info
    try:
        Amf, Bmf, data = build_residual_mf(q, w, F, p)
    except Exception as exc:
        info["error"] = str(exc)[:200]
        return None, info
    info.update({"E_degrees": data["E_degrees"], "betti": data["betti"],
                 "homotopy_identities": data["homotopy_identities"],
                 "deg_D": pdeg(data["D"]),
                 "multiplier_degrees": [pdeg(f) if pclean(f, p) else None
                                        for f in data["mult"]]})
    return {"net": q, "w": w, "D": data["D"], "A": Amf, "B": Bmf, "data": data}, info


def colon_certificate(F: dict, W: np.ndarray, d: int, p: int) -> np.ndarray:
    """{q in S_2 : q F in (W)_{d + 4}} which the adjugate syzygy forces to contain the net."""
    w = [poly_of(r, d, p) for r in W]
    deg = d + 4
    I = row_space(ideal_degree_part(w, deg, p), p)
    L = nullspace_right(I, p)
    rows = np.array([(L @ vec_of(pmul(F, {m: 1}, p), deg, p)) % p for m in monomials(2)],
                    dtype=np.int64)
    return left_kernel(rows, p)


# ---------------------------------------------------------------------------------------
# Koszul invariant support rank, and the interpolated rank drop scan that splits the plane
# ---------------------------------------------------------------------------------------
def support_rank_blocks(U: np.ndarray, WV: np.ndarray, p: int):
    """Matrices C''(g), linear in g in WV, whose rank is the dimension of the smallest subspace
    of U supporting g. The Koszul corrections of the expression live in U (x) U, so the component
    in U (x) (S_2 / U) is well defined."""
    mon2 = monomials(2)
    idx2 = {m: i for i, m in enumerate(mon2)}
    q = [poly_of(r, 2, p) for r in U]
    m = U.shape[0]
    cols, lab = [], []
    for a in range(m):
        for mm in mon2:
            cols.append(vec_of(pmul(q[a], {mm: 1}, p), 4, p))
            lab.append((a, mm))
    AE = np.array(cols, dtype=np.int64).T
    Lq = nullspace_right(U, p)              # projection S_2 -> S_2 / U
    out = []
    for r in WV:
        sol, _ = solve_affine(AE, r % p, p)
        if sol is None:
            return None
        Cm = np.zeros((m, len(mon2)), dtype=np.int64)
        for val, (a, mm) in zip(sol, lab):
            if val % p:
                Cm[a, idx2[mm]] = int(val) % p
        out.append((Cm @ Lq.T) % p)
    return np.array(out, dtype=np.int64)


def scan_rank_drop(blocks: np.ndarray, target: int, p: int, rng, minors: int = 3,
                   max_hits: int = 400000):
    """All [x] in P^{m-1} with rank(sum_a x_a blocks[a]) <= target.

    One (target + 1) by (target + 1) minor is interpolated once as a polynomial of degree
    target + 1 in the chart coordinates and evaluated on the whole chart grid; further minors and
    an exact rank test filter the survivors.
    """
    m, R, C = blocks.shape
    n = target + 1
    hits = None
    stats = {}
    for t in range(minors):
        rows = sorted(rng.choice(R, size=n, replace=False).tolist())
        cols = sorted(rng.choice(C, size=n, replace=False).tolist())
        sub = blocks[:, rows][:, :, cols] % p
        ok = False
        for _ in range(8):
            c = rng.integers(0, p, size=m)
            if det_mod_small(np.tensordot(c, sub, axes=(0, 0)) % p, p) != 0:
                ok = True
                break
        if not ok:
            continue
        found = []
        for lead, nfree in projective_charts(m, p):
            base = np.zeros(m, dtype=np.int64)
            base[lead] = 1

            def ev(x, base=base, lead=lead, nfree=nfree):
                c = base.copy()
                if nfree:
                    c[lead + 1:] = x % p
                return det_mod_small(np.tensordot(c, sub, axes=(0, 0)) % p, p)

            if nfree == 0:
                if ev(np.zeros(0, dtype=np.int64)) % p == 0:
                    found.append(base.reshape(1, m))
                continue
            Cf = interpolate_poly(ev, nfree, n, p)
            if not Cf.any():
                continue
            G = eval_poly_grid(Cf, p)
            idx = np.nonzero(G.reshape(-1) == 0)[0]
            del G
            if idx.size:
                if idx.size > max_hits:
                    raise RuntimeError(f"chart {lead} has {idx.size} zeros, too many")
                coords = np.stack(np.unravel_index(idx, (p,) * nfree), axis=1)
                V = np.tile(base, (coords.shape[0], 1))
                V[:, lead + 1:] = coords
                found.append(V)
        H = np.vstack(found) if found else np.zeros((0, m), dtype=np.int64)
        stats[f"minor{t}_zeros"] = int(H.shape[0])
        if hits is None:
            hits = H
        else:
            keep = set(map(tuple, H.tolist()))
            hits = np.array([h for h in hits.tolist() if tuple(h) in keep],
                            dtype=np.int64).reshape(-1, m)
        stats[f"after_minor{t}"] = int(hits.shape[0])
        if hits.shape[0] <= 64:
            break
    if hits is None:
        return np.zeros((0, m), dtype=np.int64), stats
    exact = []
    for x in hits[:4096]:
        Mx = np.tensordot(x % p, blocks, axes=(0, 0)) % p
        if rank_mod(Mx, p) <= target:
            exact.append(x % p)
    stats["exact"] = len(exact)
    return np.array(exact, dtype=np.int64).reshape(len(exact), m), stats


def split_plane_by_support_rank(U: np.ndarray, WV: np.ndarray, p: int, seed: int = 20270102):
    """Split the six dimensional linkage plane WV into the two triples of linkage generators.

    The locus of g in P(WV) whose support rank drops to 3 is the union of the two planes
    P(span w) and P(span v). A random three dimensional projective section of P(WV) meets each of
    them in a single point, which the interpolated rank drop scan locates exactly.
    """
    blocks = support_rank_blocks(U, WV, p)
    if blocks is None:
        return [], {"error": "linkage plane is not inside the net ideal"}
    rng = np.random.default_rng(seed)
    rep: dict = {}
    generic = []
    for _ in range(4):
        c = rng.integers(0, p, size=WV.shape[0])
        generic.append(int(rank_mod(np.tensordot(c, blocks, axes=(0, 0)) % p, p)))
    rep["generic_support_rank"] = generic
    target = min(generic) - 1
    if target < 3:
        target = 3
    out = []
    for attempt in range(6):
        sec = rng.integers(0, p, size=(4, WV.shape[0]))
        if rank_mod(sec, p) < 4:
            continue
        sub = np.tensordot(sec % p, blocks, axes=(1, 0)) % p
        try:
            pts, stats = scan_rank_drop(sub, 3, p, rng)
        except RuntimeError as exc:
            rep[f"attempt{attempt}_error"] = str(exc)[:120]
            continue
        rep[f"attempt{attempt}"] = stats
        for x in pts:
            g = (x @ sec) % p
            out.append(g)
        if out:
            break
    rep["points_found"] = len(out)
    if not out:
        return [], rep
    # a point g of support rank 3 determines its support: the net T = column space of C''(g)
    nets = []
    for g in out:
        Cg = np.tensordot(g % p, blocks, axes=(0, 0)) % p
        T = row_space(Cg.T % p, p)                    # support inside U coordinates
        if T.shape[0] != 3:
            continue
        net = row_space((T @ U) % p, p)
        if net.shape[0] == 3:
            nets.append(net)
    uniq = []
    seen = set()
    for net in nets:
        key = tuple(net.reshape(-1).tolist())
        if key not in seen:
            seen.add(key)
            uniq.append(net)
    rep["distinct_nets"] = len(uniq)
    return uniq, rep


# ---------------------------------------------------------------------------------------
# full cascades
# ---------------------------------------------------------------------------------------
def blind_two_atom(F_json, P_json, p: int, dump_path: str, verbose=True) -> dict:
    """From (F, P_target) alone: split the two hidden Koszul atoms and rebuild both blocks."""
    rep: dict = {"p": p, "mode": "two_atom"}
    t0 = time.time()
    F = from_json_poly(F_json)
    ann = graded_annihilator(F_json, P_json, p, dump_path)
    rep.update(fingerprint(ann, p))
    rep["annihilator_seconds"] = round(time.time() - t0, 1)
    A = ann["a"]
    if A.get(4) is None or A[4].shape[0] == 0:
        rep["status"] = "empty_degree_4_annihilator"
        return rep
    anchor = A[4]
    if verbose:
        print(f"  B1 annihilator dims {rep['annihilator_dims']} hessian rank "
              f"{rep['hessian_rank']} ({rep['annihilator_seconds']} s)", flush=True)

    t1 = time.time()
    stale = None
    if A.get(3) is not None and A[3].shape[0] > 0:
        stale = row_space(ideal_degree_part([poly_of(r, 3, p) for r in A[3]], 4, p), p)
        rep["stale_degree4_from_cubics"] = int(stale.shape[0])
    low, syzrep = minimal_rank_syzygies(anchor, 4, p, cap=8, stale=stale)
    rep["syzygies"] = syzrep
    rep["low_rank_syzygies"] = [int(rk) for rk, _ in low]
    rep["syzygy_seconds"] = round(time.time() - t1, 1)
    if not low:
        rep["status"] = "no_low_rank_syzygy"
        return rep
    if verbose:
        print(f"  B2 quadratic syzygies {syzrep['syzygy_dim']} with rank profile "
              f"{syzrep['rank_profile']}; minimal rank {low[0][0]}", flush=True)

    tried = []
    for rk, Mx in low:
        U = row_space(Mx, p)
        m = int(U.shape[0])
        if m < 4 or m > 6:
            continue
        pairs = []
        for want in range(2, m - 1):
            cands, crep = commutant_split(U, anchor, 4, p, want=want)
            tried.append({"syzygy_rank": int(rk), "net_space_dim": m, "want": want, **crep})
            for i, T1 in enumerate(cands):
                for T2 in cands[i + 1:]:
                    if rank_mod(np.vstack([T1, T2]), p) != m:
                        continue
                    if segre_certificate(T1, T2, anchor, 4, p):
                        pairs.append((T1, T2))
        rep["net_space_dim"] = m
        rep["commutant_attempts"] = tried
        if verbose and tried:
            print(f"  B3 net space dim {m}, commutant attempts {len(tried)}, "
                  f"{len(pairs)} certified complementary pairs", flush=True)
        for T1, T2 in pairs:
            for Ta, Tb in ((T1, T2), (T2, T1)):
                gens_a, gens_b = Ta, Tb
                info_a = info_b = {}
                if Ta.shape[0] == 2:
                    gens_a, info_a = complete_net_with_cubic(Tb, Ta, A.get(5), F, p)
                if Tb.shape[0] == 2 and gens_a is not None:
                    gens_b, info_b = complete_net_with_cubic(Ta, Tb, A.get(5), F, p)
                if gens_a is None or gens_b is None:
                    continue
                rep["cubic_completion"] = {"atom1": info_a, "atom2": info_b}
                at1 = koszul_atom(F, gens_a, p)
                at2 = koszul_atom(F, gens_b, p)
                if at1 is None or at2 is None:
                    continue
                T1, T2 = Ta, Tb
                rep["segre_certificate"] = True
                rep["status"] = "ok"
                rep["atoms"] = {
                    "atom1": {"net": [to_json_poly(f) for f in at1["net"]],
                              "partner": [to_json_poly(f) for f in at1["partner"]],
                              "partner_degrees": [pdeg(f) for f in at1["partner"]],
                              "A": [[to_json_poly(f) for f in r] for r in at1["A"]],
                              "B": [[to_json_poly(f) for f in r] for r in at1["B"]]},
                    "atom2": {"net": [to_json_poly(f) for f in at2["net"]],
                              "partner": [to_json_poly(f) for f in at2["partner"]],
                              "partner_degrees": [pdeg(f) for f in at2["partner"]],
                              "A": [[to_json_poly(f) for f in r] for r in at2["A"]],
                              "B": [[to_json_poly(f) for f in r] for r in at2["B"]]}}
                # the determinantal residual of the same linkage, as a third verified block
                res, rinfo = residual_atom_general(F, A, gens_a, p, other=gens_b)
                rep["residual_info"] = rinfo
                if res is not None:
                    rep["atoms"]["residual"] = {
                        "w": [to_json_poly(f) for f in res["w"]],
                        "D": to_json_poly(res["D"]),
                        "A": [[to_json_poly(f) for f in r] for r in res["A"]],
                        "B": [[to_json_poly(f) for f in r] for r in res["B"]]}
                rep["total_seconds"] = round(time.time() - t0, 1)
                if verbose:
                    print(f"  B4 two atoms rebuilt, partner degrees "
                          f"{rep['atoms']['atom1']['partner_degrees']} and "
                          f"{rep['atoms']['atom2']['partner_degrees']}"
                          + (", plus a residual block" if res is not None else ""), flush=True)
                return rep
    rep["status"] = "split_failed"
    rep["total_seconds"] = round(time.time() - t0, 1)
    return rep


def blind_quartic(F1_json, P_json, p: int, dump_path: str, net_space=None,
                  tries: int = 24, verbose: bool = True) -> dict:
    """Cubic anchor free determinantal linkage, fully blind.

    The minimal rank quadratic syzygy of the fifteen dimensional quartic anchor hands over a six
    dimensional net space U; the anchor meets the net ideal in a six dimensional linkage plane; the
    Koszul invariant support rank of a member of that plane drops from 5 to 3 exactly on the two
    triples of linkage generators, and the interpolated rank drop scan of a three dimensional
    projective section of the plane locates them. From a triple w the matrix N with w = N u is
    solved by graded linear algebra, D is recomputed as det N so the identity adj(N) w = det(N) u
    holds exactly, and the Eisenbud homotopies assemble the factorization. The colon space
    {q in S_2 : q F_1 in (w)_8}, forced to contain the net by that same identity, certifies the
    triple independently.

    net_space is an optional override used only for the gauge analysis in the report.
    """
    rep: dict = {"p": p, "mode": "quartic_anchor"}
    t0 = time.time()
    F1 = from_json_poly(F1_json)
    ann = graded_annihilator(F1_json, P_json, p, dump_path)
    rep.update(fingerprint(ann, p))
    rep["annihilator_seconds"] = round(time.time() - t0, 1)
    A = ann["a"]
    anchor = A.get(4, np.zeros((0, 126), dtype=np.int64))
    if anchor.shape[0] == 0:
        rep["status"] = "empty_degree_4_annihilator"
        return rep
    if verbose:
        print(f"  Q1 annihilator dims {rep['annihilator_dims']} hessian rank "
              f"{rep['hessian_rank']} ({rep['annihilator_seconds']} s)", flush=True)

    t1 = time.time()
    low, syzrep = minimal_rank_syzygies(anchor, 4, p, cap=8)
    rep["syzygies"] = syzrep
    rep["low_rank_syzygies"] = [int(rk) for rk, _ in low]
    rep["syzygy_seconds"] = round(time.time() - t1, 1)
    if verbose:
        print(f"  Q2 quadratic syzygies {syzrep['syzygy_dim']} rank profile "
              f"{syzrep['rank_profile']}, minimal rank "
              f"{low[0][0] if low else None}", flush=True)

    cands = []
    if net_space is not None:
        cands = [row_space(np.array(net_space, dtype=np.int64), p)]
        rep["net_space_source"] = "supplied"
    else:
        seen = set()
        for rk, Mx in low:
            U = row_space(Mx, p)
            if U.shape[0] == 6:
                key = tuple(U.reshape(-1).tolist())
                if key not in seen:
                    seen.add(key)
                    cands.append(U)
        # the rank-6 stratum of the syzygy module is positive dimensional and row reduction
        # surfaces one member of it per basis of the anchor, so randomizing the basis enumerates
        # the stratum. Each candidate is then certified or rejected by the support rank scan.
        n = anchor.shape[0]
        rng = np.random.default_rng(20270104)
        for _ in range(tries):
            g = rng.integers(0, p, size=(n, n))
            if rank_mod(g, p) < n:
                continue
            low_g, _ = minimal_rank_syzygies((g @ anchor) % p, 4, p, cap=8)
            for rk, Mx in low_g:
                U = row_space(Mx, p)
                if U.shape[0] != 6:
                    continue
                key = tuple(U.reshape(-1).tolist())
                if key not in seen:
                    seen.add(key)
                    cands.append(U)
        rep["net_space_source"] = ("minimal rank quadratic syzygies of the anchor over "
                                   f"{tries + 1} bases")
    rep["net_space_candidates"] = len(cands)
    attempts = []
    for U in cands:
        q = [poly_of(r, 2, p) for r in U]
        U4 = row_space(ideal_degree_part(q, 4, p), p)
        WV = intersect_rowspaces(row_space(anchor, p), U4, p)
        att = {"net_space_dim": int(U.shape[0]), "linkage_plane_dim": int(WV.shape[0])}
        if WV.shape[0] != 6:
            attempts.append(att)
            continue
        t2 = time.time()
        nets, srep = split_plane_by_support_rank(U, WV, p)
        att["support_rank_split"] = srep
        att["support_rank_seconds"] = round(time.time() - t2, 1)
        if verbose:
            print(f"  Q3 linkage plane dim {WV.shape[0]}, support ranks "
                  f"{srep.get('generic_support_rank')}, split -> {len(nets)} nets "
                  f"({att['support_rank_seconds']} s)", flush=True)
        for net in nets:
            res, rinfo = residual_atom_general(F1, A, net, p)
            att["residual_info"] = rinfo
            if res is None:
                continue
            col = colon_certificate(F1, span_rows(res["w"], 4, p), 4, p)
            att["colon_dim"] = int(col.shape[0])
            att["colon_equals_net"] = bool(
                col.shape[0] == 3
                and rank_mod(np.vstack([row_space(col, p), net]), p) == 3)
            if not att["colon_equals_net"]:
                continue
            rep["attempts"] = attempts + [att]
            rep["net_space_dim"] = int(U.shape[0])
            rep["dim_anchor_cap_net_ideal"] = int(WV.shape[0])
            rep["support_rank_split"] = srep
            rep["colon_dim"] = att["colon_dim"]
            rep["colon_equals_net"] = True
            rep["residual_info"] = rinfo
            rep["status"] = "ok"
            rep["recovered"] = {"net": [to_json_poly(f) for f in res["net"]],
                                "w": [to_json_poly(f) for f in res["w"]],
                                "D": to_json_poly(res["D"]),
                                "A": [[to_json_poly(f) for f in r] for r in res["A"]],
                                "B": [[to_json_poly(f) for f in r] for r in res["B"]]}
            rep["total_seconds"] = round(time.time() - t0, 1)
            if verbose:
                print(f"  Q4 residual ideal rebuilt, generator degrees "
                      f"{[pdeg(f) for f in res['w']] + [pdeg(res['D'])]}, colon certificate "
                      f"returns the net", flush=True)
            return rep
        attempts.append(att)
    rep["attempts"] = attempts
    rep["status"] = "completion_failed"
    rep["total_seconds"] = round(time.time() - t0, 1)
    return rep
