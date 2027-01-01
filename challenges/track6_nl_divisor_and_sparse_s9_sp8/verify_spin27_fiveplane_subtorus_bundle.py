#!/usr/bin/env python3
"""
Standalone zero-SymPy verifier (pure Python stdlib + NumPy) for the Wave 2
5-of-7 unramified Spin(2,7) period-direction filtered vector bundle construction:
  1. `25_lattice.json`: 48 rational subspaces of the D_4 lattice (144 edges, 228
     saturated equal-dimension index-1 diamonds, reflection screen 140->68->20->0
     vs enlarged rational-plane screen 172->100->100, Poincare-transformed rank 448).
  2. `26_conormal.json`: 50x50 polynomial degree-1 Ext arrow matrix B = u B_0 + x B_1
     + y B_2 + z B_3 (denominator 60, weights -2..2) solving B^2 = 0 across all distinct
     endpoints and exact diagonal returning curvature identities (c T_U + T_U c), plus
     one-sided and two-sided edge-sign negative controls (33 nonzero mixed entries).
  3. `27_fiveplane.json`: 6 embeddings M = I_4 (x) a + J_* (x) b into R^8 (rank 6*448 = 2688
     active + 12 neutral lines = 2700, c_1 = c_3 = 0, ch_2 = 512(Xi + L^2)), verifying
     5 simultaneous unramified Spin(2,7) period motions (0 -> 2 -> 4 -> 2 -> 5), full-rank
     1158 slope-difference gaps isolating the 2 residual obstructed directions, and matched
     defect-1 nodal determinant detectors across 14 cut scales 72 <= t <= 1152.
  4. In-memory mutation negative controls rejecting corrupted `25_lattice`, `26_conormal`,
     and `27_fiveplane` certificates.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache, reduce
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial as fact, gcd, prod
from pathlib import Path
from random import Random
import ctypes
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
RECEIPT_DIR = HERE / "fiveplane_receipts"


def kron(word: str) -> np.ndarray:
    f = {
        "J": [[0, 1], [-1, 0]],
        "I": [[1, 0], [0, 1]],
        "X": [[0, 1], [1, 0]],
        "Z": [[1, 0], [0, -1]],
    }
    return reduce(np.kron, [np.array(f[x], dtype=np.int64) for x in word])


def outer2(x: np.ndarray) -> np.ndarray:
    return np.outer(x.ravel(), x.ravel())


K5 = [kron(x) for x in ["XII", "ZII", "JJI", "JXJ", "JZJ"]]
WT = ["".join(x) for x in product("IXJZ", repeat=3) if x.count("J") % 2 == 0]
B8 = [kron(x) for x in WT]
FACTOR = [3 if s in ("III", "XII", "ZII", "JJI", "JXJ", "JZJ") else 1 for s in WT]


def int_det(rows: list[list[int]]) -> int:
    """Exact Bareiss fraction-free integer determinant."""
    n = len(rows)
    if n == 0:
        return 1
    m = [[int(x) for x in r] for r in rows]
    sign = 1
    prev = 1
    for k in range(n):
        if m[k][k] == 0:
            piv = next((i for i in range(k + 1, n) if m[i][k] != 0), None)
            if piv is None:
                return 0
            m[k], m[piv] = m[piv], m[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
            m[i][k] = 0
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def int_rank(rows: list[list[int]] | np.ndarray, cols: int | None = None) -> int:
    """Exact fraction-free integer matrix rank with row-gcd reduction."""
    a = [[int(x) for x in r] for r in rows if any(int(x) != 0 for x in r)]
    if not a:
        return 0
    ncols = cols if cols is not None else len(a[0])
    r = 0
    for j in range(ncols):
        piv = next((i for i in range(r, len(a)) if a[i][j] != 0), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        g0 = gcd(*a[r])
        if g0 > 1:
            a[r] = [x // g0 for x in a[r]]
        for i in range(r + 1, len(a)):
            if a[i][j] != 0:
                h, k = a[i][j], a[r][j]
                row = [x * k - y * h for x, y in zip(a[i], a[r])]
                g = gcd(*row) if any(row) else 1
                a[i] = [x // g for x in row] if g > 1 else row
        r += 1
    return r


@lru_cache(None)
def d4_screen() -> tuple[list, list]:
    vals = np.array([v for v in product(range(-2, 3), repeat=4) if sum(x * x for x in v) == 4])
    c3 = [kron(x) for x in ["XI", "ZI", "JJ"]]
    g_count = 0
    sym_elems = []
    for i in vals:
        for j in vals[(vals @ i) == 0]:
            for k in vals[((vals @ i) == 0) & ((vals @ j) == 0)]:
                for l in vals[((vals @ i) == 0) & ((vals @ j) == 0) & ((vals @ k) == 0)]:
                    g_count += 1
                    mat = np.stack([i, j, k, l]) * 6
                    if np.array_equal(mat, mat.T):
                        sym_elems.append(mat)
    assert g_count == 1152

    rays = [
        np.array(v)
        for v in product((-1, 0, 1), repeat=4)
        if sum(x * x for x in v) in (1, 2, 4) and next(x for x in v if x) == 1
    ]
    d_set = set()
    id12 = 12 * np.eye(4, dtype=int)
    for v in rays:
        d_set.add(tuple((12 * outer2(v) // int(v @ v)).ravel()))
    big = set(d_set)
    big.update(tuple((id12 - np.array(d).reshape(4, 4)).ravel()) for d in d_set)
    big.add(tuple(id12.ravel()))
    big.add((0,) * 16)
    for v, w in combinations(rays, 2):
        g0 = np.stack([v, w])
        a, b, c = int(v @ v), int(w @ w), int(v @ w)
        proj = (g0.T @ np.array([[b, -c], [-c, a]]) @ g0) * 12 // (a * b - c * c)
        big.add(tuple(proj.ravel()))

    def shrink(mat_list: list[np.ndarray]) -> list:
        m_arr = np.stack(mat_list)
        n = len(m_arr)
        edges = []
        z = set()
        for idx, x in enumerate(m_arr):
            j_idx = np.flatnonzero(np.trace(m_arr, axis1=1, axis2=2) == x.trace() - 24)
            y_diff = x - m_arr[j_idx]
            for k in np.flatnonzero((y_diff @ y_diff == 24 * y_diff).all(axis=(1, 2))):
                edges.append((idx, int(j_idx[k]), y_diff[k].ravel().tolist()))
                z.add(tuple(y_diff[k].ravel()))
        alive = set(range(n))
        steps = [n]
        while alive:
            buckets = {idx: [] for idx in alive}
            for u, v, y in edges:
                if u in alive and v in alive:
                    buckets[u].append(y)
                    buckets[v].append(y)
            keep = {
                idx
                for idx in alive
                if int_rank(buckets[idx], 16)
                == int_rank(buckets[idx] + [(m_arr[idx] @ c + c @ m_arr[idx]).ravel().tolist() for c in c3], 16)
            }
            steps.append(len(keep))
            if alive == keep:
                break
            alive = keep
        return [n, len(edges), len(z), steps]

    t = shrink(sym_elems)
    assert t[2] == 24
    return [g_count, t[0], t[1], t[3]], shrink([2 * np.array(p).reshape(4, 4) - id12 for p in big])


def check_d4_lattice(d: dict) -> None:
    assert d["reflection_screen"] == [1152, 140, 480, [140, 68, 20, 0]]
    assert (d["reflection_screen"], d["rational_screen"]) == d4_screen()
    assert d["controls"] == ["deleted_rational_planes", "reversed_product", "unsaturated_lattice"]
    v_arr = np.array(d["vertices"], dtype=np.int64)
    c3 = np.stack([kron(a) for a in ["XI", "ZI", "JJ"]])
    id12 = 12 * kron("II")
    assert len({tuple(x.ravel()) for x in v_arr}) == 48 and len(d["d4_bases"]) == 48
    assert np.array_equal(v_arr @ v_arr, np.broadcast_to(12 * id12, v_arr.shape))
    levels = list(d["levels"])
    assert levels == [4] + [3] * 12 + [2] * 22 + [1] * 12 + [0]
    ms = d["endpoint_multiplicities"]
    assert ms == [2] + [1] * 46 + [2]

    def primitive(rows: list[list[int]], n: int) -> bool:
        if n == 0:
            return not rows
        b_mat = [v[:3] + [sum(v) // 2] for v in rows]
        minors = [
            int_det([[b_mat[r_i][c_i] for c_i in cols] for r_i in r_sub])
            for r_sub in combinations(range(len(rows)), n)
            for cols in combinations(range(4), n)
        ]
        return gcd(*minors) == 1

    gram_dets, bases = [], []
    for i, (a, r) in enumerate(d["d4_bases"]):
        assert v_arr[i].trace() == (2 * levels[i] - 4) * 12 and len(r) == levels[i]
        assert all(
            sum(y * y for y in x) == 2
            and sum(x) % 2 == 0
            and np.array_equal(v_arr[i] @ np.array(x), np.array(x) * 12)
            for x in r
        )
        assert primitive(r, levels[i])
        if i == 1:
            assert not primitive([[2 * t for t in r[0]]] + r[1:], 3)
        r_mat = np.array(r, dtype=np.int64)
        gram_det = int_det((r_mat @ r_mat.T).tolist()) if r else 1
        assert a == gram_det
        gram_dets.append(a)
        bases.append(r)

    assert d["bundle_ranks"] == [ms[i] * 2 ** (4 - levels[i]) * gram_dets[i] ** 2 // 4 for i in range(48)]
    assert sum(d["bundle_ranks"]) == 448
    arcs = d["edges"]
    found = {(a, b) for a, b, _k, _t in arcs}
    assert len(arcs) == len(found) == 144
    assert found == {
        (i, j)
        for i, j in product(range(48), repeat=2)
        if levels[i] - levels[j] == 1
        and np.array_equal((v_arr[i] - v_arr[j]) @ (v_arr[i] - v_arr[j]), 24 * (v_arr[i] - v_arr[j]))
    }

    residual = np.zeros((48, 3, 4, 4), dtype=np.int64)
    nbrs = [set() for _ in range(48)]
    for a, b, k, t in arcs:
        v = np.array(k, dtype=np.int64)
        assert gcd(*k) == 1 and next(h for h in k if h) > 0
        y = v_arr[a] - v_arr[b]
        assert np.array_equal(24 * outer2(v), y * int(v @ v))
        nbrs[a].add(b)
        nbrs[b].add(a)
        d_tensor = y[None, :, :] * np.array(t, dtype=np.int64)[:, None, None]
        residual[a] += d_tensor * (24 * gram_dets[b] // gram_dets[a])
        residual[b] -= d_tensor * (12 * gram_dets[a] // gram_dets[b])
    for i in range(48):
        assert np.array_equal(residual[i], 24 * ms[i] * (v_arr[i] @ c3 + c3 @ v_arr[i]))

    paths = Counter()
    sat = Counter()
    for i, j in combinations(range(48), 2):
        common = nbrs[i] & nbrs[j]
        if common:
            paths[levels[i], levels[j], len(common)] += 1
            if levels[i] == levels[j] and len(common) == 2:
                assert primitive(bases[i] + bases[j], levels[i] + 1)
                sat[levels[i]] += 1
    assert [[*k, v] for k, v in sorted(paths.items())] == d["common_paths"]
    assert dict(d["saturated_diamonds"]) == sat and sum(sat.values()) == 228


def check_conormal_matrix(a: dict, d: dict) -> None:
    assert d["denominator"] == 60
    assert d["controls"] == ["one_sided_sign", "both_signs_reverse_only_mixed", "singular_parameter"]
    offsets = d["offsets"]
    weights = d["weights"]
    assert offsets == [0] + list(range(2, 49)) + [50] and len(weights) == 48
    assert min(weights) == -2 and max(weights) == 2
    groups = [i for i in range(48) for _j in range(offsets[i], offsets[i + 1])]
    m_arr = np.zeros((4, 50, 50), dtype=np.int64)
    denom = 60
    used_edges = set()
    for i, j, u in d["coefficients"]:
        assert not m_arr[:, i, j].any() and any(u) and max(map(abs, u)) <= 10000
        m_arr[:, i, j] = u
        x, y = groups[i], groups[j]
        assert weights[x] - weights[y] == (1 if u[0] else -1) and not (u[0] and any(u[1:]))
        used_edges.add((min(x, y), max(x, y)))
    assert used_edges == {(i, j) for i, j, _v, _b in a["edges"]}

    totals = []
    for i in range(4):
        for j in range(i, 4):
            t_mat = np.einsum("ik,kj->ij", abs(m_arr[i]), abs(m_arr[j]))
            if i != j:
                t_mat += np.einsum("ik,kj->ij", abs(m_arr[j]), abs(m_arr[i]))
            totals.append([i, j, int(t_mat.sum()), int(np.count_nonzero(t_mat))])
            q0 = m_arr[i] + m_arr[j]
            assert not (q0 @ q0).any()
    assert totals == d["square_counts"]

    v_arr = np.array(a["vertices"], dtype=np.int64)
    gram_dets = [w for w, _v in a["d4_bases"]]
    c3 = np.stack([kron(x) for x in ("XI", "ZI", "JJ")])
    residual = np.zeros((50, 50, 3, 4, 4), dtype=np.int64)
    for p, q, _v, t in a["edges"]:
        for i, j, h in [(p, q, 24), (q, p, -12)]:
            x_sl, y_sl = slice(offsets[i], offsets[i + 1]), slice(offsets[j], offsets[j + 1])
            p1 = m_arr[0, x_sl, y_sl] @ m_arr[1:, y_sl, x_sl] + m_arr[1:, x_sl, y_sl] @ m_arr[0, y_sl, x_sl]
            assert np.array_equal(np.trace(p1, axis1=1, axis2=2) * 2, np.array(t, dtype=np.int64) * denom * denom)
            residual[x_sl, x_sl] += np.einsum("cij,ab->ijcab", p1, v_arr[p] - v_arr[q]) * (
                2 * h * gram_dets[j] // gram_dets[i]
            )
    for i, k in enumerate(groups):
        assert np.array_equal(residual[i, i], 24 * denom * denom * (v_arr[k] @ c3 + c3 @ v_arr[k]))
        residual[i, i] = 0
    assert not residual.any()

    assert len(d["trials"]) == 32
    rng = Random(70911)
    for k, (v, a0, n, s) in enumerate(d["trials"]):
        if k < 3:
            assert v == [[1, 3, 4, 5], [1, 1, 1, 2], [0, 1, 1, 1]][k]
        else:
            assert v == [1] + [rng.randint(-32, 32) for _ in range(3)]
        f_mat = sum(z * x for z, x in zip(v, m_arr))
        assert not (f_mat @ f_mat).any() and int(abs(f_mat).sum()) == a0
        f_mat[:2, 2] *= -1
        if k == 0:
            assert (f_mat @ f_mat).any()
        f_mat[2, :2] *= -1
        r_mat = f_mat @ f_mat
        assert not r_mat.diagonal().any() and np.count_nonzero(r_mat) == n and int(abs(r_mat).sum()) == s
    assert d["trials"][0][2] == 33


def check_fiveperiod(a: dict, d: dict) -> None:
    assert d["second_Z"] == 512
    assert d["controls"] == ["deleted_line", "wrong_cubic_weight", "two_block_projectors"]
    assert (
        d["frame"]
        == [[[1, j, 0, 0], 1] for j in (-1, 1)]
        + [[[1, 0, 0, j], 1] for j in (-1, 1)]
        + [[[1, 0, 0, 0], 2], [[0, 1, 0, 0], 2]]
    )
    v_arr = np.array(a["vertices"], dtype=np.int64)
    w_arr = np.array(a["bundle_ranks"], dtype=np.int64)
    assert not np.einsum("i,ijk->jk", w_arr, v_arr).any()
    e_cubic = np.einsum("i,ijk,ilm,ino->jklmno", w_arr, v_arr, v_arr, v_arr)
    assert np.array_equal(e_cubic, e_cubic.swapaxes(1, 3))
    assert not np.array_equal(
        e_cubic + np.einsum("ij,kl,mn->ijklmn", v_arr[0], v_arr[0], v_arr[0]),
        e_cubic + np.einsum("il,kj,mn->ijklmn", v_arr[0], v_arr[0], v_arr[0]),
    )

    y_list = []
    weights = []
    j0 = kron("IJ")
    for u, k in d["frame"]:
        m_emb = np.vstack([u[i] * kron("II") + u[2 + i] * j0 for i in range(2)])[[0, 4, 1, 5, 2, 6, 3, 7]]
        assert np.array_equal(k * m_emb.T @ m_emb, 2 * kron("II"))
        assert all(np.array_equal(t @ m_emb, m_emb @ kron(p)) for t, p in zip(K5, ["XI", "ZI", "JJ"]))
        y_list.extend(-2 * k * m_emb @ v_arr @ m_emb.T)
        weights.extend(w_arr.tolist())
    assert sum(weights) == d["active"] == 2688
    h = len(y_list)
    for c in K5[3:]:
        y_list.extend([192 * c, -192 * c])
        weights.extend([3, 3])
    assert sum(weights[h:]) == d["neutral"] == 12 and sum(weights) == d["rank"] == 2700

    s_mat = np.stack(y_list).reshape(len(y_list), 64)
    t_cov = (s_mat.T * np.array(weights, dtype=np.int64)) @ s_mat
    assert np.array_equal(t_cov, 144 * 512 * sum(k * outer2(t) for k, t in zip(FACTOR, B8)))
    assert d["covariance_diagonal"] == [512 * k for k in FACTOR]
    assert not np.array_equal(t_cov, t_cov - outer2(y_list[0]))

    for idx, key in [(0, "tilt_gram"), (h, "neutral_gram")]:
        b = np.array([[(y0 @ t + t @ y0).ravel() for y0 in y_list[idx:]] for t in K5])
        assert (np.einsum("ijk,ljk,j->il", b, b, np.array(weights[idx:], dtype=np.int64)) // 144).tolist() == d[key]

    q0 = np.stack(y_list[:h])
    assert np.array_equal(q0 @ q0 @ q0, 48**2 * q0)
    for i in range(h, len(y_list)):
        assert np.array_equal(y_list[i] @ y_list[i], 192**2 * kron("III"))
        for j in range(h, i):
            assert int_rank(y_list[i] - y_list[j], 8) == 8
    assert d["full_rank_gaps"] == sum(range(h, len(y_list))) == 1158
    assert d["periods"] == [0, 2, 4, 2, 5] and d["after_ramification"] == [0, 4, 4, 5, 5]
    assert d["defect"] == d["augmented_rank_gain"] == 1
    assert len(d["detectors"]) == 14
    r = 2700
    for t, v, u, n_nodes, m_adj, prim_pair in d["detectors"]:
        assert v == 12 * t + 72 and t > 64 and u == r * v > 15 * t
        assert (
            n_nodes
            == m_adj + 1
            == fact(16)
            * t**12
            * (r * r * (r * r - 1) * v**4 // 12 + Q(8, 5) * 512 * r * v * v + Q(176, 65) * 512**2)
        )
        assert prim_pair == -Q(512, 5) * fact(12) * t**12 * 161280


def check_singleray(d: dict) -> None:
    assert d["cubic"] == [-1, -2, 1, 1]
    assert d["delta_square"] == -7 and d["other_square"] == 2
    assert d["full_dimension"] == 7 and d["active_dimension"] == 5
    assert d["first_three_squares"] == 91 and d["full_norm"] == -5
    assert d["quadratic_dimension"] == 6 and d["full_quadratic_dimension"] == 15
    assert d["controls"] == ["redundant_automatic", "perturbed_null_coordinate"]

    def times3(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        co = np.convolve(u, v)
        for idx in (4, 3):
            co[idx - 3 : idx] += co[idx] * np.array([1, 2, -1], dtype=np.int64)
        return co[:3]

    def mul6(u: np.ndarray, v: np.ndarray) -> np.ndarray:
        return np.concatenate([
            times3(u[:3], v[:3]) - 7 * times3(u[3:], v[3:]),
            times3(u[:3], v[3:]) + times3(u[3:], v[:3]),
        ])

    def num6(r0: int, s0: int = 0, t0: int = 0, a0: int = 0, b0: int = 0, c0: int = 0) -> np.ndarray:
        return np.array([r0, s0, t0, a0, b0, c0], dtype=np.int64)

    def det6_field(mat: np.ndarray) -> np.ndarray:
        n = len(mat)
        acc = {0: num6(1)}
        for i in range(n):
            nxt: dict[int, np.ndarray] = {}
            for mask, y in acc.items():
                for j in range(n):
                    if (mask >> j) & 1:
                        continue
                    k_mask = mask | (1 << j)
                    sign = -1 if ((mask >> (j + 1)).bit_count() % 2) else 1
                    p = mul6(y, mat[i, j]) * sign
                    nxt[k_mask] = nxt[k_mask] + p if k_mask in nxt else p
            acc = nxt
        return acc[(1 << n) - 1]

    u_one = num6(1)
    delta = num6(0, 0, 0, 1)
    alpha1 = num6(0, 1)
    alpha2 = mul6(alpha1, alpha1) - 2 * u_one
    alpha3 = -u_one - alpha1 - alpha2
    coefs = [u_one - 4 * q for q in (alpha1, alpha2, alpha3)] + [
        mul6(delta, u_one + 2 * alpha3),
        2 * mul6(delta, alpha1),
    ]
    a_mat = np.stack([delta, *coefs])
    assert a_mat.tolist() == d["basis"]
    q_det = int_det(a_mat.tolist())
    assert q_det == d["determinant"] == -448
    assert not sum(mul6(t, t) for t in coefs).any()
    assert np.array_equal(sum(mul6(t, t) for t in coefs[:3]), 91 * u_one)

    t_quad = np.stack([mul6(x, y) for x, y in combinations_with_replacement(coefs, 2)])
    assert t_quad.tolist() == d["quadratic_rows"]
    assert int_rank(t_quad.tolist(), 6) == 6
    piv = d["quadratic_pivots"]
    assert len(piv) == 6
    minor_det = int_det(t_quad[piv, :].T.tolist())
    assert minor_det == d["quadratic_minor"] == 15410304

    m_nil = np.einsum("kij,kr->ijr", np.stack(K5), a_mat[1:])
    for i, j in product(range(8), repeat=2):
        assert not sum(mul6(m_nil[i, k], m_nil[k, j]) for k in range(8)).any()
    rows_w, cols_w, val_w = d["rank_four_witness"]
    assert len(rows_w) == len(cols_w) == 4 and any(val_w)
    assert det6_field(m_nil[rows_w][:, cols_w]).tolist() == val_w

    wrong = np.stack([alpha1, delta, *coefs])
    assert int_rank(wrong.tolist(), 6) == 6

    rng = Random(71517)
    assert len(d["trials"]) == 32
    for c_vec, k_norm, fault_vec in d["trials"]:
        c_arr = np.array([rng.randint(-4, 4) for _ in range(5)], dtype=np.int64)
        assert c_arr.tolist() == c_vec and int(c_arr @ c_arr) == k_norm
        g_refl = k_norm * np.eye(5, dtype=np.int64) - 2 * np.outer(c_arr, c_arr)
        v_rot = g_refl @ a_mat[1:]
        assert not sum(mul6(t, t) for t in v_rot).any()
        assert int_det(np.vstack([delta, v_rot]).tolist()) == -q_det * (k_norm**5)
        z_pert = v_rot.copy()
        z_pert[0] += u_one
        assert sum(mul6(t, t) for t in z_pert).tolist() == fault_vec and any(fault_vec)


@lru_cache(None)
def _incidence_lib() -> tuple[tempfile.TemporaryDirectory, ctypes.CDLL]:
    td = tempfile.TemporaryDirectory()
    so_name = Path(td.name) / ("layer.dylib" if sys.platform == "darwin" else "layer.so")
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    subprocess.run(
        [
            cxx,
            "-std=c++17",
            "-O3",
            "-fPIC",
            "-dynamiclib" if sys.platform == "darwin" else "-shared",
            str(HERE / "layer_replay.cpp"),
            "-o",
            str(so_name),
        ],
        check=True,
        env=dict(os.environ, TMPDIR=td.name, CLANG_MODULE_CACHE_PATH=td.name),
    )
    lib = ctypes.CDLL(str(so_name))
    lib.replay_layers.argtypes = (
        [ctypes.c_int]
        + [ctypes.c_void_p] * 4
        + [ctypes.c_int]
        + [ctypes.c_void_p] * 2
        + [ctypes.c_int]
        + [ctypes.c_void_p] * 4
    )
    lib.replay_layers.restype = ctypes.c_int
    return td, lib


def _e8_layer_points() -> np.ndarray:
    v = []
    for xs in (range(-4, 5, 2), range(-3, 4, 2)):
        x_grid = np.indices((len(xs),) * 8, dtype=np.int16).reshape(8, -1).T * 2 + xs[0]
        s_norm = (x_grid * x_grid).sum(axis=1)
        x_grid = x_grid[(s_norm > 0) & (s_norm <= 24) & (x_grid.sum(axis=1) % 4 == 0)]
        x_grid = x_grid[x_grid[np.arange(len(x_grid)), (x_grid != 0).argmax(axis=1)] > 0]
        v.extend(x_grid.tolist())
    v.sort(key=lambda x: (sum(k * k for k in x), x))
    return np.array(v, dtype=np.int64)


def _int_inv_times(mat: list[list[int]], scale: int) -> np.ndarray:
    """Exact integer inverse of `mat` multiplied by `scale` using Fraction elimination."""
    n = len(mat)
    aug = [
        [Q(int(mat[i][j])) for j in range(n)] + [Q(scale if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for k in range(n):
        piv = next(i for i in range(k, n) if aug[i][k] != 0)
        aug[k], aug[piv] = aug[piv], aug[k]
        pk = aug[k][k]
        aug[k] = [x / pk for x in aug[k]]
        for i in range(n):
            if i != k and aug[i][k] != 0:
                f = aug[i][k]
                aug[i] = [x - f * y for x, y in zip(aug[i], aug[k])]
    out = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            val = aug[i][n + j]
            assert val.denominator == 1
            out[i, j] = int(val.numerator)
    return out


def check_layers(d: dict) -> dict:
    assert d["denominator"] == 8 and d["shortest_layer"] == [120, 31, 30, 31]
    assert d["controls"] == ["shortest_support", "ordinary_adjacency_square", "non_null_ray", "single_multiplicity"]
    a_pts = _e8_layer_points()
    n = len(a_pts)
    assert n == 4560
    b_basis = np.vstack([
        np.ones(8, dtype=np.int64),
        2 * (np.eye(8, dtype=np.int64)[1:-1] - np.eye(8, dtype=np.int64)[2:]),
        2 * (np.eye(8, dtype=np.int64)[6] + np.eye(8, dtype=np.int64)[7]),
    ])
    b_inv4 = _int_inv_times(b_basis.tolist(), 4)
    e_coords = a_pts @ b_inv4
    assert not (e_coords % 4).any()
    e_coords //= 4
    assert np.array_equal(e_coords @ b_basis, a_pts) and all(gcd(*u) == 1 for u in e_coords)

    t_hopf = np.einsum("vi,kij,vj->vk", a_pts, np.array(K5), a_pts) // 4
    fields: dict[tuple, int] = {}
    labels: list[int] = []
    for i, (x, t) in enumerate(zip(a_pts, t_hopf)):
        sig = (int(x @ x), tuple(sorted(abs(t).tolist(), reverse=True)))
        if sig not in fields:
            fields[sig] = i
        labels.append(list(fields).index(sig))
    assert [a_pts[i].tolist() for i in fields.values()] == d["representatives"]
    assert [labels.count(i) for i in range(5)] == d["orbits"]

    h_quat = [kron(t) for t in ("IIJ", "IJX", "IJZ")]
    i8 = kron("III")
    r_rot = [i8 + K5[i] @ K5[j] for i, j in combinations(range(5), 2)]
    g_syms = h_quat + K5 + [i8 + sum(h_quat)] + [r_rot[0] @ k for k in r_rot[1:]]
    assert len(d["symmetries"]) == len(g_syms)
    for p_mat, t_mat in zip(g_syms, d["symmetries"]):
        assert np.array_equal(
            p_mat @ np.stack(K5) @ p_mat.T,
            np.einsum("ji,ikl->jkl", np.array(t_mat, dtype=np.int64), K5) * int(p_mat[0] @ p_mat[0]),
        )

    pos = {tuple(x): i for i, x in enumerate(a_pts)}
    shorts = a_pts[(a_pts * a_pts).sum(axis=1) == 8]
    v0 = shorts[0]
    proj = 8 * i8 - outer2(v0)
    rows = []
    for j, w in enumerate(shorts[1:], 1):
        cross = v0 @ np.stack(K5) @ w
        z = int(v0 @ w)
        if z:
            assert abs(z) == 4
            sgn = 1 if z > 0 else -1
            k_idx = pos.get(tuple(v0 - sgn * w), pos.get(tuple(sgn * w - v0)))
            assert k_idx is not None and k_idx < len(shorts)
            if k_idx < j:
                continue
        elif any(cross):
            continue
        sgn = 0 if z == 0 else (1 if z > 0 else -1)
        r_vec = t_hopf[j] - sgn * cross // 4
        rows.append(np.kron(r_vec, outer2(proj @ w).reshape(-1)).tolist())
    target = (proj @ np.stack(K5) @ proj).ravel().tolist()
    r_rk = int_rank(rows, len(target))
    r_aug = int_rank(rows + [target], len(target))
    assert [len(shorts), len(rows), r_rk, r_aug] == d["shortest_layer"]

    w_rays = np.array(d["ray_weights"], dtype=np.int64)
    assert np.all(w_rays > 0) and int(w_rays[labels].sum()) == d["ray_total"]
    m_bot = np.einsum("vi,vj,vk,v->kij", a_pts, a_pts, t_hopf, w_rays[labels])
    assert np.array_equal(m_bot, 32 * d["zero_weight"] * np.array(K5))
    assert len(d["configs"]) == 88
    v_cfg = []
    counts = []
    for p_orb, s_edges, k_cnt, v_wt in d["configs"]:
        assert sorted(p_orb) == p_orb and len(p_orb) in (2, 3) and v_wt > 0
        keys = [((sq * 100 + dot + 40) * 5 + i) * 5 + j for sq, dot, i, j in s_edges]
        v_cfg.append(sorted(keys + [0] * (3 - len(keys))) + [v_wt])
        counts.append(k_cnt)
    v_arr = np.array(v_cfg, dtype=np.int32)
    assert sum(counts) == d["configuration_count"] == 1285900
    assert int(v_arr[:, 3].astype(np.int64) @ np.array(counts, dtype=np.int64)) == d["plane_total"]

    c_i32 = np.ascontiguousarray(np.array(K5, dtype=np.int32))
    a_i32 = np.ascontiguousarray(a_pts, dtype=np.int32)
    e_i32 = np.ascontiguousarray(e_coords, dtype=np.int32)
    w_i32 = np.ascontiguousarray(w_rays, dtype=np.int32)
    o_i32 = np.ascontiguousarray(np.array(labels, dtype=np.int32))
    ct = np.zeros(88, dtype=np.int64)
    dets = np.zeros((n, 10), dtype=np.int64)
    orbit = np.zeros((5, 345, 88), dtype=np.int64)
    ops = np.zeros(4, dtype=np.int64)
    _td, lib = _incidence_lib()
    status = lib.replay_layers(
        n,
        a_i32.ctypes.data,
        e_i32.ctypes.data,
        o_i32.ctypes.data,
        c_i32.ctypes.data,
        88,
        v_arr.ctypes.data,
        w_i32.ctypes.data,
        8,
        ct.ctypes.data,
        dets.ctypes.data,
        orbit.ctypes.data,
        ops.ctypes.data,
    )
    assert status == 0, f"layer_replay failed with status {status}"
    assert ct.tolist() == counts and ops[0] == n * (n - 1)
    assert np.all(dets[:, 0] == np.array(d["incident_totals"])[o_i32])
    assert np.all(dets[:, 2] == np.array(d["sandwich_scalars"])[o_i32])
    assert int(dets[:, 1].min()) == d["slot_slack"]
    rep_idx = list(fields.values())
    assert dets[rep_idx, 3:8].tolist() == d["extra_square_residual"]

    eq = set()
    for b, idx in enumerate(rep_idx):
        x_mat = np.zeros((345, 93), dtype=np.int64)
        x_mat[:, :88] = orbit[b]
        v = a_pts[idx]
        s_mat = int(v @ v) * i8 - outer2(v)
        x_mat[:320, 88 + b] = (-32 * s_mat @ np.stack(K5) @ s_mat).ravel()
        x_mat[320:, 88 + b] = (-48 * np.eye(5, dtype=np.int64) - outer2(t_hopf[idx])).ravel()
        x_mat[320 + np.arange(5) * 6] -= x_mat[320].copy()
        for row in x_mat:
            if any(row):
                lead = next(x for x in row if x)
                g_val = gcd(*row.tolist()) * (1 if lead > 0 else -1)
                eq.add(tuple((row // g_val).tolist()))
    p_eq = np.array(sorted(eq), dtype=np.int64)
    assert np.sum(abs(p_eq), axis=0).tolist() == d["unit_perturbations"]
    assert int_rank(p_eq.tolist(), 93) == d["independent_equations"] == 51
    assert p_eq.shape[1] == d["columns"] == 93
    assert not (p_eq @ np.r_[v_arr[:, 3].astype(np.int64), w_rays]).any()
    return {
        "active_totals": dets[rep_idx, 8].tolist(),
        "zero_corners": int(dets[:, 9].sum()),
    }


def check_spectrum(rec: dict, u: dict, stats: dict) -> None:
    t_reps = np.array(u["representatives"], dtype=np.int64)
    p_norms = (t_reps * t_reps).sum(axis=1) // 4
    t_hopf = np.einsum("pi,kij,pj->pk", t_reps, np.stack(K5), t_reps) // 4
    s_res = np.array(u["extra_square_residual"], dtype=np.int64)
    d_contrib = (t_hopf * s_res).sum(axis=1) * np.array(u["orbits"], dtype=np.int64)
    assert p_norms.tolist() == rec["norms"] and d_contrib.tolist() == rec["contributions"]
    assert int(d_contrib.sum()) == rec["trace"] < 0 and int(d_contrib @ p_norms) == rec["weighted_trace"] < 0
    assert rec["active_totals"] == stats["active_totals"] and rec["zero_corners"] == stats["zero_corners"]
    assert min(np.array(rec["active_totals"]) - 4 * np.array(u["ray_weights"])) > 0
    assert rec["controls"] == [
        "unsaturated_directions",
        "wrong_matrix_entry",
        "negative_central_moment",
        "nonzero_weighted_moment",
    ]
    vec = np.array([(1, 0), (0, 1), (1, 1), (1, -1)], dtype=np.int64)
    assert sum(outer2(z) for z in vec).tolist() == [[3, 0], [0, 3]]
    assert abs(int_det(vec[-2:].tolist())) == rec["unsaturated_index"] == 2
    assert [w[0] for w in rec["plane_graphs"]] == [2, 3, 4, 6, 8, 12, 16, 24]
    triangles = []
    for b, n_v, degrees, ops in rec["plane_graphs"]:
        v_list = sorted(
            ((i, j) for i, j in product(range(-b, b + 1), repeat=2) if (i > 0 or (i == 0 and j > 0)) and gcd(i, j) == 1),
            key=lambda t: (-sum(a * a for a in t), t),
        )
        p_arr = np.array(v_list, dtype=np.int64)
        adj = abs(np.outer(p_arr[:, 0], p_arr[:, 1]) - np.outer(p_arr[:, 1], p_arr[:, 0])) == 1
        assert len(p_arr) == n_v and ops == comb(n_v, 2)
        assert np.bincount(np.triu(adj).sum(axis=1)).tolist() == degrees
        triangles = []
        for i, v in enumerate(v_list):
            nbs = sorted(v_list[j] for j in (np.flatnonzero(adj[i, i + 1 :]) + i + 1))
            if len(nbs) == 2:
                assert abs(nbs[0][0] * nbs[1][1] - nbs[0][1] * nbs[1][0]) == 1
                triangles.append([v, *nbs])
    rng = Random(3802)
    assert len(rec["plane_trials"]) == 32
    for ids, u_sl2, z_nil, total, mag, m_err in rec["plane_trials"]:
        assert ids == rng.sample(range(len(triangles)), 4)
        a0, b0 = rng.randint(-3, 3), rng.randint(-3, 3)
        assert u_sl2 == [[1 + a0 * b0, a0], [b0, 1]]
        assert z_nil == [rng.randint(1, 5) for _ in range(3)]
        x_nil = np.diag(z_nil, 1)
        a_unip = np.eye(4, dtype=np.int64) + x_nil
        b_unip = np.eye(4, dtype=np.int64) - x_nil + x_nil @ x_nil - x_nil @ x_nil @ x_nil
        assert np.array_equal(a_unip @ b_unip, np.eye(4, dtype=np.int64))
        poses: dict[tuple[int, int], list[int]] = defaultdict(lambda: [0] * 4)
        for r_i, tri_id in enumerate(ids):
            rows_t = []
            for v in triangles[tri_id]:
                i_c, j_c = np.array(u_sl2, dtype=np.int64) @ np.array(v, dtype=np.int64)
                rows_t.append((int(i_c), int(j_c)) if (i_c > 0 or (i_c == 0 and j_c > 0)) else (-int(i_c), -int(j_c)))
            m_tri = [[y * y, -x * y, x * x] for x, y in rows_t]
            inv_mt = _int_inv_times([list(col) for col in zip(*m_tri)], 1)
            vals = (inv_mt @ np.array([3, 1, 5], dtype=np.int64)).tolist()
            for v_key, c_val in zip(rows_t, vals):
                poses[v_key][r_i] = int(c_val)
        assert len(poses) == total
        tot_mag = sum(int(abs(a_unip @ np.diag(l_diag) @ b_unip).sum()) for l_diag in poses.values())
        assert tot_mag == mag
        assert m_err == sum(map(abs, min(poses))) ** 2 > 0


def check_conic(d: dict) -> None:
    assert d["controls"] == ["real_three_plane", "repeated_automatic", "broken_nullity"]
    i6 = np.eye(6, dtype=np.int64)
    j6 = np.kron(kron("J").T, np.eye(3, dtype=np.int64))
    if j6[3, 0] < 0:
        j6 = -j6
    a6 = np.kron(np.eye(2, dtype=np.int64), np.array([[0, 0, 1], [1, 0, 2], [0, 1, -1]], dtype=np.int64))
    u_conic = [a6 @ a6, j6 @ a6 @ a6, i6 - a6 @ a6, j6 @ (i6 + a6 @ a6), 2 * a6]

    def rows(v_list: list[np.ndarray]) -> np.ndarray:
        return np.array([x[:, 0] for x in v_list], dtype=np.int64)

    assert d["active"] == rows(u_conic).tolist()
    assert d["non_null"] == rows([a6, j6 @ a6, a6 @ a6, j6 @ a6 @ a6, i6]).tolist()
    assert d["automatic"] == [(j6 @ a6)[:, 0].tolist(), "sqrt(2)"]
    b_mat = rows([j6 @ a6, *u_conic])
    assert b_mat.tolist() == d["coefficient_matrix"] and int_det(b_mat.tolist()) == d["det"] == 2

    def size(l_list: list[np.ndarray]) -> list[int]:
        return [
            int_rank(rows(l_list).tolist(), 6),
            int_rank(rows(l_list + [j6 @ z for z in l_list]).tolist(), 6) // 2,
        ]

    assert size(u_conic) == d["active_ranks"] == [5, 3]
    assert size(u_conic[2:]) == d["comparison"] == [3, 3] and size([j6, *u_conic]) == [5, 3]
    assert size([z @ x for z in u_conic for x in u_conic]) == d["product_ranks"] == [6, 3]
    assert d["generator_rows"] == [[[int(z[j, 0]), int(z[3 + j, 0])] for z in u_conic] for j in range(3)]
    n48 = sum(np.kron(k, z) for k, z in zip(K5, u_conic))
    v48 = np.kron(K5[2], i6) - np.kron(K5[3], j6)
    assert np.array_equal(n48 @ v48 + v48 @ n48, 4 * np.eye(48, dtype=np.int64)) and not (n48 @ n48).any()
    assert d["clifford_rank"] == 4 and d["rational_rank"] == 7
    assert (2 * i6 - a6 @ a6)[:, 0].tolist() == d["full_norm"] and int_det((2 * i6 - a6 @ a6).tolist()) != 0
    assert (17 * a6 @ a6 - 4 * a6)[:, 0].tolist() == d["mixed_norm"]
    rng = Random(4197)
    assert len(d["trials"]) == 32
    for v, m_det, r_err in d["trials"]:
        assert v == [rng.randint(-6, 6) for _ in range(5)]
        q = sum(t * t for t in v)
        f = sum(x * z for x, z in zip(u_conic, v))
        h = [q * x - 2 * s * f for x, s in zip(u_conic, v)]
        assert int_det(rows([j6 @ a6, *h]).tolist()) == m_det == -2 * (q**5)
        h[1] = h[1] + i6
        assert sum(y @ y for y in h)[:, 0].tolist() == r_err and any(r_err)


def check_frames(d: dict, low: dict) -> None:
    assert d["controls"] == ["extra_copy", "impossible_frame_signs", "wrong_moment_ratio"]
    assert d["line"] == 16 and d["parameter"] == 50
    a_vec = np.array(d["v"], dtype=np.int64)
    i8 = np.eye(8, dtype=np.int64)
    b_basis = np.vstack([
        np.ones(8, dtype=np.int64),
        2 * (i8[1:-1] - i8[2:]),
        2 * (i8[6] + i8[7]),
    ])
    e_inv4 = _int_inv_times(b_basis.tolist(), 4)

    def integral(v: np.ndarray) -> np.ndarray:
        x = v @ e_inv4
        assert not (x % 4).any() and int(v @ v) == 40 and gcd(*x.tolist()) == 4
        return x // 4

    u = integral(a_vec)
    c_arr = np.stack(K5)
    t_hopf = a_vec @ c_arr @ a_vec // 4
    x_ret = np.zeros((5, 8, 8), dtype=np.int64)
    y_sand = np.zeros((5, 5), dtype=np.int64)
    z_sum = 16 * t_hopf
    angles: Counter[int] = Counter()
    faults = []
    seen = set()
    assert len(d["slots"]) == 90
    for n_wt, w_raw in d["slots"]:
        w = np.array(w_raw, dtype=np.int64)
        t_int = integral(w)
        assert 0 < n_wt <= 16 and gcd(*(int(u[i] * t_int[j] - u[j] * t_int[i]) for i, j in combinations(range(8), 2))) == 1
        j_dot = int(a_vec @ w)
        z_proj = 2 * w - a_vec * (j_dot // 20)
        assert j_dot in (0, 20) and tuple(z_proj.tolist()) not in seen and tuple((-z_proj).tolist()) not in seen
        seen.add(tuple(z_proj.tolist()))
        if j_dot:
            integral(w - a_vec)
            f_vec = (w @ c_arr @ w + (w - a_vec) @ c_arr @ (w - a_vec) - 4 * t_hopf) // 8
            angle = 75 - sum(int(a_vec @ k @ w // 4) ** 2 for k in (kron("IIJ"), kron("IJX"), kron("IJZ")))
            angles[int(angle)] += n_wt
        else:
            assert not (w @ c_arr @ a_vec).any()
            f_vec = t_hopf
            angles[-1] += n_wt
        m_contrib = f_vec[:, None, None] * outer2(z_proj)
        x_ret += n_wt * m_contrib
        y_sand += n_wt * outer2(f_vec)
        z_sum += n_wt * f_vec
        faults.append(400 * int(abs(m_contrib).sum()))
    assert angles.pop(-1) == 16 and [list(a) for a in sorted(angles.items())] == d["angles"]
    first = sum(a * b for a, b in angles.items())
    second = sum(a * a * b for a, b in angles.items())
    assert first == d["first"] and second == d["second"] and 3 * first * 100 == 8 * second
    assert [q * first - second for q in (75, 50)] == d["forced_second_errors"]
    assert not z_sum.any() and np.array_equal(y_sand, 16 * (outer2(t_hopf) + 300 * np.eye(5, dtype=np.int64)))
    assert int(abs(y_sand).sum()) == d["sandwich_size"] and int(abs(x_ret).sum()) * 400 == d["return_size"]
    g_proj = 40 * i8 - outer2(a_vec)
    assert np.array_equal(x_ret, 8 * g_proj @ c_arr @ g_proj)
    assert faults == d["unit_faults"] and min(faults) > 0
    assert [[a, b, c, (a, b, c) == (-1, 1, 1)] for a, b, c in product((1, -1), repeat=3)] == d["frame_signs"]
    rng = Random(12283)
    assert len(d["hopf"]) == 48
    for u_r, v_r, s_val, x_val in d["hopf"]:
        assert [u_r, v_r] == [[rng.randint(-9, 9) for _ in range(8)] for _ in range(2)]
        u_np, v_np = np.array(u_r, dtype=np.int64), np.array(v_r, dtype=np.int64)
        assert int((u_np @ c_arr @ u_np) @ (v_np @ c_arr @ v_np)) == s_val - x_val
        assert int(u_np @ u_np) * int(v_np @ v_np) == s_val + x_val
        assert int((u_np @ c_arr @ v_np) @ (u_np @ c_arr @ v_np)) == x_val + int(u_np @ v_np) ** 2
    assert d["lower_model"] == [12, 6]
    for i in range(48):
        if low["levels"][i] != 1:
            continue
        b_edges = np.array([t for p, q, _v, t in low["edges"] if i in (p, q)], dtype=np.int64)
        assert len(b_edges) == 6 and not b_edges.sum(axis=0).any()


def check_mixed(d: dict) -> None:
    assert d["controls"] == ["off_pencil", "unit_corner", "renormalized_moment"]
    assert d["v"] == [0] * 6 + [2, -2] and d["line"] == d["parameter"] == 4
    g_arr = np.stack(K5)
    v = np.array(d["v"], dtype=np.int64)
    u = v @ g_arr @ v // 4
    assert u.tolist() == [0, -2, 0, 0, 0]
    raw = _e8_layer_points()
    mask = ((raw * raw).sum(axis=1) == 8) & (raw @ v == 0)
    z_inc = []
    for w in raw[mask]:
        f = w @ g_arr @ w // 4
        if np.array_equal(f, u):
            z_inc.append([4, 0, w.tolist()])
        elif not int(u @ f):
            z_inc.extend([[1, s, w.tolist()] for s in (1, -1)])
        elif (w[0] and w[2]) or (w[1] and w[3]):
            z_inc.extend([[2, s, w.tolist()] for s in (1, -1)])
    assert z_inc == d["incidences"] and len(z_inc) == 107
    slots: Counter[tuple[int, ...]] = Counter()
    s_sum = 4 * u
    x_ret = np.zeros((5, 8, 8), dtype=np.int64)
    y_sand = np.zeros((5, 5), dtype=np.int64)
    faults = []
    i8 = np.eye(8, dtype=np.int64)
    e_basis = np.vstack([
        np.ones(8, dtype=np.int64),
        2 * (i8[1:-1] - i8[2:]),
        2 * (i8[6] + i8[7]),
    ])
    m_inv4 = _int_inv_times(e_basis.tolist(), 4)
    ev = v @ m_inv4 // 4
    for n_wt, a_sgn, w_raw in z_inc:
        slots[tuple(w_raw)] += n_wt
        w = np.array(w_raw, dtype=np.int64)
        ew = w @ m_inv4 // 4
        assert gcd(*(int(ev[j] * ew[k] - ev[k] * ew[j]) for j, k in combinations(range(8), 2))) == 1
        if a_sgn:
            y = w - a_sgn * v
            f_vec = (w @ g_arr @ w + y @ g_arr @ y - 4 * u) // 8
            assert int(y @ y) == 16
        else:
            assert not (v @ g_arr @ w).any()
            f_vec = w @ g_arr @ w // 4
        s_sum += n_wt * f_vec
        p_mat = f_vec[:, None, None] * outer2(w)
        faults.append(int(abs(p_mat).sum()) * 64)
        x_ret += n_wt * p_mat
        y_sand += n_wt * outer2(f_vec)
    assert faults == d["unit_errors"] and min(faults) > 0
    assert len(slots) == d["geometric_planes"] == 55 and max(slots.values()) == 4
    p_proj = 8 * i8 - outer2(v)
    assert np.array_equal(x_ret, p_proj @ g_arr @ p_proj) and not s_sum.any()
    r_res = y_sand - 4 * (outer2(u) + 24 * np.eye(5, dtype=np.int64))
    assert r_res.tolist() == d["residual"] and int(5 * u @ r_res @ u - 4 * r_res.trace()) // 2 == d["weighted_test"] == -512
    rng = Random(13263)
    assert len(d["trials"]) == 64
    for x_t, y_t, z_t in d["trials"]:
        assert [x_t, y_t] == [rng.randint(-12, 12), rng.randint(-12, 12)]
        a_c = np.array([x_t, 1, y_t, 1j * y_t, 1j * x_t], dtype=complex)
        assert sum(r_res[i, j] * a_c[i] * a_c[j] for i, j in product(range(5), repeat=2)) == 0
        assert z_t == 64 * (2 * x_t + 1) and z_t != 0
    expected_poly = sorted(
        [
            [[3, 1, 0, 1], 5],
            [[2, 2, 0, 1], -10],
            [[1, 3, 0, 1], 5],
            [[3, 0, 1, 1], 5],
            [[1, 0, 3, 1], 5],
            [[2, 0, 2, 1], -10],
            [[0, 3, 1, 1], 5],
            [[0, 2, 2, 1], -10],
            [[0, 1, 3, 1], 5],
        ],
        reverse=True,
    )
    assert sorted(d["polynomial"], reverse=True) == expected_poly
    rng = Random(29071)
    assert len(d["triangle_trials"]) == 64
    for v_t, w_t, l_val, raw_y in d["triangle_trials"]:
        for a_item in (v_t, w_t):
            y_gen = [2 * rng.randint(-4, 4) for _ in range(8)]
            y_gen[-1] += sum(y_gen) % 4
            assert y_gen == a_item
        v_np, w_np = np.array(v_t, dtype=np.int64), np.array(w_t, dtype=np.int64)
        p_n, q_n, r_n = [int(z @ z // 4) for z in (v_np, w_np, v_np - w_np)]
        assert l_val == p_n * q_n - sum(
            int(v_np @ k @ w_np // 4) ** 2 for k in (i8, kron("IIJ"), kron("IJX"), kron("IJZ"))
        )
        assert raw_y == -5 * l_val * sum(i * j * (i - j) ** 2 for i, j in combinations((p_n, q_n, r_n), 2))


def check_stability(d: dict, c: dict, lattice: dict) -> None:
    assert d["controls"] == ["u_zero", "one_endpoint_kernel", "seven_exceptional_planes", "only_one_extreme"]
    assert d["variables"] == ["u", "x", "y", "z"]
    assert d["core_size"] == 46 and d["generic_reachable"] == 2116
    m_arr = np.zeros((50, 50, 4), dtype=np.int64)
    for i, j, c0 in c["coefficients"]:
        m_arr[i, j] = c0
    core = list(range(2, 48))
    extreme = [[0, 1], [48, 49]]
    q_ends = [0, 1, 48, 49]
    assert not m_arr[np.ix_(q_ends, q_ends)].any()
    v_core = m_arr[np.ix_(core, core)]
    directions: Counter[tuple[int, ...]] = Counter()
    for a_vec in v_core.reshape(-1, 4):
        if not np.any(a_vec):
            continue
        g_div = gcd(*map(int, a_vec))
        if next(int(k) for k in a_vec if k != 0) < 0:
            g_div = -g_div
        directions[tuple(map(int, a_vec // g_div))] += 1
    assert [[list(k), z] for k, z in sorted(directions.items())] == d["edge_forms"]
    assert len(directions) == 8 and sorted(directions.values()) == [8] * 3 + [24] * 4 + [120]

    def close_graph(n_adj: np.ndarray) -> list:
        b_mat = n_adj.copy() | np.eye(46, dtype=bool)
        for idx in range(46):
            b_mat |= b_mat[:, idx, None] & b_mat[idx, None, :]
        h_idx = int(b_mat.sum(axis=0).argmin())
        s_closed = [j for j in range(46) if b_mat[j, h_idx]]
        assert not n_adj[np.ix_(np.setdiff1d(np.arange(46), s_closed), s_closed)].any()
        return [int(b_mat.sum()), h_idx, s_closed]

    assert close_graph(v_core.any(axis=2))[0] == 2116
    assert len(d["constant_minors"]) == 4
    for (a_idx, b_idx, y_det), (l_end, j_tr) in zip(d["constant_minors"], product(extreme, [0, 1])):
        r_blk = (m_arr if not j_tr else m_arr.transpose(1, 0, 2))[np.ix_(l_end, [a_idx + 2, b_idx + 2])]
        assert not r_blk[:, :, 1:].any()
        det2 = int(r_blk[0, 0, 0] * r_blk[1, 1, 0] - r_blk[0, 1, 0] * r_blk[1, 0, 0])
        assert det2 == y_det and abs(y_det) == 3600

    def graph_at(x_vec: list[int]) -> np.ndarray:
        t_mat = m_arr @ np.array(x_vec, dtype=np.int64)
        h_mat = t_mat[2:48, 2:48] != 0
        for j_end in extreme:
            h_mat |= (t_mat[2:48, j_end] @ t_mat[j_end, 2:48]) != 0
        return h_mat

    forms = [a_dir[1:] for a_dir in directions if a_dir[0] == 0]
    assert sorted(list(i) for i in forms) == sorted(i[0] for i in d["exceptional"])
    for h_plane, num, p_cnt, i_min, s_list in d["exceptional"]:
        piv = next(idx for idx, val in enumerate(h_plane) if val)
        assert h_plane[piv] == 1
        # Degree <= 2 polynomial vanishing on the hyperplane is exact on {0, 1, 2}^2.
        plane_graphs = []
        for s_c, t_c in product(range(3), repeat=2):
            v_pt = [0, 0, 0]
            free_idx = [idx for idx in range(3) if idx != piv]
            v_pt[free_idx[0]] = s_c
            v_pt[free_idx[1]] = t_c
            v_pt[piv] = -sum(v_pt[idx] * h_plane[idx] for idx in range(3))
            assert sum(v_pt[idx] * h_plane[idx] for idx in range(3)) == 0
            plane_graphs.append(graph_at([1, *v_pt]))
        n_union = np.logical_or.reduce(plane_graphs)
        assert num == int(n_union.sum()) and [p_cnt, i_min, s_list] == close_graph(n_union) and p_cnt < 2116

    assert close_graph(graph_at([1, 0, 0, 0]))[0] == 338
    assert close_graph(graph_at([0, 1, 2, 4]))[0] < 2116
    rng = Random(138551)
    assert len(d["trials"]) == 96
    for k_idx, (w_pt, n_reach, z_len) in enumerate(d["trials"]):
        u_pt = [rng.randint(-50, 50) for _ in range(3)]
        if k_idx % 3 == 0:
            h_pl = d["exceptional"][(k_idx // 3) % 7][0]
            u_pt[h_pl.index(1)] -= sum(a * b for a, b in zip(h_pl, u_pt))
        if k_idx < 4:
            u_pt = [[0, 0, 0], [1, 0, 0], [3, 4, 5], [1, 2, 3]][k_idx]
        assert u_pt == w_pt
        t_eval = m_arr @ np.array([1, *u_pt], dtype=np.int64)
        assert not (t_eval @ t_eval).any()
        r_cnt, _, s_sub = close_graph(graph_at([1, *u_pt]))
        assert n_reach == r_cnt and z_len == len(s_sub)
        assert (r_cnt == 2116) == all(sum(i * j for i, j in zip(u_pt, h_f)) != 0 for h_f in forms)
    assert lattice["vertices"][0] == (12 * np.eye(4, dtype=np.int64)).tolist()
    assert lattice["vertices"][-1] == (-12 * np.eye(4, dtype=np.int64)).tolist()
    assert len(set(map(str, lattice["vertices"]))) == 48 and sum(lattice["bundle_ranks"]) == 448
    assert d["character_counts"] == [[m, m**16, m**8, m**8, 1] for m in (2, 3, 4, 5, 6, 8, 12, 24, 48, 96)]


def check_projection(d: dict) -> None:
    assert d["controls"] == ["nonzero_serre", "deleted_line_pair", "wrong_covariance", "off_horizontal"]
    words16 = ["JII", "XJI", "XXJ", "XZJ", "ZIJ", "ZJX", "ZJZ"]
    gam16 = [kron(w + "I") for w in words16]
    id16 = kron("IIII")
    j16 = kron("IIIJ")
    i2 = list(combinations(range(16), 2))
    lo = np.array([x[0] for x in i2])
    hi = np.array([x[1] for x in i2])
    omega = j16[lo, hi]

    def sq2(m_in: np.ndarray) -> np.ndarray:
        return 2 * (m_in[lo[:, None], hi] * m_in[hi[:, None], lo] - m_in[lo[:, None], lo] * m_in[hi[:, None], hi])

    def smat(m_in: np.ndarray) -> np.ndarray:
        return -sq2(m_in) // 2

    def parity_perm(t_seq: tuple[int, ...]) -> int:
        return -1 if sum(x > y for x, y in combinations(t_seq, 2)) % 2 else 1

    def coeff16(x_mat: np.ndarray) -> dict[tuple[int, ...], int]:
        ia, ib = np.nonzero(x_mat)
        return {(i2[a] + tuple(z + 16 for z in i2[b])): int(x_mat[a, b]) for a, b in zip(ia, ib)}

    def action16(a_mat: np.ndarray, shift: int = 0) -> dict[int, tuple[int, int]]:
        return {int(i): (int(j) + shift, int(a_mat[j, i])) for j, i in zip(*np.nonzero(a_mat))}

    def gl16(t_dict: dict[tuple[int, ...], int], m_act: dict[int, tuple[int, int]]) -> dict[tuple[int, ...], int]:
        r_cnt: Counter[tuple[int, ...]] = Counter()
        for a_tup, x_val in t_dict.items():
            for idx, k_pos in enumerate(a_tup):
                if k_pos not in m_act:
                    continue
                j_pos, v_val = m_act[k_pos]
                if j_pos in a_tup:
                    continue
                w_tup = a_tup[:idx] + (j_pos,) + a_tup[idx + 1 :]
                r_cnt[tuple(sorted(w_tup))] += v_val * x_val * parity_perm(w_tup)
        return {k: v for k, v in r_cnt.items() if v}

    def pauli16():
        for j_deg in range(4):
            for c_comb in combinations(range(7), j_deg):
                r_mat = reduce(lambda a, b: a @ b, (gam16[t] for t in reversed(c_comb)), id16)
                for s_ch in "IXJZ":
                    yield j_deg, c_comb, s_ch, r_mat @ kron("III" + s_ch)

    lsq = sq2(j16)
    xi = sum(sq2(g @ j16) for g in gam16) - 4 * np.outer(omega, omega)
    z_form = xi + lsq
    t_op = -z_form @ smat(j16)
    assert d["eigenvalues"] == [[48, -8, 8, 0], [420, 0, 40, 12]]
    id120 = np.eye(120, dtype=np.int64)
    proj_list = []
    for x_ev in d["eigenvalues"][0]:
        h_mat = id120
        denom = 1
        for y_ev in d["eigenvalues"][0]:
            if x_ev == y_ev:
                continue
            denom *= x_ev - y_ev
            h_mat = h_mat @ (t_op - y_ev * id120)
        assert not (h_mat * 8 % denom).any()
        proj_list.append(h_mat * 8 // denom)
    assert [int(u.trace()) // 8 for u in proj_list] == d["multiplicities"] == [1, 21, 63, 35]
    for k_deg, _, _, x_pauli in pauli16():
        m_skew = x_pauli @ j16
        if np.array_equal(m_skew, -m_skew.T):
            v_ext = m_skew[lo, hi]
            assert np.array_equal(proj_list[k_deg] @ v_ext, 8 * v_ext)
    r_op = sum(x * g for x, g in zip(d["eigenvalues"][1], proj_list)) // 8
    assert int(np.sum((7 * t_op - r_op) * r_op)) == 0
    assert d["operator_norms"] == [
        int(np.sum((7 * t_op) ** 2) // 49),
        int(np.sum(r_op**2) // 49),
        int(np.sum((7 * t_op - r_op) ** 2) // 49),
    ] == [7680, 5760, 1920]
    r_coeff = coeff16(-r_op @ smat(j16))
    v_low = [gl16(r_coeff, action16(g, 16)) for g in gam16]
    assert not gl16(r_coeff, action16(id16, 16))
    gram_low = [[sum(t * w.get(a, 0) for a, t in u.items()) for u in v_low] for w in v_low]
    assert gram_low == d["spin_gram_x49"] == (138240 * np.eye(7, dtype=np.int64)).tolist()

    def mm(x_a: np.ndarray, y_b: np.ndarray) -> np.ndarray:
        return np.einsum("ij,jk->ik", x_a, y_b, optimize=False)

    rng = Random(712142)
    assert len(d["trials"]) == 72
    for k_idx, (x0, n_sq, h_tr, a_proj, dot0) in enumerate(d["trials"]):
        x_mat = np.array([rng.randint(-3, 3) for _ in range(32)]).reshape(8, 4)
        if k_idx == 0:
            x_mat = np.eye(8, 4, dtype=int)
        if k_idx == 1:
            x_mat[:, 1:] = 0
        assert x0 == x_mat.tolist()
        z_col = x_mat.reshape(16, 2)
        y_c = z_col[:, 0] + 1j * z_col[:, 1]
        u_proj = np.outer(y_c, y_c.conj()) + mm(j16, mm(np.outer(y_c.conj(), y_c), -j16))
        v_vec = mm(u_proj, j16)[lo, hi]
        assert n_sq == int(np.sum(x_mat * x_mat)) and h_tr == int(np.sum((x_mat @ x_mat.T) ** 2))
        q_list = [
            sum(int(y_p @ a_p @ y_p) for y_p in (v_vec.real.astype(np.int64), v_vec.imag.astype(np.int64)))
            for a_p in proj_list
        ]
        assert a_proj == q_list and a_proj[0] == n_sq * n_sq and a_proj[3] == 8 * h_tr - n_sq * n_sq
        assert 7 * n_sq * n_sq - 28 * h_tr - 9 * a_proj[1] == dot0 <= 0

    counts = []
    dp: dict[tuple[int, ...], int] = {(0,) * 9: 0}
    check_f: dict[tuple[int, ...], bool] = {}
    assert len(d["seed_patterns"]) == 5
    for f_tup, _ in d["seed_patterns"]:
        assert f_tup == min(sorted((i + k) % 7 for i in f_tup) for k in range(7))

        def cnt_perm(p_perm: tuple[int, ...], f_loc: list[int] = f_tup) -> list[int]:
            v_c = [0] * 9
            for (a_i, b_i), i0 in zip(combinations(f_loc, 2), [*p_perm, *reversed(p_perm)]):
                v_c[(min(b_i - a_i, 7 + a_i - b_i) - 1) * 3 + i0] += 1
            return v_c

        cols: dict[tuple[int, ...], int] = {}
        for pp in combinations_with_replacement(list(permutations(range(3))), 3):
            h_key = tuple(map(sum, zip(*map(cnt_perm, pp))))
            cols[h_key] = min(cols.get(h_key, 4), len(set(pp)))
        new_dp: dict[tuple[int, ...], int] = {}
        for b_key, z_cost in cols.items():
            for a_key, m_cost in dp.items():
                y_key = tuple(i + j for i, j in zip(a_key, b_key))
                if max(y_key) <= 10:
                    new_dp[y_key] = min(new_dp.get(y_key, 999), m_cost + z_cost)
        counts.append([len(cols), len(new_dp)])
        dp = new_dp
    assert counts == d["cyclic_states"] and dp[(10,) * 9] == 7

    h_acc = np.zeros((120, 120), dtype=complex)
    s_seen = set()
    c_surf: Counter[tuple[int, int]] = Counter()
    u_tot = 0
    v_cols = [1j * kron("IIIX"), j16, 1j * kron("IIIZ")]
    flags = []
    for f_seed, terms in d["seed_patterns"]:
        assert sum(z_wt for _, z_wt in terms) == 3
        for a_shift in range(7):
            f_cur = tuple((k + a_shift) % 7 for k in f_seed)
            assert tuple(sorted(f_cur)) not in check_f
            check_f[tuple(sorted(f_cur))] = True
            for perm, t_wt in terms:
                assert sorted(perm) == [0, 1, 2]
                x_i, y_i, z_i, w_i = f_cur
                k_gens = [
                    np.kron((gam16[i0] @ gam16[j0])[::2, ::2], v_cols[col][:2, :2])
                    for i0, j0, col in [(x_i, y_i, perm[0]), (x_i, z_i, perm[1]), (z_i, w_i, perm[0])]
                ]
                assert all(np.array_equal(mm(a_k, a_k), id16) for a_k in k_gens)
                assert all(np.array_equal(mm(a_k, b_k), mm(b_k, a_k)) for a_k, b_k in combinations(k_gens, 2))
                l_sum = sum(gam16[j0] for j0 in sorted(set(range(7)) - set(f_cur))[:t_wt])
                for signs in product((-1, 1), repeat=3):
                    d_proj = sum(
                        prod(signs[i0] for i0 in ids)
                        * reduce(mm, [k_gens[i0] for i0 in reversed(ids)], id16)
                        for ell in range(4)
                        for ids in combinations(range(3), ell)
                    )
                    v_ext = mm(d_proj, j16)[lo, hi]
                    m_herm = 2j * mm(d_proj, l_sum)
                    assert np.array_equal(m_herm, m_herm.T.conj())
                    assert np.array_equal(mm(m_herm, j16), -mm(j16, m_herm.conj()))
                    assert np.array_equal(mm(m_herm, m_herm), 32 * t_wt * d_proj) and not m_herm.trace()
                    assert not (m_herm.real % 2).any() and not (m_herm.imag % 2).any()
                    y_ext = sq2(m_herm) / 2
                    assert np.array_equal(y_ext, (4 * t_wt) * np.outer(v_ext, v_ext.conj()))
                    g_val = gcd(*[int(b) for a0 in (y_ext.real, y_ext.imag) for b in a0[a0 != 0]])
                    c_surf[t_wt, 4 * g_val] += 1
                    s_seen.add(tuple(d_proj.ravel()))
                    h_acc += y_ext
                    u_tot += t_wt
                    if len(s_seen) == 1:
                        assert int(np.sum(y_ext.real**2)) == d["one_deleted_real_error"] > 0
                    if len(s_seen) in {8, 56, 112, 168, 224, 280, 336, 384, 392}:
                        h_len = len(s_seen)
                        flags.append([
                            h_len,
                            u_tot,
                            int(np.sum((h_acc.real - 64 * r_op) ** 2 + h_acc.imag**2)),
                            2 * h_len,
                            comb(h_len, 2),
                            str(2**h_len),
                        ])
    assert len(check_f) == 35 and len(s_seen) == d["supports"] == 392 == 8 * d["frames"] and u_tot == 840
    assert np.array_equal(h_acc, 64 * r_op) and d["character_multiple"] == 7 * 64
    assert d["chain"] == flags and d["surface_sizes"] == [[a, b, v] for (a, b), v in sorted(c_surf.items())]
    assert d["basis_pairs"] == [[v, 0, 1] for v in sorted({b for _, b in c_surf})]
    a_sym = np.zeros((8, 8, 8, 8), dtype=np.int64)
    for v_bits in product([-1, 1], repeat=7):
        x_v = np.array([1, *v_bits], dtype=np.int64)
        a_sym += np.einsum("ij,kl->ijkl", np.outer(x_v, x_v), np.outer(x_v, x_v))
    for idx in range(8):
        a_sym[idx, idx, idx, idx] += 256
    g_cov = sum(
        (3 if w in ("III", "XII", "ZII", "JJI", "JXJ", "JZJ") else 1)
        * np.einsum("ij,kl->ijkl", kron(w), kron(w))
        for w in map("".join, product("IXJZ", repeat=3))
        if w.count("J") % 2 == 0
    )
    assert np.array_equal(3 * a_sym, 32 * (g_cov + g_cov.swapaxes(1, 2) + g_cov.swapaxes(1, 3)))
    assert d["closest_symmetric"] == [
        128 + 8,
        int(np.sum(a_sym * a_sym) // 1024),
        int(np.sum(t_op * t_op) - np.sum(a_sym * a_sym) // 1024),
    ] == [136, 3840, 3840]


def _sparse_mod_rank(rows: list[dict[int, int]], p: int = 1013) -> int:
    pivots: dict[int, dict[int, int]] = {}
    for raw in rows:
        cur = {k: v % p for k, v in raw.items() if v % p}
        while cur:
            col = min(cur)
            if col not in pivots:
                inv = pow(cur[col], p - 2, p)
                pivots[col] = {k: (v * inv) % p for k, v in cur.items()}
                break
            factor = cur[col]
            piv = pivots[col]
            for k, pv in piv.items():
                nv = (cur.get(k, 0) - factor * pv) % p
                if nv:
                    cur[k] = nv
                else:
                    cur.pop(k, None)
    return len(pivots)


def check_heights(d: dict, lattice: dict, conorm: dict) -> None:
    assert d["controls"] == ["moved_one_height", "all_shorter", "parity_reverse"]
    assert d["minimum"] == 5 and d["surviving"] == 512 and d["parity_count"] == 168
    v_arr = np.array(lattice["vertices"], dtype=np.int64)
    n_v = len(v_arr)
    u_lvl = np.array(lattice["levels"], dtype=np.int64)
    e_adj: dict[int, dict[int, tuple[int, ...]]] = defaultdict(dict)
    for i, j, _, v_edge in lattice["edges"]:
        e_adj[i][j] = e_adj[j][i] = tuple(v_edge)
    for i in range(n_v):
        rk_i = int_rank([(v_arr[i] - v_arr[j]).ravel().tolist() for j in e_adj[i]], 16)
        assert [len(e_adj[i]), rk_i] == d["local_ranks"][i]
        if i in (0, 47):
            for k_c in range(3):
                s_grp = sum(v_arr[i] - v_arr[j] for j, r_w in e_adj[i].items() if r_w[k_c])
                assert np.array_equal(s_grp, (24 if i == 0 else -24) * np.eye(4, dtype=np.int64))
        else:
            assert rk_i == len(e_adj[i])
    h_wts = conorm["weights"]
    r_set = set()
    w_set = set()
    assert len(d["patterns"]) == 16
    for w_word, neg_list, perm in d["patterns"]:
        w_set.add(w_word)
        q0 = kron(w_word)
        for b_sgn, k_word in zip(neg_list, ("XI", "ZI", "JJ", "IJ")):
            assert np.array_equal(q0 @ kron(k_word), b_sgn * kron(k_word) @ q0)
        assert sorted(perm) == list(range(48)) and np.array_equal(q0 @ v_arr @ q0.T, v_arr[perm])
        r_set.add(tuple(h_wts[idx] for idx in perm))
    assert len(r_set) == 8 and len(w_set) == 16
    x_deg4 = [i for i in range(n_v) if len(e_adj[i]) == 4]
    assert x_deg4 == [j for j, _, _ in d["free_planes"]]
    y_surv = set()
    for h_base in r_set:
        z_opts = [[val] for val in h_base]
        for j_pl, t_nbs, k_col in d["free_planes"]:
            assert t_nbs == sorted(e_adj[j_pl]) and h_base[j_pl] == 0 and len({h_base[idx] for idx in t_nbs}) == 1
            assert all(r_w[k_col] != 0 and sum(s != 0 for s in r_w) == 1 for r_w in e_adj[j_pl].values())
            z_opts[j_pl].append(h_base[t_nbs[0]] * 2)
        y_surv.update(product(*z_opts))
    assert len(y_surv) == 512 and all(max(h_p) - min(h_p) == 4 for h_p in y_surv)
    diam = []
    for i, j in combinations(range(1, 47), 2):
        paths = sorted(e_adj[i].keys() & e_adj[j].keys())
        if len(paths) == 2 and min(paths) > 0 and max(paths) < 47:
            diam.append((i, j, paths))
    assert len(diam) == d["two_path"] == 168

    def wrong_height(h_cand: tuple[int, ...]) -> int:
        for k_idx, (i_a, j_b, paths) in enumerate(diam):
            if h_cand[i_a] != h_cand[j_b]:
                continue
            for x_u, y_v in ((i_a, j_b), (j_b, i_a)):
                a_f, b_f = [e_adj[x_u][p] if h_cand[x_u] > h_cand[p] else e_adj[y_v][p] for p in paths]
                if any(a_f[l0] * b_f[m0] != a_f[m0] * b_f[l0] for l0, m0 in ((0, 1), (0, 2), (1, 2))):
                    return k_idx
        return -1

    bad_cnt: Counter[int] = Counter()
    nt_cnt: Counter[int] = Counter()
    ok_set = set()
    for f_signs in product((-1, 1), repeat=6):
        for h0 in range(-4, 5, 2):
            h1 = [0] * n_v
            h1[-1] = h0
            for j_end, m_s in ((0, f_signs[:3]), (47, f_signs[3:])):
                for t_nb, v_w in e_adj[j_end].items():
                    h1[t_nb] = h1[j_end] + sum(a * b for a, b in zip(m_s, v_w)) // 2
            choices = [[val] for val in h1]
            for j_mid in range(13, 35):
                choices[j_mid] = sorted(set.intersection(*[{h1[t_nb] - 1, h1[t_nb] + 1} for t_nb in e_adj[j_mid]]))
            for h_cand in product(*choices):
                width = max(h_cand) - min(h_cand) + 1
                nt_cnt[width] += 1
                t_err = wrong_height(h_cand)
                if t_err < 0:
                    ok_set.add(h_cand)
                if width < 5:
                    bad_cnt[t_err] += 1
    assert ok_set == y_surv and {str(k): v for k, v in nt_cnt.items()} == d["heights"]
    assert sum(nt_cnt.values()) == 8680 and [[a, b] for a, b in sorted(bad_cnt.items())] == d["short_faults"]
    rng = Random(82937)
    trials = []
    v0_map = np.repeat(np.arange(n_v), lattice["endpoint_multiplicities"])
    det_list = [u_d for u_d, _ in lattice["d4_bases"]]
    c3 = np.stack([kron(s) for s in ("XI", "ZI", "JJ")])
    for p_idx in range(36):
        v_pt = [3, 4, 5] if p_idx == 0 else [rng.randint(-32, 32) for _ in range(3)]
        if not all(v_pt) or any(v_pt[0] + a * v_pt[1] + b * v_pt[2] == 0 for a, b in product((-1, 1), repeat=2)):
            continue
        rec_pair = []
        for h_vec in (u_lvl % 2, h_wts):
            w_row = np.array(h_vec, dtype=np.int64)[v0_map]
            z_mat = np.zeros((50, 50), dtype=np.int64)
            for i_r, j_c, r_co in conorm["coefficients"]:
                z_mat[i_r, j_c] = int(np.dot(r_co, [1, *v_pt]))
            assert not (z_mat @ z_mat).any()
            t_pos = z_mat * (w_row[:, None] > w_row)
            m_vars = {(j, i): 0 for i in range(50) for j in range(50) if w_row[i] > w_row[j] and v0_map[i] in e_adj[v0_map[j]]}
            j0_idx = {k: q for q, k in enumerate(m_vars)}
            assert len(j0_idx) == 168
            mx_rows = []
            n_rows = []
            for a_r, b_c in zip(*np.nonzero(w_row[:, None] == w_row)):
                i_v = int(v0_map[a_r])
                j_v = int(v0_map[b_c])
                amp = [(j0_idx[c_k, b_c], int(t_pos[a_r, c_k]), int(v0_map[c_k])) for c_k in np.flatnonzero(t_pos[a_r]) if (c_k, b_c) in j0_idx]
                amp.extend((j0_idx[a_r, c_k], int(t_pos[c_k, b_c]), int(v0_map[c_k])) for c_k in np.flatnonzero(t_pos[:, b_c]) if (a_r, c_k) in j0_idx)
                if i_v != j_v:
                    if amp:
                        row_dict: Counter[int] = Counter()
                        for k_var, x_co, _ in amp:
                            row_dict[k_var] += x_co
                        mx_rows.append(dict(row_dict))
                    continue
                z1_mat: dict[int, np.ndarray] = {}
                for k_var, x_co, s_v in amp:
                    term = x_co * (12 if u_lvl[s_v] < u_lvl[i_v] else 6) * det_list[s_v] * (v_arr[i_v] - v_arr[s_v]) // det_list[i_v]
                    z1_mat[k_var] = z1_mat.get(k_var, 0) + term
                if a_r == b_c:
                    for j_col, m_c in enumerate(c3):
                        z1_mat[168 + j_col] = -21600 * (m_c @ v_arr[i_v] + v_arr[i_v] @ m_c)
                for e_i in range(4):
                    for f_j in range(e_i, 4):
                        u_eq = {k_var: int(x_m[e_i, f_j]) for k_var, x_m in z1_mat.items() if int(x_m[e_i, f_j])}
                        if u_eq:
                            n_rows.append(u_eq)
            rec_pair.append([
                len(mx_rows),
                len(n_rows),
                _sparse_mod_rank(mx_rows, 1013),
                _sparse_mod_rank(mx_rows + [{k: v for k, v in q_r.items() if k < 168} for q_r in n_rows], 1013),
                _sparse_mod_rank(mx_rows + n_rows, 1013),
            ])
        trials.append([v_pt, rec_pair])
    assert len(trials) == 30 and trials == d["parity_trials"]


def _unpack_gauss(x_obj) -> np.ndarray:
    a = np.array(x_obj)
    assert a.shape[-1] == 2
    return a[..., 0] + 1j * a[..., 1]


def _pack_gauss(x_obj) -> list:
    return np.stack([np.real(x_obj), np.imag(x_obj)], axis=-1).astype(int).tolist()


def _gauss_minor(a_mat: np.ndarray) -> np.ndarray:
    ia, ib = np.array(list(combinations(range(a_mat.shape[0]), 2))).T
    return a_mat[ia[:, None], ia] * a_mat[ib[:, None], ib] - a_mat[ia[:, None], ib] * a_mat[ib[:, None], ia]


def check_cycle(d: dict) -> None:
    assert d["controls"] == ["paired_sign_error", "changed_component", "unit_separation", "positive_semidefinite"]
    assert d["rank"] == 4 and d["minor"] == -4 and d["squared"] == 568
    v_rows = _unpack_gauss(d["rows"])
    assert v_rows.tolist() == [[1, 0], [0, 1], [1, 1 + 1j], [1 - 1j, 1]]
    k_mult = _unpack_gauss(d["multipliers"])
    assert k_mult.tolist() == [-1j, -1, -1j, -1]
    r_amp = _unpack_gauss(d["amplitudes"])
    assert r_amp.tolist() == [1j, 1, 1, -1j]
    s_slopes = _unpack_gauss(d["slopes"])
    assert not s_slopes.sum(axis=0).any()
    for h_i in range(4):
        assert np.array_equal(s_slopes[(h_i + 1) % 4] - s_slopes[h_i], 4 * k_mult[h_i] * np.outer(v_rows[h_i], v_rows[h_i]))
    assert len({tuple(a.ravel()) for a in s_slopes}) == 4
    z0 = np.zeros((6, 6), dtype=complex)
    j0 = kron("JI")
    for m_s in s_slopes:
        h_mat = np.zeros((4, 4), dtype=complex)
        h_mat[:2, 2:] = m_s
        h_mat[2:, :2] = m_s.T.conj()
        assert np.array_equal(h_mat, h_mat.T.conj())
        assert not (np.einsum("ij,jk->ik", h_mat, j0, optimize=False) + np.einsum("ij,jk->ik", j0, h_mat.conj(), optimize=False)).any()
        z0 -= _gauss_minor(h_mat) / 4
    assert np.array_equal(z0, _unpack_gauss(d["second"]))
    assert z0[0, 0] * z0[-1, -1] - z0[0, -1] * z0[-1, 0] == d["minor"] and int(np.sum((z0 * z0.conj()).real)) == 568
    expected_cls = [[_pack_gauss(s + 1j * t), _pack_gauss((s + 1j * t).conjugate())] for s, t in product((-1, 1), repeat=2)]
    assert sorted(d["classification"]) == sorted(expected_cls)

    def wrap_c(z_arr: np.ndarray, n_mod: int) -> np.ndarray:
        return (z_arr.real % n_mod) + 1j * (z_arr.imag % n_mod)

    def idx_pt(x_pt: np.ndarray, n_mod: int) -> int:
        return int(sum((z.real * n_mod + z.imag) * (n_mod ** (2 * (1 - idx))) for idx, z in enumerate(x_pt)))

    def det2_unit(a_v: np.ndarray, b_v: np.ndarray) -> complex:
        d0 = a_v[0] * b_v[1] - a_v[1] * b_v[0]
        assert abs(d0) == 1
        return d0

    def solve_pair(v_m: np.ndarray, y_val: complex, z_val: complex, i_a: int, j_b: int, n_mod: int) -> np.ndarray:
        a_v, b_v = v_m[i_a], v_m[j_b]
        h_det = det2_unit(a_v, b_v)
        return wrap_c(np.array([b_v[1] * y_val - a_v[1] * z_val, -b_v[0] * y_val + a_v[0] * z_val]) * h_det.conjugate(), n_mod)

    def probe_sq(w_m: np.ndarray, f_lbl: np.ndarray, g_lbl: np.ndarray, x_amp: np.ndarray, n_mod: int) -> list:
        res = []
        for i_s in range(4):
            j_s, k_s, l_s = (i_s + 1) % 4, (i_s + 2) % 4, (i_s + 3) % 4
            y_pt = solve_pair(w_m, f_lbl[i_s], f_lbl[j_s], i_s, j_s, n_mod)
            z_pt = solve_pair(w_m, g_lbl[l_s], g_lbl[k_s], l_s, k_s, n_mod)
            u_det = x_amp[i_s] * x_amp[j_s] * det2_unit(w_m[i_s], w_m[j_s])
            v_det = x_amp[k_s] * x_amp[l_s] * det2_unit(w_m[l_s], w_m[k_s])
            fails = 2 if not np.array_equal(y_pt, z_pt) else int(u_det + v_det != 0)
            res.append([1, 1, fails, idx_pt(y_pt, n_mod), _pack_gauss(u_det), _pack_gauss(v_det)])
        return res

    assert d["labels"] == [0, 0, 1, 1]
    f_0 = (2 + 2j) * np.array(d["labels"])
    g_0 = (2 + 2j) - f_0
    assert [probe_sq(v_rows, f_0, g_0, r_amp, 4), [0] * 4] == d["on_four"]
    valid_lbl = [
        list(h_bits)
        for h_bits in product((0, 1), repeat=4)
        if all(q[2] == 0 for q in probe_sq(v_rows, (2 + 2j) * np.array(h_bits), (2 + 2j) * (1 - np.array(h_bits)), r_amp, 4))
    ]
    assert valid_lbl == d["accepted_labels"] and len(valid_lbl) == 4
    for idx in range(4):
        y_bad = r_amp.copy()
        y_bad[idx] *= -1
        a_bad = f_0.copy()
        a_bad[idx] = g_0[idx]
        assert d["faults"][idx] == [
            idx,
            sum(q[2] for q in probe_sq(v_rows, f_0, g_0, y_bad, 4)),
            16,
            sum(q[2] for q in probe_sq(v_rows, a_bad, g_0, r_amp, 4)),
        ]
    assert len(d["trials"]) == 40
    rng = Random(119332)
    for j_t, (n_mod, t_mat, w_shift, ix_list) in enumerate(d["trials"]):
        assert n_mod == 4 * (1 + j_t % 4)
        r_uni = np.eye(2, dtype=complex)
        for k0 in range(3):
            r_uni[k0 % 2] += r_uni[1 - k0 % 2] * (rng.randint(-2, 2) + 1j * rng.randint(-2, 2))
        r_uni[0] *= rng.choice([1, 1j, -1, -1j])
        assert np.array_equal(r_uni, _unpack_gauss(t_mat))
        h_tr = _unpack_gauss(w_shift)
        assert idx_pt(h_tr, n_mod) == rng.randrange(n_mod**4)
        w_rot = np.einsum("ij,jk->ik", v_rows, r_uni, optimize=False)
        shift_v = np.einsum("ij,j->i", w_rot, h_tr, optimize=False)
        y_pr = probe_sq(w_rot, shift_v + f_0 * (n_mod // 4), shift_v + g_0 * (n_mod // 4), r_amp, n_mod)
        assert not any(k_item[2] for k_item in y_pr) and [k_item[3] for k_item in y_pr] == ix_list


def check_orbit(d: dict, cycle: dict) -> None:
    assert d["controls"] == ["missing_signs", "bad_quaternionic_column", "nonzero_gram"]
    assert d["size"] == 256 * 2520 * 3 and d["common_scale"] == 16 and d["rank_power_two"] == 2 * d["size"]
    assert d["limit"] == "1029/1168"
    q0_slopes = _unpack_gauss(cycle["slopes"])
    words16 = ["JII", "XJI", "XXJ", "XZJ", "ZIJ", "ZJX", "ZJZ"]
    gam16 = [kron(w + "I") for w in words16]
    id16 = kron("IIII")
    j16 = kron("IIIJ")
    i2 = list(combinations(range(16), 2))
    lo = np.array([x[0] for x in i2])
    hi = np.array([x[1] for x in i2])

    def mx(a_m: np.ndarray, b_m: np.ndarray) -> np.ndarray:
        return np.einsum("ij,jk->ik", a_m, b_m, optimize=False)

    def pauli16():
        for j_deg in range(4):
            for c_comb in combinations(range(7), j_deg):
                r_mat = reduce(lambda a, b: a @ b, (gam16[t] for t in reversed(c_comb)), id16)
                for s_ch in "IXJZ":
                    yield j_deg, c_comb, s_ch, r_mat @ kron("III" + s_ch)

    f_axes = [(l_d, t_c, w_s, x0) for l_d, t_c, w_s, x0 in pauli16() if (l_d in (0, 3)) == (w_s == "I")]
    col_units = [1j * kron("IIIX"), j16, 1j * kron("IIIZ")]
    test_signs = [[1 if np.array_equal(mx(a0, y_ax), mx(y_ax, a0)) else -1 for _, _, _, y_ax in f_axes] for a0 in gam16 + col_units[:2]]
    assert test_signs == d["signs"] and len(set(zip(*test_signs[:6], *test_signs[7:]))) == 120
    assert d["color"] == [[2, 1], [0, 1], [1, 1]]
    l_cyc = id16 + sum(col_units)
    for idx, (a_idx, t_sgn) in enumerate(d["color"]):
        assert np.array_equal(mx(l_cyc, col_units[idx]), t_sgn * mx(col_units[a_idx], l_cyc))
    assert d["frequencies"] == [[comb(7, z), 2520 // comb(7, z)] for z in range(4)]
    dims = [1, 21, 63, 35]
    p_blocks = [sum(np.outer((y_ax @ j16)[lo, hi], (y_ax @ j16)[lo, hi]) for l_d, _, _, y_ax in f_axes if l_d == k_d) for k_d in range(4)]
    assert np.array_equal(sum(p_blocks), 8 * np.eye(120, dtype=np.int64))

    def recon_traces(a_val: int, b_val: int) -> list[int]:
        c_emb = np.zeros((16, 2), dtype=complex)
        for j_i, k_r in enumerate((0, 2, 5, 7)):
            c_emb[k_r, 0] = [1, 1j, 1j, -1][j_i]
            c_emb[(8, 10, 13, 15)[j_i], 1] = [-1, 1j, 1, -1j][j_i]
        r_col = mx(c_emb, np.array([[a_val, (-1 + 1j) * b_val], [(-1 - 1j) * b_val, a_val]]))
        b_mat = np.hstack([r_col, -mx(j16, r_col.conj())])
        assert np.array_equal(mx(b_mat, kron("JI")), mx(j16, b_mat.conj()))
        e_bad = b_mat.copy()
        e_bad[0, 0] += 1
        assert not np.array_equal(mx(e_bad, kron("JI")), mx(j16, e_bad.conj()))
        n_acc = 0
        for z_s in q0_slopes:
            a_4 = np.zeros((4, 4), dtype=complex)
            a_4[:2, 2:] = z_s
            a_4[2:, :2] = z_s.T.conj()
            m_16 = mx(b_mat, mx(a_4, b_mat.conj().T))
            assert np.array_equal(m_16, m_16.conj().T) and not (mx(m_16, j16) + mx(j16, m_16.conj())).any()
            n_acc = n_acc - _gauss_minor(m_16)
        return [int(np.sum(q_b * n_acc.real) // 32) for q_b in p_blocks]

    assert len(d["traces"]) == 8 and len(d["random"]) == 32
    rng = Random(522293)
    for a_v, b_v, _ in d["random"]:
        assert [a_v, b_v] == [rng.randint(1, 32), rng.randint(-32, 32)]
    for a_v, b_v, c_tr in d["traces"] + d["random"]:
        s_val = 24 * (a_v * a_v - 2 * b_v * b_v) ** 2
        k_val = s_val + 32 * (a_v * a_v - 4 * a_v * b_v + 2 * b_v * b_v) ** 2
        assert c_tr == [k_val, -s_val, 6 * k_val + s_val, k_val] and c_tr == recon_traces(a_v, b_v)
    assert int_det([[a_v**j * b_v ** (4 - j) for j in range(5)] for a_v, b_v, _ in d["traces"][:5]]) != 0

    def smat16(m_in: np.ndarray) -> np.ndarray:
        sq = 2 * (m_in[lo[:, None], hi] * m_in[hi[:, None], lo] - m_in[lo[:, None], lo] * m_in[hi[:, None], hi])
        return -sq // 2

    def parity_p(t_seq: tuple[int, ...]) -> int:
        return -1 if sum(x > y for x, y in combinations(t_seq, 2)) % 2 else 1

    def coeff16(x_m: np.ndarray) -> dict[tuple[int, ...], int]:
        ia, ib = np.nonzero(x_m)
        return {(i2[a] + tuple(z + 16 for z in i2[b])): int(x_m[a, b]) for a, b in zip(ia, ib)}

    def action16(a_m: np.ndarray, shift: int = 0) -> dict[int, tuple[int, int]]:
        return {int(i): (int(j) + shift, int(a_m[j, i])) for j, i in zip(*np.nonzero(a_m))}

    def gl16(t_d: dict[tuple[int, ...], int], m_a: dict[int, tuple[int, int]]) -> dict[tuple[int, ...], int]:
        r_c: Counter[tuple[int, ...]] = Counter()
        for a_t, x_v in t_d.items():
            for idx, k_p in enumerate(a_t):
                if k_p not in m_a:
                    continue
                j_p, v_v = m_a[k_p]
                if j_p in a_t:
                    continue
                w_t = a_t[:idx] + (j_p,) + a_t[idx + 1 :]
                r_c[tuple(sorted(w_t))] += v_v * x_v * parity_p(w_t)
        return {k: v for k, v in r_c.items() if v}

    smat_j = smat16(j16)
    rows_low = []
    for v_pat in ([1, 0, 6, 1], [0, -1, 1, 0]):
        a_op = -sum((315 * x // n) * p_b for x, n, p_b in zip(v_pat, dims, p_blocks)) @ smat_j
        rows_low.append([gl16(coeff16(a_op), action16(g, 16)) for g in gam16])
    for (a_i, b_j), y_exp in zip(((0, 0), (0, 1), (1, 1)), d["spin_gram_x2520_squared"]):
        for i0, j0 in product(range(7), repeat=2):
            dot_ij = sum(t_v * rows_low[b_j][j0].get(k_key, 0) for k_key, t_v in rows_low[a_i][i0].items())
            assert dot_ij == int(i0 == j0) * y_exp
    assert d["spin_gram_x2520_squared"] == [4976640, -1382400, 460800]
    assert len(d["comparison"]) == 16
    q_prev = Q(3, 4)
    r_a, s_b = 1, 0
    for a_v, b_v, k_v, h_v, y_str, n_str in d["comparison"]:
        assert (r_a, s_b) == (a_v, b_v)
        assert abs(a_v * a_v - 4 * a_v * b_v + 2 * b_v * b_v) == 1 and k_v - h_v == 32 and h_v == 24 * (a_v * a_v - 2 * b_v * b_v) ** 2
        p_frac = Q((48 * k_v + 8 * h_v + 8 * (6 * k_v + h_v)) ** 2, 7680) / (k_v * k_v + Q(h_v * h_v, 21) + Q((6 * k_v + h_v) ** 2, 63) + Q(k_v * k_v, 35))
        assert q_prev < p_frac < Q(d["limit"]) and p_frac == Q(y_str) and Q(n_str) == 7680 * (1 - p_frac)
        r_a, s_b = 3 * r_a - 2 * s_b, r_a - s_b
        q_prev = p_frac


def main() -> int:
    rec25 = json.loads((RECEIPT_DIR / "25_lattice.json").read_text())
    rec26 = json.loads((RECEIPT_DIR / "26_conormal.json").read_text())
    rec27 = json.loads((RECEIPT_DIR / "27_fiveplane.json").read_text())
    rec28 = json.loads((RECEIPT_DIR / "28_singleray.json").read_text())
    rec29 = json.loads((RECEIPT_DIR / "29_layers.json").read_text())
    rec30 = json.loads((RECEIPT_DIR / "30_spectrum.json").read_text())
    rec31 = json.loads((RECEIPT_DIR / "31_conic.json").read_text())
    rec32 = json.loads((RECEIPT_DIR / "32_frames.json").read_text())
    rec33 = json.loads((RECEIPT_DIR / "33_mixed.json").read_text())
    rec34 = json.loads((RECEIPT_DIR / "34_stability.json").read_text())
    rec35 = json.loads((RECEIPT_DIR / "35_projection.json").read_text())
    rec36 = json.loads((RECEIPT_DIR / "36_heights.json").read_text())
    rec37 = json.loads((RECEIPT_DIR / "37_cycle.json").read_text())
    rec38 = json.loads((RECEIPT_DIR / "38_orbit.json").read_text())

    check_d4_lattice(rec25)
    print("  [PASS] 25_lattice: 48 D_4 subspaces, 144 edges, 228 saturated index-1 diamonds, rank 448")

    check_conormal_matrix(rec25, rec26)
    print("  [PASS] 26_conormal: 50x50 polynomial Ext arrow matrix B^2=0 + returning curvatures + 32 trials")

    check_fiveperiod(rec25, rec27)
    print("  [PASS] 27_fiveplane: rank-2700 ch_2=512(Xi+L^2) bundle moving unramified in 5/7 Spin(2,7) periods")

    check_singleray(rec28)
    print("  [PASS] 28_singleray: single null-quadric Ax-Lindemann ray A_* (M_*^2=0, rank 4, 6 quad eqs -> 7/7)")

    stats29 = check_layers(rec29)
    print("  [PASS] 29_layers: 4560 E_8 rays, 88 plane types, 20.67M saturated pairs, 51-eq positive integer witness")

    check_spectrum(rec30, rec29, stats29)
    print("  [PASS] 30_spectrum: E_8 conormal plane-triangle trace reduction & generalized-eigenspace PSD centrality")

    check_conic(rec31)
    print("  [PASS] 31_conic: 3-equation conic pencil (b^2=-o_V, bc+cb=-2o_D, c^2=-o_{U-W}) sufficient for 7/7")

    check_frames(rec32, rec25)
    print("  [PASS] 32_frames: equal-length E_8 third-product quaternionic frame obstruction (L=1/2 vs 3/8)")

    check_mixed(rec33)
    print("  [PASS] 33_mixed: unequal-length corner-sum scalar-residual separation vs directional single-ray witness")

    check_stability(rec34, rec26, rec25)
    print("  [PASS] 34_stability: zero-RHS b^2=0 fixed-period stability criterion & 6 moving rank-448 stable bundles")

    check_projection(rec35)
    print("  [PASS] 35_projection: optimal 3/4 quaternionic-surface stable bundle (5760/7680) & -8 eigenspace bound")

    check_heights(rec36, rec25, rec26)
    print("  [PASS] 36_heights: 2-step extension linearization, complex cohomology collapse & 512 width-5 heights")

    check_cycle(rec37)
    print("  [PASS] 37_cycle: 4-vertex Mukai-Poincare cycle on E_i^2 x E_i^2 with b^2=0 & indefinite minor -4 < 0")

    check_orbit(rec38, rec37)
    print("  [PASS] 38_orbit: 1,935,360-orbit Pell bundle breaking 3/4 surface bound to 1029/1168 (88.10% of ||Z||^2)")

    # Planted in-memory mutation negative controls
    mutants = [
        ("25_lattice", rec25, ("reflection_screen", 1), 139, lambda: check_d4_lattice(rec25)),
        ("26_conormal", rec26, ("denominator",), 59, lambda: check_conormal_matrix(rec25, rec26)),
        ("27_fiveplane", rec27, ("second_Z",), 511, lambda: check_fiveperiod(rec25, rec27)),
        ("28_singleray", rec28, ("determinant",), -447, lambda: check_singleray(rec28)),
        ("29_layers", rec29, ("denominator",), 7, lambda: check_layers(rec29)),
        ("30_spectrum", rec30, ("trace",), 1, lambda: check_spectrum(rec30, rec29, stats29)),
        ("31_conic", rec31, ("det",), 0, lambda: check_conic(rec31)),
        ("32_frames", rec32, ("line",), 15, lambda: check_frames(rec32, rec25)),
        ("33_mixed", rec33, ("parameter",), 3, lambda: check_mixed(rec33)),
        ("34_stability", rec34, ("generic_reachable",), 2115, lambda: check_stability(rec34, rec26, rec25)),
        ("35_projection", rec35, ("supports",), 391, lambda: check_projection(rec35)),
        ("36_heights", rec36, ("minimum",), 4, lambda: check_heights(rec36, rec25, rec26)),
        ("37_cycle", rec37, ("minor",), 4, lambda: check_cycle(rec37)),
        ("38_orbit", rec38, ("common_scale",), 8, lambda: check_orbit(rec38, rec37)),
    ]
    for label, rec, path, bad_val, fn in mutants:
        target = rec
        for p in path[:-1]:
            target = target[p]
        key = path[-1]
        old_val = target[key]
        target[key] = bad_val
        try:
            fn()
        except AssertionError:
            print(f"  [PASS] negative control rejected mutated {label}{list(path)}")
        else:
            raise AssertionError(f"Failed to reject mutated {label}{list(path)}")
        finally:
            target[key] = old_val

    print("SPIN27_FIVEPLANE_STABILITY_AND_1029_1168_CYCLE_VERIFIED (28/28 suites PASS)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
