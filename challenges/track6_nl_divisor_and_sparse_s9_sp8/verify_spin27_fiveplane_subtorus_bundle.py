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
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial as fact, gcd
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

    print("SPIN27_FIVEPLANE_SINGLERAY_AND_E8_FRAMES_MIXED_VERIFIED (18/18 suites PASS)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
