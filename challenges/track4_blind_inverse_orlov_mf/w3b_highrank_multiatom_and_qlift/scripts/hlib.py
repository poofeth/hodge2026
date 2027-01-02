#!/usr/bin/env python3
"""hlib.py (w2d_t6 copy of the w2_t3 helpers, paths rebased to this thread): shared helpers (polynomials over F_p in 6 variables,
modular linear algebra with numpy, and wrappers around the compiled C++ hlab and
blind_mf_eval_kernel binaries). Pure standard library plus numpy."""
from __future__ import annotations

import itertools
import json
import os
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BIN = ROOT / ".build_cache"


def _ensure_cpp_bin(src_path: Path, bin_path: Path) -> Path:
    if bin_path.exists() and bin_path.stat().st_mtime >= src_path.stat().st_mtime:
        return bin_path
    BIN.mkdir(parents=True, exist_ok=True)
    cxx = shutil.which("g++") or shutil.which("clang++") or "c++"
    subprocess.run(
        [cxx, "-O3", "-std=c++20", "-pthread", str(src_path), "-o", str(bin_path)],
        check=True,
    )
    return bin_path


HLAB = _ensure_cpp_bin(ROOT / "src" / "hlab.cpp", BIN / "hlab")
KERNEL = _ensure_cpp_bin(ROOT / "src" / "blind_mf_eval_kernel.cpp", BIN / "blind_mf_eval_kernel")
NV = 6

# ---------------------------------------------------------------------------------------
# Monomials (ordering identical to the C++ DegreeBasis recursion)
# ---------------------------------------------------------------------------------------
_MON_CACHE: dict[tuple[int, int], list[tuple[int, ...]]] = {}


def monomials(d: int, n: int = NV) -> list[tuple[int, ...]]:
    key = (d, n)
    if key in _MON_CACHE:
        return _MON_CACHE[key]
    out: list[tuple[int, ...]] = []
    cur = [0] * n

    def rec(var: int, rem: int) -> None:
        if var == n - 1:
            cur[var] = rem
            out.append(tuple(cur))
            return
        for e in range(rem, -1, -1):
            cur[var] = e
            rec(var + 1, rem - e)

    rec(0, d)
    _MON_CACHE[key] = out
    return out


_IDX_CACHE: dict[tuple[int, int], dict[tuple[int, ...], int]] = {}


def mon_index(d: int, n: int = NV) -> dict[tuple[int, ...], int]:
    key = (d, n)
    if key not in _IDX_CACHE:
        _IDX_CACHE[key] = {m: i for i, m in enumerate(monomials(d, n))}
    return _IDX_CACHE[key]


# ---------------------------------------------------------------------------------------
# Sparse polynomials: dict {exponent tuple: coeff mod p}
# ---------------------------------------------------------------------------------------
def pclean(f: dict, p: int) -> dict:
    return {m: c % p for m, c in f.items() if c % p}


def padd(f: dict, g: dict, p: int, cg: int = 1) -> dict:
    h = dict(f)
    for m, c in g.items():
        h[m] = (h.get(m, 0) + cg * c) % p
    return {m: c for m, c in h.items() if c}


def pscale(f: dict, c: int, p: int) -> dict:
    return {m: (v * c) % p for m, v in f.items() if (v * c) % p}


def pmul(f: dict, g: dict, p: int) -> dict:
    if not f or not g:
        return {}
    h: dict = {}
    h_get = h.get
    g_items = list(g.items())
    for m1, c1 in f.items():
        m10, m11, m12, m13, m14, m15 = m1
        for m2, c2 in g_items:
            m = (m10 + m2[0], m11 + m2[1], m12 + m2[2],
                 m13 + m2[3], m14 + m2[4], m15 + m2[5])
            h[m] = h_get(m, 0) + c1 * c2
    return {m: c % p for m, c in h.items() if c % p}


def pdiff(f: dict, v: int, p: int) -> dict:
    h: dict = {}
    for m, c in f.items():
        if m[v]:
            mm = list(m)
            mm[v] -= 1
            h[tuple(mm)] = (h.get(tuple(mm), 0) + c * m[v]) % p
    return {m: c for m, c in h.items() if c}


def pdeg(f: dict) -> int:
    ds = {sum(m) for m in f}
    if not ds:
        return -1
    assert len(ds) == 1, "inhomogeneous polynomial"
    return ds.pop()


def peval(f: dict, x, p: int) -> int:
    s = 0
    for m, c in f.items():
        t = c
        for xi, e in zip(x, m):
            if e:
                t = t * pow(int(xi), e, p) % p
        s += t
    return s % p


def rand_form(d: int, p: int, rng: random.Random, density: float = 1.0) -> dict:
    f = {}
    for m in monomials(d):
        if density >= 1.0 or rng.random() < density:
            c = rng.randrange(p)
            if c:
                f[m] = c
    return f


def linform(coeffs, p: int) -> dict:
    f = {}
    for i, c in enumerate(coeffs):
        if c % p:
            e = [0] * NV
            e[i] = 1
            f[tuple(e)] = c % p
    return f


def to_json_poly(f: dict) -> list[list[int]]:
    return [list(m) + [int(c)] for m, c in sorted(f.items())]


def from_json_poly(lst) -> dict:
    return {tuple(t[:6]): int(t[6]) for t in lst}


def vec_of(f: dict, d: int, p: int) -> np.ndarray:
    idx = mon_index(d)
    v = np.zeros(len(idx), dtype=np.int64)
    for m, c in f.items():
        v[idx[m]] = c % p
    return v


def poly_of(v, d: int, p: int) -> dict:
    mons = monomials(d)
    return {mons[i]: int(c) % p for i, c in enumerate(v) if int(c) % p}


def ideal_degree_part(gens: list[dict], d: int, p: int) -> np.ndarray:
    """Rows spanning (gens)_d inside S_d (monomial coordinates), not reduced."""
    rows = []
    for g in gens:
        dg = pdeg(g)
        if dg > d or dg < 0:
            continue
        for m in monomials(d - dg):
            rows.append(vec_of(pmul(g, {m: 1}, p), d, p))
    if not rows:
        return np.zeros((0, len(monomials(d))), dtype=np.int64)
    return np.array(rows, dtype=np.int64)


# ---------------------------------------------------------------------------------------
# Modular linear algebra (numpy int64, p < 2^31 / safe for p < 65536 products)
# ---------------------------------------------------------------------------------------
def rref(M: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    A = np.array(M, dtype=np.int64) % p
    n, m = A.shape if A.ndim == 2 else (0, 0)
    piv = []
    r = 0
    for c in range(m):
        if r >= n:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        col = A[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            A[nzr] = (A[nzr] - np.outer(col[nzr], A[r])) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def rank_mod(M: np.ndarray, p: int) -> int:
    if M.size == 0:
        return 0
    return len(rref(M, p)[1])


def nullspace_right(M: np.ndarray, p: int) -> np.ndarray:
    """Basis (rows) of {x : M x = 0}."""
    M = np.array(M, dtype=np.int64) % p
    n, m = M.shape
    R, piv = rref(M, p)
    free = [c for c in range(m) if c not in set(piv)]
    basis = []
    for f in free:
        x = np.zeros(m, dtype=np.int64)
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-R[i, f]) % p
        basis.append(x)
    return np.array(basis, dtype=np.int64).reshape(len(basis), m)


def left_kernel(M: np.ndarray, p: int) -> np.ndarray:
    return nullspace_right(np.array(M, dtype=np.int64).T, p)


def row_space(M: np.ndarray, p: int) -> np.ndarray:
    if M.size == 0:
        return M.reshape(0, M.shape[1] if M.ndim == 2 else 0)
    return rref(M, p)[0]


def intersect_rowspaces(A: np.ndarray, B: np.ndarray, p: int) -> np.ndarray:
    """Rows spanning rowspace(A) intersect rowspace(B)."""
    A = row_space(A, p)
    B = row_space(B, p)
    if A.shape[0] == 0 or B.shape[0] == 0:
        return np.zeros((0, A.shape[1] if A.ndim == 2 else B.shape[1]), dtype=np.int64)
    # x A = y B  <=>  [x, y] [A; -B] = 0
    S = np.vstack([A, (-B) % p])
    K = left_kernel(S, p)
    if K.shape[0] == 0:
        return np.zeros((0, A.shape[1]), dtype=np.int64)
    X = K[:, : A.shape[0]]
    return row_space((X @ A) % p, p)


def det_mod(M: np.ndarray, p: int) -> int:
    A = np.array(M, dtype=np.int64) % p
    n = A.shape[0]
    det = 1
    for c in range(n):
        nz = np.nonzero(A[c:, c])[0]
        if nz.size == 0:
            return 0
        i = c + nz[0]
        if i != c:
            A[[c, i]] = A[[i, c]]
            det = -det
        piv = int(A[c, c])
        det = det * piv % p
        inv = pow(piv, p - 2, p)
        rows = np.arange(c + 1, n)
        if rows.size:
            f = (A[rows, c] * inv) % p
            A[rows] = (A[rows] - np.outer(f, A[c])) % p
    return det % p


def inv_mod(M: np.ndarray, p: int) -> np.ndarray:
    n = M.shape[0]
    A = np.hstack([np.array(M, dtype=np.int64) % p, np.eye(n, dtype=np.int64)])
    R, piv = rref(A, p)
    assert piv[:n] == list(range(n)), "matrix not invertible mod p"
    return R[:, n:]


def charpoly_mod(M: np.ndarray, p: int) -> list[int]:
    """Characteristic polynomial det(x I - M) coefficients (low to high) via Hessenberg reduction."""
    A = np.array(M, dtype=np.int64) % p
    n = A.shape[0]
    for k in range(n - 2):
        nz = np.nonzero(A[k + 1 :, k])[0]
        if nz.size == 0:
            continue
        i = k + 1 + nz[0]
        if i != k + 1:
            A[[k + 1, i]] = A[[i, k + 1]]
            A[:, [k + 1, i]] = A[:, [i, k + 1]]
        inv = pow(int(A[k + 1, k]), p - 2, p)
        for j in range(k + 2, n):
            f = int(A[j, k]) * inv % p
            if f:
                A[j] = (A[j] - f * A[k + 1]) % p
                A[:, k + 1] = (A[:, k + 1] + f * A[:, j]) % p
    # recurrence for charpoly of upper Hessenberg matrix
    polys = [[1]]
    for m in range(1, n + 1):
        # p_m(x) = (x - a_mm) p_{m-1} - sum_{i<m} a_{i m} prod_{j=i+1}^{m} h_{j,j-1} p_{i-1}
        prev = polys[m - 1]
        new = [0] * (m + 1)
        for i, c in enumerate(prev):
            new[i + 1] = (new[i + 1] + c) % p
            new[i] = (new[i] - int(A[m - 1, m - 1]) * c) % p
        prod = 1
        for i in range(m - 1, 0, -1):
            prod = prod * int(A[i, i - 1]) % p
            coef = int(A[i - 1, m - 1]) * prod % p
            if coef:
                for t, c in enumerate(polys[i - 1]):
                    new[t] = (new[t] - coef * c) % p
        polys.append(new)
    return polys[n]


# polynomial helpers over F_p (coefficient lists, low to high)
def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def upoly_mod(a, b, p):
    a = ptrim([x % p for x in a])
    b = ptrim([x % p for x in b])
    inv = pow(b[-1], p - 2, p)
    while len(a) >= len(b):
        f = a[-1] * inv % p
        s = len(a) - len(b)
        for i, c in enumerate(b):
            a[s + i] = (a[s + i] - f * c) % p
        a = ptrim(a)
    return a


def upoly_mul(a, b, p):
    out = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] = (out[i + j] + x * y) % p
    return ptrim(out)


def upoly_gcd(a, b, p):
    a = ptrim([x % p for x in a])
    b = ptrim([x % p for x in b])
    while b:
        a, b = b, upoly_mod(a, b, p)
    if a:
        inv = pow(a[-1], p - 2, p)
        a = [x * inv % p for x in a]
    return a


def upoly_powmod(base, e, mod, p):
    result = [1]
    base = upoly_mod(base, mod, p)
    while e:
        if e & 1:
            result = upoly_mod(upoly_mul(result, base, p), mod, p)
        base = upoly_mod(upoly_mul(base, base, p), mod, p)
        e >>= 1
    return result


def distinct_degree_profile(f, p):
    """Returns (squarefree?, list of (degree, number of irreducible factors of that degree))."""
    f = ptrim([x % p for x in f])
    df = ptrim([(i * c) % p for i, c in enumerate(f)][1:])
    sqfree = len(upoly_gcd(f, df, p)) == 1 if df else False
    prof = []
    g = f
    h = [0, 1]
    d = 0
    while len(g) > 1:
        d += 1
        h = upoly_powmod(h, p, g, p)
        diff = ptrim([(a - b) % p for a, b in itertools.zip_longest(h, [0, 1], fillvalue=0)])
        gg = upoly_gcd(g, diff, p) if diff else list(g)
        if len(gg) > 1:
            prof.append((d, (len(gg) - 1) // d))
            # divide g by gg
            q = []
            a = list(g)
            inv = pow(gg[-1], p - 2, p)
            out = [0] * (len(a) - len(gg) + 1)
            while len(a) >= len(gg):
                f0 = a[-1] * inv % p
                s = len(a) - len(gg)
                out[s] = f0
                for i, c in enumerate(gg):
                    a[s + i] = (a[s + i] - f0 * c) % p
                a = ptrim(a)
            g = ptrim(out)
            h = upoly_mod(h, g, p) if len(g) > 1 else h
        if 2 * (d + 1) > len(g) - 1 and len(g) > 1:
            prof.append((len(g) - 1, 1))
            break
    return sqfree, prof


# ---------------------------------------------------------------------------------------
# C++ wrappers
# ---------------------------------------------------------------------------------------
def run_hlab(mode: str, p: int, payload: dict, out_path: str | None = None, timeout: int = 1800) -> dict:
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        path = fh.name
    try:
        cmd = [str(HLAB), mode, str(p), path] + ([out_path] if out_path else [])
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        txt = proc.stdout.strip()
        res = json.loads(txt) if txt else {"status": "FAIL", "error": proc.stderr}
        res["_returncode"] = proc.returncode
        return res
    finally:
        os.unlink(path)


def read_hdump(path: str):
    raw = Path(path).read_bytes()
    hdr = np.frombuffer(raw[:16], dtype=np.int32)
    p, r6, r18, cnt = (int(x) for x in hdr)
    off = 16
    n6 = len(monomials(6))
    C6 = np.frombuffer(raw[off : off + n6 * r6 * 2], dtype=np.uint16).astype(np.int64).reshape(n6, r6)
    off += n6 * r6 * 2
    Hs = []
    for _ in range(cnt):
        H = np.frombuffer(raw[off : off + r6 * r18 * 2], dtype=np.uint16).astype(np.int64).reshape(r6, r18)
        off += r6 * r18 * 2
        Hs.append(H)
    return p, C6, Hs


def koszul_4x4(u: list[dict], v: list[dict], p: int):
    """Kernel convention (eval_blind_mf.py): A*B = B*A = (u0 v0 + u1 v1 + u2 v2) I_4."""
    u0, u1, u2 = u
    v0, v1, v2 = v
    neg = lambda f: pscale(f, p - 1, p)
    A = [[v0, v1, v2, {}], [neg(u1), u0, {}, v2], [neg(u2), {}, u0, neg(v1)], [{}, neg(u2), u1, v0]]
    B = [[u0, neg(v1), neg(v2), {}], [u1, v0, {}, neg(v2)], [u2, {}, v0, v1], [{}, u2, neg(u1), u0]]
    return A, B


def mf_block_json(A, B, weight: int = 1) -> dict:
    r = len(A)
    return {
        "weight": int(weight),
        "rank": r,
        "A": [[to_json_poly(A[i][j]) for j in range(r)] for i in range(r)],
        "B": [[to_json_poly(B[i][j]) for j in range(r)] for i in range(r)],
    }


def matmul_poly(A, B, p: int):
    n, m, k = len(A), len(B), len(B[0])
    out = [[{} for _ in range(k)] for _ in range(n)]
    for i in range(n):
        for j in range(k):
            acc: dict = {}
            for t in range(m):
                if A[i][t] and B[t][j]:
                    acc = padd(acc, pmul(A[i][t], B[t][j], p), p)
            out[i][j] = acc
    return out


def check_mf(A, B, F: dict, p: int) -> bool:
    r = len(A)
    for M in (matmul_poly(A, B, p), matmul_poly(B, A, p)):
        for i in range(r):
            for j in range(r):
                want = F if i == j else {}
                if pclean(M[i][j], p) != pclean(want, p):
                    return False
    return True


def fp_root_multiplicities(g, p):
    """Roots of g in F_p with multiplicities, plus degree of the cofactor without F_p roots."""
    g = ptrim([x % p for x in g])
    roots = {}
    changed = True
    while len(g) > 1 and changed:
        changed = False
        for t in range(p):
            val = 0
            for c in reversed(g):
                val = (val * t + c) % p
            if val == 0:
                # synthetic division by (x - t)
                out = [0] * (len(g) - 1)
                acc = 0
                for i in range(len(g) - 1, 0, -1):
                    acc = (acc * t + g[i]) % p
                    out[i - 1] = acc
                g = ptrim(out)
                roots[t] = roots.get(t, 0) + 1
                changed = True
                break
    return {int(k): int(v) for k, v in sorted(roots.items())}, len(g) - 1


def minimize_mf(A, B, p: int):
    """Cancel trivial summands (constant entries) of a graded matrix factorization A B = B A = F I.
    Returns (A', B', cancelled) with no nonzero constant entries left in A' or B'."""
    import copy
    A = copy.deepcopy(A)
    B = copy.deepcopy(B)
    cancelled = 0
    swapped = False

    def find_const(M):
        for i, row in enumerate(M):
            for j, f in enumerate(row):
                f = pclean(f, p)
                if f and pdeg(f) == 0:
                    return i, j, f[next(iter(f))]
        return None

    while True:
        hit = find_const(A)
        if hit is None:
            hitB = find_const(B)
            if hitB is None:
                break
            A, B = B, A
            swapped = not swapped
            hit = hitB
        i, j, c = hit
        cinv = pow(int(c), p - 2, p)
        r = len(A)
        for k in range(r):
            if k != i and pclean(A[k][j], p):
                f = pscale(A[k][j], cinv, p)
                A[k] = [padd(A[k][t], pmul(f, A[i][t], p), p, p - 1) for t in range(r)]
                for t in range(r):
                    B[t][i] = padd(B[t][i], pmul(B[t][k], f, p), p)
        for l in range(r):
            if l != j and pclean(A[i][l], p):
                g = pscale(A[i][l], cinv, p)
                for t in range(r):
                    A[t][l] = padd(A[t][l], pmul(A[t][j], g, p), p, p - 1)
                B[j] = [padd(B[j][t], pmul(g, B[l][t], p), p) for t in range(r)]
        A = [[A[a][b] for b in range(r) if b != j] for a in range(r) if a != i]
        B = [[B[a][b] for b in range(r) if b != i] for a in range(r) if a != j]
        cancelled += 1
    if swapped:
        A, B = B, A
    return A, B, cancelled
