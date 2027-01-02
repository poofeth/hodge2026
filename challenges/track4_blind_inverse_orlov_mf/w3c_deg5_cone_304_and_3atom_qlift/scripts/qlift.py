#!/usr/bin/env python3
"""qlift.py: exact characteristic zero lifting of blind modular recovery.

Every step of the blind cascade that this thread lifts is a deterministic function of the input
reduced modulo p: the graded annihilator, its reduced row echelon basis, the quadratic syzygy
module, the minimal rank syzygy and its entry span, the intersection with the net ideal, and the
Eisenbud homotopies are all plain linear algebra with a fixed pivot order and no prime dependent
randomness. The recovered objects at two different primes are therefore reductions of one and the
same object over Q whenever both primes are good, and CRT across several primes followed by
half modulus rational reconstruction returns that object exactly. Nothing is accepted on the
strength of the reconstruction: every lifted object is verified over Q by exact arithmetic, and
then independently modulo the two evaluation primes by the C++20 kernel.

The one place where a naive lift would break is an unordered pair. The blind two atom cascade
returns the two hidden nets in whatever order the eigenvalue probe happens to produce, and that
order is not prime independent. The fix used here is to lift, instead of the ordered pair, the
two dimensional commutant algebra span(I, e) spanned by the identity and the projection onto the
first summand. Swapping the two summands sends e to I - e and leaves that algebra fixed, so it is
a canonical object, and the idempotents are recovered from it over Q by one quadratic solve.
"""
from __future__ import annotations

import json
import subprocess
import tempfile
from fractions import Fraction
from pathlib import Path

import numpy as np

from hlib import KERNEL, monomials, rref
from qq import (clear_denominators, frac_to_mod, nullspace_frac, rational_reconstruct, rref_frac,
                zadd, zclean, zmod, zto_json, crt_pair)

EVAL_PRIMES = [251, 1009]
LIFT_PRIMES = [
    65521, 65519, 65497, 65479, 65449, 65447, 65437, 65423,
    65419, 65413, 65407, 65393, 65381, 65371, 65357, 65353,
    65327, 65323, 65309, 65293, 65287, 65269, 65267, 65257,
    65239, 65213, 65203, 65183, 65179, 65173, 65171, 65167,
    65147, 65141, 65129, 65123, 65119, 65111, 65101, 65099,
    65089, 65071, 65063, 65053, 65033, 65029, 65027, 65011,
    65003, 64997, 64969, 64951, 64937, 64927, 64921, 64919,
    64901, 64891, 64879, 64877, 64871, 64853, 64849, 64817,
    64811, 64793, 64783, 64781, 64763, 64747, 64717, 64709]


# ---------------------------------------------------------------------------------------
# kernel wrappers over Z
# ---------------------------------------------------------------------------------------
def kernel_accept_mod(F: dict, P_target: dict, blocks, p: int, cid: str = "qlift") -> dict:
    """Reduce an integral or rational instance modulo p and ask the kernel to accept it."""
    from w3lib import kernel_eval
    bl = [([[zmod(f, p) for f in row] for row in A], [[zmod(f, p) for f in row] for row in B],
           int(w) % p) for (A, B, w) in blocks]
    ev = kernel_eval(zto_json(zmod(F, p)), zto_json(zmod(P_target, p)), bl, p, cid=cid)
    return {k: ev.get(k) for k in ("status", "total_rank", "c_scale", "r12_mismatches")}


def kl_raw_one(F: dict, blocks, p: int) -> dict | None:
    """The unreduced weighted Kapustin-Li sum in S_12 modulo p, from the kernel."""
    from hlib import mf_block_json, to_json_poly
    payload = {"F_monomials": to_json_poly(zmod(F, p)), "emit_raw": True,
               "blocks": [mf_block_json([[zmod(f, p) for f in row] for row in A],
                                        [[zmod(f, p) for f in row] for row in B],
                                        weight=int(w) % p) for (A, B, w) in blocks]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        path = fh.name
    try:
        proc = subprocess.run([str(KERNEL), "--compute-kl", str(p), path],
                              capture_output=True, text=True, timeout=3600)
        out = json.loads(proc.stdout)
    except Exception:
        return None
    finally:
        Path(path).unlink()
    if out.get("status") != "OK" or "P_raw_monomials" not in out:
        return None
    return {tuple(t[:6]): int(t[6]) for t in out["P_raw_monomials"]}


def kl_raw_mod(F: dict, blocks, primes: list[int], start: int = 8):
    """CRT the unreduced Kapustin-Li sum across primes into an exact rational degree 12 form.

    Adaptive: primes are added one at a time and a reconstruction is attempted from the eighth
    prime on; it is accepted only when the reconstructed rational form reduces correctly at the
    next prime, which did not take part in it. The Kapustin-Li sum is cubic in the entries of the
    matrix M = dA ^ dB and therefore of degree six in the entries of the block, so its height is
    about six times the height of the block and the number of primes needed is not known in
    advance.
    """
    res: list[dict] = []
    used: list[int] = []
    for p in primes:
        r = kl_raw_one(F, blocks, p)
        if r is None:
            continue
        res.append(r)
        used.append(p)
        if len(used) < start + 1:
            continue
        cand = crt_polynomial(res[:-1], used[:-1])
        if cand is None:
            continue
        if zmod(cand, used[-1]) == {k: v % used[-1] for k, v in res[-1].items() if v % used[-1]}:
            return cand
    return None


# ---------------------------------------------------------------------------------------
# CRT of polynomials, matrices of polynomials and subspaces
# ---------------------------------------------------------------------------------------
def crt_polynomial(mods: list[dict], primes: list[int]):
    """Rational polynomial whose reduction modulo primes[i] is mods[i]."""
    keys = set()
    for m in mods:
        keys |= set(m)
    out: dict = {}
    for k in sorted(keys):
        r, M = mods[0].get(k, 0) % primes[0], primes[0]
        for i in range(1, len(primes)):
            r, M = crt_pair(r, M, mods[i].get(k, 0) % primes[i], primes[i])
        v = rational_reconstruct(r, M)
        if v is None:
            return None
        if v:
            out[k] = v
    return out


def crt_matrix_of_polynomials(mods: list, primes: list[int]):
    """Entrywise CRT of a list of equally shaped matrices of sparse polynomials."""
    n = len(mods[0])
    m = len(mods[0][0])
    if any(len(Mx) != n or any(len(r) != m for r in Mx) for Mx in mods):
        return None
    out = [[None] * m for _ in range(n)]
    for i in range(n):
        for j in range(m):
            f = crt_polynomial([Mx[i][j] for Mx in mods], primes)
            if f is None:
                return None
            out[i][j] = f
    return out


def crt_subspace(mods: list[np.ndarray], primes: list[int]):
    """CRT of a subspace presented by its reduced row echelon basis at each prime.

    The pivot columns have to agree across primes; a prime where they do not is a bad prime for
    this object and the lift refuses rather than guessing.
    """
    piv = None
    rows = []
    for Mx, p in zip(mods, primes):
        R, pv = rref(Mx % p, p)
        if piv is None:
            piv = pv
        elif pv != piv:
            return None, {"error": "pivot columns differ across primes", "pivots": [piv, pv]}
        rows.append(R)
    if any(r.shape != rows[0].shape for r in rows):
        return None, {"error": "row echelon shapes differ across primes"}
    rec = reconstruct_int_array(rows, primes)
    if rec is None:
        return None, {"error": "rational reconstruction failed"}
    return rec, {"pivots": piv, "shape": list(rows[0].shape)}


def reconstruct_int_array(mods: list[np.ndarray], primes: list[int]):
    flat = [m.reshape(-1) for m in mods]
    n = flat[0].size
    out = np.empty(n, dtype=object)
    res = [int(x) % primes[0] for x in flat[0]]
    M = primes[0]
    for k in range(1, len(primes)):
        res = [crt_pair(res[i], M, int(flat[k][i]) % primes[k], primes[k])[0] for i in range(n)]
        M *= primes[k]
    for i in range(n):
        v = rational_reconstruct(res[i], M)
        if v is None:
            return None
        out[i] = v
    return out.reshape(mods[0].shape)


def check_reduction(X, mod_expected: np.ndarray, p: int) -> bool:
    """The reconstructed rational object reduces to the modular one at an unused prime."""
    red = frac_to_mod(X, p) % p
    R1, pv1 = rref(red, p)
    R2, pv2 = rref(mod_expected % p, p)
    return pv1 == pv2 and bool(np.array_equal(R1 % p, R2 % p))


def rows_to_forms(X, d: int) -> list[dict]:
    """Rows of a rational matrix in monomial coordinates, as polynomials with cleared
    denominators."""
    mons = monomials(d)
    out = []
    for row in np.array(X, dtype=object):
        f = {mons[j]: row[j] for j in range(len(mons)) if row[j]}
        out.append(f)
    return clear_denominators(out)


# ---------------------------------------------------------------------------------------
# lifting the deterministic Eisenbud construction
# ---------------------------------------------------------------------------------------
def lift_residual_mf(u: list[dict], w: list[dict], F: dict, primes: list[int]):
    """Rational rank 6 reduced Eisenbud factorization of I_R = (w, det N) with w = N u.

    The modular construction in linkage.py and w3lib.build_residual_mf has no randomness and a
    fixed pivot order, so running it at every prime and CRT-ing the entries returns the rational
    factorization. The result is accepted only after A B = B A = F I is checked exactly over Q by
    the caller.
    """
    from hlib import check_mf, minimize_mf, pclean, pdeg
    from w3lib import build_residual_mf
    As, Bs, infos, good = [], [], [], []
    for p in primes:
        try:
            A, B, data = build_residual_mf([zmod(f, p) for f in u], [zmod(f, p) for f in w],
                                           zmod(F, p), p)
        except Exception:
            continue                       # a bad prime for this object, skipped not guessed
        if not check_mf(A, B, zmod(F, p), p):
            continue
        Am, Bm, canc = minimize_mf(A, B, p)
        if not check_mf(Am, Bm, zmod(F, p), p):
            continue
        degs = sorted({pdeg(f) for r in Am + Bm for f in r if pclean(f, p)})
        if not set(degs) <= {1, 2, 3, 4, 5}:
            continue
        As.append(Am)
        Bs.append(Bm)
        good.append(p)
        infos.append({"raw_rank": len(A), "reduced_rank": len(Am), "cancelled_units": int(canc),
                      "entry_degrees": degs, "betti": data["betti"],
                      "E_degrees": data["E_degrees"]})
    if len(good) < 4:
        return None
    keep = [i for i, inf in enumerate(infos)
            if inf["reduced_rank"] == max(set(x["reduced_rank"] for x in infos),
                                          key=[x["reduced_rank"] for x in infos].count)]
    As = [As[i] for i in keep]
    Bs = [Bs[i] for i in keep]
    good = [good[i] for i in keep]
    infos = [infos[i] for i in keep]
    Aq = crt_matrix_of_polynomials(As, good)
    Bq = crt_matrix_of_polynomials(Bs, good)
    if Aq is None or Bq is None:
        return None
    info = dict(infos[0])
    info["primes_used"] = len(good)
    info["primes_skipped"] = len(primes) - len(good)
    return Aq, Bq, info


# ---------------------------------------------------------------------------------------
# the commutant encoding of an unordered splitting
# ---------------------------------------------------------------------------------------
def commutant_encoding(N: np.ndarray, T1: np.ndarray, T2: np.ndarray, p: int):
    """RREF of span(I, e) in End(N), with e the projection onto T_1 along T_2.

    Ordering free: swapping T_1 and T_2 replaces e by I - e and fixes the algebra.
    """
    from w3lib import solve_affine
    m = N.shape[0]
    basis = np.vstack([T1, T2]) % p
    coords = []
    for r in basis:
        x, _ = solve_affine(N.T % p, r % p, p)
        if x is None:
            return None
        coords.append(x)
    C = np.array(coords, dtype=np.int64) % p          # rows: the two summands in the N basis
    if C.shape != (m, m):
        return None
    from hlib import inv_mod
    try:
        Cinv = inv_mod(C, p)
    except AssertionError:
        return None
    k = T1.shape[0]
    Pi = np.zeros((m, m), dtype=np.int64)
    for i in range(k):
        Pi[i, i] = 1
    e = (Cinv @ Pi % p) @ C % p
    rows = np.vstack([np.eye(m, dtype=np.int64).reshape(1, -1), e.reshape(1, -1)]) % p
    R, _ = rref(rows, p)
    return R


def split_from_commutant(Cq, m: int):
    """Idempotents of a rational two dimensional commutative subalgebra of End(F^m)."""
    rowsq = np.array(Cq, dtype=object)
    if rowsq.shape[0] != 2:
        return None
    Y = rowsq[1].reshape(m, m)
    Idm = np.array([[Fraction(1) if i == j else Fraction(0) for j in range(m)]
                    for i in range(m)], dtype=object)
    # Y satisfies a quadratic; its eigenvalues are the two values of the idempotent coordinate
    Y2 = _matmul_frac(Y, Y)
    sol = _solve_two(Y2, Y, Idm, m)
    if sol is None:
        return None
    a, b = sol                                   # Y^2 = a Y + b I
    disc = a * a + 4 * b
    r = _frac_sqrt(disc)
    if r is None:
        return None
    lam1 = (a + r) / 2
    lam2 = (a - r) / 2
    if lam1 == lam2:
        return None
    E1 = _scale_frac(_sub_frac(Y, _scale_frac(Idm, lam2)), Fraction(1) / (lam1 - lam2))
    E2 = _sub_frac(Idm, E1)
    return E1, E2


# ---------------------------------------------------------------------------------------
# the two atom lift
# ---------------------------------------------------------------------------------------
def two_atom_nets_mod(F: dict, P_target: dict, p: int, dump_path: str):
    """Blind two atom recovery modulo p, with the two nets put in a prime independent order.

    The cascade returns the two hidden nets in whatever order the eigenvalue probe produced, which
    is not prime independent. Each net is a three dimensional subspace of S_2, so its reduced row
    echelon pivot columns are an invariant of the subspace and agree with the pivots over Q at
    every good prime. Sorting the pair by that pivot tuple therefore fixes one and the same order
    at every prime, with no appeal to anything outside the blind data.
    """
    from multi import solve_two_atom
    from hlib import from_json_poly, vec_of
    rep = solve_two_atom(zto_json(zmod(F, p)), zto_json(zmod(P_target, p)), p, dump_path,
                         verbose=False)
    if rep.get("status") != "ok":
        return None, {k: rep.get(k) for k in ("status", "annihilator_dims", "hessian_rank",
                                              "net_candidates")}
    nets = []
    for at in rep["atoms"]:
        forms = [from_json_poly(t) for t in at["gens"]]
        Mx = np.array([vec_of(f, 2, p) for f in forms], dtype=np.int64)
        R, piv = rref(Mx, p)
        if R.shape[0] != 3:
            return None, {"status": "net is not three dimensional"}
        nets.append((tuple(piv), R))
    nets.sort(key=lambda t: t[0])
    if nets[0][0] == nets[1][0]:
        return None, {"status": "the two nets share their pivot columns at p = %d" % p}
    info = {"annihilator_dims": rep.get("annihilator_dims"),
            "hessian_rank": rep.get("hessian_rank"),
            "routes": rep.get("net_candidates", {}).get("routes"),
            "candidate_pairs": rep.get("net_candidates", {}).get("candidate_pairs"),
            "pivots": [list(nets[0][0]), list(nets[1][0])]}
    return [nets[0][1], nets[1][1]], info


def lift_two_atom(F: dict, P_target: dict, primes: list[int], dump_dir: str,
                  check_prime: int | None = None, verbose: bool = True, tag: str = "qlift"):
    """Exact characteristic zero recovery of the two hidden Koszul atoms from (F, P_target) over Q.

    Runs the blind cascade at every prime, lifts each net by CRT of its reduced row echelon basis,
    checks the lift by reducing it at a prime that was not used, and then finishes entirely over Q:
    the partner triple, the rank 4 factorization, the Jacobian determinant class and the weights
    are all exact rational objects, and A B = B A = F I_4 is verified symbolically.
    """
    from qq import atom_jacobian, zkoszul_block, zcheck_mf, zadd, zscale
    rep: dict = {"primes": list(primes), "per_prime": {}}
    mods: list[list[np.ndarray]] = []
    for p in primes:
        nets, info = two_atom_nets_mod(F, P_target, p, f"{dump_dir}/{tag}_{p}.hdump")
        rep["per_prime"][str(p)] = info
        if nets is None:
            rep["status"] = f"blind cascade failed at p = {p}"
            return rep
        mods.append(nets)
        if verbose:
            print(f"    p = {p}: nets recovered, pivots {info['pivots']}, hessian rank "
                  f"{info['hessian_rank']}", flush=True)
    lifted = []
    for j in range(2):
        Xq, sub = crt_subspace([m[j] for m in mods], primes)
        rep[f"net{j + 1}_lift"] = sub
        if Xq is None:
            rep["status"] = f"rational reconstruction of net {j + 1} failed"
            return rep
        lifted.append(Xq)
    if check_prime is not None:
        nets_c, _ = two_atom_nets_mod(F, P_target, check_prime,
                                      f"{dump_dir}/{tag}_chk_{check_prime}.hdump")
        if nets_c is None:
            rep["status"] = "the independent check prime failed the cascade"
            return rep
        rep["check_prime"] = check_prime
        rep["check_prime_agrees"] = all(
            check_reduction(lifted[j], nets_c[j], check_prime) for j in range(2))
        if not rep["check_prime_agrees"]:
            rep["status"] = "the lift disagrees with the independent check prime"
            return rep
    atoms = []
    for j in range(2):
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
    # exact rational weights: P_target = sum_a w_a (-J_a)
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


def _fit_weights_exact(cols: list[dict], target: dict):
    """Solve target = sum_a w_a cols[a] over Q exactly, by one pivot read off and a full check."""
    keys = sorted(set().union(*[set(c) for c in cols]) | set(target))
    rows = [[Fraction(c.get(k, 0)) for c in cols] + [Fraction(target.get(k, 0))] for k in keys]
    R, piv = rref_frac(rows)
    n = len(cols)
    if n in piv:
        return None
    w = [Fraction(0)] * n
    for i, c in enumerate(piv):
        if c < n:
            w[c] = R[i][n]
    acc: dict = {}
    for c, wa in zip(cols, w):
        if wa:
            acc = zadd(acc, {m: v * wa for m, v in c.items()})
    if zclean(acc) != zclean(target):
        return None
    return w


def _matmul_frac(A, B):
    m = A.shape[0]
    out = np.empty((m, m), dtype=object)
    for i in range(m):
        for j in range(m):
            s = Fraction(0)
            for k in range(m):
                s += Fraction(A[i, k]) * Fraction(B[k, j])
            out[i, j] = s
    return out


def _sub_frac(A, B):
    m = A.shape[0]
    out = np.empty((m, m), dtype=object)
    for i in range(m):
        for j in range(m):
            out[i, j] = Fraction(A[i, j]) - Fraction(B[i, j])
    return out


def _scale_frac(A, c):
    m = A.shape[0]
    out = np.empty((m, m), dtype=object)
    for i in range(m):
        for j in range(m):
            out[i, j] = Fraction(A[i, j]) * c
    return out


def _solve_two(target, X, Y, m):
    """Solve target = a X + b Y over Q for scalars a, b."""
    rows = []
    for i in range(m):
        for j in range(m):
            rows.append([Fraction(X[i, j]), Fraction(Y[i, j]), Fraction(target[i, j])])
    R, piv = rref_frac(rows)
    if piv[:1] != [0] or 2 in piv:
        # either inconsistent or a is not determined
        if 2 in piv:
            return None
    a = b = Fraction(0)
    for i, c in enumerate(piv):
        if c == 0:
            a = R[i][2]
        elif c == 1:
            b = R[i][2]
    chk = [[Fraction(X[i, j]) * a + Fraction(Y[i, j]) * b for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(m):
            if chk[i][j] != Fraction(target[i, j]):
                return None
    return a, b


def _frac_sqrt(x: Fraction):
    if x < 0:
        return None
    n, d = x.numerator, x.denominator
    rn, rd = _isqrt_exact(n), _isqrt_exact(d)
    if rn is None or rd is None:
        return None
    return Fraction(rn, rd)


def _isqrt_exact(n: int):
    if n < 0:
        return None
    r = int(n ** 0.5)
    for c in (r - 2, r - 1, r, r + 1, r + 2):
        if c >= 0 and c * c == n:
            return c
    import math
    r = math.isqrt(n)
    return r if r * r == n else None
