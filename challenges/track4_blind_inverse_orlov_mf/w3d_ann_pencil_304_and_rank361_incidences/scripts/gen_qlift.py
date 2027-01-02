#!/usr/bin/env python3
"""gen_qlift.py: small integer characteristic zero fixtures for the exact Q lift.

Two families, both planted over Z and smooth at both p = 251 and p = 1009.

  qtwoatom_222_222   two disjoint (2,2,2) Koszul complete intersection surfaces on one smooth
                     sextic X = V(F) with F = u^T M u' over Z. The blind target is the exact
                     integral degree 12 form

                         P_target  =  -(c_1 J_1 + c_2 J_2),
                         J_a       =  det( d(u^(a)_0, u^(a)_1, u^(a)_2, g^(a)_0, g^(a)_1, g^(a)_2) / dx ),

                     which is exact in characteristic zero because the Kapustin-Li class of the
                     Koszul block of F = sum_i u_i g_i equals minus that determinant in R(F)_12.
                     The generators are put in the canonical reduced row echelon form of the net
                     before the determinant is taken, and the partner triple is the deterministic
                     particular solution of F = sum_i u_i g_i, so a solver that recovers the net as
                     a subspace reproduces the same J_a on the nose.

  qquartic_222_222   the cubic anchor free determinantal linkage F_1 = u^T M u' + lambda det(M^T)
                     over Z, with the rank 6 reduced Eisenbud factorization of the residual ideal
                     I_R = (w_0, w_1, w_2, D) of generator degrees (4,4,4,6) lifted to Q by CRT of
                     the deterministic modular construction, and the blind target taken from the
                     unreduced Kapustin-Li sum of that block, itself reconstructed by CRT.

Usage: python3 -B gen_qlift.py [tag ...]
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "scripts"))

from hlib import monomials, run_hlab, to_json_poly  # noqa: E402
from katom import is_regular_sequence  # noqa: E402
from qq import (atom_jacobian, clear_denominators, jac6, lcm_denominator,  # noqa: E402
                partner_exact, rref_frac, zadd, zclean, zdeg, zkoszul_block, zcheck_mf, zmod,
                zmul, zscale, zto_json)
from qlift import (EVAL_PRIMES, LIFT_PRIMES, kl_raw_mod, lift_residual_mf,  # noqa: E402
                   kernel_accept_mod)
from fractions import Fraction  # noqa: E402

KERNEL_PRIMES = EVAL_PRIMES


def small_form(d: int, rng: random.Random, lo: int = -2, hi: int = 2,
               density: float = 0.55) -> dict:
    f = {}
    for m in monomials(d):
        if rng.random() < density:
            c = rng.randint(lo, hi)
            if c:
                f[m] = c
    return f


def canonical_net(u: list[dict]) -> list[dict]:
    """Replace a triple of forms by the canonical reduced row echelon basis of its span."""
    d = zdeg(u[0])
    assert all(zdeg(f) == d for f in u)
    idx = {m: i for i, m in enumerate(monomials(d))}
    M = [[Fraction(0)] * len(idx) for _ in u]
    for i, f in enumerate(u):
        for m, c in f.items():
            M[i][idx[m]] = Fraction(c)
    R, piv = rref_frac(M)
    if len(R) != len(u):
        return []
    out = []
    mons = monomials(d)
    for row in R:
        out.append({mons[j]: row[j] for j in range(len(mons)) if row[j] != 0})
    return clear_denominators(out)


def smooth_at(F: dict, p: int, timeout: int = 300) -> bool:
    """Macaulay quotient tower smoothness at p, with a bounded budget.

    A badly degenerate draw can make the tower run far past the time a smooth sextic needs, so the
    call is bounded and a timeout is treated as a rejected attempt rather than as an answer.
    """
    import subprocess as _sp
    try:
        res = run_hlab("tower", p, {"F_monomials": to_json_poly(zmod(F, p))}, timeout=timeout)
    except _sp.TimeoutExpired:
        return False
    return bool(res.get("smooth"))


def coeff_bound(f: dict) -> int:
    return max((abs(int(c)) for c in f.values()), default=0)


# ---------------------------------------------------------------------------------------
# family 1: two Koszul atoms over Z
# ---------------------------------------------------------------------------------------
def build_qtwoatom(tag: str, cfg: dict) -> dict:
    t0 = time.time()
    for attempt in range(200):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        u = [small_form(2, rng) for _ in range(3)]
        up = [small_form(2, rng) for _ in range(3)]
        M = [[small_form(2, rng) for _ in range(3)] for _ in range(3)]
        if any(not f for f in u + up) or any(not M[i][j] for i in range(3) for j in range(3)):
            continue
        F: dict = {}
        for i in range(3):
            for j in range(3):
                F = zadd(F, zmul(zmul(M[i][j], u[i]), up[j]))
        if not F or zdeg(F) != 6:
            continue
        ucan, upcan = canonical_net(u), canonical_net(up)
        if not ucan or not upcan:
            continue
        ok = True
        for p in KERNEL_PRIMES:
            if not (is_regular_sequence([zmod(f, p) for f in ucan], p, dmax=6)
                    and is_regular_sequence([zmod(f, p) for f in upcan], p, dmax=6)):
                ok = False
                break
            if not smooth_at(F, p):
                ok = False
                break
        if not ok:
            continue
        a1 = atom_jacobian(ucan, F, LIFT_PRIMES[:4])
        a2 = atom_jacobian(upcan, F, LIFT_PRIMES[:4])
        if a1 is None or a2 is None:
            continue
        g1, J1 = a1
        g2, J2 = a2
        A1, B1 = zkoszul_block(ucan, g1)
        A2, B2 = zkoszul_block(upcan, g2)
        if not (zcheck_mf(A1, B1, F) and zcheck_mf(A2, B2, F)):
            continue
        k1, k2 = rng.randint(1, 5), rng.randint(1, 5)
        R = zadd(zscale(J1, -k1), zscale(J2, -k2))
        if not R:
            continue
        L = lcm_denominator(R)
        P_target = zscale(R, L)
        c1, c2 = k1 * L, k2 * L
        verd = {}
        for p in KERNEL_PRIMES:
            verd[str(p)] = kernel_accept_mod(F, P_target, [(A1, B1, c1), (A2, B2, c2)], p,
                                             cid=f"{tag}_p{p}")
        if any(v.get("status") != "PASS" or v.get("c_scale") != 1 or v.get("r12_mismatches") != 0
               for v in verd.values()):
            print(f"  [{tag}] attempt {attempt}: planted verdicts {verd}", flush=True)
            continue
        meta = {"tag": tag, "kind": "qtwoatom", "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "atoms": 2, "atom_ranks": [4, 4],
                "smooth_primes": KERNEL_PRIMES,
                "max_abs_coefficient": {"F": coeff_bound(F), "P_target": coeff_bound(P_target),
                                        "u": max(coeff_bound(f) for f in ucan),
                                        "up": max(coeff_bound(f) for f in upcan)},
                "planted_kernel_verdicts": verd,
                "build_seconds": round(time.time() - t0, 1)}
        hidden = {"u": [zto_json(f) for f in ucan], "up": [zto_json(f) for f in upcan],
                  "g1": [zto_json(f) for f in g1], "g2": [zto_json(f) for f in g2],
                  "M": [[zto_json(f) for f in r] for r in M],
                  "weights": [c1, c2], "denominator_scale": L,
                  "A1": [[zto_json(f) for f in r] for r in A1],
                  "B1": [[zto_json(f) for f in r] for r in B1],
                  "A2": [[zto_json(f) for f in r] for r in A2],
                  "B2": [[zto_json(f) for f in r] for r in B2]}
        return {"meta": meta,
                "blind": {"ring": "Z", "F1": zto_json(F), "P_target": zto_json(P_target)},
                "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


# ---------------------------------------------------------------------------------------
# family 2: cubic anchor free determinantal linkage over Z
# ---------------------------------------------------------------------------------------
def build_qquartic(tag: str, cfg: dict) -> dict:
    t0 = time.time()
    for attempt in range(200):
        rng = random.Random(cfg["seed"] + 977 * attempt)
        u = [small_form(2, rng) for _ in range(3)]
        up = [small_form(2, rng) for _ in range(3)]
        M = [[small_form(2, rng) for _ in range(3)] for _ in range(3)]
        if any(not f for f in u + up) or any(not M[i][j] for i in range(3) for j in range(3)):
            continue
        w = [dict() for _ in range(3)]
        F0: dict = {}
        for i in range(3):
            for j in range(3):
                t = zmul(M[i][j], u[i])
                w[j] = zadd(w[j], t)
                F0 = zadd(F0, zmul(t, up[j]))
        N = [[M[j][i] for j in range(3)] for i in range(3)]
        D = _zdet3(N)
        if not D or zdeg(D) != 6 or not F0:
            continue
        lam = rng.choice([1, -1, 2, -2])
        F1 = zadd(F0, zscale(D, lam))
        if not F1 or zdeg(F1) != 6:
            continue
        if not all(smooth_at(F1, p) for p in KERNEL_PRIMES):
            continue
        ucan = canonical_net(u)
        if not ucan:
            continue
        # the lifted block has a very small height, measured at 9 bits, so four
        # primes are ample and sixteen cost twenty six minutes for nothing
        lifted = lift_residual_mf(ucan, w, F1, LIFT_PRIMES[:6])
        if lifted is None:
            print(f"  [{tag}] attempt {attempt}: rational Eisenbud lift failed", flush=True)
            continue
        A, B, linfo = lifted
        if not zcheck_mf(A, B, F1):
            print(f"  [{tag}] attempt {attempt}: lifted block fails the identity over Q",
                  flush=True)
            continue
        # The unreduced Kapustin-Li sum of a rank 6 block is cubic in M = dA ^ dB and therefore
        # of degree six in the entries of the block, so its height over Q is about six times the
        # height of the lifted block and CRT of it needs far more primes than the block itself.
        # Measured below rather than reconstructed: the blind target of this family is supplied as
        # the canonical normal form of the class at each evaluation prime, computed by the kernel
        # from the rational block, so the class statement is modular while the factorization is
        # exact over Q. See REPORT.md section 6.4.
        heights = max(_height_bits(A), _height_bits(B))
        # Preferred: an exact integral blind target, the unreduced Kapustin-Li sum of the rational
        # block reconstructed adaptively across primes. It is cubic in M = dA ^ dB and therefore of
        # degree six in the entries of the block, so the number of primes it needs is about six
        # times what the block itself needs and is not known in advance; the adaptive
        # reconstruction accepts only when the candidate reduces correctly at a prime that took no
        # part in it. Fallback: the canonical normal form of the class at each evaluation prime.
        raw = kl_raw_mod(F1, [(A, B, 1)], LIFT_PRIMES[:24])
        targets = None
        if raw is not None:
            c1 = rng.randint(1, 5)
            L = lcm_denominator(raw)
            P_target = zscale(raw, c1 * L)
            weights = [c1 * L]
            verd = {str(p): kernel_accept_mod(F1, P_target, [(A, B, weights[0])], p,
                                              cid=f"{tag}_p{p}") for p in KERNEL_PRIMES}
        else:
            targets = {}
            for p in KERNEL_PRIMES:
                kl = compute_kl(zmod_block(A, p), zmod_block(B, p), zmod(F1, p), p)
                if kl is None:
                    targets = None
                    break
                targets[str(p)] = kl
            if targets is None:
                print(f"  [{tag}] attempt {attempt}: modular class computation failed", flush=True)
                continue
            P_target = None
            weights = [1]
            verd = {str(p): kernel_accept_mod(F1, _from_canon(targets[str(p)]), [(A, B, 1)], p,
                                              cid=f"{tag}_p{p}") for p in KERNEL_PRIMES}
        if any(v.get("status") != "PASS" or v.get("c_scale") != 1 or v.get("r12_mismatches") != 0
               for v in verd.values()):
            print(f"  [{tag}] attempt {attempt}: planted verdicts {verd}", flush=True)
            continue
        meta = {"tag": tag, "kind": "qquartic", "attempt": attempt,
                "seed": cfg["seed"] + 977 * attempt, "atoms": 1, "atom_ranks": [len(A)],
                "lambda": lam, "smooth_primes": KERNEL_PRIMES,
                "residual_generator_degrees": [zdeg(f) for f in w] + [zdeg(D)],
                "eisenbud": linfo,
                "max_abs_coefficient": {"F1": coeff_bound(F1),
                                        "P_target": (coeff_bound(P_target) if P_target
                                                     else None)},
                "rational_block_height_bits": heights,
                "class_is_modular_only": P_target is None,
                "planted_kernel_verdicts": verd,
                "build_seconds": round(time.time() - t0, 1)}
        hidden = {"u": [zto_json(f) for f in ucan], "up": [zto_json(f) for f in up],
                  "w": [zto_json(f) for f in w], "D": zto_json(D),
                  "M": [[zto_json(f) for f in r] for r in M], "weights": weights,
                  "A": [[zto_json(f) for f in r] for r in A],
                  "B": [[zto_json(f) for f in r] for r in B]}
        blind = {"ring": "Z", "F1": zto_json(F1)}
        if P_target is not None:
            blind["P_target"] = zto_json(P_target)
        else:
            blind["P_target_by_prime"] = targets
        return {"meta": meta, "blind": blind, "hidden": hidden}
    raise RuntimeError(f"{tag}: no instance found")


def _height_bits(Mx) -> int:
    """Largest bit length of a numerator or denominator in a matrix of rational polynomials."""
    b = 0
    for row in Mx:
        for f in row:
            for c in f.values():
                if isinstance(c, Fraction):
                    b = max(b, c.numerator.bit_length(), c.denominator.bit_length())
                else:
                    b = max(b, int(c).bit_length())
    return int(b)


def zmod_block(Mx, p: int):
    return [[zmod(f, p) for f in row] for row in Mx]


def _from_canon(mons) -> dict:
    return {tuple(t[:6]): int(t[6]) for t in mons}


def compute_kl(A, B, F: dict, p: int):
    """Canonical normal form in R(F)_12 of the Kapustin-Li class of one block, from the kernel."""
    from hlib import KERNEL, mf_block_json, to_json_poly
    import subprocess as _sp, tempfile as _tf
    payload = {"F_monomials": to_json_poly(F),
               "blocks": [mf_block_json(A, B, weight=1)]}
    with _tf.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(payload, fh)
        path = fh.name
    try:
        proc = _sp.run([str(KERNEL), "--compute-kl", str(p), path], capture_output=True,
                       text=True, timeout=3600)
        out = json.loads(proc.stdout)
    except Exception:
        return None
    finally:
        Path(path).unlink()
    return out.get("P_canonical_monomials") if out.get("status") == "OK" else None


def _zdet3(N):
    out: dict = {}
    for perm, sgn in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1),
                      ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        t = zmul(zmul(N[0][perm[0]], N[1][perm[1]]), N[2][perm[2]])
        if t:
            out = zadd(out, t, sgn)
    return zclean(out)


PROFILES = {
    "qtwoatom_222_222": {"kind": "twoatom", "seed": 5010011},
    "qtwoatom2_222_222": {"kind": "twoatom", "seed": 5030033},
    "qquartic_222_222": {"kind": "quartic", "seed": 5020022},
}
BUILDERS = {"twoatom": build_qtwoatom, "quartic": build_qquartic}


def main() -> int:
    tags = sys.argv[1:] or list(PROFILES)
    (HERE / "data").mkdir(exist_ok=True)
    for tag in tags:
        cfg = PROFILES[tag]
        print(f"building {tag} ({cfg['kind']}) ...", flush=True)
        out = BUILDERS[cfg["kind"]](tag, cfg)
        (HERE / "data" / f"{tag}.json").write_text(json.dumps(out))
        m = out["meta"]
        print(f"  [{tag}] built: atoms {m['atoms']}, ranks {m['atom_ranks']}, "
              f"max |coeff| {m['max_abs_coefficient']}, {m['build_seconds']} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
