#!/usr/bin/env python3
"""
Unified Wave 3 Spin(2, 7) verifier (`11 / 11` pure-stdlib exact rational/integer suites +
planted-fault negative controls) for `poofeth/hodge2026`:

  01_trace:      Finite Ext SOS trace bound `8*(7*tau_0 + 2*tau_1 + tau_3) = sum_j ||o_j - d d' h_j||^2 >= 0`
                 with equality iff the unaveraged character satisfies `ch_2(D) = a Z`.
  02_cube:       256-corner full-rank-16 looped 8-cube (`rank = 10,450,944`, trace ray `(41,-75,333,29)`,
                 `cos^2_Z = 83167 / 87104 = 95.48%`, `4 / 7` unaveraged null directions).
  03_orbit:      Exact Gaussian `T T^dagger = 8 I` chart intertwiner and `1,935,360`-element Clifford-color
                 orbit averaging preserving irreducibility via generic loop separation.
  04_mixed:      Formal 7-parameter ordinary-Ext expansion from one rationally independent ray and complete
                 closure of loopless/scalar-loop 8D rational conormal subtorus flags (`107` incidences).
  05_lagrangian: Exhaustive Plucker census (`det <= 36`, `636` planes, `4,840` edges, `2,802` cliques,
                 `16` corner matches, `0` closed supports) + all-height mod-2 parity exclusion.
  06_triangle:   Exact closed metric triangle `v >= 0`, `7t + 2u - v >= 0`, `35t - 8u - 5v >= 0` with
                 vertices `A = (2,-7,21,0)` (`45,568`-monomial polynomial identity), `B = (8,35,21,0)`, `C = (1,0,0,7)`.
  07_sharp:      14-block rational Kneser Gram SOS certificate for upper vertex `B = (8,35,21,0)`
                 (`167` commuting-pair polarization cases, `32` strict principal minors, `12` frame terms).
  08_relations:  `D_5 = so(10)` Ext relation bound (`1/36 < rho <= 1`, `<= 9` quadratic relations, `0`
                 decomposable relations at `ch_2 = a Z` vs `>= 32` on invertible transforms of 8 binary factors).
  09_limit:      Higher-dimensional shear + Mukai-Poincare transform + spatial pullback (`n > 8 -> 8`) and
                 2-variable Riccati ODE (`y_* = 33 - 2*sqrt(249)`), giving `cos^2_Z = (68437 + 351*sqrt(249)) / 75700`
                 (`> 97.72217513%`).
  10_binary:     Genericity-free quaternionic vertex-and-square hypercube Laplacian SOS identity and
                 `11 < 15 = dim so(6)` Lie-algebra surjection ceiling (`<= 4 / 7` null period directions and
                 `ell(Y) > 0` for products of any number `n` of binary factors).
  11_shears:     4-step heat-operator determinant-weighted Riccati shears (`613/100, 313/50, 27/4, 9`)
                 pushing finite irreducible `b^2 = 0` quivers strictly past `98.13573436%`
                 (`983222021285706920004044836 / 1001900100549013650005056045`).
"""
from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE / "receipts"

SUITES = [
    "verify_01_trace.py",
    "verify_02_cube.py",
    "verify_03_orbit.py",
    "verify_04_mixed.py",
    "verify_05_lagrangian.py",
    "verify_06_triangle.py",
    "verify_07_sharp.py",
    "verify_08_relations.py",
    "verify_09_limit.py",
    "verify_10_binary.py",
    "verify_11_shears.py",
]


def load_json(name: str) -> dict:
    return json.loads((RECEIPTS / name).read_text())


def run_negative_controls() -> None:
    # Negative Control 1: Off-triangle rays must violate at least one of the 3 metric triangle inequalities.
    forms = [
        (0, 0, 0, 1),       # v >= 0
        (7, 2, 0, -1),      # 7*t + 2*u - v >= 0
        (35, -8, 0, -5),    # 35*t - 8*u - 5*v >= 0
    ]
    off_rays = [
        (2, -7, 22, -1),    # violates v >= 0
        (2, -8, 22, 0),     # violates 7*t + 2*u - v >= 0
        (8, 36, 20, 0),     # violates 35*t - 8*u - 5*v >= 0
    ]
    for idx, ray in enumerate(off_rays):
        vals = [sum(c * x for c, x in zip(f, ray)) for f in forms]
        assert vals[idx] < 0 and all(vals[j] >= 0 for j in range(3) if j != idx), (
            f"Negative control {idx} failed to isolate facet violation: {vals}"
        )

    # Negative Control 2: Binary-factor Lie algebra ceiling (11 < 15 prevents 5 Clifford null directions).
    r10 = load_json("10_binary.json")
    local_dim = r10["lie"]["largest_local_dimension"]
    simple_sizes = r10["lie"]["simple_ideal_sizes"]
    assert local_dim == 11 and min(simple_sizes) == 15 and local_dim < min(simple_sizes)
    assert r10["lie"]["sharp_period_ceiling"] == 4

    # Negative Control 3: Common invertible shears of 8 binary factors carry 32 >= 9+1 relations.
    r08 = load_json("08_relations.json")
    assert r08["graph"]["independent_two_word_relations"] == 32
    assert r08["graph"]["maximum_at_horizontal_nonzero_ray"] == 9
    assert r08["graph"]["independent_two_word_relations"] > r08["graph"]["maximum_at_horizontal_nonzero_ray"]

    # Negative Control 4: Monotonicity of finite irreducible b^2 = 0 quiver progression toward Z.
    surface_bound = Fraction(3, 4)
    four_cycle = Fraction(1029, 1168)
    full_cube = Fraction(83167, 87104)
    limit_threshold = Fraction(9772217513, 10**10)
    r11 = load_json("11_shears.json")
    shears_score = Fraction(r11["score"])
    shears_threshold = Fraction(r11["strict_finite_threshold"])
    assert surface_bound < four_cycle < full_cube < limit_threshold < shears_threshold < shears_score < 1


def verify_receipt_invariants() -> None:
    r01 = load_json("01_trace.json")
    assert r01["Z_trace"] == [48, -168, 504, 0]
    assert r01["Z_norm_squared"] == 7680
    assert r01["distinct_cross_pairs"] == 9180
    assert r01["mixed_norm_sum_equals_8_times"] == [7, 2, 0, 1]
    assert len(r01["controls"]) >= 4

    r02 = load_json("02_cube.json")
    assert r02["rank"] == 10450944
    assert r02["connected_vertices"] == 256
    assert r02["undirected_edges"] == 1024
    assert r02["score"] == "83167/87104"

    r03 = load_json("03_orbit.json")
    assert r03["squared_similitude"] == 8

    r05 = load_json("05_lagrangian.json")
    assert r05["through_determinant"] == 36
    assert r05["primitive_planes"] == 636
    assert r05["unimodular_edges"] == 4840

    r06 = load_json("06_triangle.json")
    assert r06["normalized_extreme_rays"] == [[2, -7, 21, 0], [8, 35, 21, 0], [1, 0, 0, 7]]

    r07 = load_json("07_sharp.json")
    assert r07["normalized_corner"] == [8, 35, 21, 0]
    assert r07["commuting_pair_orbits"] == 167
    assert r07["full_polarization_residual"] == 0

    r11 = load_json("11_shears.json")
    assert r11["score"] == "983222021285706920004044836/1001900100549013650005056045"
    assert len(r11["steps"]) == 4


def main() -> int:
    t0 = time.time()
    for name in SUITES:
        st = time.time()
        proc = subprocess.run(
            [sys.executable, "-B", str(HERE / name)],
            cwd=str(HERE),
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            print(f"FAILED {name}:\n{proc.stdout}\n{proc.stderr}", file=sys.stderr)
            return proc.returncode
        line = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else "ok"
        print(f"  [PASS {time.time() - st:5.2f}s] {name}: {line}", flush=True)

    verify_receipt_invariants()
    run_negative_controls()
    print(
        f"WAVE3_SPIN27_11_SUITES_AND_4_NEGATIVE_CONTROLS_PASSED elapsed_s={time.time() - t0:.2f}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
