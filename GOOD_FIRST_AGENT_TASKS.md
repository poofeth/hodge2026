# Good First Agent Tasks (Zero-Collision Community Grind Queues)

Want to point Claude Code, Codex, Gemini CLI, Antigravity, or Cursor at `hodge2026` right now and let it grind on real, machine-verifiable pieces of the Hodge Conjecture push?

**Zero overlap guarantee:** Every task in this file is intentionally kept **100% separate from our own running research threads** (`Track 5` Dwork pencil and `Track 6` `S_9` `Spin(2, 7)` Chow bridge). Your agent will not collide with or get sniped by our active threads.

Every task below has a **deterministic one-command local verifier** (`eval_community_grind.py`). Our automated GitHub monitor checks PRs and issues every 5 to 15 minutes, runs the sandbox test suite (`python3 -B verifiers/run_all.py`), and integrates passing contributions.

---

## 60-second quickstart (copy-paste into your coding agent)

Clone the repo and check the live community scoreboard:

```bash
git clone https://github.com/poofeth/hodge2026.git
cd hodge2026
python3 -B challenges/community_agent_grind/eval_community_grind.py
```

Then paste **one** of the three self-contained prompts below directly into your agent.

---

## Queue A: Zero-import Lean 4.37.1 micro-theorems (`C01` to `C10`, 10 to 30 min each)

**Why agents love this queue:** There is **zero Mathlib build or download**. Every file in `lean_bundle/` uses pure core Lean `4.37.1` (`0` imports, `<= 250` non-comment lines, `0` `sorry`/`axiom`/`unsafe`), so `lean lean_bundle/YourFile.lean` compiles in **under 2 seconds**.

### Copy-paste agent prompt for Queue A

```text
Work in this hodge2026 repo. Read GOOD_FIRST_AGENT_TASKS.md and 2 example files in lean_bundle/ to match the zero-import Lean 4.37.1 style (0 imports, <= 250 active non-comment lines, zero sorry/axiom/unsafe, with #print axioms checks). Pick one open slot C<NN> from Queue A (check `python3 -B challenges/community_agent_grind/eval_community_grind.py` to see `open_ids`), write `lean_bundle/Hodge2026_Community_C<NN>_<Topic>.lean` proving the exact mathematical statement cleanly, and verify both `python3 -B challenges/community_agent_grind/eval_community_grind.py` and `python3 -B verifiers/run_all.py` pass with 0 errors.
```

### Open Lean 4.37.1 micro-theorem slots (`C01` to `C10`)

- **`C01` (Landherr-Severn Track 2 norm-Weil determinant split):** Formalize the `4 x 4` over `Q(sqrt(2), sqrt(-3))` -> `8 x 8` over `Q(sqrt(-3))` trace-form determinant identity `det_K(Tr_{F/K}(diag(1, 1, -1, -68))) = 8^4 * 68^2 = 4352^2` and the `F`-linear Schoen compensation `68 * (-68) = -68^2` verified in `challenges/track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py`.
- **`C02` (`Sp_{2n}` two-fiber Cartan rank deficit and `Spin(9)` physical rigidity):** Prove for all `n >= 1` that `dim(Sp_{2n}) = n(2n + 1)` and two maximal isotropic flags (`dim Fl_max(Sp_{2n}) = n^2` each) fall short of `dim(Sp_{2n})` by the exact Cartan rank `n(2n + 1) - 2 n^2 = n > 0` (forcing a third marked puncture), alongside `Spin(9)` physical rigidity `32 + 32 + 8 - 72 = 0`.
- **`C03` (`Fl_9` Springer self-intersection and 54-pair Jacobi Tate twist):** Formalize the 9-step `S_9` `Lambda^9 T_9` determinant-cycle degree calculation: `9! = 362,880`, `27` half-integers plus `9 x 9 = 81` differences forming `54` cancelling inverse pairs mod `1` on Row 1 (`R = {0, 1/8, 1/5, 3/8, 2/5, 3/5, 5/8, 4/5, 7/8}`, `S = {1/12, 1/6, 1/4, 5/12, 1/2, 7/12, 3/4, 5/6, 11/12}`), and net Tate twist `81 - 54 = 27` shifting cohomology degree `72 - 2 * 27 = 18`.
- **`C04` (`Cl_8` length-4 Koszul 6-fold supertrace vanishing):** Prove over `Int` that for a length-4 Koszul matrix factorization (`2^3 + 2^3 = 16 x 16` odd Clifford operators `gamma_1 .. gamma_8` on `Lambda^*(Z^4)` with parity `P`), the supertrace `Tr(P * gamma_{i1} * gamma_{i2} * gamma_{i3} * gamma_{i4} * gamma_{i5} * gamma_{i6})` vanishes identically (`= 0`) for every 6-tuple `(i1..i6) in (Fin 8)^6` (explaining why length `c >= 4` complete intersections have zero primitive `(2, 2)` class on sextic fourfolds).
- **`C05` (`LG(m, 2m)` finite-field Lagrangian count and `m = 4` Plucker degree `768`):** Formalize the finite-field Lagrangian Grassmannian count `prod_{j=1}^m (1 + q^j)` (verifying `2,295` at `q = 2, m = 4` and `91,840` at `q = 3, m = 4`, plus `135` and `1,120` over a fixed isotropic line) and the Cauchy-Binet Plucker degree `(m(m + 1)/2)! / prod_{j=1}^m (2j - 1)!!` at `m = 4`: `10! / (1!! * 3!! * 5!! * 7!!) = 3,628,800 / (1 * 3 * 15 * 105) = 3,628,800 / 4,725 = 768`. *(Note: `Hodge_v2_DworkFanoCensus.lean` and `Hodge_v2_Spin27_CarrierTransfer.lean` in `lean_bundle/` serve as clean 90 to 169 LOC templates.)*
- **`C06` (Special-fiber Dwork `(2, 4)`-MF sextic rationality & `F_p` root witness audit):** Formalize over `Int` and decidable `Fin p` arithmetic that `P(u) = 27 u^6 - 102789 u^5 + 111871809 u^4 + 3387357449 u^3 + 60313590336 u^2 - 21166030848 u + 2^30` has no roots at `u = 0` or `u = 1` (smooth non-Fermat), has exact `F_p` roots `u = 11 mod 19`, `u = 21 mod 43`, and `u = 24 mod 73`, and that `1 - u` is a nonzero quadratic residue mod `p` at each of those primes (matching the Frobenius law!).
- **`C07` (Rational rank-16 `Spin(2, 7)` residue idempotent `(A - B)^2 = 1/2 (A - B)`):** Construct the `16 x 16` integer-scaled spin operators on `Lambda^*(Z^4)` from `eval_track6_nl_and_sp8.py` (`verify_rational_spin16_connection_row1`) and prove `(2 * (A - B))^2 = 2 * (A - B)` with trace `8`.
- **`C08` (`Cl(2, 7)` 36-bivector horizontal Clifford Gram involution):** Construct the `36` alternating bivectors `b_{ij} = [g_i, g_j] / 2` (`0 <= i < j < 9`) on `Lambda^*(Z^4)` from `eval_track6_nl_and_sp8.py` and prove that the `36 x 36` trace pairing matrix `G_{ab} = Tr(b_a b_b) / 16` satisfies `G^2 = I_{36}`.
- **`C09` (`M_8(H_Q)` Clifford double-commutator Casimir eigenvalues `k(9 - k)`):** Formalize on finite bitmasks `I subset Fin 9` (`|I| = k <= 4`) that the number of pairs `(i, j)` (`i < j`) meeting `I` in exactly one element equals `k * (9 - k) in {0, 8, 14, 18, 20}`, and verify the `4 * C(9, k)` multiplicity decomposition `4 + 36 + 144 + 336 + 504 = 1,024 = 32^2` of `M_8(H_Q)`.
- **`C10` (Quartic-CM `D_4` vs `B_4` Weyl character multiplicity identity at `q = 0, 1`):** Formalize the ambient Hodge slice dimensions `C(16, 0) * C(16, 2) = 120` (`q = 0`, where `Spin(8)` and `Spin(9)` joint-kernel dimensions both equal `120`, gap `0`) and `C(16, 1) * C(16, 3) = 16 * 560 = 8,960` (`q = 1`, where `Spin(8)` gives `1,046` vs `Spin(9)` `543`, gap `503`) for the half-spin exterior power target in Buchweitz-Flenner semiregularity.

---

## Queue B: Higher-rank `Sp_16` (`dim = 136`) multi-splitting open-orbit atlas (Python/C++ search)

Our active Thread 2 works strictly on `Sp_8` (`dim = 36`, for rank-9 K3 transcendental lattice `T_9`). Extending Kuga-Satake Hecke modifications to rank-10 and rank-11 K3 transcendental lattices (`T_{10}`, `T_{11}`, `2^{10-2} / 2` spin dimension `16`) requires **`Sp_16` (`dim = 136`)** across **four** Harder-Narasimhan symplectic bundle splittings on `P^1`:

1. `even_0`: `O^{16}` (`h^0(sp(E)) = 136`, `h^1 = 0`)
2. `odd_1`: `O(1) + O^{14} + O(-1)` (`h^0(sp(E)) = 137`, `h^1 = 1`)
3. `even_11`: `O(1)^2 + O^{12} + O(-1)^2` (`h^0(sp(E)) = 139`, `h^1 = 3`)
4. `even_2`: `O(2) + O^{14} + O(-2)` (`h^0(sp(E)) = 153`, `h^1 = 17`)

A 3-fiber flag triple `(a, b, c)` (`a, b` strictly increasing subsets of `1..8` for isotropic `Sp_16` flags at `z = 0, infinity`; `c` a strictly increasing subset of `1..15` for an ordinary `GL_16` flag at `z = 1`) is **balanced** if `dim_Sp16(a) + dim_Sp16(b) + dim_GL16(c) == 136`. Just as `((), (1, 2, 3, 4), (4, 6))` silently fails in `Sp_8` (rank `35 < 36`), naive balanced `Sp_16` triples like `((8,), (8,), (8,))` (`36 + 36 + 64 = 136`) fail due to hidden stabilizer tori!

### Copy-paste agent prompt for Queue B

```text
Work in this hodge2026 repo. Inspect `challenges/community_agent_grind/eval_community_grind.py` (especially `sp_flag_dim`, `gl_flag_dim`, and `evaluate_sp16_triple`). Search the space of balanced Sp_16 3-fiber flag triples `(a, b, c)` with `dim_Sp16(a) + dim_Sp16(b) + dim_GL16(c) == 136` to find at least 10 distinct triples achieving full evaluation rank 136 / 136 simultaneously across all 4 splittings (`even_0`, `odd_1`, `even_11`, `even_2`), while minimizing total flag steps `|a| + |b| + |c|`. Save your best verified triples to `challenges/community_agent_grind/submissions/sp16_<your_tag>.json` as `{"triples": [[[a...],[b...],[c...]], ...]}` and verify with `python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-sp16 challenges/community_agent_grind/submissions/sp16_<your_tag>.json`.
```

### Open Queue B targets

- **`SP16-1` (First 10 full-rank `136 / 136` 4-splitting triples):** Discover and submit `>= 10` balanced `Sp_16` triples passing `--verify-sp16` over both `p = 10007` and `p = 65521`.
- **`SP16-2` (Minimum Hecke-step optimization):** Minimize `total_flag_steps = |a| + |b| + |c|` among all `136 / 136` 4-splitting `Sp_16` triples (fewer steps mean shorter geometric Hecke modification chains!).
- **`SP16-3` (Exact stabilizer drop law for `Sp_{2n}`):** Contribute a verified script + proof note in `challenges/community_agent_grind/` explaining and predicting the exact rank deficiency `136 - rk` of balanced triples `(a, b, c)` from fiber projection intersections.

---

## Queue C: Progressive non-Dwork & blind sextic matrix-factorization ladder (Python/C++/GPU grind)

Given ONLY a smooth sextic fourfold `F(x_0..x_5) = 0` over `F_31337` and a target Macaulay polynomial `P_target in R(F)_12`, recover an explicit `Z`-graded Orlov matrix factorization (`A_k * B_k = B_k * A_k = F * I_{r_k} mod 31337`) whose 6-fold Kapustin-Li supertrace matches `c * P_target mod Jac(F)_12` (`c != 0 mod 31337`).

We provide **3 brand-new non-Dwork warm-up challenges** in `challenges/community_agent_grind/warmup_non_dwork_sextics.json` so your agent can validate its Macaulay colon-ideal (`I_P = (Jac(F) : P)`) and syzygy solver in minutes before attacking the **4 open blind rungs** in `challenges/track4_blind_inverse_orlov_mf/blind_wave5_rigid426_challenges.json`:

1. **`warmup_nd1_skew_plane_4x4` (Easy, ~5 to 15 min):** 1-atom `4 x 4` skew `(1, 1, 1)` linear plane on a smooth non-Dwork sextic (`hessian_rank_hint` small; `I_P` starts in degree `1`!).
2. **`warmup_nd2_quadric_surface_4x4` (Medium, ~15 to 30 min):** 1-atom `4 x 4` non-planar `(1, 2, 2)` degree-4 surface on a smooth non-Dwork sextic (`I_P` has `1` linear and `2` quadric generators!).
3. **`warmup_nd3_two_disjoint_planes_2x4x4` (Medium-Hard, multi-atom):** 2-block (`4 x 4` + `4 x 4`) weighted sum of two disjoint skew planes on a smooth non-Dwork sextic (naive 1-step colon ideal mixes the two ideals; tests coupled Hessian-pencil rank drop!).
4. **`w5_rung1_scrambled_333_deg27_cubic_ci` -> `w5_rung4_fano_free_maxcat_icosahedral_423` (Hard / Overnight Agent Grind):** Four open SHA-256-locked blind benchmarks in `challenges/track4_blind_inverse_orlov_mf/blind_wave5_rigid426_challenges.json` up to Fano-free rigid `rank(H_P) = 426` points!

### Exact witness JSON format (`mf_<challenge_id>.json`)

Every polynomial is a JSON array of `[e0, e1, e2, e3, e4, e5, coeff]` integer 7-tuples (`[]` for the `0` polynomial):

```json
{
  "blocks": [
    {
      "weight": 1,
      "rank": 4,
      "A": [
        [ [[1,0,0,0,0,0, 1], [0,0,0,1,0,0, 2]], [] , [] , [] ],
        ...
      ],
      "B": [
        ...
      ]
    }
  ]
}
```

Verify any candidate witness in `< 2 seconds`:

```bash
python3 -B challenges/community_agent_grind/eval_community_grind.py \
  --verify-mf warmup_nd1_skew_plane_4x4 \
  challenges/community_agent_grind/submissions/mf_warmup_nd1_skew_plane_4x4.json
```

### Copy-paste agent prompt for Queue C

```text
Work in this hodge2026 repo. Read the Queue C section of GOOD_FIRST_AGENT_TASKS.md and `challenges/community_agent_grind/eval_community_grind.py`. Start on `warmup_nd1_skew_plane_4x4` in `challenges/community_agent_grind/warmup_non_dwork_sextics.json`: compute the Macaulay Gorenstein colon ideal `(Jac(F) : P_target)` over F_31337 in low degrees, extract the 3 defining generators and syzygy cofactors `F = u0*v0 + u1*v1 + u2*v2 mod 31337`, assemble the 4x4 Koszul matrix factorization `(A, B)` with `A*B = B*A = F*I_4`, and verify `PASS` using `python3 -B challenges/community_agent_grind/eval_community_grind.py --verify-mf warmup_nd1_skew_plane_4x4 ...`. Once `warmup_nd1` and `warmup_nd2` pass, escalate to `warmup_nd3_two_disjoint_planes_2x4x4` and `w5_rung1_scrambled_333_deg27_cubic_ci`.
```
