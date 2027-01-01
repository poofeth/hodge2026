# Wave 2m: All-order eightfold Maurer-Cartan closure, curved `45`-degree diamond `8(1 - z^2)^2` law, and coupled `D_4` `39 / 11` ceiling

## Epistemic grading and prior-art attributions

Every claim in this document carries one of four epistemic grades:

- `[T1]` Exact mathematical proof, quiver path theorem, or rational polynomial identity.
- `[T2]` Machine-checked Python and C++20 verification with explicit planted-fault negative controls.
- `[T3]` Exact structural scope boundary separating formal/Fock closure from compact global descent.
- `[T4]` Research roadmap note.

Prior-art attributions:

- **Mukai (1981)**, **Polishchuk (2003)**, and **Kontsevich and Soibelman (2001)** for Fourier-Mukai transforms, homological perturbation, and Stasheff `A_infty` / Kuranishi Maurer-Cartan equations on complex tori.
- **Buchweitz and Flenner (2003)** and **Chatzistamatiou (2008)** for higher-Chern semiregularity maps `exp(-omega)`.
- **Verbitsky (1996)** and **Markman (2025)** for hyperholomorphic bundles and slope-stable derived deformations.

Executable verifiers and receipts:

- `challenges/track2_nonsplit_eightfold_complex/verify_wave2m_allorder_mc_and_curved_diamond.py`
- `challenges/track2_nonsplit_eightfold_complex/f2a_diamond_zcurve_verifier.cpp`
- `challenges/track2_nonsplit_eightfold_complex/verify_wave2m_coupled_d4_and_kuranishi_contraction.py`
- `challenges/track2_nonsplit_eightfold_complex/receipts/wave2m_a_t4m_receipt.json`
- `challenges/track2_nonsplit_eightfold_complex/receipts/wave2m_b_t4m_receipt.json`
- `challenges/track6_nl_divisor_and_sparse_s9_sp8/wave3_spin27_cone_and_shears/verify_52_zeros.py`

---

## 1. Hypothesis H4.2: Amplitude-`4` termination, acyclic polynomial `D(eps)^2 == 0` closure, and bidirectional Kuranishi contraction on the `338`-component eightfold complex (`[T1]`, `[T2]`, `[T3]`)

Wave 2l lifted higher-Chern `A X B^T = 0` balancing to a globally connected `338`-component `95,744`-line-bundle pure-integer `Z[sqrt(2)]` unit-multiplicity differential complex on `A_a x A_b` with `m_3 = m_4 = 0`. Two independent Wave 2m verifiers close all higher Fock Maurer-Cartan orders `m_k` (`k >= 5`):

1. **Exact amplitude-`4` termination (`k_max = 4`) and Koszul `5`-face `m_5` cancellation (`[T1]`, `[T2]`):** On `Core (+K)`, internal `K^*_base` amplitude is `3` (`q in {0, 1, 2, 3}`), with `(Delta p, Delta_K)` shifts `d_K = (+1, +1)`, `F_{21} = (+1, 0)`, and `B_{ij} = (+1, +2)`. Exhaustive DAG path enumeration finds `24, 30, 24, 8` paths at lengths `k = 1, 2, 3, 4` and **`0` paths at `k >= 5`** (`B F B` carries `Delta_K = 4 > 3`, and all `337` inter-component bridges have max crossing length `4`). On Koszul `5`-faces inside the `6`- and `8`-cubes, all four `m_5` tree branches cancel over `S_5` (`120` permutations) to `4.15e-19` (`k23`) and `1.02e-20` (`k14`), with planted `1`-permutation sign-flip faults at `5.93e-4` and `5.83e-5`.
2. **Acyclic bivariate polynomial Maurer-Cartan closure `D(eps)^2 == 0` (`[T1]`, `[T2]`):** On the acyclic `338`-component witness (`B_{12} = B_{11} = 0`, preserving all `95,744 / 95,744` distinct line bundles, `0 / 621` non-`ch_2` Chern coordinates with `c_W = 622,561,765,883,904,000`, `0 / 576` `A X B^T`, `337` positive-definite bridges, and `dim End_{theta, slope-pres} = 1`), exact bivariate cocycles (`sol_biv`, `B^1_biv`, `v_R_biv`, `w_L_biv` vanishing at `z_1 != w_1` to `6.84e-16` to `1.03e-17`) and full `60`-row `C_{B22}` (`2,940` equations, residual `1.29e-13`) make the degree-`2` operator `D(eps) = D_0 + eps D_1 + eps^2 D_2` satisfy `D(eps)^2 == 0` identically through `eps^infty` (checked explicitly through `eps^{10}`).
3. **Bidirectional `Core (+K)` `u_b^2` repair and analytic Kuranishi contraction (`[T1]`, `[T2]`):** On the bidirectional core (`B_{12} != 0`), `M(W(t); t) B(t) = 0` is strictly linear in `B(t)` and polynomial of degree `<= 3` in `t`, while all `b`-theta derivatives factor through a `19`-dimensional subspace (`rank(P_27) = 19`). Accounting for the quadratic `u_b^2` moment opens exact `1,024 / 1,024` static solutions at `r = 54 to 59` on `E^*_conn(4, 64)` (`r = 59` residual `1.30e-16`), and diagonal preconditioning plus thin-SVD Woodbury contraction certifies analytic Neumann convergence (`||K_coup||_2 = 0.242 to 0.327 < 1`, coupled residuals `1.25e-16` to `4.26e-16` across `r = 43 to 59`).
4. **Exact remaining analytic step (`[T3]`):** Both results hold in the Bargmann-Fock / Beltrami model; replacing Fock primitives `h_1, h_2` by the compact `Lambda`-quasi-periodic theta-Fourier Hodge-Green operator `G_Lambda = dbar^* Delta_{dbar}^{-1}` on `X_t = C^8 / Lambda` simultaneously across all `4` transverse parameters `t in C^4` (`8 / 8` non-split period space) is the active Wave 2n target.

---

## 2. Hypothesis H1: Codim-2 jump exclusion, curved `45`-degree diamond `8(1 - z^2)^2` law, single-vertex packet reducibility, and coupled `D_4` `39 / 11` ceiling (`[T1]`, `[T2]`)

1. **Unconditional exclusion of codimension-2 jump arrows `f_2` (`[T1]`, `[T2]`):** On the non-product `45`-degree diamond `{0, V_A, V_B, Q^2}`, `0 <-> Q^2` has curvature signature `(2, 2, 0)` (`Ext^1 = 0`), **`0 / 1,331`** derived shift tuples `(0, s_A, s_B, s_Q) in {0} x [-5, 5]^3` support bidirectional codim-1 returns with `f_2 in Ext^2`, and formal degree-`1` `f_2, g_2` arrows inject `8 n_V ||f_2||^2` codim-1 cross-block error with `0.0` effect on the four `2`-step blocks.
2. **Curvature-activated chiral vanishing at `n_V = 2, C = 2 z (Z - X)` and universal `8(1 - z^2)^2` pencil law (`[T1]`, `[T2]`):** Across general symmetric curvature `C = alpha Z + beta X + gamma I`, returning diagonal blocks allow a unique nonzero ray: `n_V = 2` and `C = 2 z (Z - X)`. Along this ray,
   `||b(z)^2 + o_c(z)||^2 = 4 ||E(z)||^2 = (1 - z^2)^2 (L_{20} + L_{02}) + (1 + z)^4 L_{AB} + (1 - z)^4 L_{BA}`,
   and portable C++20 Stiefel optimization (`f2a_diamond_zcurve_verifier.cpp`) verifies `min ||b(z)^2 + o_c(z)||^2 == 8(1 - z^2)^2` across `D = 4, 8`. At `z = +-1`, an explicit `(U_{12} x U_{12})`-invariant rank-`2` frame drives all `16` matrix blocks of `b^2 + o_c` and `{b, b^nat}` to `6.06e-19` with `dim End(b) = 1` (planted fault `128.0`), solving the curved ray `b(s) = sqrt(|s|/2) b_*` while ruling out flat-to-curved linear pencils (`z != +-1`).
3. **Exact-scope negative results on single-vertex `PACKETS.md` sharing and coupled `D_4` product sites (`[T1]`, `[T2]`):**
   - *Single-vertex articulation reducibility:* When two packet summands `P_1, P_2` share only one cut line vertex `*` on a triangle-free bipartite quiver (`384 / 192` incidences at `(0,0), (1,5), (3,12)`), every nonlinear `b^2 = -o_D` deformation preserves the proper subrepresentation `I_1 = (P_1 \ {*}) (+) K_2^{out}` (`dim End >= 2`), and `Ext^1_{(b_0)}(P_2, P_1) = 0` on all `48 / 48` vertices of `INTEGRAL.md`.
   - *Coupled rank-`448` `D_4` product-site ceiling (`verify_wave2m_coupled_d4_and_kuranishi_contraction.py` and `verify_52_zeros.py`):* Direct summation over `48^3 = 110,592` corners proves `A(U) = 3 I_2 - d(U) / w(U)` is the normalized `(P, Q)` covariance matrix (`ch_2 = a Z` requires `A(U) = 3 I_2`, `tr(A) = 6`, whereas `A(U) = 0` is the `rank(U) = 1` singular limit giving `cos^2_Z = 196 / 205`), and proves `tr(A(U)) <= 39 / 11 < 6` (`||d / w||_F^2 >= 729 / 121`) across `n = 2 to 5` coupled `D_4` sites.
   - *Concrete structures left open (`[T3]`, `[T4]`):* Biconnected packet overlaps sharing `>= 2` distinct line vertices `(*_1, *_2)`, irreducible symmetric/Schur powers `Sym^n D` (`cos^2_Z > 99.8979734%`), and multi-site couplings of non-product zero-neutral-line 8D `E_8 / D_8` seeds (`Seed 1`, `Seed 2`) remain open.
