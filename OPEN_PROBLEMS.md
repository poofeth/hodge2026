# Four open collaborative targets for the Rational Hodge Conjecture

Each target below represents the exact verified frontier reached across Waves 1 to 5. Every target pairs with an executable baseline script under `challenges/` so contributors and automated research agents can test candidate witnesses locally and in GitHub Actions CI.

---

## Target 1: Unbranched two-surface Clifford correspondence `Theta_a` or `GFGA` Hilbert-polynomial bound for `Xi`

- **Verifier:** `python3 -B challenges/track1_spin27_clifford_and_gfga/eval_track1_spin27.py`
- **Mathematical objective:** Prove rational algebraicity of the `Spin(2, 7)`-invariant quartic Hodge class `Xi in H^{2,2}(B, Q)` on a very general fiber of the 7-parameter family of 16-dimensional abelian varieties `B` (which implies the Rational Hodge Conjecture on all powers of every classical Mumford fourfold with split corestriction).
- **Three equivalent positive routes proved in Wave 5:**
  1. **Unbranched two-surface correspondence:** On the 20-dimensional quaternion-twisted quotient `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>` (`b != a`) over the level-3 (`T_9 / 3 T_9`) or principally polarized mod-2 (`w^2 = a_3 f_0 D / R^3`, `chi(s) = (-1)^e Q_1^a Q_2^b`) global family, construct an algebraic cycle or derived object realizing `Theta_a = sum_{i<j} s_i s_j (t_i (x) t_j - t_j (x) t_i) (x) Psi J_i J_j Q_a in H^6(S_9^2 x B, Q)`, which satisfies `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`.
  2. **Non-`SO(16)`-invariant horizontal cycle on `B^k`:** Construct one horizontal algebraic cycle on any power `B^k` whose spin-module tensor projection is not invariant under `SO(16)` (for example a global 7-fold of class `d L^[9] + c D`, where `D * D = 225,280 Xi + 1,239,040 L^[2]`). Its rotation Gram operator on `Lambda^3 V_9` (`dim = 84`) automatically projects out `Xi`.
  3. **Uniform Hilbert-polynomial bound on formal determinantal jets:** Across the simultaneous flat integral determinantal jet lifts `Z_+^{(m)} - Z_-^{(m)} = Xi` over `Qbar[t_1..t_7] / (t_1..t_7)^{m+1}` (`m >= 1`), prove a uniform upper bound `(N_m, t_m) <= (N_0, t_0)` on the auxiliary bundle rank and ample twist. By Noetherian stabilization of constructible Hilbert-scheme jet images, Grothendieck `GFGA` (EGA III.5.4.1), and Artin approximation, uniform boundedness is logically equivalent to global rational algebraicity of `Xi`.

---

## Target 2: Extending non-bundle derived complexes from 4 to 8 parameters on non-split quartic-CM eightfolds

- **Verifier:** `python3 -B challenges/track2_nonsplit_eightfold_complex/eval_track2_eightfold.py`
- **Mathematical objective:** On the 8-parameter `F`-linear Weil eightfold family over `Q(sqrt(2), sqrt(-3))` with Hermitian polarization `h = (1, 1, -1, -68)`, construct a global algebraic cycle or derived perfect complex realizing the Weil class `W = X + 68 Y`.
- **Exact constraints any construction must respect:**
  - Every vector bundle of rank `1 <= R <= 7` is blocked at `r_2 <= 104`.
  - At rank `8`, the unique full-support character `8 * w42_d68` (`r_2 = 100`, `BG = 26,112 > 0`) admits **no** slope-semistable torsion-free sheaf (ruled out by Bando-Siu admissible Hermitian-Einstein metrics, flat Bochner vanishing, and the 3D spherical site moment contradiction `E[tr A^3] = 1632 != 0`) and **no** locally free filtration with a line, projectively flat, or `theta`-only linear-factor graded piece (`17`-adic Newton valuations `v_17(b_{ij}) = 1_{i<4} + 1_{j<4}`).
  - Virtual-rank-8 two-term perfect complexes `E (+) F[1]` exist analytically over a 4-parameter product subdomain (`1,584` nonzero coordinates verified) and lift to every finite jet order in all `8` directions. Extending a non-bundle perfect complex analytically or algebraically across `k in {5, 6, 7, 8}` parameters is the open target.

---

## Target 3: Smooth `Q(t)`-irreducible residual liaison surfaces for Long's 151 global directions

- **Verifier:** `python3 -B challenges/track3_long_global151_smooth_liaison/eval_track3_long_liaison.py`
- **Mathematical objective:** On Long's sextic fourfold family `X_t subset P^5` over `Q(t)`, all `983 / 983` local flat `(2, 2)` directions now have Singular-certified smooth mixed complete-intersection surface representatives (`(1,1,1)`, `(3,4,3)`, `(3,2,3)`, `(2,4,3)`, `(5,2,3)`, `(1,4,3)`, `(1,5,3)`) over the branch tower, and their Galois-orbit sums span all `151` global `Q(t)`-rational Hodge directions under `(Z/3)^4 x S_3` (order `486`).
- **Why naive orbit unions fail smoothness:** Conjugate planes intersect along lines (`6 P . P' = -25`, intersection number `-4`), generic conjugate `(3, 3, 4)` surfaces intersect in points, and all `216` pairwise-disjoint smooth `(1, 1, 3)` conjugate pairs have opposite primitive classes (`6 P . P' = -225 = -6 P . P`, spanning `0` dimensions).
- **Concrete goal:** Use residual algebraic liaison (`Y' = (G_1 = G_2 = G_3 = 0) \ cup_{g in O} S_g`) over `F_{1021}(t)` (`t = 340`) and `F_{1069}(t)` (`t = 409`) to construct smooth `Q(t)`-irreducible surfaces spanning all `151` global directions.

---

## Target 4: Asymmetric trivial-stabilizer `[6, 21, 56]` Fano-plane-free full-rigid `426 / 426` blind matrix factorization

- **Verifier:** `python3 -B challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py --self-check`
- **Mathematical objective:** Given only `(F, P_target in R(F)_12)` on a smooth `GL_6(F_p)`-scrambled sextic fourfold `Z = {F = 0} subset P^5`, reconstruct polynomial matrix factorizations `A_m * B_m = B_m * A_m = F * I_{r_m}` whose weighted Kapustin-Li supertrace equals `c * P_target mod Jac(F)_12` (`c != 0 mod p`).
- **Current Wave 5 `2000 / 2000` reference marks:**
  - `w5_rung1_scrambled_333_deg27_cubic_ci` (`p = 157`, `hrank = 141`): `1` block, `total_rank = 4`.
  - `w5_rung2_mixed_galois_112_plus_planes` (`p = 157`, `hrank = 318`): `7` blocks, `total_rank = 56`.
  - `w5_rung3_fano_free_deg3_galois_rigid_426` (`p = 109`, `F_2 = 0`, `hrank = 426 / 426`): `13` blocks, `total_rank = 156` (proved minimal across `791,350` cubic-orbit unions).
  - `w5_rung4_fano_free_maxcat_icosahedral_423` (`p = 109`, `cats = [6, 21, 56]`, `F_2 = 0`, `hrank = 423 / 426`): `15` blocks, `total_rank = 60`.
- **Two open sub-challenges:**
  1. Construct a smooth sextic fourfold over `F_p` simultaneously achieving `cats = [6, 21, 56]`, exhaustive `F_2(F_p) = 0`, full rigid `rank(H_P) = 426 / 426` (`ker(H_P) = {0}`), and **trivial `GL_6` stabilizer** (`dim ker(M_F) = 0` modulo scalars, closing the `378 -> 426` or `423 -> 426` asymmetric gap).
  2. Develop a blind polynomial-time or sub-exponential syzygy / coupled Hessian-pencil inversion algorithm that recovers `Q^2 = F I_{2r}` when `ker(H_P) = {0}`, `C_{3,3}(F)` has full rank `56`, and `Aut(F) = {1}`.

---

## Target 5 (Added Dec 31, 2026): Characteristic-0 Hodge-level-4 Dwork sextic pencil multi-prime algebraization and 55-parameter monic Fano covers

- **Verifier:** `python3 -B challenges/track5_dwork_level4_and_monic_fano/eval_track5_dwork_level4.py`
- **Background:** See [docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md](docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md). On the Dwork sextic fourfold pencil `F_psi = x_0^6 + ... + x_5^6 - 6 psi x_0...x_5` (`h^{4,0} = 1`), `1,170` to `1,290` primitive `(2, 2)` Hodge classes persist across every `psi` (including `360` explicit 1D `G_D`-character blocks `P_a = x^(a-1)` where `a` permutes `(1, 2, 3, 3, 4, 5)`), while `0 / 109,350` planes, `(2, 2, 3)` complete intersections, and coordinate-`P^3` sections survive even to first order.
- **Concrete goals:**
  1. **Multi-prime or symbolic `Qbar(psi)` non-Koszul matrix factorizations on Dwork size-1 blocks:** By Chevalley constructibility + Orlov + Polishchuk-Vaintrob, `HC(lambda)` holds in characteristic zero if and only if graded matrix factorizations `A B = B A = F_psi I_r` of one fixed shape realize `c P_a mod Jac(F_psi)_12` at infinitely many primes `p == 1 mod 6`. Because length `c >= 4` Koszul supertraces vanish identically, use `G_D`-equivariant symmetry, degree `7..10` colon syzygies `(Jac(F_psi) :_S P_a)` (`+90 / +222 / +346` Hilbert escape), and non-Koszul `(1, 5)` Ulrich, `(2, 4)`, or `(3, 3)` blocks across primes `p` (or over `Qbar(psi)`) to construct uniform-shape matrix factorizations for the Dwork-persistent classes.
  2. **55-parameter and 20-parameter monic Fano cover exhaustion (`X_L = {H(x) + L(x, u)^{6/d} = 0} subset P^5`, `d in {2, 3}`):** Verify the `299`-class transfer on non-cyclic perturbations and formalize the single-node discriminant / Picard-Lefschetz exhaustion theorem `Hdg^2(X_L) = q_L^* Hdg^2(W) = Alg^2(X_L)` for very general monic `L`.

---

## Target 6 (Added Dec 31, 2026): Square-class rank-8 Noether-Lefschetz divisor semiregularity and sparse `S_9` `Spin(9)`-rigid `Sp_8` bundle modifications

- **Verifier:** `python3 -B challenges/track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py`
- **Background:** See [docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md](docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md). In `T_9 ~= U^2 + <-1>^4 + <-2>`, every square-class divisor `D_v = v^perp` (`q(v) = -2 n^2`) carries the rank-8 Kuga-Satake theorem (`Xi|_{D_v}` algebraic with bounded degree) while shrinking `dim Hdg^2(B_t)` `1,200x` from `14,400` at `E_i^16` down to `12` (`9` exceptional). Simultaneously, `S_9` contains `7` sparse 5-monomial rank-9 hypergeometric subpencils (`6` finite-boundary with full `O(2, 7)` monodromy) where the 16D spinor local system `W_16` is physically rigid in `Spin(9)` (`32 + 32 + 8 - 72 = 0`) and balanced in Langlands-dual `Sp_8` (`16 + 20 = 36 = dim Sp_8`).
- **Concrete goals:**
  1. Compute `dim Ext^2(E_t, E_t)` and the full Buchweitz-Flenner Atiyah-trace rank of `sigma : Ext^2(E_t, E_t) -> sum_q H^{q,q+2}(B_t)` for a non-direct-sum `S_{22}` Killing-square convolution complex `E_t` on `B_t = A_t^+ x A_t^-` (`t in D_v`), testing full injectivity (`ker sigma = 0`, which propagates `Xi` across all `7` parameters).
  2. Construct the algebraic 9-surface determinant `delta = det(T_9) in H^{18}(S_{9,lambda}^9, Q)` via length-9 Hecke modifications across the `7` sparse `S_9` pencils and test `Sp_8` (`36 / 36` open-orbit parabolic flag) isotropic-incidence modifications over `P^1` to realize `W_16` and `Theta_a` geometrically.
