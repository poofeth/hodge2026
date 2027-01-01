# Wave 2c Thread 4c Report: `4 / 7 -> 5, 6, 7 / 7` Yoneda lifting ceilings, constructive `5 / 7` `Herm_2(C)` reduction, and `T_9` K3 similarity audit against `Artsemyeu 2612.13168` and `OpenAI Sept 30`

Date: 2026-12-31.
Model slot: Gemini 4 Neon (XHigh), Wave 2c Thread 4c.
Primary verifier: `challenges/track1_spin27_clifford_and_gfga/verify_wave2c_bott_and_t9_artsemyeu.py` (`exit 0`, pure Python stdlib, `9 / 9` checks passed in `8.25s`).
Verification receipt: `challenges/track1_spin27_clifford_and_gfga/receipts/wave2c_t4c_receipt.json`.

## Executive summary

This report resolves both `Hypothesis H1` (`Spin(2, 7)` quartic class `Xi`) targets assigned to Wave 2c Thread 4c.

1. **Target 1 (Pushing `4 / 7 -> 5, 6, 7 / 7` on the all-orders Yoneda equation `b^2 = -o_A`):**
   - **`[T2]` Impossibility of upgrading `FOURPLANE.md` by replacing only the `24` split `J`-initial lines:** In `E_ext = E_{72} (+) E_{24}`, the `72` active lines alone carry obstruction Gram matrix `diag(24576, 24576, 18432, 18432, 18432)` (compared to `diag(0, 0, 6144, 6144, 6144)` on `U24`). All `2,376` matrix differences between distinct six-line blocks have exact symmetric rank `4`, and all `864` differences between `U72` and `U24` have exact rank `8`, so `Ext^1 = Ext^2 = Ext^3 = 0` across blocks. Inside each six-line block `E_{6,v}`, `Proj(Pi_v) * {C_a, S} * Proj(Pi_v) = 0` identically for `a in {3, 4, 5}`, while every internal `Ext^1` arrow squares strictly into `F(Sym^2(Pi_v))`. Replacing only `U24` by any disconnected `8`-line, `16`-line, or rank-2 semi-homogeneous block therefore remains locked at `4 / 7`.
   - **`[T2]` Universal semi-homogeneous index floor and stable-surface `Ext^1` rigidity:** Inside `NS(E_i^{16})_R` (dimension `256`), the hyperholomorphic subspace `H_136` has real dimension `136 = 36 + 36 + 36 + 28`, of which exactly `36` (`i * X (x) Sym_8`) are killed by both `g_0` and `g_1`. Every hyperholomorphic Hermitian matrix `H_M = -i eps M` satisfies `H_M eps = -eps conj(H_M)`, forcing paired `+/- lambda` eigenvalues and Morse index `q(H_M) = rank(H_M) / 2`. By Mukai's isogeny theorem for semi-homogeneous bundles, any two hyperholomorphic semi-homogeneous vector bundles `F_1, F_2` of arbitrary ranks `r_1, r_2 >= 1` and distinct slopes satisfy `min {k : Ext^k(F_1, F_2) != 0} = rank(H_2 - H_1) / 2`. Moreover, by Kunneth on `E_i^2 x E_i^2`, any two slope-0 stable non-trivial bundles `F_1, F_2` pulled back from distinct hyperholomorphic `E_i^2` quotients satisfy `H^0(F_1^v) = H^0(F_2) = 0` and therefore `Ext^1_{B_0}(q_1^* F_1, q_2^* F_2) = 0`.
   - **`[T2]` Exact Bott-periodicity / quaternionic commutant ceiling `d_max(2m)` for hyperholomorphic quotients `B_0 -> A_{2m}`:** For `d` independent spin lowerings in `span(g_0, ..., g_6)`, the commutant `E_d = End_{Cl_{0,d} (x) H}(C^{16})` has exact real dimensions `128, 64, 32, 16, 8, 4, 4` for `d = 1, ..., 7`. In particular:
     - product-elliptic surface quotients (`2m = 2`, `E_i^2`) have sharp ceiling `d_max = 3 / 7` (attained by `SYMMETRIC.md` Section 2);
     - abelian fourfold quotients (`2m = 4`, `E_i^4`) have sharp ceiling `d_max = 4 / 7` (`E_4 ~= M_4(R)`, attained by `FOURPLANE.md`);
     - abelian eightfold quotients (`2m = 8`, `E_i^8`) have sharp ceiling `d_max = 5 / 7` (`E_5 ~= M_2(C)`);
     - at `d = 6` and `d = 7`, `E_6 = E_7 ~= H` (`span_R(IIII, IIIJ, IIJX, IIJZ)`) is a division algebra with zero nontrivial idempotents, so NO proper hyperholomorphic quotient (`2m < 16`) can move across `6 / 7` or `7 / 7` directions.
   - **`[T2]` Hopf-fibration Block-2 leakage and minimal step-depth floors:** For the three division algebras `K = R, C, H` (`(n, k, d) = (2, 2, 4), (4, 3, 5), (8, 5, 7)`), `Sym_n(R)` splits as `Herm_2(K) (+) Block_2` with dimensions `3 = 3 + 0`, `10 = 4 + 6`, and `36 = 6 + 30`. Every rank-1 projector `P_v = v v^t` has exact universal Frobenius-squared leakage `0`, `1/2`, and `3/4` into `Block_2` respectively. Every nonzero element of `Herm_2(C)` has rank `2` or `4` (zero internal `Ext^1`), and every nonzero element of `Herm_2(H)` has rank `4` or `8` (zero internal `Ext^{1,2,3}`). Subtracting `m` rank-1 projectors from `l I_n` cannot annihilate even a single direction `A in C_k` unless `m >= n / 2` (`m_min = 1` at `d = 4`, `m_min = 2` at `d = 5`, `m_min = 4` at `d = 7`), isolating why `FOURPLANE.md`'s 1-step bipartite butterfly works at `4 / 7` and why `5 / 7` requires at least a 3-layer (`>= 2`-step) non-involution extension or a non-semi-homogeneous bundle on `E_i^8`.
   - **`[T1]` / `[T2]` Constructive new `5 / 7` reduction onto `E_i^8` via `Herm_2(C)` projections:** Inside `E_5 ~= M_2(C)`, the three mutually anticommuting symmetric involutions `U in {IIX, IIZ, IJJ}` commute with all five lowerings `g_0, g_1, C_1, C_2, C_3` and define six explicit integral rank-4 projections `P_{U, +/-} = (I_8 +/- U) / 2` (`q_{U, +/-} : B_0 -> E_i^8`). Pulling back the unique `Spin(2, 5)`-invariant quartic `Q_4` on `E_i^8` (weights `2` on `II, XI, ZI, JJ` and `1` on the other six symmetric `4 x 4` Pauli words) along all six quotients reproduces **all `34` non-neutral symmetric Pauli words of `Z`** with zero off-diagonal error (including `IJJ, XJJ, ZJJ, JIJ, JJX, JJZ`), halving the neutral obstruction from `24` lines (`Gram = 6144 I_3`) down to `12` neutral lines (`+/- 2 JXJ` and `+/- 2 JZJ` each with multiplicity `3`, `Gram = diag(0, 0, 0, 3072, 3072)`). On `E_i^8`, the `140`-vertex `F_4`-involution graph carries a unique `B_1, B_2, B_3`-invariant virtual complex through `ch_2, ch_4, ch_6` with `ch_2 = 96 Q_4` (weights `10, -2, 2, 2, 3, 6`). Any algebraic bundle `E_4` on `E_i^8` realizing `ch_2 = c Q_4` across `Spin(2, 5)` immediately pushes `4 / 7` to `5 / 7` on `B_0 = E_i^{16}`.

2. **Target 2 (Direct `T_9 = U^2 (+) D_4(-1) (+) <-2>` K3 similarity audit against `Artsemyeu 2612.13168` and `OpenAI Sept 30`):**
   - **`[T1]` / `[T3]` `Artsemyeu 2612.13168` ALREADY covers `T_9` unconditionally for multipliers `2` and `3`:** Our lattice `T_9 = U^2 (+) D_4(-1) (+) <-2>` (`NS(S_9) = U (+) D_4(-1) (+) E_7(-1)`, Picard rank `rho = 13`, transcendental rank `r = 9`, `det_sf = -2`, `h_inf = h_2 = -1`, `h_p = +1` for all odd `p`) satisfies both `Artsemyeu` Corollary 2(i) (`rho = 13 >= 10`, `r = 9 <= 12`, multiplier `2`) and Corollary 2(ii) (`rho = 13 >= 13`, `r = 9 <= 9`, multiplier `3`). We exhibit explicit rational isometric embedding matrices `E_2` (`15 x 9`, `E_2^T G_{V_2(1)} E_2 = G_{T_9}`) and `E_3` (`11 x 9`, `E_3^T G_{V_3(6)} E_3 = G_{T_9}`), together with the exact `9 x 9` rational isometry `T_9 ~= V_9(2)` (where `V_9 = U^2 (+) <-1>^5`). Hence `Artsemyeu` Corollary 2(i) produces an unconditional algebraic multiplier-2 correspondence `L in CH^2(S_9 x S_9')_Q` bridging `S_9` (`T_9`) and a dual projective K3 family `S_9'` (`T(S_9') ~= V_9`). Multiplier `p = 5` (`V_5(d)`, rank `7 < 9`) fails by rank, and `V_3(3)` fails by a sharp `3`-adic obstruction verified as a negative control.
   - **`[T2]` Four exact barriers preventing `Artsemyeu 2612.13168` and `OpenAI Sept 30` from closing `Xi` or the residual `Q(zeta_7)^+` Mumford curve:**
     1. **OpenAI Sept 30 rank-8 wall (`9 > 8`):** `OpenAI Sept 30` requires a rational isometric embedding into `W_OAI = U^2 (+) <-1>^4` (rank `8`, signature `(2, 6)`, Picard rank `>= 14`). Neither `T_9`, `V_9 = T_9(2)`, nor any finite-index sublattice or similarity `T_9(k)` embeds into `W_OAI` by dimension alone. On the codimension-1 Noether-Lefschetz divisor `D_6 = e_9^perp`, we verify an explicit `8 x 8` rational isometry `T_8 = U^2 (+) D_4(-1) ~= W_OAI`, whereas on the `w^2 = -4` rank-8 divisor `w^perp subset T_9` (`det_sf = +2 != +1`), even rank `8` leaves `det_sf = +2` invariant under every multiplier `p in {2, 3, 5}`, so even combining Artsemyeu similarities with OpenAI Sept 30 cannot reach `w^perp`.
     2. **Artsemyeu Theorem 3 determinant threshold (`2a + b < 9`):** At a very general point of the 7D domain (`End_Hdg(T_9) = Q`), Theorem 3 settles `S_9^b x (S_9')^{b'}` only for `b + b' <= 8 < 9` (pure `O(T_9)` pair invariants), explicitly stopping short of the alternating volume line `delta = det(T_9) in Lambda^9 T_9` on `S_9^9`.
     3. **Spinor / Kuga-Satake category gap (`Theta_a` and `Xi`):** Every variety in `Artsemyeu 2612.13168` (`S_9, S_9', OG10, K3^{[m]}`, cubic and Gushel-Mukai fourfolds/sixfolds) carries only even cohomology inside the `SO(T_9)` vector tensor category (trivial on `-1 in Spin(2, 7)`). While `Varesco 2304.02519` proves `(Kuga-Satake HC) => (algebraic similarities)`, the converse does not hold. Because `Cl^+(V_9) ~= Cl^+(V_9(2)) ~= Cl^+(T_9)` canonically over `Q` (verified on all `36` bivector generators), `S_9` and `S_9'` share the same isogenous Kuga-Satake 16-fold `B`, and Artsemyeu's cycle `L in CH^2(S_9 x S_9')_Q` merely translates the open two-surface Clifford class `Theta_a(S_9, B)` (`pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`) into the equivalent open class `Theta_a(S_9', B)`.
     4. **Cubic real-multiplication wall on the residual `Q(zeta_7)^+` Mumford curve:** For `F = Q(zeta_7)^+` (`x^3 + x^2 - 2x - 1 = 0`, `disc = 49`) and `D = (-11 - alpha + 7 alpha^2, -2)_F`, we construct an explicit `9 x 9` rational change-of-basis matrix `R_D` verifying `R_D^T G_D R_D = diag(1, 1, -1, -1, -1, -1, -1, -1, -1)` (matching `V_9` at every prime, contrasted with the non-split negative control `b_bad = -3 + alpha` which has the same signature `(2, 7)` and `det_sf = -1` yet local Hasse mismatches at `[2, 13]`). Along the 1D Mumford curve `C_D`, `Res_{F/Q}(SL_1(D))` acts irreducibly on `V_9` with `End_Hdg(T(S_t)) = F != Q`, violating the scalar-endomorphism hypothesis of `Artsemyeu` Theorem 3. Moreover, all three Artsemyeu primes `p = 2, 3, 5` are inert in `F`, and because `[F : Q] = 3` is odd, no non-scalar element `beta in F` satisfies `beta^2 in Q^x`, so no non-scalar real-multiplication endomorphism is a scalar Hodge similarity.

---

## Section 1: Target 1 analysis (`4 / 7 -> 5, 6, 7 / 7` on `b^2 = -o_A`)

### 1.1 Exact breakdown of `FOURPLANE.md`'s `E_ext = E_{72} (+) E_{24}` (`[T1]` / `[T2]`)

In the second spin chart (`SYMMETRIC.md` Section 1), the abelian sixteenfold `B_0 = E_i^{16} = A_x x A_y` (`A = E_i^8`) has symplectic form `eps = J (x) I_8` and seven mutually anticommuting spin lowerings
$$g_0 = -i X \otimes I_8, \quad g_1 = J \otimes I_8, \quad g_{j+1} = -i Z \otimes C_j \quad (j = 1, \dots, 5),$$
where `C_1 = XII, C_2 = ZII, C_3 = JJI, C_4 = JXJ, C_5 = JZJ` are five symmetric mutually anticommuting `8 x 8` involutions (`Z = diag(1, -1)`). On symmetric line bundles `L_S = M_S (x) M_{-S}` (`h_S = -i p^t (X (x) S) q`, `S in 2 Sym_8(Z)`), `N_{g_0} h_S = N_{g_1} h_S = 0` automatically and `N_{g_{j+1}} h_S = -F(C_j S + S C_j)`.

In `FOURPLANE.md`, `E_ext` splits as `E_{72} (+) E_{24}`, where `E_{72}` is the direct sum of `12` six-line nonsplit extensions `E_{6,v}` supported on the `2`-planes `Pi_v = span((v, 0), (0, v))` (`v in Z^4`, eight sign vectors `(1, +/-1, +/-1, +/-1)` with `k_v = 1` and four coordinate vectors `e_i` with `k_v = 4`), and `E_{24}` consists of `24` split neutral lines `+/- 2 M_j` for the six `J`-initial symmetric Pauli words (`JJI, JXJ, JZJ` with multiplicity `3`, `JJX, JJZ, JIJ` with multiplicity `1`).

**Proposition 1.1 (Exact impossibility of breaking `4 / 7` by replacing `U24` alone) `[T2]`:**
Keep `E_{72}` fixed inside `E = E_{72} (+) E_new` (for any replacement bundle `E_new` with no `Ext^1` arrows into `E_{72}`). Then `E` cannot deform (even after arbitrary finite ramification `t = s^2`) along any nonzero direction in `span(C_3, C_4, C_5)`.

**Proof:** Verified in `check_1a_fourplane_and_u24_obstruction`:
1. At the `FOURPLANE.md` even scale `2`, the obstruction Gram matrices across `(C_1, ..., C_5)` are
   $$\operatorname{Gram}(U_{96}) = 24576 I_5, \qquad \operatorname{Gram}(U_{72}) = \operatorname{diag}(24576, 24576, 18432, 18432, 18432), \qquad \operatorname{Gram}(U_{24}) = \operatorname{diag}(0, 0, 6144, 6144, 6144).$$
   Thus `E_{72}` itself carries three-quarters (`18432 / 24576`) of the total squared obstruction along `C_3, C_4, C_5`.
2. By Kunneth on `A_x x A_y`, `Ext^k(L_{S_1}, L_{S_2}) = H^k(B_0, L_{S_2 - S_1})` vanishes for all `k < rank(S_2 - S_1)`. Across all `2,376` ordered pairs of lines from distinct six-line blocks in `U72`, `rank(S_2 - S_1) = 4` identically (within the same block, `96` pairs have rank `1` and `84` pairs have rank `2`). Across all `864` pairs between `U72` and `U24`, `rank(S_2 - S_1) = 8`. Hence all `12` six-line blocks split off as `Ext^{1,2,3}`-orthogonal direct summands.
3. Write `C_a = J (x) K_a` for `a in {3, 4, 5}`, where `K_3 = JI, K_4 = XJ, K_5 = ZJ` are skew-symmetric `4 x 4` quaternion complex structures (`K_a^T = -K_a`, `K_a^2 = -I_4`). Since `v^t K_a v = 0`, `K_a v` is orthogonal to `v`, so `C_a(Pi_v) = Pi_{K_a v} perp Pi_v`. Consequently `Proj(Pi_v) * {C_a, S} * Proj(Pi_v) = 0` for every `S in E_{6,v}` and every `a in {3, 4, 5}`. Because every `Ext^1` arrow inside `E_{6,v}` has step projector `P_w` supported strictly inside `Pi_v`, every square `b^2` in `Ext^2(E_{6,v}, E_{6,v})` lands inside `F(Sym^2(Pi_v))`, strictly orthogonal to `o_{C_a}`. QED.

In `check_1a`, our exact Yoneda engine also validates two positive controls (the `6`-line `n = 2` butterfly across `2 X - 3 Z`, and a `3`-layer `36`-vertex tensor product of two `6`-line butterflies across `2 B_1 + 5 B_2`) and two planted-fault negative controls (reversing one edge orientation in the `6`-line butterfly preserves the diagonal while triggering `8` nonzero off-diagonal pairs; testing `B_3` on the `36`-vertex tensor product fails immediately).

### 1.2 Full hyperholomorphic `NS(B_0)` classification and semi-homogeneous / stable-surface `Ext^1` rigidity (`[T2]`)

Because `End(E_i) = Z[i]`, the real Neron-Severi space `NS(E_i^{16})_R = H^{1,1}(E_i^{16}, R)` has real dimension `256`. Writing `h = p^t M q` (`M in M_{16}(C)`), reality under conjugation `conj(p) = -eps q`, `conj(q) = eps p` is `M = -eps M^H eps`, while `I`-hyperholomorphicity (`N_I h = 0`) is `M^T = M`. Verified in `check_1b_hyperholomorphic_and_wedge2_spectrum`:

| Real `H^{1,1}` block | Real dim | Hyperholomorphic (`N_I = 0`) | Killed by `g_0` | Killed by `g_1` |
| :--- | :---: | :---: | :---: | :---: |
| `1 * I (x) Sym_8` | `36` | Yes | Yes | No |
| `i * X (x) Sym_8` | `36` | Yes | Yes | Yes |
| `i * Z (x) Sym_8` | `36` | Yes | No | Yes |
| `1 * J (x) Skew_8` | `28` | Yes | No | No |
| `1 * X (x) Skew_8` | `28` | No | No | No |
| `1 * Z (x) Skew_8` | `28` | No | Yes | No |
| `i * I (x) Skew_8` | `28` | No | No | Yes |
| `i * J (x) Skew_8` | `28` | No | Yes | Yes |
| **Total** | **`256`** | **`136`** | **`128`** | **`128`** |

**Proposition 1.2 (Universal semi-homogeneous index floor and stable-surface `Ext^1` decoupling) `[T2]`:**
1. For any hyperholomorphic class `M in H_136`, the corresponding Hermitian matrix `H_M = -i eps M` satisfies `H_M eps = -eps conj(H_M)`. If `H_M v = lambda v`, then `H_M (eps conj(v)) = -lambda (eps conj(v))`, so the eigenvalues of `H_M` occur in opposite pairs `+/- lambda` (verified by `tr(H_M) = tr(H_M^3) = 0` on all four hyperholomorphic blocks). Therefore the Morse index of `H_M` is `q(H_M) = rank(H_M) / 2`.
2. Let `F_1, F_2` be any two hyperholomorphic semi-homogeneous vector bundles on `B_0` of arbitrary ranks `r_1, r_2 >= 1` and distinct slopes `H_1 != H_2 in H_136`. By Mukai's theorem (`Mukai 1978`, Proposition 6.13), pulling back by multiplication `[m] : B_0 -> B_0` turns `F_1^v (x) F_2` into a direct sum of copies of `L_{m^2 (H_2 - H_1)}`. Since `[m]^*` injects on cohomology in characteristic `0`,
   $$\min \{k : \operatorname{Ext}^k(F_1, F_2) \neq 0\} = \frac{1}{2} \operatorname{rank}(H_2 - H_1).$$
   In particular, `Ext^1(F_1, F_2) != 0` still requires `rank(H_2 - H_1) = 2` (`rank(S_2 - S_1) = 1` inside `i * X (x) Sym_8`). Higher-rank semi-homogeneous bundles therefore cannot bridge rank-2 or rank-4 slope gaps by `Ext^1`.
3. Let `q_1 : B_0 -> E_i^2` and `q_2 : B_0 -> E_i^2` be two distinct hyperholomorphic abelian-surface quotients (corresponding to distinct quaternionic lines `W_1 != W_2 subset C^{16}`), and let `F_1, F_2` be slope-0 stable bundles on `E_i^2` neither isomorphic to `O_{E_i^2}` (for example, rank-2 stable bundles with `c_1 = 0, c_2 > 0`, or nontrivial hyperholomorphic lines). Pulling back along the isogeny `E_i^2 x E_i^2` gives
   $$\operatorname{Ext}^1_{E_i^4}(p_1^* F_1, p_2^* F_2) = \bigl(H^0(E_i^2, F_1^\vee) \otimes H^1(E_i^2, F_2)\bigr) \oplus \bigl(H^1(E_i^2, F_1^\vee) \otimes H^0(E_i^2, F_2)\bigr) = 0$$
   because slope stability with `mu(F_j) = mu(F_j^v) = 0` and `F_j not~= O` forces `H^0(E_i^2, F_j) = H^0(E_i^2, F_j^v) = 0`. Hence stable non-trivial bundles pulled back from distinct `E_i^2` quotients cannot couple via `Ext^1` extensions.

In addition, `check_1b` computes the exact second-compound operator `W_tot = sum_{j=1}^{36} a_j Lambda^2(M_j)` on `Lambda^2(R^8)` (dimension `28`). Its exact spectrum splits into three `Spin(5)` eigenspaces:
- eigenvalue `+8` (multiplicity `3`): `span(IIJ, IJX, IJZ) = Im(H)` (the quaternionic commutant of `C_1, ..., C_5`);
- eigenvalue `0` (multiplicity `10`): `span(C_i C_j) = so(5)`;
- eigenvalue `-8` (multiplicity `15`): the complementary `5 (x) 3` irrep.

Every `2`-plane `Pi_v` in `U72` satisfies `u_1^t K u_2 = 0` for all `K in {IIJ, IJX, IJZ}`, so `U72` contributes zero to the `+8` quaternionic eigenspace; the entire `+8` block came from `U24`.

### 1.3 Exact Bott-periodicity / quaternionic commutant ceiling `d_max(2m)` (`[T2]`)

Let `V_d = span_R(g_0, ..., g_{d-1}) subset span_R(g_0, ..., g_6)` be a `d`-dimensional period subspace (`1 <= d <= 7`). Because `g_a g_b + g_b g_a = -2 delta_{ab} I_{16}` and `g_a eps = eps conj(g_a)`, the `g_a` generate the real Clifford algebra `Cl_{0, d}` commuting with the quaternionic structure `j(v) = eps conj(v)` (`j^2 = -I_{16}`). A hyperholomorphic abelian quotient `q_W : B_0 -> A_{2m}` (`dim_C W = 2m`) is preserved along `V_d` if and only if `W subset C^{16}` is a nonzero `Cl_{0, d} (x)_R H`-submodule, equivalently the image of a nonzero idempotent in the commutant algebra `E_d = End_{Cl_{0, d} (x) H}(C^{16})`.

**Theorem 1.3 (Exact Bott-Periodicity Quotient Ceiling) `[T2]`:**
Verified exhaustively across all `512` real Pauli-phase basis matrices in `check_1c_bott_periodicity_quotient_ceiling`:

| Period dimension `d` | Real Clifford algebra `Cl_{0,d}` | Commutant `E_d = End_{Cl_{0,d} (x) H}(C^{16})` | `dim_R E_d` | Minimal faithful quotient `A_{2m}` | Exact status |
| :---: | :---: | :---: | :---: | :---: | :--- |
| `1` | `C` | `M_8(C)` | `128` | `E_i^2` (`2m = 2`) | Proper quotient |
| `2` | `H` | `M_8(R)` | `64` | `E_i^2` (`2m = 2`) | Proper quotient |
| `3` | `H (+) H` | `M_4(R) (+) M_4(R)` | `32` | `E_i^2` (`2m = 2`) | Sharp ceiling for `E_i^2` (`SYMMETRIC.md` §2) |
| `4` | `M_2(H)` | `M_4(R)` | `16` | `E_i^4` (`2m = 4`) | Sharp ceiling for `E_i^4` (`FOURPLANE.md`) |
| `5` | `M_4(C)` | `M_2(C)` | `8` | `E_i^8` (`2m = 8`) | Sharp ceiling for `E_i^8` (Section 1.5 below) |
| `6` | `M_8(R)` | `H` (division algebra) | `4` | `B_0 = E_i^{16}` (`2m = 16`) | Zero nontrivial idempotents (`m < 8` impossible) |
| `7` | `M_8(R) (+) M_8(R)` | `H` (division algebra) | `4` | `B_0 = E_i^{16}` (`2m = 16`) | Zero nontrivial idempotents (`m < 8` impossible) |

For `d = 6` and `d = 7`, `E_6 = E_7 = span_R(IIII, IIIJ, IIJX, IIJZ)`. The three imaginary generators `Q_1 = IIIJ, Q_2 = IIJX, Q_3 = IIJZ` satisfy `Q_a^2 = -I_{16}` and pairwise anticommute, so `(x_1 Q_1 + x_2 Q_2 + x_3 Q_3)^2 = -(x_1^2 + x_2^2 + x_3^2) I_{16}`. Every nonzero element of `E_6 = E_7` is invertible, so `E_6` and `E_7` contain zero nontrivial idempotents. Consequently:
- any direct sum or filtration of pullbacks from product-elliptic surfaces (`E_i^2`) that moves quotient-wise has sharp ceiling `d_max = 3 / 7`;
- pullbacks from abelian fourfolds (`E_i^4`) have sharp ceiling `d_max = 4 / 7`;
- pullbacks from abelian eightfolds (`E_i^8`) have sharp ceiling `d_max = 5 / 7`;
- reaching `6 / 7` or `7 / 7` requires an indecomposable genuinely 16-dimensional bundle or complex on `B_0 = E_i^{16}` that does not factor through any proper hyperholomorphic quotient.

As a planted-fault negative control, dropping `g_5, g_6` to `d = 5` immediately restores nontrivial symmetric involutions `IIX, IIZ, IJJ in E_5 ~= M_2(C)` with rank-8 idempotents `(I_{16} +/- U) / 2`.

### 1.4 Hopf-fibration Block-2 leakage and minimal step-depth obstruction (`[T2]`)

Passing from `d = 4` (`k = 2`, `n = 2`) to `d = 5` (`k = 3`, `n = 4`) and `d = 7` (`k = 5`, `n = 8`) corresponds to the three `2 x 2` Hermitian matrix spaces `Herm_2(R) subset Sym_2`, `Herm_2(C) subset Sym_4`, and `Herm_2(H) subset Sym_8`:

**Proposition 1.4 (Hopf-Fibration Leakage and Minimal Step-Depth Floor) `[T2]`:**
Verified in `check_1d_hopf_leakage_and_step_depth_floors`:
1. Under `Spin(k)`, `Sym_n(R) = Herm_2(K) (+) Block_2` decomposes as `3 = 3 + 0` (`n = 2`), `10 = 4 + 6` (`n = 4`, where `Block_2 = Sym^2_C(C^2)`), and `36 = 6 + 30` (`n = 8`, where `Block_2 = Lambda^2(R^5) (x) Im(H)`).
2. For every nonzero vector `v in R^n`, the Hopf map `v |-> (v^t C_1 v, ..., v^t C_k v)` satisfies `sum_{j=1}^k (v^t C_j v)^2 = ||v||^4`, so the orthogonal projection of the rank-1 matrix `P_v = v v^t` onto `Herm_2(K) = span(I_n, C_1, ..., C_k)` has squared Frobenius norm `2 ||v||^4 / n`, leaving an exact universal mandatory leakage into `Block_2` of fraction
   $$1 - \frac{2}{n} = \begin{cases} 0 & (n = 2,\ d = 4), \\ 1/2 & (n = 4,\ d = 5), \\ 3/4 & (n = 8,\ d = 7). \end{cases}$$
3. Every nonzero matrix in `Herm_2(C)` has even rank `2` or `4` (zero rank-1 differences, hence zero `Ext^1` inside `Herm_2(C)`), and every nonzero matrix in `Herm_2(H)` has rank `4` or `8` (zero `Ext^{1,2,3}` inside `Herm_2(H)`).
4. For any `l != 0` and any `m` rank-1 projectors `P_{v_1}, ..., P_{v_m}`, setting `S = l I_n - sum_{r=1}^m k_r P_{v_r}` and requiring `{A, S} = 0` for a nonzero Clifford direction `A in C_k` forces `2 l A = sum_{r=1}^m k_r (A P_{v_r} + P_{v_r} A)`. Since `A^2 = ||A||^2 I_n` has rank `n` while each `A P_{v_r} + P_{v_r} A` has rank at most `2`, this forces `2 m >= n`, hence
   $$m_{\min}(n) = \frac{n}{2} = \begin{cases} 1 & (n = 2,\ d = 4), \\ 2 & (n = 4,\ d = 5), \\ 4 & (n = 8,\ d = 7). \end{cases}$$
   At `n = 4`, every 1-step neighbor `S = l I_4 - k P_v` still has full 3-dimensional obstruction space `dim Im(L_S) = 3` (verified explicitly). Consequently, no 1-step (`2`-layer bipartite) butterfly centered at `I_4` can replicate `FOURPLANE.md`'s mechanism for `B_1, B_2, B_3`: any line-bundle Yoneda solution at `5 / 7` requires at least `2` iterated `Ext^1` steps (`>= 3` filtration layers) and must traverse non-Clifford `Block_2` vertices.

### 1.5 Constructive new `5 / 7` reduction onto `E_i^8` via `Herm_2(C)` projections (`[T1]` / `[T2]`)

Although `E_ext` cannot be upgraded by replacing `U24` alone, our commutant analysis uncovers an exact constructive `5 / 7` decomposition of `Z` on `B_0 = E_i^{16}` that reduces the entire `4 / 7 -> 5 / 7` problem to a single 8-dimensional building block `E_4` on `E_i^8`:

**Theorem 1.5 (Constructive `5 / 7` `Herm_2(C)` Decomposition of `Z`) `[T1]` / `[T2]`:**
1. On `E_i^8` (`n = 4`) with `B_1 = XI, B_2 = ZI, B_3 = JJ`, the unique diagonal `B_1, B_2, B_3`-invariant quadratic form on the `10` symmetric `4 x 4` Pauli words is
   $$Q_4 = 2 \bigl(h_{II}^2 + h_{XI}^2 + h_{ZI}^2 + h_{JJ}^2\bigr) + \bigl(h_{IX}^2 + h_{IZ}^2 + h_{XX}^2 + h_{XZ}^2 + h_{ZX}^2 + h_{ZZ}^2\bigr).$$
2. Inside `E_5 = End_{Cl_{0,5} (x) H}(C^{16}) ~= M_2(C)`, the three symmetric involutions `U in {IIX, IIZ, IJJ}` pairwise anticommute and commute with all five lowerings `g_0, g_1, C_1, C_2, C_3`. Their six rank-4 orthogonal projections `P_{U, +/-} = (I_8 +/- U) / 2` are integral after scaling by `2` and define six algebraic `8`-fold quotients `q_{U, +/-} : B_0 -> E_i^8` that move holomorphically across all `5 / 7` directions `span(g_0, g_1, C_1, C_2, C_3)`.
3. Verified in `check_1e_constructive_5of7_herm2c_reduction_and_f4`, summing the pullback covariance of `Q_4` across all six quotients `q_{U, +/-}` gives zero off-diagonal covariance in the `36`-word symmetric Pauli basis and exact diagonal weights:
   - weight `3` on `III, XII, ZII, JJI` (`4` words);
   - weight `1` on all `30` non-Clifford words (including `IJJ, XJJ, ZJJ, JIJ, JJX, JJZ`, none of which were reachable from real `Sym_4 (x) Sym_2` pullbacks);
   - weight `0` on `JXJ = C_4` and `JZJ = C_5` (`2` words).
4. Adding only `12` split neutral lines (`+/- 2 JXJ` and `+/- 2 JZJ`, multiplicity `3` each) recovers `ch_2 = c Z` identically while cutting the neutral obstruction in half from `24` lines (`Gram = 6144 I_3`) to `12` lines (`Gram = diag(0, 0, 0, 3072, 3072)`), completely unobstructed on all `5 / 7` directions `g_0, g_1, C_1, C_2, C_3`.
5. On `E_i^8`, the `140`-vertex `F_4`-involution graph (generated from `2 I_4` by the `24` root lines of `F_4`) carries a unique `B_1, B_2, B_3`-invariant virtual complex through `ch_2, ch_4, ch_6` with weights `(10, -2, 2, 2, 3, 6)` on its six orbits (`ch_2 = 96 Q_4`, `N_{B_k}(ch_2) = N_{B_k}(ch_4) = N_{B_k}(ch_6) = 0`, verified against a planted-fault weight perturbation `6 -> 7` which breaks `N_{B_1}(ch_4) = 0`).

This isolates the exact minimal non-product building block required to break `4 / 7`: a fixed algebraic bundle `E_4` on the 5-parameter `Spin(2, 5)` abelian eightfold `E_i^8` with `c_1 = c_3 = 0`, `ch_2(E_4) = c Q_4` (`c != 0`), solving `b(A)^2 = -o_A` across `A in span(B_1, B_2, B_3)` (either via a `>= 3`-layer non-involution `Ext^1` cancellation graph or via a non-semi-homogeneous hyperholomorphic bundle on `E_i^8`).

---

## Section 2: Target 2 analysis (`T_9` K3 similarity audit vs `Artsemyeu 2612.13168` and `OpenAI Sept 30`)

### 2.1 Exact rational invariants and explicit isometric embeddings of `T_9` (`[T1]` / `[T3]`)

Recall our Weierstrass K3 family `S_9 : y^2 = x^3 + t^2 A(t) x + t^3 B(t)` (`deg A <= 3, deg B <= 4`) with `NS(S_9) = U (+) D_4(-1) (+) E_7(-1)` (`rho = 13`) and transcendental lattice `T_9 = U^2 (+) D_4(-1) (+) <-2>` (`r = 9`). Verified in `check_2a_t9_invariants_isometries_and_clifford` (with Hilbert reciprocity `prod_v h_v = 1` checked on every form):

| Quadratic space | Rank | Signature | `det_sf` | `(h_inf, h_2, h_3, h_5, h_7, h_13)` | Relation to `T_9` |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `T_9 = U^2 (+) D_4(-1) (+) <-2>` | `9` | `(2, 7)` | `-2` | `(-1, -1, +1, +1, +1, +1)` | Target K3 transcendental lattice |
| `V_9 = U^2 (+) <-1>^5` | `9` | `(2, 7)` | `-1` | `(-1, -1, +1, +1, +1, +1)` | `T_9(2) ~= V_9`, `T_9 ~= V_9(2)` (multiplier `2`) |
| `NS(S_9) = U (+) D_4(-1) (+) E_7(-1)` | `13` | `(1, 12)` | `+2` | `(+1, +1, +1, +1, +1, +1)` | `NS(S_9) (+) T_9 ~= Lambda_K3` over `Q` |
| `Artsemyeu B_2 = U^3 (+) E_8(-2) (+) D` | `16` | `(3, 13)` | `-3` | `(+1, -1, -1, +1, +1, +1)` | Matches `2612.13168` p. 2 (`det = -3, h_3 = -1`) |
| `Artsemyeu V_2(1) = B_2 cap <3>^perp` | `15` | `(2, 13)` | `-1` | `(+1, +1, +1, +1, +1, +1)` | **Explicit `15 x 9` embedding `E_2 : T_9 -> V_2(1)`** |
| `Artsemyeu B_3 = U^3 (+) D^3` | `12` | `(3, 9)` | `-3` | `(+1, +1, +1, +1, +1, +1)` | Unconditional `p = 3` ambient (`12 - 9 = 3`) |
| `Artsemyeu V_3(6) = U^2 (+) D^3 (+) <-6>` | `11` | `(2, 9)` | `-2` | `(+1, +1, +1, +1, +1, +1)` | **Explicit `11 x 9` embedding `E_3 : T_9 -> V_3(6)`** |
| `Artsemyeu V_5(1) = U^2 (+) D (+) <-3>` | `7` | `(2, 5)` | `-1` | `(+1, +1, +1, +1, +1, +1)` | Blocked by rank (`7 < 9`) |
| `OpenAI W_OAI = U^2 (+) <-1>^4` | `8` | `(2, 6)` | `+1` | `(-1, -1, +1, +1, +1, +1)` | Blocked by rank (`8 < 9`); isometric to `T_8` |
| `T_8 = U^2 (+) D_4(-1)` | `8` | `(2, 6)` | `+1` | `(-1, -1, +1, +1, +1, +1)` | **Explicit `8 x 8` isometry `T_8 ~= W_OAI`** |

**Theorem 2.1 (Explicit `Artsemyeu 2612.13168` Coverage of `T_9`) `[T1]` / `[T3]`:**
`T_9` already satisfies both Corollary 2(i) (`rho = 13 >= 10`, multiplier `2`) and Corollary 2(ii) (`rho = 13 >= 13`, multiplier `3`) of `Artsemyeu 2612.13168`:
1. **Explicit `9 x 9` rational isometry `T_9 ~= V_9(2)`:** Using `D_4(-1)` simple roots `R_D4` (mapping `D_4(-1) -> <-1>^4`), the Hadamard scaling `H_4 / 2` (mapping `<-1>^4 -> <-2>^4`), and `diag(1/2, 1)` on each hyperbolic plane `U`, `M_{T_9 -> V_9(2)}^T G_{V_9(2)} M_{T_9 -> V_9(2)} = G_{T_9}` holds identically.
2. **Explicit `15 x 9` embedding `E_2 : T_9 -> V_2(1)` (multiplier `2`):** Using the Bourbaki root matrix `R_{E_8}` (`R_{E_8} (-I_8) R_{E_8}^T = E_8(-1)`), `(R_{E_8}^{-1})^T` gives an exact rational isometry `<-2>^8 -> E_8(-2)`. Taking the first five columns composes with `D_4(-1) (+) <-2> ~= <-2>^5` to embed `T_9` directly into `U^2 (+) E_8(-2) subset V_2(1)`, satisfying `E_2^T G_{V_2(1)} E_2 = G_{T_9}` identically. By `Artsemyeu 2612.13168` Theorem 1 and Corollary 2(i), every rational Hodge similarity `L : T(S_9) -> T(S_9')` of multiplier `2` (in particular, the bridge to a projective K3 surface `S_9'` with `T(S_9') ~= V_9 = U^2 (+) <-1>^5`) is induced by an algebraic cycle in `CH^2(S_9 x S_9')_Q`.
3. **Explicit `11 x 9` embedding `E_3 : T_9 -> V_3(6)` (multiplier `3`):** Diagonalizing `A_2(-1)` to `diag(-2, -6)` via `P_{A_2} = [[1, 1], [0, 2]]` yields `V_3(6)_Q = U^2 (+) <-2>^3 (+) <-6>^4`. Applying `Q_3 / 3` where `Q_3 = [[1,1,1,0],[-1,1,0,1],[-1,0,1,-1],[0,-1,1,1]]` (`Q_3^T Q_3 = 3 I_4`) maps `<-2>^4 -> <-6>^4`, embedding `T_9` explicitly into `V_3(6)` with `E_3^T G_{V_3(6)} E_3 = G_{T_9}`. Hasse-Minkowski checks confirm `T_9` embeds into `V_3(m)` for `m in {1, 2, 5, 6, 7}` and fails at `m = 3` strictly at `p = 3` (where `-det(W_3 (-) <3>) = -2` is a square in `Q_3`, forcing `h_3 = +1` against target `-1`).
4. **Planted-fault controls (`check_2b`):** The verifier independently reproduces Artsemyeu's `r = 13` failing `Q_3`-class `T_fail = U^2 (+) <-1>^6 (+) <-3, -3, -2>` (`det_sf = -2 in Q_3^{x2}`, `h_3(T_fail) = -1`, giving anisotropic ternary `W` of determinant `6` and `h_3(W) = +1` omitting `3` over `Q_3`), confirming our Hasse-Minkowski engine matches `2612.13168` p. 2 verbatim.

### 2.2 Four exact barriers blocking closure of `Xi` and the residual `Q(zeta_7)^+` Mumford curve (`[T2]`)

Despite full unconditional coverage of `T_9` by `Artsemyeu` Corollary 2(i) and (ii), combining `Artsemyeu 2612.13168` with `OpenAI Sept 30` and our two-surface Clifford identity `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi` does **not** close `Xi` on either the 7D `Spin(2, 7)` family or the residual `Q(zeta_7)^+` Mumford curve. Four sharp barriers isolate the exact missing input:

1. **Barrier 1 (`OpenAI Sept 30` rank-8 wall and non-square-discriminant rank-8 divisors):**
   `OpenAI Sept 30` proves algebraicity of standard even-Clifford Kuga-Satake tensors and HC/GHC for self-powers of projective K3 surfaces whose transcendental space embeds rationally isometrically into `W_OAI = U^2 (+) <-1>^4` (rank `8`, Picard rank `>= 14`, including ample `P = U (+) D_8(-1) (+) D_4(-1)` polarizations). Because `rank(T_9) = rank(V_9) = rank(T_9(k)) = 9 > 8`, neither `T_9`, `V_9`, nor any finite-index sublattice or similarity `T_9(k)` embeds into `W_OAI`. On the codimension-1 Noether-Lefschetz divisor `D_6 = e_9^perp` (`a_3 = 0` in `S_9`), `T_8 = U^2 (+) D_4(-1)` is explicitly isometric to `W_OAI` (`check_2c`, `8 x 8` matrix `M_{T_8 -> W_OAI}`), so `OpenAI Sept 30` covers `D_6`. However, on the `w^2 = -4` rank-8 hyperplane section `w^perp subset T_9` (`w = (1, 1, 0, 0, 0)` in `<-2>^5`), `det_sf(w^perp) = +2 != +1 = det_sf(W_OAI)`; because rank `8` is even, scaling `w^perp` by any `p in {2, 3, 5}` multiplies the determinant by `p^8 in Q^{x2}` and preserves `det_sf = +2`, so even combining Artsemyeu similarities with `OpenAI Sept 30` cannot reach `w^perp`.

2. **Barrier 2 (`Artsemyeu` Theorem 3 determinant threshold `2a + b < 9`):**
   At a very general point of the 7D domain (`End_Hdg(T_9) = Q`), Theorem 3 (and Corollary 10) proves the Rational Hodge Conjecture on products of `a` classical OG10 tenfolds and `b` K3 / cubic-fourfold factors associated to `S_9` and `S_9'` whenever `2a + b < r = 9`, i.e., `b <= 8` (`a = 0`) or `a <= 4` (`b = 0`). As Section 7.1 and Scope (p. 15) of `2612.13168` state explicitly, for `b < 9` every `SO(T_9)`-invariant tensor is already `O(T_9)`-invariant (generated by pair contractions from `q`), whereas at `b = 9` the alternating volume line `delta = det(T_9) in Lambda^9 T_9` enters and is not constructed.

3. **Barrier 3 (Spinor / Kuga-Satake category gap: `L` transfers `Theta_a` without constructing it):**
   Every geometric variety in `Artsemyeu 2612.13168` (`S_9, S_9'`, singular and resolved OG10 tenfolds, `K3^{[m]}`, cubic and Gushel-Mukai fourfolds/sixfolds) has purely even cohomology inside the `SO(T_9)` vector tensor category, where the central element `-1 in Spin(2, 7)` acts trivially. By contrast, `H^1(B, Q)` is a spinor module (`-1` acts as `-I`), and constructing `Theta_a in H^6(S_9^2 x B, Q)` (which squares under pushforward to `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`) requires an algebraic correspondence between `S_9^2` and `B`. In `Varesco 2304.02519`, the implication runs strictly from `(Kuga-Satake HC)` to `(algebraic similarities)`, not backwards. Because scaling a quadratic form by `2` induces a canonical `Q`-algebra isomorphism `Cl^+(V_9) -> Cl^+(V_9(2)) ~= Cl^+(T_9)` sending `e_i e_j |-> (1/2) tilde{e}_i tilde{e}_j` (verified on all `36` bivectors in `check_2a`), `S_9` and `S_9'` share the same isogenous Kuga-Satake 16-fold `B`. Composing `Theta_a(S_9, B)` with Artsemyeu's multiplier-2 cycle `L in CH^2(S_9 x S_9')_Q` merely translates `Theta_a(S_9, B)` into the equivalent open correspondence `Theta_a(S_9', B)`.

4. **Barrier 4 (Cubic real-multiplication wall on the residual `Q(zeta_7)^+` Mumford curve):**
   For `F = Q(zeta_7)^+` (`x^3 + x^2 - 2x - 1 = 0`, `disc = 49`) and `D = (-11 - alpha + 7 alpha^2, -2)_F`, `check_2d` constructs an explicit `9 x 9` rational change-of-basis matrix `R_D` (following `TRACE.md` Section 1 via the quaternion `(-2, -3)` norm-91 element `(1, 3, 4, 2)` and the orthogonal basis `v_1 = (7, 2, 3)`, `v_2 = (14, 1, -9)`, `v_3 = (-14, 5, -3)` of `Tr_{F/Q}(x^2)`) verifying `R_D^T G_D R_D = diag(1, 1, -1, -1, -1, -1, -1, -1, -1)`. The planted-fault control `b_bad = -3 + alpha` has identical rank `9`, signature `(2, 7)`, and `det_sf = -1`, yet fails Hasse-Minkowski at `[2, 13]`. Along the 1D Mumford curve `C_D`:
   - `Res_{F/Q}(SL_1(D))` acts `Q`-irreducibly on `V_9 = Res_{F/Q}(D^0)`, so the generic transcendental Hodge structure `T(S_t)` has rank `9` and real-multiplication endomorphism algebra `End_Hdg(T(S_t)) = F = Q(zeta_7)^+ != Q`. This directly violates the scalar-endomorphism hypothesis (`End_Hdg = Q`) of `Artsemyeu` Theorem 3 even at `b = 2` (`S_t x S_t`).
   - All three Artsemyeu primes `p = 2, 3, 5` are inert in `F` (`0` roots of `x^3 + x^2 - 2x - 1 mod p`; `p = 7` ramifies; `p = 13, 29` split completely).
   - For multiplication by `beta in F^x` on `D^0` to define a scalar Hodge similarity `(beta x, beta y) = p (x, y)` (`p in Q^x`), one must have `beta^2 = p in Q^x`. Because `[F : Q] = 3` is odd, `gcd(2, 3) = 1` forces `beta in Q` (verified explicitly on all non-scalar triples in `[-2, 2]^3`). Unlike real quadratic multiplication `Q(sqrt(2))`, `Q(sqrt(3))`, `Q(sqrt(5))` in even rank, where `sqrt(p)` is a scalar self-similarity settled by `Artsemyeu` Theorem 1, cubic real multiplication by `Q(zeta_7)^+` in odd rank `9` contains zero non-scalar Hodge similarities.

---

## Section 3: Actionable frontier implications for Wave 3

1. **On the Yoneda / curved lifting track (`CURVED.md`, `FOURPLANE.md`):**
   - Freeze all attempts to patch `U24` inside `E_ext = E_{72} (+) E_{24}` and all attempts to push product-elliptic (`E_i^2`) or abelian-fourfold (`E_i^4`) pullbacks past `3 / 7` or `4 / 7`.
   - To achieve the next discrete step **`4 / 7 -> 5 / 7`**, attack the single clean 8-dimensional problem isolated by Theorem 1.5: construct ONE fixed algebraic bundle `E_4` on `E_i^8` with `c_1 = c_3 = 0`, `ch_2(E_4) = c Q_4` solving `b(A)^2 = -o_A` for `A in span(B_1, B_2, B_3)` (either via a `>= 3`-layer non-involution `Ext^1` cancellation graph or a non-semi-homogeneous hyperholomorphic bundle on `E_i^8`). Pulling `E_4` back along our six explicit `Herm_2(C)` quotients `q_{U, +/-}` plus the `12` neutral lines `+/- 2 JXJ, +/- 2 JZJ` immediately yields a `5 / 7` bundle for `Z` on `B_0 = E_i^{16}`.
   - To jump directly to **`6 / 7` or `7 / 7`**, Theorem 1.3 proves that no proper hyperholomorphic quotient can participate; the object must be genuinely 16-dimensional on `B_0 = E_i^{16}` (either solving the rank-2 off-diagonal system of `SYMMETRIC.md` Section 7 with step depth `>= 4`, or constructing a stable hyperholomorphic bundle of character `c Z` as in `TWISTOR.md`).

2. **On the `T_9` K3 / Kuga-Satake bridge (`Artsemyeu 2612.13168`, `OpenAI Sept 30`):**
   - Treat `Artsemyeu` Corollary 2(i) as a verified `[T3]` algebraic bridge `S_9 <-> S_9'` identifying the Kuga-Satake problem for `T_9 = U^2 (+) D_4(-1) (+) <-2>` with that for the unit-normalized lattice `V_9 = U^2 (+) <-1>^5`.
   - Do not expect `Artsemyeu 2612.13168` or `OpenAI Sept 30` alone to close rank `9` (`Xi`, `Theta_a`, `det(T_9)`, or cubic real multiplication by `Q(zeta_7)^+`). Closing `Xi` via K3 geometry requires either extending the `OpenAI Sept 30` even-Clifford Kuga-Satake construction from rank `8` (`U^2 (+) <-1>^4`) across the odd-rank jump to rank `9` (`U^2 (+) <-1>^5`), or constructing `Theta_a` directly on the 20-dimensional twisted quotient `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>` (or via the rigid `Sp_8 <-> Spin(9)` bundle-modification program on our `7` sparse `S_9` pencils).
