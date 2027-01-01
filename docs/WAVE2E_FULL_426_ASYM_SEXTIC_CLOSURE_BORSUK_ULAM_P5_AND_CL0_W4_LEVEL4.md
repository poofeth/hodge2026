# Wave 2e certified `426 / 426` full-rigid `F_13`-plane-free `Aut(F) = {1}` `[6, 21, 56]` sextic witness, Borsuk-Ulam `p >= 5` cubic theorem, and `Cl^0(W_4)` level-4 bi-weight theorem at Guillera `psi = 5/3`

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track5_dwork_level4_and_monic_fano/rigid_426_closure_and_psi53_chiral/verify_rigid_426_and_psi53_chiral.py` (`100%` pure Python standard library, `0` third-party dependencies, verifying `witness_426_p13.json` and writing `receipts/wave2e_t5e_receipt.json`).

---

## 1. Epistemic grades and attributions

Every result carries an explicit `[T1]` or `[T2]` grade from [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), crediting `Chatzistamatiou 2008` (`arXiv:0804.2472`), `Zheng 2612.04681`, and `rStation #163` for generic off-`V_0` Dwork cycles, `Long 2612.12762` for the `4 + 1` `Q(sqrt(19))` split of `V_0` at Guillera's `psi = 5/3`, `Macaulay` for regular zero-dimensional projective quotients, `Lam` for 4-dimensional quadratic Clifford algebras, and `Orlov 2009` / `Kapustin-Li` for graded matrix-factorization supertraces.

---

## 2. Frontier 1 (Hypothesis `H4.1` Existence Solved): Full `rank(H_P) = 426 / 426` smooth `F_13`-plane-free `Aut(F) = {1}` `[6, 21, 56]` sextic witness (`[T1]`/`[T2]`)

1. **Automatic first-order `1D` line and `0D` point incidence locking identity (`Theorem 1.1`, `[T2]`):**
   - For geometric `2`-planes `Pi_1, ..., Pi_{3M} subset X^4 = V(F)` on a smooth sextic fourfold (`char(k) >= 7`), smoothness forces `H^0(P^2, N_{Pi_i / X^4}) = 0` (`19` linear obstructions per plane, `57` per `F_{13^3}` Frobenius orbit), and every `[dot_F] in bigcap_i ker(H_{P_i})` automatically preserves all pairwise `1D` line intersections (`gcd(A_5|_L, B_5|_L) = 1`) and all pairwise `0D` point intersections (`A_5(q) != 0`, `<[Pi_a], [Pi_b]>_{X^4} = +1`).
   - Consequently, at generic orbit weights `w_m in F_13^*`, **`rank(H_P : R^6 -> R^{18}) = (h_Z - 35) - e_proj(Z)`**, so `rank(H_P) = 426` (`ker(H_P) = {0}`) holds iff `h_Z = 461` (`dim I_{Z, 6} = 1`) and `e_proj(Z) = 0`.
2. **Two-stroke zero-modulus `P^4`-slice open and `P^3` close ratchet (`[T1]`):**
   - Starting from a zero-modulus 2-orbit frame anchor `{pi_0, pi_1}` (`e_proj = 140 - 35 - 105 = 0`, where `pi_0` concurs at `q_* = [1 : 1 : 1 : -1 : -1 : -1]` inside `{H_6 = 0}` with `h_{pi_0} = 80 == 2 mod 3`) and a `T_sigma`-broken 5-orbit seed (`e_proj = 9`), alternating `>= 5`-point `P^4`-slice pencil open-strokes (`Delta e_proj <= -3`) with `P^3` close-strokes (`max_planes_per_p3 = 3`) drives `e_proj` down `9 -> 3 -> 0` at `8` orbits and holds `e_proj = 0` to `11` orbits (`h_Z = 461, nb_rk = 426`).
3. **Complete deterministic certificate for `witness_426_p13.json` (`[T1]`):**
   - **Polynomial & non-saturated web:** `419`-term sextic `F in F_13[x_0, ..., x_5]_6`; `11` `F_{13^3}`-orbits (`33` geometric `2`-planes, `60` `1D`-line pairs, `210` `0D`-point pairs, `258` skew pairs across `42` active `P^3` subspaces with **`max_planes_per_p3 = 3`**, planted `4`-plane `P^3` fault caught).
   - **Full apolarity & trivial geometric automorphism group:** Catalecticant ranks **`[6, 21, 56]`** (Fermat control `[6, 6, 6]`), `dim Lie(Aut F) = 0`, and `GL_6`-covariant centralizer `dim = 1`, certifying **`Aut_{PGL_6(F_13_bar)}(F) = {1}`** (involution fault caught at `dim = 2`).
   - **Exhaustive `F_13`-plane-freeness:** **`0` `F_13`-rational `2`-planes across all `11,561,414,060` planes in `Gr(3, 6)(F_13)`** (`20` Schubert cells; planted `1`-plane fault caught).
   - **Base-field `12 x 12` matrix factorizations & smoothness:** `11` explicit `12 x 12` matrix factorizations `A_m B_m = B_m A_m = F I_{12}` over `F_13[x_0, ..., x_5]`, full `26`-degree palindromic Jacobian ring `[1, 6, 21, ..., 1751, ..., 1, 0]` (`R_{24} = 1, R_{25} = 0`, smooth over `F_13_bar`), and **`rank(H_P : R^6 -> R^{18}) = 426 / 426`** (`ker(H_P) = {0}`, `e_proj = 0`).

---

## 3. Frontier 2 (Hypothesis `H2`): `S_6`-chirality, Borsuk-Ulam `p >= 5` cubic theorem, and `Cl^0(W_4)` level-4 bi-weights at Guillera `psi = 5/3` (`[T1]`/`[T2]`)

1. **`S_6`-chirality superselection and Hall-Paige `(Z/2Z)^3` `Cl_8` supertrace vanishing (`Theorem 2.1`, `[T1]`/`[T2]`):**
   - Odd permutations `tau in S_6 \ A_6` flip `P_{Q^tau}(x) = -P_Q(tau x)`, forcing `lam_{5/3}(P_Q) = 0` on every odd-`S_6`-even MF; homogeneous `(3, 3)` `G_D`-monomial skeletons have `0` solutions at `r = 6, 7`; `4` of `5` order-8 groups (`(Z/2Z)^3, C_4 x C_2, D_4, Q_8`) admit `48` Hall-Paige mappings (`C_8` admits `0`); and `(Z/2Z)^3` `Cl_8` rank-8 factorizations over `F_{61}, F_{73}` satisfy `STr_{16}((dQ)^6) = 0` identically by `Cl_8` volume parity.
2. **Rank-7 signature-`(5, 2)` `(C_3 x C_3)`-cubic collapse at `9 psi^2 = 25` and Borsuk-Ulam `p >= 5` theorem (`Theorem 2.2`, `[T2]`):**
   - On `(C_3 x C_3)`-invariant cubics, `F_psi` decomposes over `Q` into `4` positive squares, `2` negative squares, and `5 u_+^2 - 6 psi u_+ u_- + 5 u_-^2` (`det = 25 - 9 psi^2`), dropping from rank `8` to **rank `7` of signature `(5, 2)` exclusively at Guillera's `psi = +- 5/3`**.
   - By the Borsuk-Ulam theorem on `S^4 subset {x_5 = 0}` (where `F_{5/3}|_{S^4} = sum_{k=0}^4 x_k^6 > 0`), **every** real or `Q(sqrt(19))`-rational cubic signed-square representation `F_{5/3} = sum_{a=1}^p f_a^2 - sum_{b=1}^q g_b^2` satisfies **`p >= 5`**, unconditionally ruling out all `(3, 3, 3)` cubic `4 x 4` Koszul MFs (`p <= 3`, zero symmetry assumptions) and all `(4, 4)` split-octonion `Cl_{4, 4}` MFs (`p = 4`) over `Q(sqrt(19))`.
3. **Global splitting `Cl^0(W_4) ~= Mat_2(Q(sqrt(19)))`, integer `Sp_4` Humbert `H_{76}` operator `R_{19}`, and level-4 bi-weight obstruction (`[T1]`/`[T2]`):**
   - Both ramified places `{2, 19}` of `Cl^0(W_4) ~= (-7, -57)` ramify in `K = Q(sqrt(19))`, so **`Cl^0(W_4) ~= Mat_2(Q(sqrt(19)))` splits globally at every place of `Q(sqrt(19))`**, with explicit rational basis diagonalizing `G_5` to `diag(1, -1, 1, -19, 4104)`, rank-1 Asai period factorization (`|det M_Asai| = 4.19e-24`), and explicit `4 x 4` integer `Sp_4(Q)` Humbert `H_{76}` operator `R_{19}` (`R_{19}^2 = 19 I_4, Tr = 0, R_{19}^T J_4 = J_4 R_{19}`).
   - Because `W_4 subset H^4_{prim}(X_{5/3})` has **Hodge level `4` (`(1, 1, 0, 1, 1)`)**, `Cl^0(W_4)` carries **level-2 mixed Hodge bi-weights `(-1, 1) + (0, 0) + (1, -1)`** rather than weight-1 abelian-surface type `(-1, 0) + (0, -1)`, ruling out classical genus-2 `A_2 in H_{76}` Hodge isomorphisms `H^2_{tr}(A_2)(1) ~= W_4` and isolating `Q(sqrt(19), i)` `6`-square `Cl_5`, non-Koszul `A_6`-chiral MFs, and derived mixed-Hodge correspondences.
