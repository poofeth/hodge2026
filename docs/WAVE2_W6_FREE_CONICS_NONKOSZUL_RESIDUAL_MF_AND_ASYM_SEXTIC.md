# Wave 2 level-4 sextic breakthroughs: free weighted conics on `W_6`, all-orders rank-7 non-Koszul residual matrix factorizations, and `Aut(F) = {1}` `[6, 21, 56]` witnesses

Date: 2026-12-31. Thread: Wave 2 Thread 3 (`Claude Opus 5.6`, clean-slate `amnesia` slot).

Primary artifacts in `poofeth/hodge2026`:
- Zero-import, zero-axiom Lean `4.37.1` finite-arithmetic certificate: `lean_bundle/W6ConicArithmetic.lean` (`15` exported theorems, `<= 91` LOC, `0` axioms).
- Part 1 (`Hypothesis H3.1`) verifier: `challenges/track5_dwork_level4_and_monic_fano/opus_w6_and_residual_mf/verify_w6_conic_conte_murre.py` (`20 / 20` checks passed).
- Part 2(a) (`Hypothesis H3.2`) verifier: `challenges/track5_dwork_level4_and_monic_fano/opus_w6_and_residual_mf/verify_residual_linkage_mf.py` (`11 / 11` checks passed).
- Part 2(b) (`Hypothesis H4.1`) verifier: `challenges/track5_dwork_level4_and_monic_fano/opus_w6_and_residual_mf/verify_h4_asym_witness.py` (`11 / 11` checks passed).

---

## 1. Free `e = 2` weighted conics and Conte-Murre uniruled cycle extraction on `W_6 subset P(1^5, 2)` (`[T1]` / `[T2]`)

Across the `107`-dimensional moduli space of smooth non-Fermat, non-Dwork sextic fourfolds `X = {G(x_0..x_4, x_5^2) = 0} subset P^5` invariant under `3` commuting coordinate reflections (`119` monomials minus `12` linear coordinate automorphisms), reflection-Fano transfer settles `1,400 / 1,751` degree-12 Jacobian-ring directions on `X` (`351` all-reflection-even residual directions). The quotient `W_6 = X / tau subset P(1^5, 2)` (`tau : x_5 |-> -x_5`) is a smooth index-1 Fano fourfold (`-K_{W_6} = O_{W_6}(1)`, `(-K_{W_6})^4 = 3`) with Hodge numbers
\[
  h^{4,0}(W_6) = 0,\qquad h^{3,1}(W_6) = 156,\qquad h^{2,2}_{\mathrm{prim}}(W_6) = 730,\qquad h^{1,3}(W_6) = 156.
\]

Because unirationality of smooth degree-3 index-1 Fano fourfolds (triple covers of `P^4` branched over a degree-12 surface) is open in algebraic geometry and `e = 1` weighted lines (`dim = 2`, `5` unknowns vs `6` equations through a point) do not cover `W_6`, we replace lines by `e = 2` weighted conics `C : P^1 -> W_6` (`deg L_i(t) = 2` for `i = 0..4`, `deg Q(t) = 4` for `w = x_5^2`):

1. **Explicit free conic and dominant `558,900 : 1` covering family (`[T1]` / `[T2]`):** On a concrete `107`-monomial non-Fermat, non-Dwork smooth sextic `X` (`64` monomials in `>= 3` variables, `w^3` coefficient `393,216`, smoothness certified at `p = 241, 251` with `dim R(F)_{25} = 0`), `w6_construction.json` exhibits an exact integral weighted conic `C_0 subset W_6` (`G(L(t), Q(t)) == 0` over `Z`, `13` independent incidence conditions leaving a `106`-D subfamily of `W_6`). Fixing `C_0(0) = pt_0`, the `12 x 14` through-point Jacobian has **exact rank `12`** (`Aut(P^1, 0)` spans its `2`-D kernel) with a **nonzero `105`-digit integer `12 x 12` gauge-slice determinant**. Hence `C_0` is a **free conic**, the Hilbert-scheme component `T` at `[C_0]` is smooth of dimension `3`, and the evaluation morphism `ev : P^1 x T -> W_6` is dominant and generically finite of degree
   \[
     N_{\mathrm{conic}} = a_2 - \frac{a_1^2}{2} = \frac{12!}{(2!)^5\,4!} - \frac{1}{2}\left(\frac{6!}{(1!)^5\,2!}\right)^2 = 623{,}700 - 64{,}800 = 558{,}900
   \]
   conics through a general point (`W6ConicArithmetic.lean` + `verify_w6_conic_conte_murre.py` checks `P1` to `P8`).
2. **`tau`-even Kapustin-Li extraction and planted negative controls:** Pulling back a weighted surface `S subset W_6''` produces a `(1, 1, 2)` quadric surface `q^{-1}(S) subset X''` whose Kapustin-Li class in `R(F)_{12}` (verified independently by `blind_mf_eval_kernel --compute-kl`) has `726` `x_5`-odd monomials and `0` `x_5`-even monomials, landing strictly inside `R(F)_{12}^{tau = +1}`, whereas a non-`tau`-invariant plane has `1,014` nonzero `x_5`-even monomials (`N4`/`N4b`, cancelled to `0` on the `tau`-symmetrized pair). Planted negative controls reject `e = 1` lines (`rank 5 < 6`), non-free planar conics (`rank 4 < 12`), coefficient perturbations, and determinant corruptions.
3. **Honest geometric scope (`[T2]`):** Dominance of `P^1 x T -> W_6` establishes Conte-Murre uniruledness (`CH_0(W_6)_Q = Q`) without assuming unirationality, reducing `H^{2,2}(W_6, Q)` by the Conte-Murre / Bloch-Srinivas cylinder map (`1978` / `1983`) to divisors on a smooth projective resolution `tilde{T}` of the 3-fold `T` (which are algebraic by Lefschetz `(1, 1)` on `tilde{T}`) plus divisor-supported classes on `W_6`. Writing down explicit defining equations of a divisor on `tilde{T}` spanning a prescribed residual class on `W_6` remains an effective computational challenge.

---

## 2. All-orders coupled non-Koszul matrix-factorization lifting via determinantal residual linkage (`Hypothesis H3.2` solved, `[T1]` / `[T2]`)

Let `Z_1 = V(u_1, u_2, u_3)` and `Z_2 = V(u_1', u_2', u_3')` be two Koszul complete-intersection surfaces on a smooth sextic fourfold `X = V(F) subset P^5`, with Kapustin-Li classes `P_1, P_2 in R(F)_{12}` and Hessian multiplication operators `H_i : R(F)_6 -> R(F)_{18}`.

1. **Exact coupled first-order excess law (`W6ConicArithmetic.lean` + `verify_residual_linkage_mf.py`):**
   - When `Z_1` and `Z_2` meet transversally (`I_1 + I_2 = S`), `ker H_1 + ker H_2 = R(F)_6` and the pencil `t H_1 + H_2` has **zero** special coupling ratio (`excess = 0`).
   - When `Z_1` and `Z_2` are disjoint (`I_1 + I_2` is `m`-primary of finite Artinian length), the **unique** special ratio in `t H_1 + H_2` is the natural cycle sum `t = 1` (`[Z_1] + [Z_2]`), where `rank(t H_1 + H_2)` drops below its generic value (`t = 2, 3`) by exactly
     \[
       \Delta_{\mathrm{excess}} = \dim_k \bigl(S / (I_1 + I_2)\bigr)_6
     \]
     (`5`, `35`, and `6` for degree types `(2,2,3)+(1,2,3)`, `(2,3,3)+(2,2,3)`, and `(2,2,2)+(2,2,3)` respectively).
2. **Constructive all-orders non-Koszul rank-7 Eisenbud matrix factorization (`A4` configuration over `F_{251}`):**
   - For disjoint `Z_1 = V(u)` of type `(2, 2, 2)` and `Z_2 = V(u')` of type `(2, 2, 3)` on smooth `X = V(F)`, `m`-primality of `(u, u')` expresses `F` bilinearly as
     \[
       F = u^T M u' = w \cdot u', \qquad w := M^T u, \qquad D := \det(M) \quad (\deg D = 5),
     \]
     with `adj(M^T) M^T = D I_3`.
   - The `6` coupled excess directions at `t = 1` are **literally `D * S_1 mod Jac(F)_6`** (`dim(J_1 cap J_2) = 234`, `dim ker(H_1 + H_2) = 240 = 234 + 6`, `rank(H_1 + H_2) = 186` vs `rank(2 H_1 + H_2) = 192`).
   - In `R(F)_{12}`, the coupled sum `[Z_1] + [Z_2]` equals the class of the **determinantal residual surface `R = V(w_1, w_2, w_3, D)`** (`Betti numbers [1, 4, 6, 3]`, non-complete-intersection!). Assembling the Eisenbud matrix factorization from the length-3 free resolution of `S / (w, D)` yields an explicit **reduced rank-7 non-Koszul matrix factorization `(A_0, B_0)`** (`entry degrees in {1, 2, 3, 4, 5}`, zero unit entries, `A_0 B_0 = B_0 A_0 = F I_7`).
   - Along any linear form `b in S_1`, the deformed sextic family `F_eps = F + eps D b` **leaves both `I_{Z_1}` and `I_{Z_2}` at first order** (`F + D b notin I_{Z_1}`, `F + D b notin I_{Z_2}`, `X_1` smooth with `dim R(F_1)_{25} = 0` and `rank H_{P_R} = 186`), yet `R subset X_eps` persists to **all polynomial orders** via an exact closed-form rank-7 matrix factorization
     \[
       A(\varepsilon) B(\varepsilon) = (F + \varepsilon D b) I_7, \qquad A(\varepsilon) = A_0 + \varepsilon A_1,\qquad B(\varepsilon) = B_0 + \varepsilon B_1 + \varepsilon^2 B_2,
     \]
     satisfying `A_0 B_0 = F I_7`, `A_0 B_1 + A_1 B_0 = D b I_7`, `A_0 B_2 + A_1 B_1 = 0`, and `A_1 B_2 = 0` (`verify_residual_linkage_mf.py` checks `R1` to `R6`). This resolves `Hypothesis H3.2` affirmatively.

---

## 3. Smooth plane-free `Aut(F) = {1}` `[6, 21, 56]` Weil-restricted witness and the implanted-cycle capacity bound (`Hypothesis H4.1`, `[T1]` / `[T2]`)

In `verify_h4_asym_witness.py` (`data/h4_asym_p251_k8.json`), we construct a smooth sextic fourfold `X = V(F) subset P^5` over `F_{251}` (`dim R(F)_{25} = 0`, `dim R(F)_{12} = 1,751`) satisfying:
1. **Maximal catalecticants:** `ranks(C_{1,5}, C_{2,4}, C_{3,3}) = [6, 21, 56]`.
2. **Exhaustive `F_p`-plane absence (`F_2(F_{251}) = 0`):** `src/plane_free.cpp` enumerates all `63,516` `F_{251}`-points of `S_0 = X cap {x_4 = x_5 = 0}` and certifies `0` `F_{251}`-lines in `X cap {x_5 = 0}` admitting a first-order `F_{251}`-plane on `X` (vs `993` detected on a planted-plane control).
3. **Certified trivial projective automorphism group `Aut(F) = {1}`:** Using the `PGL_6`-covariant `36 x 36` operator `M_F` (`mu_M = 201`, characteristic-polynomial cofactor degrees `[2, 3]`, rejecting Fermat and reflection-symmetric controls), `Aut(F)` is certified trivial.
4. **Verified rank-64 Weil-restricted matrix factorization and exact capacity law:** `8` non-rational conjugate `F_{251^2}`-plane pairs `Pi_j != conj(Pi_j)` give `8` rank-8 Weil-restricted matrix-factorization blocks `[[A_r, -A_i], [A_i, A_r]]` (`A B = B A = F I_8`, total rank `64`), accepted with `0` mismatches in `R(F)_{12}` by `blind_mf_eval_kernel --eval`.
5. **Honest `rank(H_P) = 304 < 426` scope and implanted-cycle capacity bound (`[T2]`):** Here `rank(H_P) = 304 = 8 * 38 < 426`. In general, planting cycles imposing `h` linear conditions on `S_6` (`h <= 461`) with stabilizer dimension `s` and `e` non-projective internal cycle-deformation parameters in `P^5` obeys
   \[
     \operatorname{rank}(H_P) \le h - 35 + s - e.
   \]
   For `8` conjugate plane pairs (`h = 447`, `s = 0`), `16` planes in `Gr(3, 6)` (`dim = 9` each) carry `16 * 9 = 144` moduli (`e = 144 - 36 = 108` non-projective), forcing `rank(H_P) <= 447 - 35 - 108 = 304`. Reaching full rigidity `rank(H_P) = 426` with `Aut(F) = {1}` therefore requires planting higher-degree surfaces whose condition-to-Hilbert-dimension surplus `h - e` reaches `461` (`e = 0`, rigid on `X`), rather than planes (`56 - 9 = 47` net rank per plane, saturating `S_6` before `426`).
