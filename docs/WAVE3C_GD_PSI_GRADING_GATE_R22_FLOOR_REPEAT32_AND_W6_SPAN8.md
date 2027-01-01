# Wave 3c: G_D Psi-Grading Gate, Rank-32 Kummer Extension Closure, Repeat-Rank-32 Lemma, Rank <= 22 Biplane Uniqueness, and W_6 Span 6 and 8 Sextics

## Overview and epistemic scope

Wave 3c sharpens the $G_D$-equivariant matrix-factorization boundary for Guillera's Dwork sextic fiber $F_{5/3} = \sum_{i=0}^5 x_i^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5 = 0$ (`Hypothesis H2`) and enlarges the certified $\tau$-invariant algebraic cycle span on smooth integer $x_5$-even $W_6$ sextic fourfolds (`Hypothesis H3.1`) from `4` to `6` and `8`.

Epistemic grading tags follow the repository convention:
- `[T1]` Exact mathematical proof or deterministic finite certificate over $\mathbb{Z}$ or $\mathbb{Q}$ (including exhaustive combinatorial search with cross-checked pruning rules).
- `[T2]` Machine-checked computation over finite primes ($\mathbb{F}_{61}, \mathbb{F}_{73}, \mathbb{F}_{251}, \mathbb{F}_{509}, \mathbb{F}_{1009}$) with planted-fault negative controls.
- `[T3]` Direct structural boundary or open corridor delimited by `[T1]` and `[T2]`.
- `[T4]` Concrete next target for successor waves.

Prior-art attributions: Eisenbud (1980) and Orlov (2009) for matrix factorizations; Kapustin and Li (2003) and Polishchuk and Vaintrob (2012) for the Chern character supertrace in $R(F)_{12}$; Guillera (2006) for the $1/\pi^2$ Ramanujan-Sato period fiber $\psi = 5/3$; Buchweitz and Flenner (2003) for semiregularity and Griffiths-ring classes.

---

## 1. Integer psi-grading gate and rank-32 Kummer extension closure (Hypothesis H2)

1. **Theorem 5 (Type-level integer $\psi$-grading gate) `[T1]`.**
   Given a $G_D$-equivariant type configuration $(R, K)$ in $\Gamma = \mathbb{Z}^6 / L_0$, if rational weights $\nu(\mathrm{var})$ and $N(\mathrm{eq})$ satisfy $\nu(x) + \nu(y) = N(\mathrm{eq})$ on every product $x y$ appearing in $A B = B A = F_\psi I_r$ with $N = 0$ on diagonal $x_v^6$ equations and $N = 1$ on diagonal $P = x_0 \cdots x_5$ equations, then substituting $\mathrm{var} \mapsto t^{\nu(\mathrm{var})}\mathrm{var}$ embeds every factorization $(A, B)$ on $(R, K)$ into an algebraic $\mathbb{G}_m$-family over the $\psi$-line. By flat Gauss-Manin parallel transport on the irreducible local system $V_0$ (Wave 3b Theorem 3), every factorization on a $\psi$-gradable type configuration satisfies $\lambda_\psi = 0$ identically.
   - This single linear certificate settles all `210` generalized rank-32 Koszul configurations $K(d)$ (`182` carry an explicit integer $\psi$-grading certificate; the remaining `28` have zero $P$ cells and exist only at $\psi = 0$).

2. **Theorem 6 (Complete classification of rank-32 extensions of the Kummer `(16, 6, 2)` biplane) `[T1][T2]`.**
   Extending the rigid Fermat Kummer `(16, 6, 2)` biplane $Q$ from rank `16` to rank `32` searches $62^{32}$ candidate pairs of Jacobian/monomial $16$-tuples. Exhaustive edge propagation on the folded $6$-cube (`60,159` nodes) proves that **only `62` constant configurations $(T = U, T' = U^c)$ for $\emptyset \subsetneq U \subsetneq \{0..5\}$ are admissible** (`6, 15, 20, 15, 6` for $|U| = 1..5$), matching the support of $Q \otimes (x_U, -6\psi x_{U^c})$.
   - Solving $A B = B A = F_\psi I_{32}$ explicitly (`448 / 480 / 640` unknowns, `1,792 / 1,984 / 2,464` equations) yields two isolated gauge classes $Q \otimes L$ and $\bar Q \otimes L$ for $|U| = 3$, a $1$-parameter $\mathbb{G}_m$ torus joining $Q \otimes L$ to $\bar Q \otimes L$ through non-tensor factorizations for $|U| = 2, 4$, and a single $32$-dimensional unipotent orbit for $|U| = 1, 5$.
   - Every one of the `62` configurations carries a verified integer $\psi$-grading in $\{-1, 0, 1\}$ (`[T1]`), and direct Kapustin-Li evaluation at $\psi = 5/3$ over $\mathbb{F}_{61}$ and $\mathbb{F}_{73}$ confirms $\lambda_{5/3} = 0$ across all `18` tested tensor and non-tensor solutions (`[T2]`, versus $\lambda_0 = 19, 61 \neq 0$ on the rigid Fermat Kummer control).

---

## 2. Sharp Repeat Lemma (r >= 32) and exhaustive rank <= 22 biplane uniqueness (Hypothesis H2)

1. **Theorem 7 (Sharp Repeat-Rank-32 Lemma) `[T1]`.**
   If any row or column of a reduced $G_D$-equivariant matrix factorization of $F_\psi$ (for any $\psi$) contains two power cells of the same variable $x_a$, its single-variable restriction forces a companion row $R_1 = R_0 + s e_a$ ($0 < |s| \le 4$) whose $10$-row server set $S_1$ is completely disjoint from the $20$-row two-hop server set $S_0$ of $R_0$ (`22.5M` symbol-degree-shift cases checked, `0` coincidences). Consequently $r \ge 2 + 20 + 10 = 32$ (attained at $r = 32$ by $|U| = 1$ Kummer extensions and $K(x, 3, 3, 3, 3, 3)$). Every reduced $G_D$-equivariant factorization of rank $r \le 31$ is therefore strictly multiplicity-free and repeat-free (`6` power cells per row and column, every slot served once).

2. **Theorem 8 (Complete enumeration through $r = 21$ and $r = 22$) `[T1]`.**
   Two independent C++20 branch-and-bound search organizations (`src/gd_enum_rf.cpp`, cross-checked seed-by-seed against Python `lib/gdenum_ref.py` and `4` planted pruning-fault traps) enumerate all repeat-free $G_D$-equivariant type configurations:
   - Through $r \le 21$, **both independent organizations** (`6.80 \times 10^{11}` weighted seeds / `8.77 \times 10^{10}` nodes in Org 1; `1.42 \times 10^8` nodes in Org 2) find **only the rank-16 Kummer `(16, 6, 2)` biplane** (`0` configurations with $\psi \neq 0$).
   - At $r = 22$, Organization 2 (`7.16 \times 10^8` orbit-reduced nodes covering `2,089,290` root cases) again finds **only the rank-16 Kummer biplane**.
   - **Exact open $G_D$ corridors `[T3][T4]`:** Any $G_D$-equivariant carrier of $\lambda_{5/3} \neq 0$ must either lie in the repeat-free corridor $23 \le r \le 31$ with at least one absent $2$-cycle partner, or have rank $r \ge 32$ on a **non-$\psi$-gradable** configuration whose diagonal $P$-loop class is torsion modulo relation cycles (e.g. chiral idempotent splittings of multiplicity-$\ge 2$ families whose endomorphism algebra jumps at $\psi^6 - 1 = 2^4 \cdot 7^2 \cdot 19 / 3^6$).

---

## 3. Smooth integer W_6 sextics with certified tau-invariant span 6 and 8 (Hypothesis H3.1)

Keeping the exact determinantal residual surface $R = V(w, D)$ of Wave 3b (`deg(R) = 30`, $R^2 = 282$) while adapting a hexahedron of six coplanar weighted complete-intersection faces $S_t = V(l, \lambda_t, Q_0) \subset V(l, Q_0)$ to the determinantal cubic $D$ ($Q_0 = Q_D + \kappa \lambda_2 \lambda_3$ so $D|_{V(l, Q_0)} = \kappa \lambda_1 \lambda_2 \lambda_3$) avoids the $P_5 = [0:0:0:0:0:1]$ singularity obstruction (`52` effective sextic parameters over $\mathbb{Q}$, $F(P_5) = 8 \neq 0$):
- **`data/w6_hexa6_construction_Q.json` (`span = 6`) `[T1][T2]`:** Smooth integer $x_5$-even sextic (`289` monomials, max coefficient `443`, Jacobian tower `426 / 1751 / 426 / 1 / 0` at $p = 251, 509, 1009$) carrying `6` hexahedral faces (spanning `5` independent classes, since $\sum_{t=1}^6 [S_t] = 2 h^2$) plus the non-Koszul rank-6 determinantal residual surface $R$, achieving **certified span `6` in $R(F)_{12}^{\tau = +1}$** and exact degree-24 socle intersection matrix ($S^2 = 34$, $S \cdot S' = -6$, $R \cdot S_t = (12, 24, 24, 0, 0, 0)$, $R^2 = 282$, nonzero Gram determinant $40^4 (20/3)(573/5) \neq 0$ over $\mathbb{Q}$).
- **`data/w6_hexa8_construction_Q.json` (`span = 8`) `[T1][T2]`:** Smooth integer $x_5$-even sextic (`294` monomials, verified at $p = 251, 1009$) adjoining two additional weighted complete intersections sharing conics with faces `4` and `5`, achieving **certified span `8` in $R(F)_{12}^{\tau = +1}$** (`7` from CIs plus `1` independent non-Koszul direction from $R$).

---

## Verification

Run the standalone Wave 3c master verifier from the repository root:

```bash
python3 -B challenges/track5_dwork_level4_and_monic_fano/chiral_gd_and_w6_deg3/verify_all_w3c.py
```
