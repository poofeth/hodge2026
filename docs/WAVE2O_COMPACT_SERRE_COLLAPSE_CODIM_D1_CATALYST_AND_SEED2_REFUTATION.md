# Wave 2o: Compact Torus E1-to-E2 Serre Collapse, 8-Shell and Containing Codim-(d-1) Catalyst Theorems, Seed 2 Bundle Refutation, and 8D Torsion-Shell Q-Mixing Boundaries

## Overview and epistemic scope

Wave 2o tests the two primary escape routes isolated by Wave 2n on compact non-split quartic-CM abelian eightfolds $X_0 = \mathbb{C}^8 / \Lambda$ (`Hypothesis H4.2`) and on `Spin(2, 7)` hyperholomorphic / quiver constructions over $E_i^{16}$ (`Hypothesis H1`).

Epistemic grading tags follow the repository convention:
- `[T1]` Exact mathematical proof or deterministic finite algebraic certificate over $\mathbb{Z}$ or $\mathbb{Q}$.
- `[T2]` Machine-checked computation over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{F}_{1000000009}$, or float64 with explicit residual bounds and planted-fault negative controls.
- `[T3]` Direct structural consequence combining `[T1]` and `[T2]`.
- `[T4]` Remaining open frontier target for successor waves.

Prior-art attributions: Mukai (1981) and Polishchuk (2003) for Fourier-Mukai and theta-bundle calculus on abelian varieties; Mumford (1970) for the index theorem on line-bundle Dolbeault cohomology; Bloch (1972) and Buchweitz and Flenner (2003) for semiregularity and Atiyah-Kodaira-Spencer classes.

---

## 1. Compact torus E1-to-E2 Serre collapse and minimal catalyst architecture (Hypothesis H4.2)

1. **Theorem 1.1 (Pointwise transverse annihilation on `(4, 4, 0)` and `(0, 8, 0)` harmonic forms) `[T1][T2]`.**
   On $X_0 = A_a \times A_b = \mathbb{C}^8 / \Lambda$ ($\Lambda = \mathcal{O}_F^4$, $F = \mathbb{Q}(\sqrt{2}, \omega)$), exact `16`-period compact harmonic forms $\omega_{(4,4,0)}$ (`dim H^{0,4} = 419,430,400`) and $\omega_{(0,8,0)}$ satisfy `16`-period quasi-periodicity to `2.31e-11`. Across all `4` transverse Beltrami parameters $t \in \mathbb{C}^4$ simultaneously (`8 / 8` period space), $\mu(t)$ is strictly off-block between $A_a$ and $A_b$, so $F^{0,2}_{M, t}$ is pure `(1, 1)_{a,b}` (`aa = bb = 0`, `ab = 0.975413`), forcing $\mu(t)\partial_M \omega \equiv 0$ and $F^{0,2}_{M, t} \wedge \omega \equiv 0$ identically to all orders without any Green primitive.

2. **Theorem 1.2 ($E_1 \to E_2$ collapse of `C_pos[+2]` Serre-dual $H^{0,8}$ returns in $D^b(X_0)$) `[T1][T2]`.**
   Although shifting $C_{\mathrm{pos}}$ by an even shift `[+2]` creates $k_a - k_b = 7$ line-bundle $E_1$ pairs of huge dimension (`1.31 \times 10^{12}` on a prototype pair), passing to $E_2 = D^b(X_0)$ kills every `(+2, -5)` arrow via sheaf injectivity of $(d_K^2)^\vee$ and restricts $\mathcal{H}^3(K^*_{\mathrm{base}}) = \mathcal{O}_{W_3}$ to codimension `3` ($Z_d \cap W_3$ is a curve for $d = 4$ and empty for $d \in \{6, 8\}$). Consequently:
   - On Wave 2m's Acyclic Core (`[0, 4]`), **all `168 / 168` cubes of `C_pos[+2]` remain strictly isolated** ($\mathrm{Ext}^1 = 0$) while all `168 / 168` forward bridges from `Core (+K)[+4]` are severed.
   - On Wave 2l's Bidirectional Core (`[0, 5]`), **`110 / 168` positive cubes** (`52` `4c-`, `30` `6c+`, `26` `6c-`, `2` `8c-`) remain strictly isolated with nonzero Buchweitz-Flenner image modulo `1000000009` on all `4 / 4` transverse directions (`92` slots at degree `4`, `84` at degree `5`, `26` at degree `6`, `3` at degree `7`).
   - Larger even shifts `C_pos[+4]` and `C_pos[+6]` spawn non-scalar $\mathrm{Ext}^0 \neq 0$ (`dim End > 1`), while `C_pos[+8]` resets all $\mathrm{Ext}^0$ and $\mathrm{Ext}^1$ to `0`.

3. **Theorem 1.3 (Curvature-degree cycle law: `>= 8` shells) and Theorem 1.4 (Containing codimension-`(d-1)` catalyst threshold) `[T1][T2][T3]`.**
   - Closing shift and curvature sums on $X_0 = A_a \times A_b$ satisfies $n_+ - 3(n_{+-} + n_{-+}) - 7 n_- = 0$, proving **minimum cycle length `8`** (`>= 8` curvature shells) for both definite `(8,0,0)/(0,8,0)` and `(8,0,0) + (4,4,0)` complexes.
   - Any single nondegenerate line bundle $L_c[-k_c]$ or transverse subvariety catalyst $Z_{d_1} \pitchfork Z_d$ ($d \ge 3$) has Koszul support width `< 6` (`0` simultaneous forward and backward $\mathrm{Ext}^1$ solutions), while containing codimension-2 catalysts ($Z_2 \supset Z_4$, $Z_4 \supset Z_6$) land strictly in Yoneda bidegree `(2, 0)` $\in H^0(Z_d, \Lambda^2 N_{Z_d})$ with zero Bloch semiregularity projection.
   - **Exact surviving compact threshold `[T3][T4]`:** Only a containing codimension-`(d-1)` flag catalyst ($Z_3 \supset Z_4$, $Z_5 \supset Z_6$) at $\Delta k \in \{-1, 0\}$ hits `(1, 1)` $\in H^1(Z_d, N_{Z_d})$, routed around an `>= 8`-shell cycle back into `E_nonpos`. Separately, expanding Fock `E^*_conn(4, n_2)` from `n_2 = 60` to `n_2 = 100` closes all `6 / 6` simultaneous 4-parameter Fock cross-terms $t_a t_b$ (`97` eqs, rank `97 / 100`, residual `4.43e-17`).

---

## 2. Refutation of Seed 2 bundle/quiver realization and 8D torsion-shell Q-mixing boundaries (Hypothesis H1)

1. **Theorem 2.1 (Mobius-invariant `1,344`-component disconnection of `Seed 2`) `[T1][T2]`.**
   Exhaustive C++20 $2 \times 2$ minor evaluation over all $\binom{2496}{2} = 3,113,760$ pairs of `Seed 2` (cross-checked in Python) proves its rank-1 $\mathrm{Ext}^1$ graph has `1,152` edges and **`1,344` disconnected components** (`1,152` isolated `orb_e8h2` singletons plus `192` disconnected `7`-stars). Because invertible rational Mobius and Fourier-Mukai maps preserve $\operatorname{rank}(R(S_j) - R(S_i)) = \operatorname{rank}(S_j - S_i)$, `dim End >= 1,344` holds across every Mobius image, and every degree-1 `orb_3p` 3-plane forces curved $D = 0$ across all `5 / 5` directions.

2. **Theorem 2.2 (`2 / 7` collapse for $t > 1$ and exact nonzero rational $\mathrm{ch}_4(\text{Seed 2})$ lowerings at $t = 1$) `[T1][T2]`.**
   For all tested $t > 1$, `Seed 2` has strictly positive lowering norms on all `5 / 5` nontrivial directions (`2 / 7` horizontal directions). At $t = 1$ (where $\mathrm{ch}_2 = a Z$ and $\ell = 0$), exact rational `Fraction` Laurent expansion (`F = 294,912`, $1/\varepsilon$ pole `= 0`) proves **`4 / 5` lowerings of $\mathrm{ch}_4(\text{Seed 2})$ are nonzero**: `(XII, ZII, JJI, JXJ, JZJ) = (-1/144, -1/36, -17/288, 0, +7/72)`. By `TRACE_BOUND.md` ($\ell = 0 \implies N_{g_j}(\mathrm{ch}_k) = 0$ for all `7 / 7` directions and all $k \ge 2$), no `b^2 = 0` quiver or slope-stable hyperholomorphic bundle on $E_i^{16}$ can realize `Seed 2` at $t = 1$.

3. **Theorem 2.3 (Mobius regularization factorization) and 8D torsion-shell `Q`-mixing boundaries `[T1][T2][T3]`.**
   Any symmetric $P$-anticommuting shift $A$ ($A^2 = c I_8$, $A P + P A = 0$) obeys $(S - A)(R(S) + P) = S(S + P)(I + P A)$ with $\det(I + P A) = (1 + c)^4 \neq 0$, preserving all `1,152` singular corners of `Seed 2`. On $E_\omega^8$, the graded exterior product $B_{8D}(1, -1)$ on `2,400` distinct line bundles (`5,000 x 5,000`) is strictly simple (`dim End = 1`), while three exact invariants (`Pic^0` Chern invariance, `2,304 / 2,304` distinct $Q$-quotients on `ROTATION.md`, and `0` induced edges / max `2 / 18` neighbor overlap on `PACKETS.md` Copy `0` $\cap$ Copy `1`) block direct torsion-shell $Q$-mixing.

---

## Verification

Run the standalone Wave 2o verifier (`~45s`) from the repository root:

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2o_serre_collapse_and_seed2_refutation.py
```
