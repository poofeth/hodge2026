# Wave 2p: Compact Torus Codim-(d-1) Flag Catalyst and 8-Shell Loop Obstructions, and Constructive 21-Orbit Z^8 Joint (ch_2, ch_4) 7/7 Spin(2,7) Witness

## Overview and epistemic scope

Wave 2p tests the minimal surviving compact catalyst architecture on non-split quartic-CM abelian eightfolds $X_0 = \mathbb{C}^8 / \Lambda$ (`Hypothesis H4.2`) and solves the joint $(\mathrm{ch}_2, \mathrm{ch}_4)$ `7 / 7`-direction cone test across the $P_{\mathrm{stab}}$-invariant reflection-orbit cone on $E_i^{16}$ (`Hypothesis H1`).

Epistemic grading tags follow the repository convention:
- `[T1]` Exact mathematical proof or deterministic finite algebraic certificate.
- `[T2]` Machine-checked computation over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{F}_{1000000009}$, or float64 with explicit residual bounds and planted-fault negative controls.
- `[T3]` Out-of-sample separating-hyperplane or structural consequence combining `[T1]` and `[T2]`.
- `[T4]` Remaining open frontier target for successor waves.

Prior-art attributions: Mukai (1981) and Polishchuk (2003) for Fourier-Mukai and theta-bundle calculus on abelian varieties; Mumford (1970) for the index theorem on line-bundle Dolbeault cohomology; Bloch (1972) and Buchweitz and Flenner (2003) for semiregularity and Atiyah-Kodaira-Spencer classes; Kontsevich and Soibelman (2001) for Stasheff $A_\infty$ planar trees.

---

## 1. Compact torus codim-(d-1) flag catalyst and 8-shell loop obstructions (Hypothesis H4.2)

Augmenting Wave 2m/2o's `338`-component witness on $X_0 = \mathbb{C}^8 / \Lambda$ (`800 / 800` even-degree $A X B^T = 0$ slots modulo `1000000009`, $c_W = 6720 \neq 0$) with Chern-neutral containing flag pairs $\mathcal{O}_{Z_{d-1}}[0] \oplus \mathcal{O}_{Z_{d-1}}(\xi)[1]$ ($Z_3 \supset Z_4$, $Z_5 \supset Z_6$) and the `8`-shell `(8,0,0) + (4,4,0)` loop makes the `12`-node $E_1$ directed graph strongly connected (`0` isolated subcomplexes), yet three interlocking theorems prevent global compact Maurer-Cartan cancellation with $\dim \mathrm{End} = 1$:

1. **Theorem 1.1 (Unconditional shift dichotomy $s \in \{0, 1\}$, `(0, 2)`-blindness, and Buchweitz-Flenner Chern-shift mismatch) `[T1][T2]`.**
   Any containing flag catalyst $B = \mathcal{O}_{Z_{d-1}}(L_0 - M)[s]$ with bidirectional $\mathrm{Ext}^1$ to $A = \mathcal{O}_{Z_d}(L_0)$ ($2 \le d \le 6$) satisfies $s \in \{0, 1\}$ unconditionally for every $M \in \mathrm{NS}(X_0)$, projects identically to `0` in $H^2(Z_d, \mathcal{O}_{Z_d})$ (`168 / 168` non-$H$-invariant base twists of $C_{\mathrm{pos}}$ remain obstructed), and even under $H$-invariant twists hits an exact triple mismatch: $(s = 1, M = D_d)$ adds obstructions as $(m + r) F^{0,2}_{D_d, t} \neq 0$; $(s = 0, M = D_d)$ glues $\mathcal{O}_{Z_d} \oplus \mathcal{O}_{Z_{d-1}}(-D_d)$ back into $\mathcal{O}_{Z_{d-1}}$ and destroys $c_W$; and $(s = 0, M = \mathcal{O})$ leaves $-F^{0,2}_{D_d, t}\mathrm{ch}(\mathcal{O}_{Z_d}(L_0)) \neq 0$ (`56` nonzero monomials through degree `7` at $d = 4$; `8` at $d = 6$).

2. **Theorem 1.2 (Galois skew-rank $\ge 4$ floor and universal $\varepsilon^1$ Jacobi-trace decoupling) `[T1][T2]`.**
   Across both real places of $\mathbb{Q}(\sqrt{2})$, every non-$H$-invariant class $M \in \mathrm{NS}(X_0) = \mathbb{Z}^{12}$ has $\max_{t \in \mathbb{C}^4} \operatorname{rk}(F^{0,2}_{M, t}) \in \{4, 6, 8\} \ge 4$ (`1,000 / 1,000` random lattice vectors hit rank `8`, `0` hit rank `2`). By the $O(\varepsilon^1)$ Jacobi identity $\sum_{\mathrm{cyc}(x,y,z)} (\omega_b - \omega_a)(y, z)(T_0)_{ab}(x) = 0$, skew-rank $\ge 4$ forces $(T_0)_{ab} \equiv 0$ between all distinct curvature shells for any constant-$H^1(X_0, \mathcal{O})$ differential across all multiplicities $m_a \ge 1$.

3. **Theorem 1.3 (`8`-shell `(8,0,0) + (4,4,0)` cycle breakage and $\ge 4^8$ Heisenberg channel spreading) `[T1][T2]`.**
   Every `(4, 4, 0)` bundle has full skew-rank `8`; across all Catalan $C_7 = 429$ planar binary Stasheff trees for $m_8$, a single unique tree hits the `(1, 1)` cross-block at shell $k = 7$, while $m_2(\alpha_0, \alpha_0) = 0$ breaks every rank-1 `8`-shell cycle on integral $X_0$ and kills both closing `(4, 4, 0)` arrows in $E_1$ hypercohomology on Koszul higher-rank cycles (with non-scalar $\mathrm{Ext}^0 \neq 0$ appearing at $d \ge 6$, and compact theta multiplication spreading across `4` to `5` Heisenberg channels per complex factor, $\ge 4^8 = 65,536$ channels on $X_0$).

---

## 2. Constructive 21-orbit Z^8 joint (ch_2, ch_4) 7/7 Spin(2,7) witness and connectivity frontier (Hypothesis H1)

1. **Theorem 2.1 (`16 x 8` stack-minor continuation, `15`-dimensional $N_{C_0}(\mathrm{ch}_4)$ subspace, and `16`-coset reduction) `[T1][T2]`.**
   The polynomial stack matrix $M(S) = [S + P;\; P S - I_8]$ evaluates all `382,592` exact lowering slots of $N_{C_k}(\mathrm{ch}_4)$ (`31,360` Type `(3, 0)` plus `351,232` Type `(2, 1)`) uniformly across singular $\operatorname{rk}(S + P) \in \{6, 7\}$ and regular $\operatorname{rk}(S + P) = 8$ corners. Under $|P_{\mathrm{stab}} / \{\pm I\}| = 4,608$, $N_P(\mathrm{ch}_4) \equiv 0$ holds identically on all $S \leftrightarrow -S$ paired orbits, the $P_{\mathrm{stab}}$-invariant subspace of $N_{C_0}(\mathrm{ch}_4)$ has exact dimension `15`, and `16` right cosets match full `4,608`-element averaging to relative error `< 1e-11` (`288x` speedup).

2. **Theorem 2.2 (Sharp $\operatorname{rk} \ge 7$ versus $\operatorname{rk} = 6$ dichotomy and pure root-lattice separation) `[T2][T3]`.**
   Without $\operatorname{rk}(S + P) = 6$ (`dim = 2 / 6`) orbits, $N_{C_0}(\mathrm{ch}_4) = 0$ is strictly infeasible across `350` $\operatorname{rk} \ge 7$ (`dim = 3, 4`) orbits; the separating Farkas vector $W_{\mathrm{fark}} \in \mathbb{R}^{15}$ achieves `200 / 200` out-of-sample separation (`0 / 80` negative on `dim = 3`, `0 / 80` negative on `dim = 4`, `40 / 40` strictly negative on `dim = 2`). Pure small-root $B_8 / D_8 / E_8$ subspaces (`229` orbits including `dim = 2, 3, 4`) also fail joint $(\mathrm{ch}_2, \mathrm{ch}_4)$ vanishing.

3. **Theorem 2.3 (Constructive `21`-orbit small-integer $\mathbb{Z}^8$ regularizable joint $(\mathrm{ch}_2, \mathrm{ch}_4)$ `7 / 7` witness) `[T2]`.**
   Admitting non-root small-integer $\mathbb{Z}^8$ planes (entries in $\{-2, -1, 0, 1, 2\}$) produces an explicit **`21`-orbit positive witness** (`12` `dim = 4`, `5` `dim = 3`, `4` `dim = 2`) verified directly over all `4,608` elements of $P_{\mathrm{stab}}$ and all `382,592` lowering slots:
   - $\max |\mathrm{ch}_2 / \bar u - Z| = 1.044 \times 10^{-13}$ (`7 / 7` horizontal directions on $\mathrm{ch}_2$);
   - $\max |\text{slot of } N_{C_0}(\mathrm{ch}_4)| = 7.696 \times 10^{-14}$ across all `382,592` slots (`7 / 7` horizontal directions on $\mathrm{ch}_4$);
   - `FOURTH.md` parameter $\rho = 0.62123620 \in [11/21, 1]$ ($\mathrm{Var}(D_{\mathrm{res}}) = +26.783 > 0$);
   - All three `TRIANGLE.md` inequalities ($\ell > 0, \tau_3 > 0, e_2 > 0, \mathrm{tr}(A) < 6$) hold along the $P$-centered flow down to $t = 1.0001^+$ ($\mathrm{tr}(A) = 6.000000$).

4. **Theorem 2.4 (`Seed 2` curved rank-2 $45$-degree graph and the connectivity frontier) `[T1][T2][T4]`.**
   Adding all `3,456` curved rank-2 $45$-degree ($z = \pm 1$) edges to `Seed 2`'s `1,152` rank-1 edges merges `{3p, 5p, d8}` into a single `1,344`-vertex giant component while leaving all `1,152` `e8` vertices isolated ($\max \mathrm{tr}(S_0 S) = 4 < 6$, intra-`e8` $\mathrm{tr} = 6$ pairs have rank `4`). Constructing a single `1`-component biconnected (`min_deg >= 2`, $\dim \mathrm{End} = 1$) rank-1 or curved rank-2 reflection graph reaching the $\operatorname{rk} = 6$ negative half-space of $N_{C_0}(\mathrm{ch}_4)$ is the exact next target for `H1`.

---

## Verification

Run the standalone Wave 2p verifier (`~88s`) from the repository root:

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2p_flag_8shell_and_joint_ch2_ch4_7of7.py
```
