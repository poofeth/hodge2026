# Wave 2n: Compact Torus 8/8 Hodge-Green Operator, Subcomplex-Isolation Theorem, Pic^0 Torsion-Shell Simple Gluing, and Non-Product 8D Seed 2 Spin(2,7) Coupling

## Overview and epistemic scope

Wave 2n bridges Wave 2m's all-order polynomial Fock Maurer-Cartan witness to the actual compact abelian eightfold $X_0 = \mathbb{C}^8 / \Lambda$ across all `8 / 8` non-split quartic-CM period parameters simultaneously, while advancing two geometric coupling mechanisms on Sharp Line 1 (`Spin(2, 7)`).

Epistemic grading tags follow the repository convention:
- `[T1]` Exact mathematical proof or deterministic finite algebraic certificate.
- `[T2]` Machine-checked computation over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{F}_{1000000009}$, or float64 with explicit residual bounds and planted-fault negative controls.
- `[T3]` Direct structural consequence combining `[T1]` and `[T2]`.
- `[T4]` Open frontier target for successor waves.

Prior-art attributions: Mukai (1981) and Polishchuk (2003) for Fourier-Mukai and theta-bundle calculus on abelian varieties; Mumford (1970) for the index theorem on line-bundle Dolbeault cohomology $H^{0, q}(X_0, L)$; Buchweitz and Flenner (2003) for semiregularity and Atiyah-Kodaira-Spencer obstructions; Kontsevich and Soibelman (2001) for homological perturbation and Kuranishi contraction.

---

## 1. Compact torus 8/8 Hodge-Green operator and Subcomplex-Isolation Obstruction (Hypothesis H4.2)

1. **Exact 16-period lattice and global first-order compact Hodge-Green primitive `[T1][T2]`.**
   On $F = \mathbb{Q}(\sqrt{2}, \omega)$ with $\Lambda = \mathcal{O}_F^4 \subset \mathbb{C}^8$, exact symplectic Frobenius normal forms produce unimodular $U \in GL_8(\mathbb{Z})$, symmetric Siegel period matrices $\tau_a, \tau_b \in \mathfrak{H}_4$, and 4D Cholesky-ellipsoid unitary-gauge theta bases $\psi^{(0)}_m(z)$. Across all `4` split parameters $s \in \mathcal{M}_4$ ($F^{0,2}_{L, s} = 0$ to `2.78e-17`) and all `4` transverse Beltrami parameters $t = (t_1, t_2, t_3, t_4) \in \mathbb{C}^4$ simultaneously ($\det \mu(t) = (t_1 t_2 t_3 t_4)^2 \neq 0$), the compact Hodge-Green operator
   $$h_{1, \Lambda}(t)\,\psi^{(0)}_m(z) = -G_\Lambda\!\left(\mu(t)\partial_L \psi^{(0)}_m\right)(z) = \frac{1}{\pi} \sum_{p, q = 0}^{7} M_G(t)_{pq}\, D_p D_q \psi^{(0)}_m(z)$$
   satisfies the exact compact Hodge identity $\bar\partial_L(h_{1, \Lambda}\psi) + \mu(t)\partial_L\psi = \bar\partial_L^* \Delta^{-1}(F^{0,2}_{L, t}\psi)$ to `6.51e-17` (diagonal) and `1.45e-16` (non-diagonal $\mathbb{Q}(\sqrt{2})$), with exact $\Lambda$-multiplier quasi-periodicity around all `16 / 16` real lattice periods (`3.15e-13` diagonal; `1.17e-10` non-diagonal).

2. **Compact versus Fock 2-step comparison `[T1][T2]`.**
   On distinct-ray rank-1 corners of $K^*_{\mathrm{base}}$, $\|W_2 H_1^T\|_{\max} = 2.22 \times 10^{-16}$, so $\Delta_{\mathrm{rel}} \equiv 0$ and the compact 2-step obstruction vanishes identically across all theta channels and all $t \in \mathbb{C}^4$. On full-rank positive-definite steps ($B_{22} \circ F_{21}$), multi-channel theta spreading varies $\Delta_{\mathrm{rel}}(\psi_1, \psi_2)/(\psi_1\psi_2)$ by `1.994412` across $X_0$ (versus `0.0` in Fock), and the `6` simultaneous quadratic cross-terms $t_a t_b$ raise Wave 2m's `60`-column `C_{B22}` system from `49` equations (nullity `11`) to `97` equations (rank `60 / 60`, nullity `0`).

3. **Theorem 1.2 (Subcomplex-Isolation Obstruction on $E^*_{338}$ on compact $X_0$) `[T1][T2]`.**
   In Wave 2m's `338`-component `95,744`-bundle complex $E^*_{338}$, the `168` positive Koszul cubes form an exact subcomplex $C_{\mathrm{pos}} \hookrightarrow E^*_{338}$ (`47,360` line bundles, `0` outgoing bridges) with quotient $E_{\mathrm{nonpos}} = E^*_{338} / C_{\mathrm{pos}}$. Every pair $(L_a \in C_{\mathrm{pos}}, L_b \in E_{\mathrm{nonpos}})$ has strictly negative-definite curvature difference of signature `(0, 8, 0)` ($q_{\mathrm{Dolb}} = 8$ by Mumford's index theorem). Because $\max \deg(C_{\mathrm{pos}}) = +1$ and $\min \deg(E_{\mathrm{nonpos}}) = -5$, every spectral-sequence term for $\mathrm{Ext}^1_{D^b(X_0)}(C_{\mathrm{pos}}, E_{\mathrm{nonpos}})$ has total degree
   $$\deg_{\mathrm{tot}} = k_b - k_a + 8 \ge (-5) - (+1) + 8 = +2 > +1,$$
   forcing $\mathrm{Ext}^1_{D^b(X_0)}(C_{\mathrm{pos}}, E_{\mathrm{nonpos}}) = 0$. Any first-order global compact deformation of $E^*_{338}$ therefore restricts to $C_{\mathrm{pos}}$ alone, whereas $[A X B^T](C_{\mathrm{pos}}) \neq 0$ modulo $1000000009$ on all `4 / 4` transverse parameters (`30` nonzero slots at degree `4` and `12` at degree `6`).

4. **Exact scope and open compact escape corridors `[T2][T4]`.**
   Theorem 1.2 rules out compact descent only for complexes whose positive ample cubes sit at cohomological degrees $\le +1$ with pure `(0, 8, 0)` reverse differences. Shifting $C_{\mathrm{pos}}$ by an even shift `[+2]` preserves `(-1)^2 = +1`, all `625` Chern coordinates, and all `576 / 576` global `A X B^T = 0` equations while creating $k_a - k_b = 7$ pairs (`(+3, -4)` and `(+2, -5)`) where $\mathrm{Ext}^1_{D^b(X_0)} \cong H^{0, 8}(X_0, L_b \otimes L_a^{-1}) \cong H^0(X_0, L_a \otimes L_b^{-1})^\vee \neq 0$ provides Serre-dual return channels; indefinite `(4, 4, 0)` catalyst bridges likewise lower $q_{\mathrm{Dolb}}$ from `8` to `4`.

---

## 2. Pic^0 torsion-shell simple gluing and non-product 8D Seed 2 Spin(2,7) coupling (Hypothesis H1)

1. **Biconnected rigidity and Pic^0 torsion-shell simple gluing `[T1][T2]`.**
   On `INTEGRAL.md`'s `48`-vertex `50 x 50` seed over $\mathbb{F}_{1000000009}$, $\mathrm{Ext}^1 = 0$ holds on all `48 / 48` singletons, all `1,128 / 1,128` pairs `|S| = 2`, and all `228 / 228` monotone 4-cycle diamonds. Sharing a complete neighborhood shell $S = \mathrm{adj}(v)$ around an unshared vertex $v \notin S$ gives $\dim \mathrm{Ext}^1 = m_v^2$ on all `48 / 48` vertices. Exact integer Smith Normal Form classification of $T_v = \bigcap_{u \in \mathrm{adj}(v)} \pi_u^*(\mathrm{Pic}^0(E_u))$ on $E_\omega^4$ proves **`28 / 48` degree-6 vertices carry nontrivial finite torsion** (`12` with $\mathbb{Z}/2\mathbb{Z}$ and `16` with $\mathbb{Z}/3\mathbb{Z}$), yielding `208` disjoint-shell pairs at graph distance $\ge 3$. On `(v_1, v_2) = (4, 15)` (`|S| = 46`), the `100 x 100` coupled complex $b_{\mathrm{mix}}(M_1, N_2)$ satisfies $b^2 = 0$, exact $\mathrm{Sym}^2(\mathbb{R}^4)$ returns, $\dim \mathrm{End} = 1$, and zero proper nonzero vertex-graded invariant subrepresentations if and only if $M_1 \neq 0$, $N_2 \neq 0$, and $M_1 N_2 \neq 1$. Across `PACKETS.md`'s `16`-copy union (`2,304` corners), opposite-$Q$-sign copies share `0 / 2,304` corners.

2. **Non-product 8D Seed 2 breaking the `D_4` product ceiling `tr(A) <= 39 / 11` inside the strict `TRIANGLE.md` cone `[T2][T3]`.**
   On 1-site $t$-flow ($X_0 = t P$) with zero neutral lines, `Seed 1` (`1,354` corners) violates $\ell > 0$ for all $t > 1$, whereas `Seed 2` (`2,496` corners) satisfies all three `TRIANGLE.md` inequalities ($\ell > 0, \tau_3 > 0, e_2 > 0$) with `0` singular corners for all $t > 1$, reaching `tr(A)_eff = 5.955690` and `cos^2_Z = 0.99999875` at $t = 1.05$. Full unreduced multithreaded C++20 2-site sums (`6,230,016` pairs on `S2 x S2`) exceed `39 / 11 = 3.545455` inside the strict `TRIANGLE.md` cone (`tr(A)_eff = 5.043110` on `S2 x S2 (1, 1)` at $t = 2.20$; `tr(A)_eff = 5.326593` and `cos^2_Z = 0.99965837` on `S2 x S2 (1, 0.25)` at $t = 1.30$), with $e_2 = 0$ acting as the binding equal-weight 2-site boundary near $t = 2.18$.

---

## Verification

Run the standalone verifier from the repository root:

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2n_compact_torus_8of8_and_seed2_spin27.py
```
