# Wave 3b (Opus 5.6): Search-Free Partner-Pencil `k`-Atom Blind Orlov Recovery at `rank(H_P) = 273`, Exact Characteristic-Zero `Q` CRT Lift, and `ciplusres` Single-Step Reduction

Executable package: [challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/verify_highrank_multiatom_and_qlift.py](../challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/verify_highrank_multiatom_and_qlift.py)
Full technical report: [REPORT.md](../challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/REPORT.md) and [LAB_NOTES.md](../challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/LAB_NOTES.md)

## Epistemic tags and prior-art attribution

- `[T1]`: Exact polynomial, matrix-factorization, or modular linear-algebra certificate over `Q` or `F_p` reproduced by `verify_highrank_multiatom_and_qlift.py`.
- `[T2]`: Computational audit across positive benchmarks and planted-fault negative controls.
- `[T3]`: Exact remaining open boundary.
- `[T4]`: Exploratory design note.
- **Prior-art attribution:** Matrix-factorization derived equivalence and Chern-character supertrace identities follow `Orlov 2009`, `Polishchuk-Vaintrob 2012`, and `Kapustin-Li 2003`; Gorenstein linkage and non-Koszul resolution complexes follow `Peskine-Szpiro 1974` and `Eisenbud 1980`.

## 1. Summary of verified results

| Target | Verified statement | Grade |
| :--- | :--- | :--- |
| Search-free Partner-Pencil blind `3 x (2, 2, 2)` recovery at **`rank(H_P) = 273`** | On three independent smooth trilinear sextic fourfolds over `F_251` (`tri3a_222x3`, `tri3b_222x3`, `tri3c_222x3`, `dim Ann(P)_{1..6} = [0, 0, 0, 9, 54, 189]`, `rank(H_P) = 273`, `+75` above the 2-atom ceiling `198`), one generalized eigenvalue problem on `P(Syz) = P^1` (`rank 9 -> 6` at `3` triple roots) recovers all three hidden quadric nets and rank-4 Koszul blocks (`total_rank = 12, c_scale = 1, r12_mismatches = 0`) without any `10^{43}` `Gr(3, 21)` search | `[T1]`, `[T2]` |
| Multi-family blind `k`-atom recovery (`k = 3, 4`) | Blind recovery from `(F, P_target)` alone solves `3 x (1, 2, 2)` (`rank(H_P) = 162`), `4 x (1, 2, 2)` (`rank(H_P) = 216`, `total_rank = 16`), and mixed `(2, 2, 2) + 2 x (1, 2, 2)` (`rank(H_P) = 200`), all accepted with `r12_mismatches = 0` and exact ideal equality; `7` planted negative controls (`N1..N6`, `Q6`) rejected | `[T1]`, `[T2]` |
| Exact characteristic-zero `Q` CRT lift of blind 2-atom recovery (`qtwoatom_222_222`, `qtwoatom2_222_222`) | Proves the integral Jacobian class identity `P_KL(Koszul block) = -det(d(u_0..u_2, g_0..g_2)/dx)` in `R(F)_12`, runs deterministic prime-independent blind recovery at `p = 65521, 65519, 65497` (cross-checked at `65479`), reconstructs the rational nets via CRT, and certifies `A B = B A = F I_4` and exact rational weight/class equality symbolically over `Q` (`PASS` at `p = 251` and `1009`) | `[T1]` |
| Characteristic-zero `Q` lift of cubic-anchor-free `(4, 4, 4, 6)` rank-6 non-Koszul Eisenbud residual (`qquartic_222_222`) | Lifts the reduced rank-6 (`7 -> 6` unit-cancelled) Eisenbud factorization of `(w_0, w_1, w_2, D)` on `F_1 = u^T M u' - det(M^T)` to `8`-bit rational coefficients over `Q`, certifying `A B = B A = F_1 I_6` symbolically over `Q` with `dim Ann(P)_{1..6} = [0, 0, 0, 15, 90, 280]` (`rank(H_P) = 182`) and `PASS` at `p = 251, 1009` | `[T1]` |
| `ciplusres_222_223` Wave 3 generator-completion fix & 1-step reduction + `(2,2,3)+(1,2,3)` cubic-scan proof | Proves exact anchor split `17 = 6 + 6 + 2 + 3`, fixes `complete_net_with_cubic` to scan projective quotient classes (`47`th of `252` classes!), certifies full downstream closure (`total_rank = 8, r12_mismatches = 0`) from the projected rank-5 linkage syzygy, and proves `F_1 - c h in a_4 S_2` is constant (`theta = 56`) across all `c in P(a_3)` on `rank6a_223_123` because `a_3 S_1 subset a_4` | `[T1]`, `[T3]` |

## 2. Open boundaries attacked in Wave 3c

1. Degree-5-anchor (`a_4 = 0`) multi-atom blind recovery on `k122_k5` (`5 x (1,2,2)`, `dim a_5 = 7`, `rank(H_P) = 270`), `mix4_222_122x3` (`254`), and `mix3_222_222_122` (`237`), plus multi-atom benchmarks exceeding `rank(H_P) > 300` (`[T3]`).
2. Oracle-free algebraic surfacing of the rank-5 linkage syzygy inside the `26`-dimensional projected `11 x 21` syzygy module of `ciplusres_222_223`, and prime-independent commutant CRT blind lift of `qquartic_222_222` and `3 x (2, 2, 2)` over `Q` (`[T3]`).

## 3. Reproduction

```bash
python3 -B challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/verify_highrank_multiatom_and_qlift.py --quick
python3 -B challenges/track4_blind_inverse_orlov_mf/w3b_highrank_multiatom_and_qlift/verify_highrank_multiatom_and_qlift.py
```
