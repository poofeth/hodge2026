# Wave 3: Blind cubic-anchor-free residual recovery and two-atom Orlov decomposition on smooth sextic fourfolds

## Epistemic grading and prior-art attributions

Every claim in this document carries one of four epistemic grades:

- `[T1]` Exact mathematical proof or deterministic certificate over exact finite-field arithmetic.
- `[T2]` Blind algorithmic recovery over `F_251` certified by the independent C++20 Kapustin-Li evaluation kernel with planted-fault negative controls.
- `[T3]` Exact open structural boundary or characteristic-zero lift target.
- `[T4]` Research roadmap note.

Prior-art attributions:

- **Eisenbud (1980)** for matrix factorizations and free resolution homotopies over hypersurface rings.
- **Orlov (2009)** for the triangulated equivalence `D^b_sg(R_F) ~= HMF^{gr}(F)` on smooth sextic fourfolds (`h^{4,0} = 1, h^{3,1} = 426`).
- **Peskine and Szpiro (1974)** and **Kustin and Ulrich** for liaison and determinantal residual ideals.
- **Kapustin and Li (2003)** and **Polishchuk and Vaintrob (2012)** for the boundary Chern character `STr((dQ)^6)` in `R(F)_12`.
- **Rond (`arXiv:1506.04717`)** for multi-generator syzygy and linkage stratification background.

Executable verifiers and receipts:

- `challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/verify_blind_quartic_and_two_atom_mf.py`
- `challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/scripts/blind2.py`
- `challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/scripts/w3lib.py`
- `challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/receipts/blind_quartic_and_two_atom_mf_receipt.json` (`78 / 78` checks passed)

---

## 1. Cubic-anchor-free blind determinantal residual recovery (`[T1]`, `[T2]`)

Wave 2d solved blind non-Koszul residual recovery when `Ann_{R(F_1)}(P_target)_3` had dimension `1` (`deg u = (2,2,2), deg u' = (2,2,3)`). Wave 3 removes the cubic anchor completely (`Hypotheses H3.2` and `H4.2`).

On three independent random smooth deformed sextics `F_1 = u^T M u' + lambda det M` over `F_251` with `deg u = (2,2,2)`, `deg u' = (2,2,2)`, `deg M_{ij} = 2`, and `lambda in F_251^*` (`quartic1_222_222`, `quartic2_222_222`, `quartic3_222_222`), neither Koszul complete intersection survives on `X_1 = V(F_1)`. Only determinantal residual surfaces `I_R = (w_0, w_1, w_2, det N)` of generator degrees `(4, 4, 4, 6)` and Betti numbers `(1, 4, 6, 3)` survive.

1. **Blind annihilator fingerprint (`[T2]`):** `dim Ann_{R(F_1)}(P_target)_d` for `d = 1 to 6` equals `(0, 0, 0, 15, 90, 280)` with `rank(H_P : R_6 -> R_18) = 182`. In particular `a_1 = a_2 = a_3 = 0`, `a_6 / (a_4)_6 = 0`, and `{q in S_2 : q F_1 in (a_4)_8} = S_2`, so every Wave 2d cubic-anchor step is inapplicable.
2. **Rank-6 quadratic syzygy stratum, Koszul-invariant support-rank scan, and colon certificate (`[T1]`, `[T2]`):**
   - From `(F_1, P_target)` alone, quadratic syzygies of the `15`-dimensional quartic anchor `a_4` have dimension `35` with positive-dimensional rank-`6` stratum (`F - F = sum_j u'_j w_j - sum_i u_i v_i = 0`). Enumerating randomized anchor bases surfaces candidate `6`-dimensional quadric net spaces `U`.
   - Intersecting `a_4 cap (U)_4` gives a `6`-dimensional linkage plane `WV`. Modulo Koszul syzygies in `U (x) U`, the coefficient map in `U (x) (S_2 / U)` has generic support rank `5` and drops to `3` on two codimension-`3` planes inside `P(WV) = P^5`. One interpolated `4 x 4`-minor scan on a `P^3` section locates both rank-`3` triples without any `Gr(3, 6)` search.
   - The colon test `dim {q in S_2 : q F_1 in (w)_8} == 3` certifies true linkage triples (`adj(N) w = det(N) u` puts `D u_i` in `(w)_8`, vs `0` on random `3`-planes), and Eisenbud's free-resolution homotopy builds a raw rank-`7` factorization that reduces after `1` unit cancellation (`lambda`) to rank `6` with entry degrees `{2, 4}`.
3. **Kernel acceptance and positive-dimensional class-sharing residual family (`[T2]`):** Across all `3 / 3` blind instances (`87.9 s`, `87.7 s`, `113.6 s`), the independent C++20 evaluation kernel accepts the recovered rank-`6` matrix factorization with `status = PASS`, `total_rank = 6`, `c_scale = 1`, and `r12_mismatches = 0`. Moreover, check `Q10` reveals a geometric phenomenon on `X_1`: `span(w_r), span(w), span(v)` have joint dimension `9`, showing that `X_1` carries a positive-dimensional family of distinct determinantal residual surfaces sharing one identical Hodge class in `R(F_1)_12`.

---

## 2. Blind two-atom Orlov decomposition via zero-search commutant split (`[T1]`, `[T2]`)

On smooth sextics `X = V(F)` carrying two disjoint `(2, 2, 2)` Koszul complete intersection surfaces `Z_1 = V(u)` and `Z_2 = V(u')` (`twoatom1_222_222`, `twoatom2_222_222`), the solver receives only `(F, P_target)` for `P_target = c_1 P(Z_1) + c_2 P(Z_2)` with unknown nonzero weights `(c_1, c_2)`.

1. **Unique rank-6 Segre syzygy and 2D self-adjoint commutant algebra (`[T1]`, `[T2]`):** Here `dim Ann(P_target)_d` equals `(0, 0, 0, 15, 90, 279)` (`rank(H_P) = 183`), and `a_4 = span(u_i u'_j) + span(w) + span(v)` (`9 + 3 + 3 = 15`). The `9`-dimensional Segre subspace `(I_1 I_2)_4` pins a unique rank-`6` quadratic syzygy whose entry span is `U = span(u) (+) span(u')`. Because the multiplication forms `beta_k(q, q') = [q q']_k in S_4 / a_4` vanish on `span(u) x span(u')` and are nondegenerate on each diagonal block, the operators on `U` self-adjoint for every `beta_k` form an exact `2`-dimensional algebra whose eigenspaces recover `span(u)` and `span(u')` with zero search.
2. **Kernel acceptance and six planted-fault negative controls (`[T2]`):** Both blind instances (`43.0 s`, `42.0 s`) recover `span(u)` and `span(u')` on the nose, fit the hidden weights (`(188, 223)` and `(60, 12)`), and pass the C++20 evaluation kernel (`total_rank = 8, c_scale = 1, r12_mismatches = 0`). All six negative controls (`N1` corrupted entry, `N2` monomial class, `N3` random degree-12 form with `a_1..a_4 = 0` and `rank(H_P) = 426`, `N4` dropped residual generator, `N5` swapped weights giving `1,743 / 1,751` mismatches, and `N6` single-atom rejection) behave as predicted.

---

## 3. Exact-scope two-CI Hessian-rank ceiling and open multi-atom ladder (`[T1]`, `[T3]`)

- **Exact-scope negative result (two-CI `rank(H_P) <= 198` ceiling) (`[T1]`, `[T2]`):** Because `rank(H_P) = 462 - dim Ann(P)_6` and two disjoint complete intersections on `X` force `F = u^T M u'`, both linkage triples `w = M^T u` and `v = M u'` together with `I_1 I_2` lie in `Ann(P)_6`, capping measured two-atom Hessian ranks at `183` (`(2,2,2)+(2,2,2)`), `192` (`(2,2,2)+residual(2,2,3)`), and `198` (`(2,2,2)+(3,3,3)`).
- **Concrete structures left open (`[T3]`, `[T4]`):** This ceiling applies strictly to pairs (`k = 2`) of linked complete intersections. Three or more (`k >= 3`) disjoint complete intersections (`k = 3` `(2,2,2)` CIs via trilinear `27`-monomial sextics, or `k = 4, 5` `(1,2,2)` CIs), mixed `CI + residual` basis-randomized Segre extraction (`ciplusres_222_223`), `4`-dimensional cubic-anchor `(2,2,3)+(1,2,3)` filtering (`rank6a/b_223_123`), full `426 / 426` plane-free Fano/syzygy inversion, and Hensel/LLL lifting from `F_251` to `Q` remain open and active (`[T3]`).
