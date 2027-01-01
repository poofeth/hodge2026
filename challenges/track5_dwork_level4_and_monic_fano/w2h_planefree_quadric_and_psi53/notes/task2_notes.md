# Task 2 notes: exhaustive `psi = 5/3` closures, packaged and re-verified

Thread: Wave 2h Thread 5h, Task 2. Source packaged from `w2g_seed/f2_exhaustive_certs.cpp` (read only).
Deliverable source: `src/f2_psi53_certs.cpp`. Certificate output: `data/f2_psi53_certs.json`.

Epistemic tags used below: `[T1]` exact finite-field certificate, `[T2]` audited with positive and
planted controls, `[T3]` exact open boundary, `[T4]` roadmap note.

## 1. What is being certified

The target is the Dwork sextic fiber at Guillera's `psi = 5/3`, written in the `C_5` Fourier
coordinates `(x5, u0, u1, u2, u3, u4)`:

```
F = x5^6 + 5^-5 * sum_{wt(c) = 0} multinom(6; c) u^c - 10 * 5^-5 * x5 * det Circ(u0..u4),
wt(u^c) = c1 + 2 c2 + 3 c3 + 4 c4 mod 5.
```

Three parts run:

- Part L, partition span test over `F_61`. For each partition `(r0, r1, r2)` with
  `r0 + 2 r1 + 2 r2 = 6`, build the span of the allowed cubic products and test whether `F` lies in
  that span.
- Part A, exhaustive `C_5`-character `(2,1,1)` search over `F_61` for
  `F = W0 WT0 + A B + C D` with weights `0, 0` and `1, 4` and `2, 3`.
- Part B, exhaustive sign-twisted `D_5` 39-parameter `6x6` quadric Pfaffian search over `F_331`
  for `Pf_6(K) = F`.

## 2. Exact command line

```
c++ -std=c++20 -O3 -pthread src/f2_psi53_certs.cpp -o f2_psi53_certs     # arm64 darwin clang
g++ -std=c++20 -O3 -march=native -pthread f2_psi53_certs.cpp -o f2_certs  # x86_64 Ubuntu g++ 11.4

./f2_psi53_certs --threads 48 --controls 3 --seed 20270101 --deep-controls \
    --out data/f2_psi53_certs.json
```

Flags: `--threads N`, `--out PATH`, `--controls K` (extra randomized planted controls per solver),
`--seed S`, `--quick` (skip the heavy Guillera scans), `--parts LAB` (select parts),
`--deep-controls` (also run the unrestricted capped positive control per Part A control),
`--qu-zero-controls` (also attempt the cost-pathological `qU = 0` controls, see section 6).
Exit code is `0` only when every listed condition holds, `1` on any failed condition, `3` on an
internal precondition violation such as an inverse of zero.

## 3. Determinism changes relative to the seed

The seed merged per-thread result buffers in thread-completion order and used a
`stop_on_first` early exit driven by a shared mutable counter, so both the reported counts and the
reported solution of a positive control depended on thread scheduling. In the packaged version:

- every parallel loop writes into a per-task slot indexed by the task number, and merged output is
  concatenated in task index order, so all counts are independent of `--threads`;
- solution lists are sorted by a total order on the parameter tuple and deduplicated;
- the only early exits are explicit and their verdicts are thread-count independent: a targeted scan
  stops once a named target has been emitted (the predicate "the target was emitted" is a property of
  the union over all tasks), and a capped scan stops once a requested number of solutions exists.
  Whenever an early exit fires, the JSON marks the auxiliary counts with
  `early_exit_partial_counts: true`.

Verified: identical JSON counts on `--threads 4` locally and `--threads 48` remotely (section 7).

## 4. Results

### Part L, partition span test mod 61 `[T1]`

| partition `(r0, r1, r2)` | span rank | rank of span + `F` | `F` support outside span, mod 61 | same over `Q` | excluded |
| --- | --- | --- | --- | --- | --- |
| `(0,0,3)` | 76 | 77 | 11 | 11 | yes |
| `(0,1,2)` | 87 | 88 | 3 | 3 | yes |
| `(0,2,1)` | 87 | 88 | 3 | 3 | yes |
| `(0,3,0)` | 76 | 77 | 11 | 11 | yes |
| `(2,0,2)` | 90 | 91 | 4 | 4 | yes |
| `(2,1,1)` | 94 | 94 | 0 | 0 | no |
| `(2,2,0)` | 90 | 91 | 4 | 4 | yes |
| `(4,0,1)` | 90 | 91 | 4 | 4 | yes |
| `(4,1,0)` | 90 | 91 | 4 | 4 | yes |
| `(6,0,0)` | 68 | 69 | 22 | 22 | yes |

The span ranks reproduce the seed list exactly. The seed reported only the ranks and treated
`rank < 94` as exclusion. A rank below 94 does not by itself exclude `F`, because a proper linear
subspace can still contain `F`. The correct criterion is span membership, and it is the second and
third columns that decide: for the nine excluded partitions the rank strictly increases when `F` is
appended, so `F` is not in the span. The spans here are spanned by coordinate monomials, so the
exclusion is witnessed concretely by monomials in the support of `F` that the partition cannot
reach, counted in column four. Column five repeats the count on the integer model `5^5 F`, so the
exclusion is not an artifact of reducing mod 61. Exactly one partition, `(2,1,1)`, has full span
rank 94 and is therefore not excluded by any linear argument, which is why it needs the exhaustive
Part A search.

### Part A, `C_5`-character `(2,1,1)` over `F_61` `[T1]`, `[T2]`

Guillera `psi = 5/3`, exhaustive: 2 fixed-line cubic pairs, 459168 slice survivors,
0 full solutions, all reported solutions re-verified. These three numbers reproduce the seed
(`guillera_5_3_cubic_pairs: 2`, `guillera_5_3_slice_survivors: 459168`,
`guillera_5_3_full_solutions: 0`) exactly.

The packaged run additionally reports `slice_survivors_qU_zero: 0`, which matters for the cost
defect in section 6: the stratum that would blow up the cascade contributes no survivors on the
Guillera target, which is why the exhaustive scan terminates.

Controls, all recovered: the seed planted instance, three randomized planted instances, and two
in-scope degenerate instances (`degenerate_um_zero`, `degenerate_M_zero`). Each control is checked
two ways.

1. Cell-restricted recovery. The planted decomposition is mapped into the solver chart, and the
   scan restricted to that point's own cubic-pair index, `qU` class, `qV` value and `qA` cell is run
   to exhaustion. Both the planted point and its `W0` with `WT0` swap are confirmed present. Each
   such scan yields exactly 1 slice survivor and exactly 1 full solution, in a few milliseconds.
2. Unrestricted capped scan (`--deep-controls`). The full cascade with no restriction at all is run
   until it has emitted one solution. All 6 controls return a solution, in 1.2 to 1.9 seconds each
   on 48 threads. This is the faithful analogue of the seed's positive control, made deterministic:
   the verdict "at least one solution exists" does not depend on the thread count.

Check 2 is what establishes that the Guillera result of 0 solutions is a property of the target and
not a solver that never reports anything: the same unrestricted code path, on a planted target,
returns a solution quickly.

### Part B, sign-twisted `D_5` `Pf_6` over `F_331` `[T1]`, `[T2]`

Fixed-line factorization verified rather than assumed: `z^6 - 10 z + 5 mod 331` has exactly the
roots `61` and `181`, the two remaining quadratic factors have non-square discriminants, and the
product of the three binary quadrics equals `F` restricted to the fixed line.

Guillera `psi = 5/3`, exhaustive: 6 quadratic-factor permutations, 24 permutation and gauge-class
cases, 16 slice survivors on the `u1 u4` slice and 16 on the `u2 u3` slice, 0 full 39-parameter
solutions. The seed numbers (`guillera_5_3_quad_permutations: 6`,
`guillera_5_3_perm_kappa_cases: 24`, `guillera_5_3_slice_survivors: 16`,
`guillera_5_3_full_39param_solutions: 0`) are reproduced exactly.

A structural detail the seed did not record: `slice_pairs_tested` is 0 on the Guillera target. No
pair of slice solutions satisfies the gauge compatibility condition linking the two slices, so the
39-parameter extension stage is never entered. The closure at `psi = 5/3` is therefore already
forced at the gauge-matching step between the two slices, not at the 39-parameter stage.

Seed planted control, identity permutation only (seed comparable): 8 slice survivors, matching the
seed, and 32 raw hits, also matching the seed, which deduplicate to 8 distinct 39-parameter
solutions. See section 5. The same planted instance searched blind over all 6 permutations and all
4 gauge classes gives 48 slice survivors and still recovers the planted point.

Controls, all recovered: three randomized planted instances in randomly drawn permutations and gauge
classes, and five in-scope degenerate instances exercising the special branches of the slice solver
(`La = 0` and `Lb = 0`, the two `zero_case` branches; `La` proportional to `Lb`, the `dep_case`
branch; `c14 = 0`; `d23 = 0`). Every reported full solution is re-verified by expanding the
15-term Pfaffian and comparing against the target polynomial.

## 5. The seed's "32" planted solutions `[T1]`

The seed reported `planted_pos_ctrl_full_39param_solutions: 32`. That figure counts hits with
multiplicity from the `(sg2, sg4, lam)` gauge enumeration in the extension step. Deduplicating the
resulting 39-parameter tuples gives 8 distinct solutions, and `32 = 8 * 4`. The factor 4 is the
Klein four-group of sign choices `(sg2, sg4)` in `{+1, -1}^2`, which is redundant in the seed's
parametrization: each distinct parameter tuple is produced four times. The packaged JSON reports
both numbers, `raw_full_hits: 32` and `distinct_full_solutions: 8`, and lists the 8 tuples. The
planted point is among them, so the orbit statement is that the planted point sits in an orbit of 8
distinct parameter tuples all giving the same Pfaffian.

## 6. Defects found in the seed `[T1]`

1. Nondeterministic positive control. `stop_on_first` read a shared non-atomic counter
   (`res.full_solutions`) from worker threads while the main thread wrote it, and which solution was
   reported depended on scheduling. Fixed by the determinism changes in section 3. This is also a
   data race on a non-atomic `size_t`, so the seed program has undefined behaviour under the C++
   memory model, independent of the count question.

2. Cost blow-up in the `qU = 0` stratum, and the seed's control silently avoided it. When the
   slice quadratic `qU` vanishes, the quantity `qAW` vanishes too, and three of the cascade's
   scalar divisions (for `b7`, `a10`, `d9`) degenerate from a single determined value into a full
   sweep over all `p` residues, so one cell costs about `p^5` instead of about `p^2`. The seed's
   positive control skipped the stratum outright (`if (stop_on_first && qU_zero) continue;`), so the
   control never paid that cost. The packaged version reports the stratum's survivor count, and on
   the Guillera target it is 0, so the exhaustive certificate is unaffected. A planted instance
   placed deliberately in that stratum does not finish in reasonable time; those two controls are
   gated behind `--qu-zero-controls` and are not part of the pass criteria. Note that this is
   specific to the stratum and not to planted instances in general: planted instances with `qU`
   nonzero are solved by the unrestricted cascade in under 2 seconds (section 4, check 2). Recorded
   as a cost boundary, not a correctness gap in the Guillera result.

3. Unchecked inverses of zero. The seed used a table with `inv[0] = 0`, so a zero denominator
   silently produced 0 rather than failing. Affected sites included `inv[oc]`, `inv[L6]`,
   `inv[Q[2]]` in the modular-quadratic helpers, `inv[det]` in `inv_mod_deg2` (which is only valid
   when `gcd(A, Q) = 1`), and `inv[(2 * A) % p]`. The packaged version routes these through a
   checked inverse that aborts with exit code 3 and a named site. No abort was triggered on any run
   reported here, so the seed's results were not corrupted by this, but the guard is what
   establishes that.

4. Assumed rather than verified arithmetic facts. The seed hard-coded the factorization of
   `z^6 - 10 z + 5 mod 331` into three binary quadrics, and hard-coded `-1` as a non-square mod 331
   with the comment `331 == 3 mod 4`. Both are true and both are now verified at run time by Euler's
   criterion and by multiplying the three quadrics back together, rather than trusted. A related
   seed comment (`== 1 since k0*k1*k2 == 1? No, k0*k2 = k1^{-1}`) shows the author was unsure about
   the gauge normalization; the packaged code computes `k0` as the inverse of `k1 * k2` through a
   checked inverse so the constraint `k0 k1 k2 = 1` holds by construction.

5. Mislabelled control. The seed JSON key is `fermat_pos_ctrl`, and the printed label says
   `Planted_pos_ctrl`, but the instance is neither the Fermat fiber nor `psi = 0`: the code plants an
   explicit `W0 WT0 + A B + C D` decomposition at `p = 61` that reuses Guillera's own fixed-line
   cubic pair and Guillera's `w_lin0` and `w_lin1` values. The packaged JSON names it
   `seed_planted_211` under a `controls` array.

6. Dead code. `cmat` in the `C_5` solver is written and never read. Removed.

## 7. Machines, thread counts, timings

Local: Apple M4 Max, 16 cores, arm64, Apple clang 21.0.0, darwin 25.6.0. The machine was under heavy
load from other agents during this work (load average about 225), so local timings are not
representative of the hardware.

Remote: Linux test node instance, AMD EPYC 9655, 48 hardware threads, x86_64, Ubuntu 22.04, g++ 11.4.0,
working directory `remote_validation/`.

Both machines ran the identical final source with identical arguments
(`--controls 3 --seed 20270101`) and different thread counts:

| run | machine | threads | scope | wall clock | exit |
| --- | --- | --- | --- | --- | --- |
| `data/f2_psi53_certs.json` | EPYC 9655, x86_64, g++ 11.4 | 48 | all parts, `--deep-controls` | 507.1 s | 0 |
| `data/f2_psi53_certs_local_arm64.json` | M4 Max, arm64, clang 21 | 4 | all parts | 2854.8 s | 0 |
| `data/f2_psi53_certs_local_arm64_partA.json` | M4 Max, arm64, clang 21 | 4 | Part A, `--deep-controls` | 987.6 s | 0 |

Component timings on 48 threads: Part A Guillera 4.8 s, Part B Guillera 64.9 s, each Part B control
about 50 to 85 s, each Part A unrestricted capped control 1.2 to 1.9 s. On the 4-thread local run
Part A Guillera took 62.3 s and each Part B control about 160 to 200 s; the local machine was under
load from other agents, so its wall clock is not a hardware comparison.

Determinism check: the JSON files are identical after removing the `threads` field and every field
whose name contains `elapsed` or `sec`. Every count, every survivor total, every solution list and
every control verdict agrees between a 48-thread x86_64 run and a 4-thread arm64 run. This was
confirmed both for the whole certificate (remote all parts against local all parts) and for Part A
with `--deep-controls` (remote against `data/f2_psi53_certs_local_arm64_partA.json`).

Control summary, both machines: 6 of 6 Part A controls recovered the planted point and its swap and
returned a solution from the unrestricted capped scan, 8 of 8 Part B controls recovered the planted
point with 8 distinct solutions each.

## 8. Scope and what is not proved `[T3]`

The certificates are exhaustive searches over `F_p`-points of explicitly normalized parameter charts.
Precisely what they establish:

- Part A establishes that there is no `F_61`-rational `(2,1,1)` decomposition
  `F = W0 WT0 + A B + C D` of the stated `C_5`-character shape, in the solver's normalized chart:
  `W0` restricted to the fixed line is a monic cubic factor of `F` restricted to that line, the
  `u0 u3^2` coefficient of `A` is scaled to match `w_lin0`, and the `u2^3` coefficient of `D` is
  scaled to 1. Solutions outside that chart, if the normalization is not always achievable, are not
  covered; the packaged code reports `planted_normalizable` per control so the chart assumption is
  visible.
- Part B establishes that there is no `F_331`-rational sign-twisted `D_5` 39-parameter `6x6`
  quadric Pfaffian with `Pf_6(K) = F`, over the 6 orderings of the three fixed-line quadratic
  factors and the 4 gauge classes generated by the non-square `-1`.

These are statements about `F_p`-rational points of those charts. They do not prove nonexistence
over `F_p_bar`, over `Q_bar`, or over any extension field, and they do not prove nonexistence for
`psi = 5/3` in characteristic zero. A decomposition defined over `F_{61^k}` or `F_{331^k}` for
`k > 1`, or over a number field whose reduction does not land in these charts, is untouched by this
computation. The partition span test of Part L is a genuine linear exclusion and does hold over `Q`
for the nine partitions, as column five of the table records, but it says nothing about `(2,1,1)`.

A non-existence result mod `p` does imply non-existence over `Z` localized at `p` for decompositions
with `p`-integral coefficients that reduce into the chart, which is the useful direction; it does not
imply non-existence over `Q` in general, because a rational decomposition may have denominators
divisible by `p` or may reduce outside the chart.

## 9. Roadmap `[T4]`

- The `qU = 0` stratum of the Part A cascade deserves a separate treatment with its own
  normalization, so that a planted control inside it becomes checkable. At present the stratum is
  certified empty on the Guillera target only through its survivor count being 0.
- Part B closes at the gauge-matching step between slices. Understanding why no slice pair matches
  would likely give a short structural proof that replaces the `F_331` search, and one that would
  not be limited to a single prime.
- Running both parts at a second split prime would raise confidence that the closures are not
  accidents of the chosen prime.
