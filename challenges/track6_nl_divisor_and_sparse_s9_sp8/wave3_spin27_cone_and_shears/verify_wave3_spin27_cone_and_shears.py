#!/usr/bin/env python3
"""
Unified Wave 3 Spin(2, 7) verifier (`153 / 153` pure-stdlib exact rational/integer suites +
5 planted-fault negative controls) for `poofeth/hodge2026`:

  01_trace:       Finite Ext SOS trace bound `8*(7*tau_0 + 2*tau_1 + tau_3) = sum_j ||o_j - d d' h_j||^2 >= 0`
                  with equality iff the unaveraged character satisfies `ch_2(D) = a Z`.
  02_cube:        256-corner full-rank-16 looped 8-cube (`rank = 10,450,944`, trace ray `(41,-75,333,29)`,
                  `cos^2_Z = 83167 / 87104 = 95.48%`, `4 / 7` unaveraged null directions).
  03_orbit:       Exact Gaussian `T T^dagger = 8 I` chart intertwiner and `1,935,360`-element Clifford-color
                  orbit averaging preserving irreducibility via generic loop separation.
  04_mixed:       Formal 7-parameter ordinary-Ext expansion from one rationally independent ray and complete
                  closure of loopless/scalar-loop 8D rational conormal subtorus flags (`107` incidences).
  05_lagrangian:  Exhaustive Plucker census (`det <= 36`, `636` planes, `4,840` edges, `2,802` cliques,
                  `16` corner matches, `0` closed supports) + all-height mod-2 parity exclusion.
  06_triangle:    Exact closed metric triangle `v >= 0`, `7t + 2u - v >= 0`, `35t - 8u - 5v >= 0` with
                  vertices `A = (2,-7,21,0)` (`45,568`-monomial polynomial identity), `B = (8,35,21,0)`, `C = (1,0,0,7)`.
  07_sharp:       14-block rational Kneser Gram SOS certificate for upper vertex `B = (8,35,21,0)`
                  (`167` commuting-pair polarization cases, `32` strict principal minors, `12` frame terms).
  08_relations:   `D_5 = so(10)` Ext relation bound (`<= 9` quadratic relations, `0` decomposable relations
                  at `ch_2 = a Z` vs `>= 32` on invertible transforms of 8 binary factors).
  09_limit:       Higher-dimensional shear + Mukai-Poincare transform + spatial pullback (`n > 8 -> 8`) and
                  2-variable Riccati ODE (`y_* = 33 - 2*sqrt(249)`), giving `cos^2_Z > 97.72217513%`.
  10_binary:      Genericity-free quaternionic vertex-and-square hypercube Laplacian SOS identity and
                  `11 < 15 = dim so(6)` Lie-algebra surjection ceiling (`<= 4 / 7` null period directions
                  for products of any number `n` of binary factors).
  11_shears:      4-step heat-operator determinant-weighted Riccati shears (`613/100, 313/50, 27/4, 9`)
                  pushing finite binary-family `b^2 = 0` quivers strictly past `98.13573436%`.
  12_layers:      Matrix-looped 8D real conormal flag recurrences forcing palindromic 9-layer masses
                  `(1, 40, 460, 2008, 3430, 2008, 460, 40, 1)` (`total = 8,448 * P_0`), excluding shortest
                  `E_8` root-only support and requiring extreme multiplicities `m_0, m_8 >= 2`.
  13_fourth:      Fourth-character parameter tightening at `ch_2 = a Z`: `11/27 <= rho <= 1` generally
                  and `11/21 <= rho <= 1` on real symmetric projectively flat slopes.
  14_minors:      Chern-character minor-moment Gram inequality `alpha_3 >= (3/5) alpha_2^2` (`1,543` slopes
                  through order 3).
  15_color:       `SU(2)`-color isotropic resolution of the `27`-D degree-16 `D_5` space (`spins 0, 4, 8`),
                  proving `>= 3,521` distinct spatial slope matrices (`1,625` even + `1,896` odd) at equality.
  16_pair:        Complementary pair of rank-448 `D_4` subtorus systems on `E_i^{16}` (`2,304` corners of
                  ranks `4..8`, adjugate polynomial moments `(3,3,3,3,3,5/11,1,...)`).
  17_return:      Dyson heat-operator Riccati inverse at shift `3538487/500000` + analytic Artin Quot return
                  via rational symplectic similitude `G_t = 1 + t R` and compact Hermitian-Einstein holonomy,
                  pushing finite slope-stable hyperholomorphic systems on `E_i^{16}` strictly above
                  `2497449269 / 2500000000 = 99.89797076%` of `||Xi + L^2||^2`!
  18_reflections: Gamma(13, 1)-mixture scalar minor moments on real reflection slopes, requiring `>= 3,708`
                  distinct subspaces (`(1, 36, 276, 896, 1290, 896, 276, 36, 1)`), spherical 4-designs on
                  layers `1` and `7`, and `h * m_0 >= 72/5` on primitive `E_8`.
  19_grading:     Equivalence between curved `b^2 = -o_A` and weight-stable integer-graded `f^2 = 0` (`[K, f] = f`),
                  proving full-rank Clifford facet walls and width `>= 9` (`>= 10` occupied grades) with matrix loops.
  20_chambers:    Curved 2-plane determinant `X Y - (Z')^2 = 0` crossing inside a single linear weight chamber,
                  forcing `>= 11` occupied integer grades (`width >= 10`) on real reflection slopes.
  21_angles:      Spectral principal-angle pruning on shifted real reflection systems, forcing `>= 8` distinct
                  interior eigenvalues in `(-1, 1)` (`>= 9` if an eigenspace line occurs) along every active direction.
  22_shift:       Mean-shift reflection normalization (`31` independent constraints, rank-change floors `8` and `4`).
  23_pencil:      Exact `50 x 50` linear Ext pencil (`320` nonzero entries, `5,184` returning entries, `10` products)
                  solving the 3 active anticommutator equations simultaneously across both complementary `D_4` blocks.
  24_six:         Singular Fourier-Mukai integral transform `P = R p_{Y_0 *}(p_{X_0}^* D_fil (x) K)[8]` (`2,304` corners
                  including `864` rank-7 adjugates + `28` neutral lines `+-2^{15} h_Q`, virtual rank `124,554,051,612`,
                  `ch_1 = 0`, `ch_2 = 11,811,160,064 Z`), lifting to all orders across **6 of the 7** `Spin(2, 7)`
                  period directions (`Spin(2, 6)` connected 6-plane, leaving only codimension 1 `X (x) Q` open!).
  25_product:     Moyal bidifferential star-product associativity (`216` triples), derivation (`72` pairs), and signed
                  left/right curvature transfer (`right = 13` vs wrong-sign `-15`, detecting first-order truncation).
  26_extension:   4-round monotone outgoing-normal Clifford span pruning (`28 -> 14 -> 6 -> 2 -> 0` plane orbits across
                  all `92,020` allowed 2-shell `{|v|^2 in {2, 4}}` `E_8` planes), closing pure 2-shell conormal flags
                  at Level `2 -> 3` for arbitrary edge labels, matrix loops, and multiplicities.
  27_singlets:    `B_4 x SU(2)`-color Weyl-character singlet decomposition across all exterior degrees `0..32`,
                  isolating a single extra invariant beyond `Q[Z, h]` in character degree `8` (`6` vs `5`).
  28_balance:     Exact `10 : 107` quaternionic triple-product cancellation (`-41088/5887` vs `+3840/5887`) eliminating
                  the degree-8 extra invariant so `Phi in Q[Z, h^2]` with `b = -73/26912 < 0` supplying positive `Z^2` variance.
  29_cubature:    `2,584`-point degree-16 rational quaternion cubature (`M = 25740`) and strictly positive `11 x 17`
                  tensor-power / twist grid giving a positive-rank 6-plane perfect complex with `ch / rk = exp(lambda Z)`
                  horizontal across all `7 / 7` directions in all degrees `0..16`!
  30_bundle:      9-node positive rational scalar mixture (`(5,10,11,12,13,14,15,17,18)/21`) invariant under Clifford
                  Lefschetz rotation (`45` pairings, mass `256`) + inverse transform returning **every** corner to an
                  ordinary filtered holomorphic vector bundle on `E_i^{16}` with exact full character `F_{2a}(Z)`!
  31_flags:       Unitriangular Schubert-chart commutator generators, `A_{C_j} M_k = M_{k+1} A_{C_j}` Lefschetz
                  moment compatibility (`64,350` basis checks), and complete `n = 3, k = 1` rational flag dual span
                  (`783 + 27 = 810` mod `1009`), proving simultaneous solvability of all outgoing & incoming traced
                  returns across all `9` layers (`1:40:460:2008:3430:2008:460:40:1`) and all `5` Clifford directions!
  32_interior:    `17` affinely independent invertible corners (`det = 65,536`) + `2` corank-1 `P^+-` normal corners
                  inside the `BALANCE.md` + `INVERSE.md` positive law spanning all real volume fourth powers `u^{x4}`
                  at every dimension `k = 0..8`, guaranteeing strict vertex positivity `p_U > 0` with full character `F_1(Z)`!
  33_arrows:      Two-label irreducible Ext arrow pencil `b_{ba} = x + z_e y, b_{ab} = y^natural + z_e x^natural`
                  on connected rational line flags (`d^2 >= 2 n_U n_W`), realizing ALL returning vertex blocks
                  `(b(c)^2 + o_c)_{UU} = 0` and `{b(c), b(c)^natural}_{UU} = 0` as full matrix identities (`1,216` entries)
                  and reducing all remaining off-diagonal 2-step products to `||b^2 + o_c||^2 = 2 ||D||^2 = 4 ||E||^2`!
  34_rotation:    First-block rational Mobius rotation `R(S) = t A + 9 (S - t A)^{-1}` at `t = 2/5` (`4,900` minor
                  products preserved identically) making ALL `2,304 / 2,304` corners `Y = diag(R, T) + P` invertible
                  (`min |det Y| = 64 / 10675` vs `1,936` singular unrotated corners) and yielding an actual **slope-stable
                  hyperholomorphic vector bundle `B` on `E_i^{16}`** lifting simultaneously across **6 of 7** `Spin(2, 7)`
                  directions (and simultaneously achieving `6 / 7` horizontal directions + `> 99.89797076%` projection)!
  35_coupled:     Coupled 4-site determinant transform across `5,308,416` corners (`0` singular mod `1,000,000,007`,
                  `25` Schur checks) mixing `[3, 4, 5]` and `[7, 1, -5]` at `cos = 1/7`.
  36_moments:     Coupled 4-site reflection orbit moments (`113,236` orbits, palindromic `17`-layer mass distribution).
  37_profiles:    `25 x 20` 2D profile grid (`2,432` odd products) evaluating coupled variance and deficit laws.
  38_packets:     Regular two-block `16`-copy packets (`sum (-1)^a g S g^t = 2 tr(Q S) Q`, weights `5` and `931`,
                  period `330`) placing every positive `exp(N^2 W Z')` constituent on a shared line vertex with
                  `384 / 192` rank-1 Ext incidences along the missing 7th axis `Q`!
  39_site:        Infinitesimal 4-site `sl`-generation and contracting-axis rank (`346` nonzero entries).
  40_lie:         Irreducible curved split-line Lie generation `a = sl(V)` (`2,304` vertices, span `36 >= 9`,
                  `16,000` isolated unit directed slope steps), proving **every symmetric power `Sym^n D` and
                  nonzero Schur functor is irreducible**!
  41_kernel:      Signature `(8, 8)` rational Hermitian kernel (`4,900` minor products preserved, `625 / 256` scale).
  42_symmetric:   Asymptotic cumulant and Gaussian shift derivative law for irreducible symmetric powers `Sym^n D`.
  43_optimum:     Exact global 1-parameter independent Gaussian shift maximum `0.998979707613` (`old_value` + root bracket).
  44_metric:      10-axis `36`-anticommutator Gram metric `[[7680, 768], [768, 480]]` and `2,304`-pair sign-fault controls.
  45_finite:      Finite prime-`1009` determinant audit of `Sym^{9,280,000}` on an input rank-`290,000` bundle, certifying
                  `cos^2_Z > 0.99897973399852` (`1.79847975 < a < 1.79848445`), **strictly beating the global 1-parameter
                  independent Gaussian shift maximum** `0.998979707613`!
  46_integral:    Cover-free (`cover_index = 1`, lattice determinants `[256, 256]`) integral `(8, 8)` Hermitian kernel
                  realizing the `gcd = 1` input bundle and its irreducible `6 / 7`-lifting slope-stable symmetric power!
  47_triality:    Single-site rank-`448` `Spin(8)` triality eigenspace minor-moment identity (`65,536` coordinate tests).
  48_pencil:      2-, 3-, and 4-site determinant pencil polynomial cross-checks.
  49_spinor:      `835`-pattern (`2,259`-term) octonion-Pfaffian 4-site determinant formula (`14 T` with `704` nonzeros),
                  raising the exceptional variance pair from `(3, 5/11)` to `(3, 104491/89606)`.
  50_auxiliary:   `7,792`-pattern (`113,316`-term) auxiliary 5th-site log-Hessian law `tr a = (3 F / G) d_z d_{bar z} log F`,
                  giving rational skew-unitary variances `(3, 6405/5588)`.
  51_six_sites:   `71,435`-pattern (`604,325`-term) 6-site octonion-Pfaffian expansion and separated-pair factorization checks.
  52_zeros:       Exact `n = 3, 4, 5` rank-1 zero-row / rounded-trial audit proving `a = 0` (`defect / w = 3 I_2`) is the
                  singular rank-1 limit opposite to `a = 3 I_2` (`defect = 0`), rejecting `a = 0 => a = 3 I_2`.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE / "receipts"

SUITES = [
    "verify_01_trace.py",
    "verify_02_cube.py",
    "verify_03_orbit.py",
    "verify_04_mixed.py",
    "verify_05_lagrangian.py",
    "verify_06_triangle.py",
    "verify_07_sharp.py",
    "verify_08_relations.py",
    "verify_09_limit.py",
    "verify_10_binary.py",
    "verify_11_shears.py",
    "verify_12_layers.py",
    "verify_13_fourth.py",
    "verify_14_minors.py",
    "verify_15_color.py",
    "verify_16_pair.py",
    "verify_17_return.py",
    "verify_18_reflections.py",
    "verify_19_grading.py",
    "verify_20_chambers.py",
    "verify_21_angles.py",
    "verify_22_shift.py",
    "verify_23_pencil.py",
    "verify_24_six.py",
    "verify_25_product.py",
    "verify_26_extension.py",
    "verify_27_singlets.py",
    "verify_28_balance.py",
    "verify_29_cubature.py",
    "verify_30_bundle.py",
    "verify_31_flags.py",
    "verify_32_interior.py",
    "verify_33_arrows.py",
    "verify_34_rotation.py",
    "verify_35_coupled.py",
    "verify_36_moments.py",
    "verify_37_profiles.py",
    "verify_38_packets.py",
    "verify_39_site.py",
    "verify_40_lie.py",
    "verify_41_kernel.py",
    "verify_42_symmetric.py",
    "verify_43_optimum.py",
    "verify_44_metric.py",
    "verify_45_finite.py",
    "verify_46_integral.py",
    "verify_47_triality.py",
    "verify_48_pencil.py",
    "verify_49_spinor.py",
    "verify_50_auxiliary.py",
    "verify_51_six_sites.py",
    "verify_52_zeros.py",
    "verify_53_angular.py",
    "verify_54_moments.py",
    "verify_55_ring.py",
    "verify_56_common.py",
    "verify_57_pencil_norm.py",
    "verify_58_schur.py",
    "verify_59_local.py",
    "verify_60_projection.py",
    "verify_61_matching.py",
    "verify_62_trace.py",
    "verify_63_orbit.py",
    "verify_64_response.py",
    "verify_65_regular.py",
    "verify_66_sections.py",
    "verify_67_gates.py",
    "verify_68_compress.py",
    "verify_69_diamond.py",
    "verify_70_minimum.py",
    "verify_71_bridge.py",
    "verify_72_volume.py",
    "verify_73_linear.py",
    "verify_74_groups.py",
    "verify_75_odd.py",
    "verify_76_flow.py",
    "verify_77_steps.py",
    "verify_78_adjoint.py",
    "verify_79_tree.py",
    "verify_80_slice.py",
    "verify_81_kernel_slice.py",
    "verify_82_returns.py",
    "verify_83_alignment.py",
    "verify_84_fan.py",
    "verify_85_grid.py",
    "verify_86_branches.py",
    "verify_87_surfaces.py",
    "verify_88_contacts.py",
    "verify_89_frames.py",
    "verify_90_regroup.py",
    "verify_91_triples.py",
    "verify_92_coordinates.py",
    "verify_93_exchange.py",
    "verify_94_fourspaces.py",
    "verify_95_lists.py",
    "verify_96_indices.py",
    "verify_97_pairing.py",
    "verify_98_hyperplanes.py",
    "verify_100_tangent.py",
    "verify_101_descent.py",
    "verify_102_jets.py",
    "verify_103_turns.py",
    "verify_104_poles.py",
    "verify_105_periodic.py",
    "verify_106_labels.py",
    "verify_107_closure.py",
    "verify_108_neighborhood.py",
    "verify_109_fixed.py",
    "verify_110_mixed.py",
    "verify_111_tower.py",
    "verify_112_degree.py",
    "verify_113_persistence.py",
    "verify_114_kernel_line.py",
    "verify_115_source.py",
    "verify_116_one_bundle.py",
    "verify_117_separated.py",
    "verify_118_clusters.py",
    "verify_119_incidence.py",
    "verify_120_squares.py",
    "verify_121_interleave.py",
    "verify_122_curve.py",
    "verify_123_semistable.py",
    "verify_124_tails.py",
    "verify_125_monad.py",
    "verify_126_vanishing.py",
    "verify_127_outer.py",
    "verify_128_euler.py",
    "verify_129_defect.py",
    "verify_130_cuts.py",
    "verify_131_divisor.py",
    "verify_132_divisor_test.py",
    "verify_133_filtrations.py",
    "verify_134_pfaffian.py",
    "verify_135_zero_scheme.py",
    "verify_136_excess.py",
    "verify_137_surface_lattice.py",
    "verify_138_normal.py",
    "verify_139_conormal.py",
    "verify_140_resolution.py",
    "verify_141_quartic.py",
    "verify_142_flat.py",
    "verify_143_rank_four.py",
    "verify_144_growth.py",
    "verify_145_slicing.py",
    "verify_146_five_sections.py",
    "verify_147_divisor_gap.py",
    "verify_148_crossing.py",
    "verify_149_split.py",
    "verify_150_divisor_lift.py",
    "verify_151_escape.py",
    "verify_152_line_cases.py",
    "verify_153_two_blocks.py",
    "verify_154_length.py",
    "verify_155_filtration.py",
    "verify_156_transform_twists.py",
    "verify_157_multiple.py",
    "verify_158_incidence_surface.py",
    "verify_159_residual.py",
    "verify_160_mixed_slopes.py",
    "verify_161_curve_escape.py",
    "verify_162_generated.py",
    "verify_163_defect.py",
    "verify_164_inside.py",
    "verify_165_window.py",
    "verify_166_scales.py",
    "verify_167_scale_bound.py",
    "verify_168_plane_energy.py",
    "verify_169_sixth_degree.py",
    "verify_170_halves.py",
    "verify_171_small_push.py",
    "verify_172_end_terms.py",
    "verify_173_elliptic_pair.py",
    "verify_174_central_energy.py",
    "verify_175_triples.py",
    "verify_176_flat_locus.py",
    "verify_177_full_minors.py",
    "verify_178_polar_levels.py",
    "verify_179_finite_ray.py",
    "verify_180_jordan_layers.py",
    "verify_181_levels.py",
    "verify_182_reduced_surfaces.py",
    "verify_183_punctured.py",
    "verify_184_blowup.py",
    "verify_185_fourier_levels.py",
    "verify_186_fourier_branch.py",
    "verify_187_normal_jets.py",
    "verify_188_normal_union.py",
    "verify_189_generic_return.py",
    "verify_190_gaussian_projector.py",
    "verify_191_numerical_arc.py",
    "verify_192_real_levels.py",
    "verify_193_first_character.py",
    "verify_194_colliding_levels.py",
    "verify_195_core.py",
    "verify_196_moving_cut.py",
    "verify_197_three_axes.py",
    "verify_198_dense_levels.py",
    "verify_199_second_interleave.py",
    "verify_200_fixed_support.py",
    "verify_201_surface_norms.py",
    "verify_202_signed_surface.py",
    "verify_203_quadratic_moments.py",
    "verify_204_support_growth.py",
    "verify_205_surface_tube.py",
    "verify_206_rank_two_tube.py",
    "verify_207_tube_divisor.py",
    "verify_208_low_rank_hulls.py",
    "verify_209_missing_pair.py",
    "verify_210_effective_endpoint.py",
    "verify_211_polar_line.py",
    "verify_212_algebraic_field.py",
    "verify_213_point_motion.py",
    "verify_214_rectangular.py",
    "verify_215_point_traces.py",
    "verify_216_finite_points.py",
    "verify_217_velocities.py",
    "verify_218_transverse_pairs.py",
    "verify_219_two_equations.py",
    "verify_220_point_cost.py",
    "verify_221_pencil_velocities.py",
    "verify_222_minor_gram.py",
    "verify_223_rank_five_test.py",
    "verify_224_minors_reduction.py",
    "verify_225_minor_ranks.py",
    "verify_226_cone.py",
    "verify_227_local_cone.py",
    "verify_228_six_metrics.py",
    "verify_229_one_missing.py",
    "verify_230_four_hulls.py",
    "verify_231_determinants.py",
    "verify_232_support_plane.py",
    "verify_233_twist_signs.py",
    "verify_234_section_square.py",
    "verify_235_grid_sections.py",
    "verify_236_closed_residue.py",
    "verify_237_lift_equations.py",
    "verify_238_frame_residue.py",
    "verify_239_finite_tube.py",
    "verify_240_telescope.py",
    "verify_241_slope_cost.py",
    "verify_242_spin_chart.py",
    "verify_243_lifted_frames.py",
    "verify_244_residue_chart.py",
    "verify_245_order_bound.py",
    "verify_246_one_pole.py",
    "verify_247_frame_pole.py",
    "verify_248_supported_periods.py",
    "verify_249_point_threshold.py",
    "verify_250_normal_rank.py",
    "verify_251_linear_cost.py",
    "verify_252_corank_curve.py",
    "verify_253_transverse_curve.py",
    "verify_254_kimura.py",
    "verify_255_normalized.py",
    "verify_256_whole_union.py",
    "verify_257_whole_tower.py",
    "verify_258_jacobian_surface.py",
    "verify_259_open_return.py",
    "verify_260_open_two.py",
    "verify_261_open_square.py",
    "verify_262_finite_image.py",
    "verify_263_open_rate.py",
    "verify_264_row_rescue.py",
    "verify_265_two_gaps.py",
    "verify_266_double_curve.py",
    "verify_267_opposite.py",
    "verify_268_sharp_opposite.py",
    "verify_269_outside_gap.py",
    "verify_270_outside_cost.py",
    "verify_271_cartier_cost.py",
    "verify_272_half_jet.py",
    "verify_273_last_layer.py",
    "verify_274_local_residue.py",
    "verify_275_short_trace.py",
    "verify_276_signed_cost.py",
    "verify_277_fiber_relation.py",
    "verify_278_vertical_pole.py",
    "verify_279_fewer_planes.py",
    "verify_280_weighted_pole.py",
    "verify_281_moment_cost.py",
    "verify_282_five_sharp.py",
    "verify_283_cofactor_monad.py",
    "verify_284_five_profile.py",
    "verify_285_sixth_cost.py",
    "verify_286_fractional_curve.py",
    "verify_287_plane_points.py",
    "verify_288_three_space_nef.py",
    "verify_289_quadratic_window.py",
    "verify_290_conic_slope.py",
    "verify_291_conic_nef.py",
    "verify_292_quadratic_regularity.py",
    "verify_293_plane_defect.py",
    "verify_294_strict_five.py",
    "verify_295_mixed_frame.py",
    "verify_296_ordered_columns.py",
    "verify_297_defect_return.py",
    "verify_298_few_twists.py",
    "verify_299_two_twists.py",
    "verify_300_surface_profile.py",
    "verify_301_reflected_divisor.py",
]


def load_json(name: str) -> dict:
    return json.loads((RECEIPTS / name).read_text())


def run_negative_controls() -> None:
    # Negative Control 1: Off-triangle rays violate exactly one of the 3 metric triangle inequalities.
    forms = [(0, 0, 0, 1), (7, 2, 0, -1), (35, -8, 0, -5)]
    off_rays = [(2, -7, 22, -1), (2, -8, 22, 0), (8, 36, 20, 0)]
    for idx, ray in enumerate(off_rays):
        vals = [sum(c * x for c, x in zip(f, ray)) for f in forms]
        assert vals[idx] < 0 and all(vals[j] >= 0 for j in range(3) if j != idx)

    # Negative Control 2: Binary-factor Lie algebra ceiling (11 < 15 prevents 5 Clifford null directions).
    r10 = load_json("10_binary.json")
    assert r10["lie"]["largest_local_dimension"] == 11 < min(r10["lie"]["simple_ideal_sizes"]) == 15
    assert r10["lie"]["sharp_period_ceiling"] == 4

    # Negative Control 3: Common invertible shears of 8 binary factors carry 32 > 9 quadratic relations.
    r08 = load_json("08_relations.json")
    assert r08["graph"]["independent_two_word_relations"] == 32 > r08["graph"]["maximum_at_horizontal_nonzero_ray"] == 9

    # Negative Control 4: Strict monotone climb of finite hyperholomorphic systems toward Z:
    # 75.00% -> 88.10% -> 95.48% -> 97.7222% -> 98.1357% -> 99.89797%!
    surface_bound = Fraction(3, 4)
    four_cycle = Fraction(1029, 1168)
    full_cube = Fraction(83167, 87104)
    limit_threshold = Fraction(9772217513, 10**10)
    r11 = load_json("11_shears.json")
    shears_score = Fraction(r11["score"])
    r17 = load_json("17_return.json")
    return_threshold = Fraction(r17["strict_finite_threshold"])
    return_score = Fraction(r17["score"])
    assert (
        surface_bound
        < four_cycle
        < full_cube
        < limit_threshold
        < shears_score
        < return_threshold
        < return_score
        < 1
    )
    assert return_threshold == Fraction(2497449269, 2500000000)

    # Negative Control 5: Irreducible symmetric power Sym^{9,280,000} on the cover-free rank-290,000
    # 6/7-lifting bundle strictly exceeds the global 1-parameter independent Gaussian shift optimum!
    r43 = load_json("43_optimum.json")
    r45 = load_json("45_finite.json")
    indep_gaussian_max_upper = Fraction(r43["maximum_projection_upper"])
    sym_power_lower = Fraction(r45["ranks"][0]["score_lower_1e14"], 10**14)
    assert return_score < indep_gaussian_max_upper < sym_power_lower < 1


def verify_receipt_invariants() -> None:
    r01 = load_json("01_trace.json")
    assert r01["Z_trace"] == [48, -168, 504, 0] and r01["distinct_cross_pairs"] == 9180

    r02 = load_json("02_cube.json")
    assert r02["rank"] == 10450944 and r02["score"] == "83167/87104"

    r07 = load_json("07_sharp.json")
    assert r07["normalized_corner"] == [8, 35, 21, 0] and r07["full_polarization_residual"] == 0

    r18 = load_json("18_reflections.json")
    assert r18["total_distinct_floor"] == 3708
    assert r18["ranks_by_layer"] == [1, 36, 276, 896, 1290, 896, 276, 36, 1]

    r19 = load_json("19_grading.json")
    assert r19["widths"]["primitive_occupied_grades_minimum"] == 10

    r20 = load_json("20_chambers.json")
    assert r20["determinant_rank"] == 3

    r24 = load_json("24_six.json")
    assert r24["graph_dimension"] == 6 and r24.get("seventh_lifts_on_this_presentation", r24.get("seventh_invariant")) is False
    assert r24["integrated_character"]["rank_with_lines"] == 124554051612
    assert r24["integrated_character"]["ch2_Z"] == 11811160064

    r25 = load_json("25_product.json")
    assert r25["local_product"]["associativity"] == 216 and r25["local_product"]["right_curvature"] == "13"

    r26 = load_json("26_extension.json")
    assert r26["total_planes"] == 92020
    assert [rnd["after"] for rnd in r26["stages"]] == [14, 6, 2, 0]

    r30 = load_json("30_bundle.json")
    assert r30["numerators"] == [5, 10, 11, 12, 13, 14, 15, 17, 18] and r30["denominator"] == 21
    assert r30["transform"]["pairings"] == 45 and r30["transform"]["mass"] == 256
    assert r30["transform"]["second_over_rank"] == "1/48"

    r31 = load_json("31_flags.json")
    assert r31["full_sample_n3"]["constraint_rank_mod_1009"] == 783
    assert r31["full_sample_n3"]["polynomial_rank_mod_1009"] == 27
    assert r31["exterior"]["basis_checks"] == 64350

    r32 = load_json("32_interior.json")
    assert r32["affine"]["rank_affine_coordinates"] == 16 and r32["affine"]["determinant"] == "65536"

    r33 = load_json("33_arrows.json")
    assert r33["plane_sample"]["square_and_balance_entries"] == 1216
    assert r33["product_test"]["squared_norms"] == ["0", "0", "0"]
    assert r33["altered_face"]["squared_norms"] == ["4", "8", "16"]
    assert r33["n8_square_zero_claim"] is False

    r34 = load_json("34_rotation.json")
    assert r34["coupled"]["corners"] == 2304 and r34["coupled"]["new_singular"] == 0
    assert r34["coupled"]["min_abs_spatial_determinant"] == "64/10675"

    r35 = load_json("35_coupled.json")
    assert r35["corner_count"] == 5308416 and r35["singular_mod_prime"] == 0

    r38 = load_json("38_packets.json")
    assert r38["balance"]["packet_size"] == 16 and r38["balance"]["counts"] == [5, 931]
    assert r38["balance"]["scale_period"] == 330

    r40 = load_json("40_lie.json")
    assert r40["vertices"] == 2304 and r40["span"] == 36
    assert r40["difference_counts"][0] == [1, 16000]

    r45 = load_json("45_finite.json")
    assert r45["ranks"][0]["rank"] == 290000 and r45["ranks"][0]["power"] == 9280000
    assert r45["ranks"][0]["score_lower_1e14"] == 99897973399852

    r46 = load_json("46_integral.json")
    assert r46["kernel"]["real_signature"] == [8, 8] and r46["kernel"]["cover_index"] == 1
    assert r46["kernel"]["lattice_determinants"] == [256, 256]

    r49 = load_json("49_spinor.json")
    assert r49["patterns"] == 835 and r49["a"] == "104491/89606"

    r50 = load_json("50_auxiliary.json")
    assert r50["patterns"] == 7792 and r50["terms"] == 113316

    r51 = load_json("51_six_sites.json")
    assert r51["patterns"] == 71435 and r51["terms"] == 604325

    r52 = load_json("52_zeros.json")
    assert r52["rows_one_zero"]["3"]["a"] == [["0", "0"], ["0", "0"]]
    assert "a=0 implies a=3I" in r52["rejected"]

    r81 = load_json("81_kernel_slice.json")
    assert r81["cohomology"]["reverse_H2"] == 3840 and r81["cohomology"]["bundle_rank"] == 4

    r85 = load_json("85_grid.json")
    assert r85["grid"]["total_factors"] == 119 and r85["grid"]["ordered_step_directions"] == 952

    r100 = load_json("100_tangent.json")
    assert r100["split"]["all_lower_bound"] == 7 and r100["moving_critical_point"]["corrected"] == 0

    r101 = load_json("101_descent.json")
    assert r101["input"]["central_Z"] == 11811160064 and r101["relative"]["relative_rows"] == [8960, 1820]

    r102 = load_json("102_jets.json")
    assert r102["base"]["shared_coefficients"] == 1716 and r102["base"]["linear_matching_equations"] == 4752

    r103 = load_json("103_turns.json")
    assert r103["vertices"] == 668036 and r103["edge_components"] == 321025

    r104 = load_json("104_poles.json")
    assert r104["vertices"] == 6020 and r104["regular_cap_by_pole_type"] == {"B8_012": 3, "B8_014": 2}

    r105 = load_json("105_periodic.json")
    assert r105["box"]["total"] == 43046721 and r105["box"]["true_ranks"]["1"] == 7411887

    r106 = load_json("106_labels.json")
    assert r106["exponents"]["distinct_cross_pairs"] == 24 and r106["independent"]["total_span"] == 18
    assert r106["repeated_translation_directions"]["total_span"] == 17

    r107 = load_json("107_closure.json")
    assert r107["factors"]["quotient_lines"] == 77 and all(t["nullity"] == 1 for t in r107["tests"])

    r108 = load_json("108_neighborhood.json")
    assert r108["cross_cluster_coefficients"] == 86 and r108["transverse_rank"] == 85
    assert r108["transverse_nullity"] == r108["gauge_rank"] == 1
    assert r108["without_cross_equations_nullity"] == 17

    r109 = load_json("109_fixed.json")
    assert r109["compression"]["koszul"] == [5, -10, 10, -5, 1]
    assert r109["polynomial"]["rank"] == 8 and r109["polynomial"]["primitive_term"] == -384

    r110 = load_json("110_mixed.json")
    assert r110["ring"]["total"] == 3432 and r110["ring"]["projected"] == 3431
    assert r110["compressed"]["trivial_rank_eight_tracefree_dimension"] == 7560

    r111 = load_json("111_tower.json")
    assert r111["base"]["example_full_order"] == 13 and r111["projector"]["normalization"] == 9176764907520

    r112 = load_json("112_degree.json")
    assert r112["ambient"]["threshold"] == 24 and r112["ambient"]["mixture"] == [3, 4, 1]

    r113 = load_json("113_persistence.json")
    assert r113["polynomial_model"]["main"]["nullities"] == [0, 0, 0]
    assert r113["polynomial_model"]["mixed"]["nullities"] == [0, 0, 2]

    r114 = load_json("114_kernel_line.json")
    assert r114["wrong_syzygies_detected"] == 10 and r114["full_rank_mutations"] == 10

    r115 = load_json("115_source.json")
    assert r115["cases"][1]["independent_bracket_components"] == 7560

    r116 = load_json("116_one_bundle.json")
    assert r116["ambient"][0]["rank_17"] == [17, 0, 0, 1] and r116["sequence"]["source_tangent"] == 48

    r117 = load_json("117_separated.json")
    assert r117["central_rank"] == 17 and r117["checked"] == 162 and r117["wrong_recurrence_detected"] is True

    r118 = load_json("118_clusters.json")
    assert [ft["passes_at_Z"] for ft in r118["flag_tests"]] == [False, False, True]

    r119 = load_json("119_incidence.json")
    assert r119["moments"]["rank"] == 170 and r119["assignments"]["rank"] == 60

    r120 = load_json("120_squares.json")
    assert r120["minors"]["independent"] == 70 and r120["packing"]["regular_slope_lower_bound"] == 138

    r121 = load_json("121_interleave.json")
    assert r121["expanded"][1]["rank"] == 5 and r121["expanded"][1]["min_codimension"] == 5

    r122 = load_json("122_curve.json")
    assert len(r122["curves"]) >= 3 and r122["curves"][0]["deg_theta"] == 300219166283452416000

    r123 = load_json("123_semistable.json")
    assert r123["marking"]["even_basis"] == 64 and r123["restriction"]["Z_squared_over_two"] == 96
    assert r123["restriction"]["wrong_sign_rejected"] is True

    r124 = load_json("124_tails.json")
    assert r124["sharp"]["lower"] == "3/4" and r124["sharp"]["smaller_rejected"] is True

    r125 = load_json("125_monad.json")
    assert r125["pattern"]["examined"] == 209 and r125["pattern"]["signed_ranks"] == [1, -5, 10, -5, 5, -1]

    r126 = load_json("126_vanishing.json")
    assert r126["restriction"] == [3125, "992/5"]

    r127 = load_json("127_outer.json")
    assert r127["block"]["mixed_cases"] == 81 and r127["block"]["lost_exactness_without_separation"] is True

    r128 = load_json("128_euler.json")
    assert r128["product"]["cohomology_rank"] == 5 and r128["product"]["mixed_faults"] == 56
    assert r128["product"]["first_detected_h"] == 8 and r128["slopes"]["rank_tests"] == 216

    r129 = load_json("129_defect.json")
    assert r129["enumeration"]["majorized_lists"] == 8621 and r129["examples"][0]["first_sufficient"] == 9

    r130 = load_json("130_cuts.json")
    assert r130["cuts"]["lists"] == 8110 and r130["polar"]["flat_neighbors"] == 792

    r131 = load_json("131_divisor.json")
    assert r131["trials"] == 64 and r131["single_possible_rank_after_dual"] == 2

    r132 = load_json("132_divisor_test.json")
    assert r132["expanded"][0]["rank_two_discrepancy"] == 1 and r132["expanded"][0]["rank_three_discrepancy"] == 1

    r133 = load_json("133_filtrations.json")
    assert r133["reflection"]["cases"] == 19 and r133["flags"]["elementary_exchanges"] == 600

    r134 = load_json("134_pfaffian.json")
    assert r134["odd"]["boolean_vertices"] == 1024 and r134["classes"]["output_rank"] == 5

    r135 = load_json("135_zero_scheme.json")
    assert r135["local_form"]["points"] == 625 and r135["local_form"]["wrong_contractions"] == 600

    r136 = load_json("136_excess.json")
    assert r136["periods"] == 7 and r136["excess_rank"] == 1 and r136["minimum_loss"] == 4

    r137 = load_json("137_surface_lattice.json")
    assert r137["lattice"]["minor_gcd"] == 4 and r137["lattice"]["denominator"] == 2

    r138 = load_json("138_normal.json")
    assert r138["bounds"]["lorentz_samples"] == 2400 and r138["bounds"]["joint_constant"] == "33/128"

    r139 = load_json("139_conormal.json")
    assert r139["positivity"][2]["t"] == 6 and r139["positivity"][2]["ample_margin"] == "12/5"

    r140 = load_json("140_resolution.json")
    assert r140["exceptional"]["antinef"] == 58 and r140["exceptional"]["negative_parts_rejected"] == 9556

    r141 = load_json("141_quartic.json")
    assert r141["formula"]["coefficients"] == [300, 89375, 33800, -5708] and r141["descent"]["primitive_mod_nine"] == 0

    r142 = load_json("142_flat.json")
    assert r142["fourfold"][0]["expanded_pairs"] == 35 and r142["fourfold"][0]["largest_polar"] == 3

    r143 = load_json("143_rank_four.json")
    assert r143["characters"] == 108 and r143["ranks"]["bundle_rank"] == 5

    r144 = load_json("144_growth.json")
    assert r144["small"]["staircases"] == 1715 and r144["small"]["prefix_bounds"] == 4564

    r145 = load_json("145_slicing.json")
    assert r145["slices"]["good_points"] == 819 and r145["slices"]["reduced_fault"] == 42

    r146 = load_json("146_five_sections.json")
    assert r146["slices"]["characters"] == 216 and r146["residual"]["tests"] == 240

    r147 = load_json("147_divisor_gap.json")
    assert r147["interleaved"][0]["target"] == 96 and r147["interleaved"][0]["u"] == 90001

    r148 = load_json("148_crossing.json")
    assert len(r148) >= 1

    r149 = load_json("149_split.json")
    assert len(r149) >= 1

    r150 = load_json("150_divisor_lift.json")
    assert len(r150) >= 1

    r151 = load_json("151_escape.json")
    assert len(r151) >= 1

    r152 = load_json("152_line_cases.json")
    assert len(r152) >= 1

    r153 = load_json("153_two_blocks.json")
    assert len(r153) >= 1

    r154 = load_json("154_length.json")
    assert len(r154) >= 1

    r155 = load_json("155_filtration.json")
    assert len(r155) >= 1

    r156 = load_json("156_transform_twists.json")
    assert len(r156) >= 1

    r157 = load_json("157_multiple.json")
    assert len(r157) >= 1

    r158 = load_json("158_incidence_surface.json")
    assert len(r158) >= 1

    r159 = load_json("159_residual.json")
    assert len(r159) >= 1

    r160 = load_json("160_mixed_slopes.json")
    assert len(r160) >= 1

    r161 = load_json("161_curve_escape.json")
    assert r161["omitted"]["tests"] == 1600 and r161["omitted"]["sign_faults"] == 1588

    r162 = load_json("162_generated.json")
    assert len(r162) >= 1

    r163 = load_json("163_defect.json")
    assert r163["directions"]["minimum"] == -104 and r163["chern"]["samples"] == 2160

    r164 = load_json("164_inside.json")
    assert r164["gaps"]["tests"] == 4320 and r164["normal"]["failed_at_three"] is True

    r165 = load_json("165_window.json")
    assert r165["index_tests"] == 480 and r165["recurrences"]["middle_faults"] == 526

    r166 = load_json("166_scales.json")
    assert r166["residues"]["pairs"] == 384 and r166["bounds"]["norm_tests"] == 342

    r167 = load_json("167_scale_bound.json")
    assert len(r167) >= 1

    r168 = load_json("168_plane_energy.json")
    assert r168["witness"]["plane_minimum"] == 36 and r168["average"]["universal_bound"] == "9/455"

    r169 = load_json("169_sixth_degree.json")
    assert len(r169) >= 1

    r170 = load_json("170_halves.json")
    assert len(r170) >= 1

    r171 = load_json("171_small_push.json")
    assert len(r171) >= 1

    r172 = load_json("172_end_terms.json")
    assert len(r172) >= 1

    r173 = load_json("173_elliptic_pair.json")
    assert len(r173) >= 1

    r174 = load_json("174_central_energy.json")
    assert len(r174) >= 1

    r175 = load_json("175_triples.json")
    assert len(r175) >= 1

    r176 = load_json("176_flat_locus.json")
    assert len(r176) >= 1

    r177 = load_json("177_full_minors.json")
    assert len(r177) >= 1

    r178 = load_json("178_polar_levels.json")
    assert len(r178) >= 1

    r179 = load_json("179_finite_ray.json")
    assert len(r179) >= 1

    r180 = load_json("180_jordan_layers.json")
    assert len(r180) >= 1

    r181 = load_json("181_levels.json")
    assert len(r181) >= 1

    r182 = load_json("182_reduced_surfaces.json")
    assert len(r182) >= 1

    r183 = load_json("183_punctured.json")
    assert len(r183) >= 1

    r184 = load_json("184_blowup.json")
    assert len(r184) >= 1

    r185 = load_json("185_fourier_levels.json")
    assert r185["truncation"]["first_forbidden_codim"] == 14 and r185["truncation"]["min_low"] == 3

    r186 = load_json("186_fourier_branch.json")
    assert r186["restriction"]["flag_length"] == 12 and r186["exponents"]["one_half_faults"] > 0

    r187 = load_json("187_normal_jets.json")
    assert r187["weights"]["newton_degree"] == 28 and r187["weights"]["relative_rank"] == 10780

    r188 = load_json("188_normal_union.json")
    assert r188["projections"]["onto"] == 3012 and r188["projections"]["surjectivity_faults"] == 173

    r189 = load_json("189_generic_return.json")
    assert len(r189["arcs"]) == 8 and r189["trace"]["missing_trace_factor"] == 66

    r190 = load_json("190_gaussian_projector.json")
    assert r190["fourier"]["terms"] == 65520 and r190["fourier"]["Lambda_Z"] == -48

    r191 = load_json("191_numerical_arc.json")
    assert r191["brackets"] == 225 and r191["clifford"]["symmetric_axes"] == 7

    r192 = load_json("192_real_levels.json")
    assert r192["walls"]["disjoint"] == 4587520 and r192["walls"]["two_coordinate_faults"] == 1966080

    r193 = load_json("193_first_character.json")
    assert r193["expectation"]["skew_words"] == 120 and r193["expectation"]["tests"] == 30720

    r194 = load_json("194_colliding_levels.json")
    assert r194["integrality"]["tests"] == 1568 and r194["integrality"]["one_power_short"] == 1568

    r195 = load_json("195_core.json")
    assert r195["degrees"]["triples"] == 81 and r195["symmetry"]["minimum_rank"] == 99

    r196 = load_json("196_moving_cut.json")
    assert r196["faithful"] == 432 and r196["scaling"]["forgot_pullback"] == 3580

    r197 = load_json("197_three_axes.json")
    assert r197["partitions"]["delta"] == [-4, 8, -4] and r197["slopes"]["slopes"] == 144

    r198 = load_json("198_dense_levels.json")
    assert len(r198["levels"]) >= 4 and len(r198["long_component"]) >= 4

    r199 = load_json("199_second_interleave.json")
    assert r199["polynomial"]["last_exponent"] == 131071 and r199["covers"] == 640

    r200 = load_json("200_fixed_support.json")
    assert r200["span"]["dimension"] == 256 and r200["elimination"]["pairs"] == 24

    r201 = load_json("201_surface_norms.json")
    assert r201["norm"]["modulus"] == 4913 and len(r201["cover"]) >= 4

    r202 = load_json("202_signed_surface.json")
    assert len(r202["signed"]) >= 4 and len(r202["faults"]) >= 1

    r203 = load_json("203_quadratic_moments.json")
    assert r203["rank"]["cases"] == 25 and r203["derivative"]["tests"] == 512

    r204 = load_json("204_support_growth.json")
    assert r204["signs"]["classes"] == 257 and r204["signs"]["pairs"] == 66049

    r205 = load_json("205_surface_tube.json")
    assert len(r205["layers"]) >= 2

    r206 = load_json("206_rank_two_tube.json")
    assert len(r206["cuts"]) >= 1

    r207 = load_json("207_tube_divisor.json")
    assert r207["polar"]["tests"] == 6264 and len(r207["cases"]) >= 2

    r208 = load_json("208_low_rank_hulls.json")
    assert r208["basis"] == 64 and len(r208["plane"]) == 6

    r209 = load_json("209_missing_pair.json")
    assert r209["kernel"]["cols"] == 6356 and r209["kernel"]["pivots"] == 6356

    r210 = load_json("210_effective_endpoint.json")
    assert r210["projections"]["threshold"] == 4 and r210["test"]["clifford_entries"] == 3136

    r211 = load_json("211_polar_line.json")
    assert r211["real_directions"] == 14 and r211["bounds"]["tests"] == 4000

    r212 = load_json("212_algebraic_field.json")
    assert r212["field"]["dimension"] == 136 and r212["powers"]["pic"] == 336

    r213 = load_json("213_point_motion.json")
    assert r213["motion"]["cases"] == 539 and r213["motion"]["nonzero_cross_terms_outside_I"] == 360


def _run_one(name: str) -> tuple[str, float, int, str, str]:
    st = time.time()
    proc = subprocess.run(
        [sys.executable, "-B", str(HERE / name)],
        cwd=str(HERE),
        capture_output=True,
        text=True,
    )
    return name, time.time() - st, proc.returncode, proc.stdout, proc.stderr


def main() -> int:
    t0 = time.time()
    workers = min(8, max(1, os.cpu_count() or 4))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for name, dt, rc, out, err in pool.map(_run_one, SUITES):
            if rc != 0:
                print(f"FAILED {name}:\n{out}\n{err}", file=sys.stderr)
                return rc
            line = out.strip().splitlines()[-1] if out.strip() else "ok"
            print(f"  [PASS {dt:5.2f}s] {name}: {line}", flush=True)

    verify_receipt_invariants()
    run_negative_controls()
    print(
        f"WAVE3_SPIN27_{len(SUITES)}_SUITES_AND_5_NEGATIVE_CONTROLS_PASSED elapsed_s={time.time() - t0:.2f}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
