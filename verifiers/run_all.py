#!/usr/bin/env python3
"""
One-command verification runner for `poofeth/hodge2026`:
  1. Audits all 102+ zero-import Lean 4.37.1 modules in `lean_bundle/` for zero imports,
     <= 250 active non-comment LOC, and strictly empty axiom footprint `[]`.
  2. Runs the 20-check multi-model step-back arbitration suite (residual Q(zeta_7)^+ Mumford
     V_9 realization, F_oct 9-reflection 0/1751 closure, Long F_t 1744/1751 + join closure,
     W_6 e=2 Conte-Murre conic system, V_0 parity obstruction, and q=0/1/2 B_4 vs D_4 slices).
  3. Runs all six open collaborative Hodge Conjecture challenge verifiers and positive/negative
     control harnesses plus the Community Agent Grind scoreboard.
"""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import time

REPO_ROOT = Path(__file__).resolve().parent.parent

CHECKS = [
    ("Zero-Import Zero-Axiom Lean 4.37.1 Certificate Suite (102+ Modules)", REPO_ROOT / "verifiers" / "verify_lean_zero_axioms.py", []),
    ("Step-Back Arbitration Suite: Residual Q(zeta_7)^+ Mumford V_9, F_oct 9-Reflection Closure & Unexplored Gates (20/20)", REPO_ROOT / "verifiers" / "verify_stepback_truth_and_reflections.py", []),
    ("Track 1: Spin(2,7) Quartic Class Xi & Two-Surface Clifford K3 Bridge", REPO_ROOT / "challenges" / "track1_spin27_clifford_and_gfga" / "eval_track1_spin27.py", []),
    ("Track 1d (Wave 2c): Bott-Periodicity Quotient Ceilings (d_max = 3, 4, 5) & Artsemyeu 2612.13168 / OpenAI Sept 30 T_9 Similarity Audit (9/9)", REPO_ROOT / "challenges" / "track1_spin27_clifford_and_gfga" / "verify_wave2c_bott_and_t9_artsemyeu.py", []),
    ("Track 2: Non-Split Quartic-CM Eightfold 17-Adic & Moment Closure", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "eval_track2_eightfold.py", []),
    ("Track 2b & 1b (Wave 2): Rank>=2 Unstable Filtrations, 2-Term Semi-Homogeneous M_4 Closure, and Unequal-Branch Row-2 Deg-12 Spin(2,7) Cover", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2_nonsplit_and_multibranch.py", []),
    ("Track 2c & 1c (Wave 2b): 3- and 4-Term Massey Twisted-Complex M_4 Closure (m=5 Threshold) & Row-2 Norton MeatAxe Irreducibility", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2b_massey4_and_row2_meataxe.py", []),
    ("Track 2d & 1e (Wave 2d): 8D Single-Ray Associative Sandwich Annihilation & m=5 Anisotropic B_mat Rigidity (N_b=7 / m=6 Threshold, 5/5)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2d_singleray_and_massey5.py", []),
    ("Track 2e & 1f (Wave 2e): Gaussian Q(i)-Subtorus Closure, All-m K-Conic/Plane A_infty Contraction Closure & 16x16 ch=96(W_1+W_2) Witness (6/6)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2e_qi_subtori_and_massey6.py", []),
    ("Track 2f & 1g (Wave 2f): 3D Off-Plane Catalyst Phi_{3D} Invariant, Spin(7)xSO(3) Rank-q Bound, q=3 b^2=0 3-Cube & Plucker-Bogomolov Theorem (9/9)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2f_catalyst_and_h136_cubes.py", []),
    ("Track 2g & 1h (Wave 2g): Full-H_{136} Mukai-Orlov alpha=1 Riccati Simplex Flow, 4D Distinct-Ray Null-Cone Vanishing & M=6 Diamond / 25x21 Witness (7/7)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2g_riccati_and_4d_diamonds.py", []),
    ("Track 2h & 1i (Wave 2h): 4-Term Unsplit Distinct-Ray m_3=0 Complex (dim End=1), Bott sp(2m)+R Stabilizer Hierarchy & 2-Shell E_8 Plane Solutions (5/5)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2h_eightfold_m3_and_nonbinary_spin27.py", []),
    ("Track 2i & 1j (Wave 2i): Compact 16/24-Twist Globally Connected Eightfold Complexes (m_4=0, dim End=1), 2-Shell E_8 Farkas Closure & D_4xD_4 7th-Axis Curve (4/4)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2i_connected_eightfold_m4_and_e8_farkas.py", []),
    ("Track 2j & 1k (Wave 2j): Bidirectional Loop Cancellation (3r>8 Multi-Cocycle m_4=0, Asym E(4,24) 16/16 Phi_2=0), 3-Shell E_8 L2-4 Survival (170/170) & Zero-Neutral Spin(2,7) 8D Seeds", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2j_eightfold_loop_and_3shell_e8.py", []),
    ("Track 2k & 1l (Wave 2k): Unsummed 16/16 Eightfold Loop m_4=0 (E(4,60), r=43), 576/576 Buchweitz-Flenner Higher-Chern Balance & 3-Shell E_8 Zero-Prime Rational Farkas Impossibility (4/4)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2k_all_entry_m4_and_3shell_e8_farkas.py", []),
    ("Track 2l & 1m (Wave 2l): Connected 338-Component All-Chern Eightfold Complex (95,744 Line Bundles, 621/625 Non-ch_2 & 576/576 AXB^T=0, m_4=0, dim End=1) & Non-Product Flag Monogamy", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2l_connected_allchern_and_arrows_offdiag.py", []),
    ("Track 2m-A & 1n-A (Wave 2m): Amplitude-4 Termination (k_max=4), Acyclic All-Order Polynomial Maurer-Cartan Closure D(eps)^2=0 on 338-Component Witness, Curved 45-Deg 8(1-z^2)^2 Law & Packet Reducibility", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2m_allorder_mc_and_curved_diamond.py", []),
    ("Track 2m-B & 1n-B (Wave 2m): Coupled D_4 Multi-Site tr(A)<=39/11 Ceiling (110,592 Corners), Codim-2 Jump Exclusion, u_b^2 Static Repair (r=54..59) & All-Orders Kuranishi Contraction", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2m_coupled_d4_and_kuranishi_contraction.py", []),
    ("Track 2n & 1o (Wave 2n): Compact Torus C^8/Lambda 8/8 Hodge-Green Operator, Subcomplex-Isolation Theorem, Pic^0 Torsion-Shell Simple Gluing (M_1*N_2!=1) & Non-Product 8D Seed 2 Coupling", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2n_compact_torus_8of8_and_seed2_spin27.py", []),
    ("Track 2o & 1p (Wave 2o): Compact Torus E_1->E_2 Serre Collapse, 8-Shell & Containing Codim-(d-1) Catalyst Threshold, Fock n_2=100 4-Param Closure & Seed 2 Rational ch_4 Refutation", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2o_serre_collapse_and_seed2_refutation.py", []),
    ("Track 2p & 1q (Wave 2p): Compact Torus Codim-(d-1) Flag Catalyst & 8-Shell Loop Closure (Galois rk>=4 Jacobi) + Constructive 21-Orbit Z^8 Joint (ch_2, ch_4) 7/7 Spin(2,7) Witness", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2p_flag_8shell_and_joint_ch2_ch4_7of7.py", []),
    ("Track 2q & 1r (Wave 2q): Constructive 62-Orbit (446,852-Vertex) 1-Component Biconnected Joint (ch_2, ch_4) 7/7 Spin(2,7) Witness (1,912,960 Slots) + 74-Orbit P^1 Diamond Sym^2 Nullity & Compact Torus L<=3 Monad / K>=8 Weyl-Mumford Bounds", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py", []),
    ("Track 2r & 1s (Wave 2r): Unequal-Multiplicity Irreducible K_{2,4} Fans, 86-Orbit (668,036-Vertex) 45-Deg det(G)-Square K_{2,4} Biconnected 7/7 Witness, BRANCHES.md Finite-Box Boundary Theorem & Compact X_0 (A_b ~= E_omega^4) Mukai Semi-Homogeneous + Pure M_a=0 L=4 Closure", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py", []),
    ("Track 2s & 1t (Wave 2s): SIX_SLICES 3-Stage Universal-Kernel & 97.8% Slope-Disjointness Audit, Shared-Hub (M+1)-D Orthogonal-Kernel K_{2,4} Schur Bricks, 86-Orbit p1-Conflict Clique Bounds (max=14), Rank-64 NS(X_0) Picard Drops & 15-Vertex Strict L=4 Coupled Bicomplex Escape (c_W=2 != 0, rk=57/58)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2s_six_slices_schur_bricks_and_coupled_l4.py", []),
    ("Track 2t & 1u (Wave 2t): Degree-7 Kuranishi Smoothness Regimes of JETS.md, Strictly Mumford-Stable Dual Shared-Hub K_{2,4} Schur Bricks V_M^* (0/1,048,575 Destabilizing), Global Holomorphic 2*Theta_b=O(2,2,2,2) Coupled L=4 Schur Brick (4,096-Slot Kummer d_4!=0, rk=233/234) & 448D (1,3) Buchweitz-Flenner Filter", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2t_deg7_kuranishi_dual_schur_and_theta_l4.py", []),
    ("Track 2u & 1v (Wave 2u): Off-Diagonal Yoneda Degree-7 Cancellation Regimes & Twist-Gap/Isospectral Bounds, Strictly Mumford-Stable B8_d3_012 Dual Anchor Brick V^*(B8_d3_012) (0/511 Destabilizing) + V_14^* (0/(2^70-1)), and Full 8-Moduli W_F-Balanced 480-Vertex Global Holomorphic 2*Theta_b L=4 Schur Brick (E_1 rk=9,279/9,280)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2u_yoneda_deg7_b8_anchor_and_wf_theta_l4.py", []),
    ("Track 2v & 1w (Wave 2v): Derived Bottleneck Conservation Law (m=3 Threshold), Constructive All-Chern Global Repair E_WF^all-Chern (ch_k=0 for k!=2), Explicit (0,2)-Harmonic Siegel Theta eta_rev, 1,376-Vertex Regular-Square Core, Patched B8 King Stability (0/537.9M) vs 3-Piece Mumford Instability & SEPARATED.md H^2(sl(D_0)) Splitting", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2v_bottleneck_allchern_l4_and_b8_patch.py", []),
    ("Track 2w & 1x (Wave 2w): Sign-Definite A-Slice & Opposite-Parity Kunneth Laws, Pure-ch_2 Same-Parity Global 960-Vertex m>=7 Theta Brick E_WF^pure-ch2 (dim End=1, E_1=18,559/18,560, d^2=7.9e-15), 1,376-Core Lambda^2_+ Theorem & 70/70 Repair, Fixed-Weight Mumford-Stable W_core(M) (0/(2^71-1) Destabilizing) & Unseparated O(1)-Twist Trace/Gauge Rigidity", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2w_m7_pure_ch2_l4_and_core_mumford.py", []),
    ("Track 2x & 1y (Wave 2x): 23-D E_4 Cokernel Solve (23/23 on sameB Fam1), 3*Theta_b vs n=6 Saturation Law & Pure-ch_2 Saturated Syzygy Upgrade H_sat6 (E_2^{-4,5}=0, dim End=1, d^2=2.3e-13) + Oppositely-Obstructed D_+<->D_- 2/15 Ceiling & Massey m_3/m_4, Closed 74,720-Vert 70/70 Core (3/3 Poles 5/5) & Multi-Hub/4-Cycle Mumford-Stable W_core(K;M) (0/(2^74-1) Destabilizing)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2x_23coker_sat6_and_multihub_core.py", []),
    ("Track 2y & 1z (Wave 2y): Active-Offset s_Phi=+1 Holomorphic sameA Intertwiner on S_6^{+-} (Live Theta d^2=1.8e-14, 1-Component [32] iso32 Weil 0.00e+00), Two-Cohomology-Degree Escape widehat{S}_6^{+-} & O(t)->O(t^2) Maurer-Cartan Solve (5.5e-32 vs Fault 3.26) + Exhaustive Height-2 Tarski Collapse (164,53)->(0,0), Non-Triangular TWO_BLOCKS Sigma Collapse & Non-Abelian (D_+, D_-) Escapes", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2y_sameA_sat6_and_height2_tarski.py", []),
    ("Track 2z & 1aa (Wave 2z): Global 64-Block (256-Summand) iso32 Cohomology DGLA (dim End=1, O(t)->O(t^2)->O(t^3) MC Tower 34/34 Solved < 1e-13 vs Triple Massey Fault sqrt(6)), Live Torus dbar-Green d_2 Threshold (m=6 ker=0 -> m=7,8,9 ker=17,64,147; k=6 All 15/15 B-Pairs Positive) + Matched-b Weak-Lefschetz l=0 Theorem & L_{576} G_orth Phase Transition (Nonempty Strict Fixed Point (3,155, 3,057))", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave2z_iso32_mc_tower_and_l576_phase.py", []),
    ("Track 2aa & 1ab (Wave 3a): Live m=8..16 Pointwise Dolbeault Maurer-Cartan Hierarchy on X_0 (m=8 64-D ker(d_2) Reverse Cocycle 1.8e-14, m=16 Same-NS All-Order 256-Unitary Solve vs Sheared rk(O_3)=12/12, A_a 186-Edge [64] Connectivity dim End=1), Inclusion-Minimal L_{576} G_orth Subcores Core A (186 P, 124 R) & Core B (359 P, 273 R) + 3-Scale Z[T] Bezout & 44.8x SCALE_BOUND Compression", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave3a_t4_neon.py", []),
    ("Track 2ab & 1ac (Wave 3b): Ample-Shifted Theta_a=(1/2)I_4 Coupled Syzygy Squares on X_0 (20/20 Type I Reverse Ext^1, Holomorphic 2x2 Kunneth Rigidity, O(t^2) 28/32 Spectral Split), Spin(2,7) Core A Dual Farkas Impossibility Certificates (Core A & (486,379) k-Core + Clique-6 Floor & 49/52 Trace Ray), and X_4 Integer 3-Scale MILP Closure for Ranks s<=25 (30/30 Triples in 0.40s + s=35 Witness)", REPO_ROOT / "challenges" / "track2_nonsplit_eightfold_complex" / "verify_wave3b_t4_neon.py", []),
    ("Track 3: Long's Sextic Fourfold 983 Smooth CIs & 151 Global Liaison", REPO_ROOT / "challenges" / "track3_long_global151_smooth_liaison" / "eval_track3_long_liaison.py", []),
    ("Track 4: C++20 Blind Inverse Orlov Matrix-Factorization Kernel (Positive + 3 Negative Controls)", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "eval_blind_mf.py", ["--self-check"]),
    ("Track 4d (Wave 2d): Blind Non-Koszul Rank-7 Residual MF Recovery (7-Stage Cascade, 3-Param Gauge & Unit-Cancellation Law)", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "blind_nonkoszul_residual" / "verify_blind_nonkoszul_mf.py", ["inst1_222_223", "inst3_223_123"]),
    ("Track 4f (Wave 3): Blind Cubic-Anchor-Free (4,4,4,6) Rank-6 Residual Recovery & Zero-Search Two-Atom (2,2,2)+(2,2,2) Orlov Commutant Split", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "blind_nonkoszul_residual" / "verify_blind_quartic_and_two_atom_mf.py", ["twoatom1_222_222", "quartic1_222_222", "rank6a_223_123", "ciplusres_222_223", "twoatom3_222_333"]),
    ("Track 4l (Wave 3b): Search-Free Partner-Pencil Blind k-Atom Orlov Recovery at rank(H_P)=273 (3x(2,2,2), 4x(1,2,2), Mixed 3-Atom), Exact Characteristic-Zero Q CRT Lift of 2-Atom & (4,4,4,6) Non-Koszul Rank-6 Eisenbud MFs, and ciplusres 1-Step Reduction", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "w3b_highrank_multiatom_and_qlift" / "verify_highrank_multiatom_and_qlift.py", ["--quick"]),
    ("Track 4n (Wave 3c): Zero-Search Degree-5 Cone Rank-1 Sym^2 Blind 5-Atom Recovery (5x(1,2,2) at rank(H_P)=270 in 0.1s) & Deg-5 Rank-2 Syzygy Mixed 4-Atom Recovery (rank 254), Closed-Form Rank-Ladder Law Reaching rank(H_P)=304 (planes16), and Exact Characteristic-Zero Q Blind Recovery of 3x(2,2,2)", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "w3c_deg5_cone_304_and_3atom_qlift" / "verify_wave3c_multiatom_and_qlift.py", ["--quick"]),
    ("Track 5k (Wave 2d): W_6 3-Reflection Non-CI Determinantal Residual Cycle Enlarging R(F)_12^{tau=+1} (4 -> 5, 19/19)", REPO_ROOT / "challenges" / "track4_blind_inverse_orlov_mf" / "blind_nonkoszul_residual" / "verify_w6_incidence_cycles.py", []),
    ("Track 5: Characteristic-0 Level-4 Dwork Sextic Pencil & Monic Fano Covers", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "eval_track5_dwork_level4.py", []),
    ("Track 5b: Dwork Order-12 Griffiths Tower, Gauss-Manin sqrt(1-psi^6) & Reflection-Fano Transfer", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_dwork_census.py", []),
    ("Track 5c: Special-Fiber Characteristic-0 (2,4) Matrix Factorizations & Two-Cubic K3 Hodge Jumps", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_special_fibre_mf.py", []),
    ("Track 5d: Generic-Psi Rank-6 (2,4) & (1,2,4,5) Determinantal Matrix Factorizations (810/1170)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_generic_fibre_mf.py", []),
    ("Track 5e (Wave 2): Dwork V_0 100-Digit Monodromy-Betti Hodge Classes at psi=5/3 & Guillera Fibers", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_hodge_class_receipts.py", []),
    ("Track 5f (Wave 2): Guillera 1/pi^2 Polynomial = De Rham Realization of V_0 Hodge Class (5 Fibers)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "verify_guillera_hodge_bridge.py", []),
    ("Track 5g (Wave 2): Free e=2 Weighted Conics on W_6 (558,900:1 Conte-Murre Cover, 20/20 Checks)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "opus_w6_and_residual_mf" / "verify_w6_conic_conte_murre.py", []),
    ("Track 5h (Wave 2): All-Orders Rank-7 Non-Koszul Determinantal Residual Matrix Factorization (H3.2 Solved, 11/11)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "opus_w6_and_residual_mf" / "verify_residual_linkage_mf.py", []),
    ("Track 5i (Wave 2d): Guillera A_6 Discriminant Cover Transversality, chi_5 Twist & G_D-Equivariant MF Rank-4/Odd-Sign Law (5/5)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "guillera_a6_cover_and_mf" / "verify_guillera_a6_cover_and_mf.py", []),
    ("Track 5j & 4c (Wave 2d): Guillera psi=5/3 Exact De Rham Class 25(J_0+84J_1+1064J_2), Maximal-A_6 Obstructions & Smooth Plane-Free Aut(F)={1} 390/426 Sextic Witness", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "guillera_de_rham_and_390_asym" / "verify_guillera_de_rham_and_390_asym.py", []),
    ("Track 4e & 5p (Wave 2e): Certified 426/426 Full-Rigid F_13-Plane-Free Aut(F)={1} [6,21,56] Sextic Witness (11.56B Planes), Borsuk-Ulam p>=5 Cubic Theorem & Cl^0(W_4) Level-4 Bi-Weights", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "rigid_426_closure_and_psi53_chiral" / "verify_rigid_426_and_psi53_chiral.py", []),
    ("Track 4g & 5q (Wave 2f): Strict Blind 426/426 Inverse Orlov Recovery (33/33 F_{13^3}-Planes, 11/11 12x12 MFs + GL_6 Scramble), 6-Square Cl_5 Supertrace Uniqueness & 7-Square Schur Closure at psi=5/3", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "rigid_426_closure_and_psi53_chiral" / "verify_blind_426_and_cl5_psi53.py", []),
    ("Track 5l (Wave 3): G_D-Equivariant MF Rank Floor (r >= 12/16/17), Kummer (16,6,2) Biplane Chiral Fermat Carrier & Resolvent Flatness (4/4)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_chiral_gd_mf.py", []),
    ("Track 5m (Wave 3): Characteristic-Zero x_5-Even deg(D)=3 Non-Koszul Rank-6 Residual Cycle on W_6 (10/10)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_w6_deg3_nonkoszul.py", []),
    ("Track 5n (Wave 3b): Unconditional G_D-Equivariant Slot-Count Law (r >= 16n), psi != 0 Rank-19 Floor, psi-Family V_0 Rigidity Gate & Rank-32 Koszul Gauge Classification (5/5)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_gd_rank12_to_32_chiral.py", []),
    ("Track 5o (Wave 3b): Characteristic-Zero 3-Planted Weighted CIs + deg(D)=3 Non-Koszul Residual Cycle on W_6 (3 -> 4 Span & 4-CI P_5 Singularity Theorem, 10/10)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_w6_multi_nonkoszul.py", []),
    ("Track 5r (Wave 3c): G_D Integer Psi-Grading Gate (210 Koszul + 62 Kummer Extensions Closed), Sharp Repeat-Rank-32 Lemma, Exhaustive r<=22 Biplane Uniqueness & W_6 Span 6 and 8 Sextics (5/5 Suites)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_all_w3c.py", ["--quick"]),
    ("Track 5s (Wave 3d): Single-Sharer Rule & 82x Most-Candidates Tree Closing r<=24 (psi!=0 Forces r>=25), Multiplicity-2 Rank-32 Uniqueness (K(3^6) Fold, 0 psi!=0), Rank-48 Cyclic Controls, W_6 Mirror/Span-8 Maximality, Double-Hexahedron Singularity & 12x12 Conic System (16/16 Checks)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "chiral_gd_and_w6_deg3" / "verify_all_w3d.py", ["--quick"]),
    ("Track 5t (Wave 3e): Dual-Tree Closure of r<=25 (psi!=0 Forces r>=26), Theorem 14 Unipotent-Gauge Slice Grading Closing All 614 Non-Gradable Rank-48 C_3(x)K_4 Configs, W_6 Koszul-Grid Integer Sextics (Span 14 & 18 with R, 25 without) & Exact N=558,900 e=2 Conic Proof (34/34 Checks)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w3e_nonkoszul_gd48_and_w6_grid_conics" / "verify_all_w3e.py", ["--quick"]),
    ("Track 4h & 5u (Wave 2h): Smooth F_13-Bar Plane-Free (1,1,2) Quadric-Surface Sextic Witness (11+1 Orbits, rank(H_P)=419/426, Gr(2,5) F4 10/10 Unit Ideal), Full Blind GL_6(F_13) Recovery & C_5/D_5 psi=5/3 Pfaffian/(1,1,2) Closures", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2h_planefree_quadric_and_psi53" / "verify_wave2h_t5h.py", ["--quick"]),
    ("Track 5v (Wave 3f): Z/6 Level Decomposition Closing Entire r<=31 G_D Corridor (psi!=0 Forces r>=32 Sharp, 59.8M Nodes), Complete r<=35 & 5-Symbol 17..23 Lists, Machine-Proved Kapustin-Li Null-Homotopy Theorem & W_6 Triple/Ruled-Fourth Quadric Grids (Span 65 without R, 27 with R, 36/36 Quick Checks)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w3f_gd_r32_floor_and_w6_triple_grid" / "verify_all_w3f.py", ["--quick"]),
    ("Track 5z (Wave 3g): Nested Repeat-Allowing Z/6 Level Decomposition Classifying Rank-32 Repeats (100% Rank-32 Blind at psi!=0), Excluding Ranks 33..35, Closing In-Class Ranks 36..40 & All 12,930 G_15(x)K_2 Configs, 52,116-Node Clean-Room Corridor Enumerator & W_6 Four-Quadric Grids (Span 75 without R, 37 with R, 32/32 Quick Checks)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w3g_gd_r32_repeats_and_w6_span75_37" / "verify_all_w3g.py", ["--quick"]),
    ("Track 4i & 5w (Wave 2j): Full-Rigid 426/426 Smooth F_13-Bar Plane-Free Sextic Witness (14 Surfaces: 7 Smooth (1,2,2) + 7 (1,1,2), 27 Lines + 27 Conic Pencils Empty) + Even-A_4 & Universal Curve-Times-Curve Guillera psi=5/3 Obstructions (9 Planted Faults Rejected)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2j_rigid426_planefree_and_psi53_nonmonomial" / "verify_wave2j_t5j_amnesia.py", []),
    ("Track 4j & 5x (Wave 2k): Blind Dense GL_6(F_13) C++20 Inversion of Full-Rigid 426/426 Plane-Free Sextic (92 & 118 MFs, 0 Residual, 426/426 R_6->R_18) + Arbitrary-Rank Ternary-Pullback Obstruction & Non-Null-Homotopic (3,3,2) MFs (340->341) on Guillera X_{5/3} (10 Planted Faults Rejected)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2k_blind426_planefree_and_psi53_ternary" / "verify_wave2k_t5k_amnesia.py", []),
    ("Track 4k & 5y (Wave 2i): Asymmetric Lie(Aut X)=0 [6,21,56] Full-Rigid 426/426 F_13-Bar Plane-Free Quadric-Surface Sextic Witness (14 (1,1,2) Quadrics, Gr(2,5) F4 10/10 Unit Ideal), Symmetry-Free Blind GL_6(F_13) Solver & Complete C_5/D_5 (1,2,2) and (2,2,2) Closures at psi=5/3", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2i_rigid426_planefree_and_c5_122_222" / "verify_wave2i_t5i.py", ["--quick"]),
    ("Track 4m & 5ab (Wave 2l): Characteristic-Zero Z_13 Hensel Lift (mod 13^16) of Asymmetric Lie(Aut X)=0 [6,21,56] Full-Rigid 426/426 Geometrically Plane-Free Sextic Fourfold (Inc Rank 531/531, Cech h^0=461, h^1=0, 14/14 Lifted 8x8 Koszul MFs), Complete Smooth-Char (2,2,2) Closure (p=11,3109,8854169) & Q(sqrt 57) C_5/D_5 (1,2,3) Surfaces on X_{5/3}", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2l_char0_z13_lift_426_and_c5_123" / "verify_wave2j_t5j.py", ["--quick"]),
    ("Track 4o & 5ad (Wave 2p): Blind GL_6(Z/13^k) Inverse Orlov Solver (14/14 Surfaces, 8x8 Koszul Operators, Unit-Minor rank(H_P)=426/426 via 209x169 Grothendieck Residue Kernels, Exact Weight Recovery), Joint Z/13^64 Lift with 40 Gauge-Free Cross Ratios & Deg-12 LLL Bounds, S_5 Transposition-Parity Vanishing of lambda_{5/3}(det Jac(I_lambda)) & Complete Qbar Closure of C_5-Stable (1,2,3) on X_{5/3}", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "w2p_blind_gl6_z13k_and_c5_123_qbar" / "verify_wave2p_t5p.py", ["--quick"]),
    ("Track 4b (Wave 2): Smooth Plane-Free Aut(F)={1} [6,21,56] Weil-Restricted Rank-64 MF Witness & Capacity Law (11/11)", REPO_ROOT / "challenges" / "track5_dwork_level4_and_monic_fano" / "opus_w6_and_residual_mf" / "verify_h4_asym_witness.py", []),
    ("Track 6: Rank-8 NL Divisor Semiregularity, Sparse S_9 Sp_8 Flags & Track 2 Norm Closure", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "eval_track6_nl_and_sp8.py", []),
    ("Track 6b: Normal Nilpotence Index 8 (o^7 != 0, o^8 = 0), Mukai-Fourier Bundles, 7-Row Mixed-Product RHC & Curve Collision Exclusion", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "verify_normal_nilpotence8_and_period_rigidity.py", []),
    ("Track 6c (Wave 2): 5-of-7 Spin(2,7) Bundle, 3-Eq Conic Pencil, Zero-RHS b^2=0 Stability & 1029/1168 Fourfold Cycle Verifier (28/28 Suites)", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "verify_spin27_fiveplane_subtorus_bundle.py", []),
    ("Track 6d (Wave 3): Spin(2,7) Regular 6-of-7 Slope-Stable Bundle B, Pro-cdh Degree-13 Tower, Rank-5 Fixed-Hilbert Fourfold Bundle, Arbitrary-Line Polar-Divisor Equivalence, Curve & Threshold-Free CM Surface Escapes, Unconditional Rank<=17 Unequal-Scale Slope Bound, Quaternionic-Plane ch_4 Energy Bound, Unconditional Primitive-Triples rho >= 11/21 Bound, Finite Single-Ray / Jordan-Jet / Filtered-Monad Criteria, All-Reduced-Surfaces / Blowup Bounds & Mukai-Fourier / Gaussian-Projector / Moving-Cut / Surface-Tube / Low-Rank-Hull / Pencil-Velocity Bounds (TRIPLES.md..PENCIL_VELOCITIES.md, 220/220 Suites + 5 Controls)", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "wave3_spin27_cone_and_shears" / "verify_wave3_spin27_cone_and_shears.py", []),
    ("Track 6e & 3b (Wave 3a): K3 S_9 Noether-Lefschetz Linear Chow-Degree Lower Bound (>= 118.67m General, >= 237.35 s^2 Square), Bernoulli-691 Complete Nikulin Cubic/GM Embeddings (12 & 17 Orbits, Fano/LSV Spin(2,7) Center z=-1 Parity), and Long's Square-Root-Monodromy (1/2, 5/6) 3-Sylow Global Zero-Span Theorem (0/108) vs F_{397^2} Fiberwise 108/108 Recovery", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "w3a_s9_nl_and_long_l4" / "verify_wave3a_s9_nl_and_long_l4.py", []),
    ("Track 6f & 5aa (Wave 3b): Long's Flux G_b Order-6 Kuranishi Vanishing on {c_10=0} (66/66), All-Orders Closed-Form 4D Cube-Quadric & 3D Dickson-Long Hodge Subvarieties, 207-Block Off-Curve Non-Join Koszul MF Realization + Guillera X_{5/3} Geometric Plane-Freeness, Non-Ternary Z_19 Ranks 4,6,7,8 MFs (p=73,229) & Multi-Pair Torus Pullback Obstruction (7 Planted Faults Caught)", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "w3b_offcurve_kuranishi_and_split73_psi53" / "verify_wave3b_offcurve_kuranishi_and_split73_psi53.py", []),
    ("Track 6g & 5ac (Wave 3c): Combinadic Order-10 Kuranishi Vanishing on 8-D K_8 & Exact <K[4],K[7]> Splitting Law (-30-7z-z^2-19z^3)c_4^6 c_7^4 on {c_10=0}, 5-D Dickson-Schur Row-1 M_{015} Order-6 Coupling, 97-Block Curved (t_6,t_8,t_9) Off-Curve Koszul MF Realization (t_8 t_9 != 0) + Five 6-Way Cross-Pair (2,2,3) Surfaces, 3+3 Coordinate-Split CI Obstruction Theorem & Ranks 6,7,8,12 MFs on Guillera X_{5/3} (9 Planted Faults Caught)", REPO_ROOT / "challenges" / "track6_nl_divisor_and_sparse_s9_sp8" / "w3c_order10_kuranishi_and_6way_psi53" / "verify_wave3c_10d_kuranishi_and_non_u_psi53.py", []),
    ("Community Agent Grind Scoreboard (Queues A, B, C)", REPO_ROOT / "challenges" / "community_agent_grind" / "eval_community_grind.py", []),
]


def main() -> int:
    t0 = time.time()
    only_lean = "--only-lean" in sys.argv[1:]
    skip_lean = "--skip-lean" in sys.argv[1:]
    shard_arg = None
    for idx, arg in enumerate(sys.argv[1:]):
        if arg.startswith("--shard="):
            shard_arg = arg.split("=", 1)[1]
        elif arg == "--shard" and idx + 2 <= len(sys.argv[1:]):
            shard_arg = sys.argv[1:][idx + 1]

    selected = list(CHECKS)
    if only_lean:
        selected = selected[:2]
    elif skip_lean:
        selected = selected[2:]

    if shard_arg is not None:
        k_str, n_str = shard_arg.split("/")
        k_idx, n_tot = int(k_str), int(n_str)
        assert 1 <= k_idx <= n_tot
        selected = [item for i, item in enumerate(selected) if (i % n_tot) == (k_idx - 1)]
        print(f"Running shard {k_idx}/{n_tot} ({len(selected)} checks)", flush=True)

    for label, script, extra in selected:
        st = time.time()
        print(f"=== {label} ===", flush=True)
        proc = subprocess.run(
            [sys.executable, "-B", str(script)] + extra,
            cwd=str(REPO_ROOT),
            text=True,
        )
        if proc.returncode != 0:
            print(f"FAILED: {label}", file=sys.stderr)
            return proc.returncode
        print(f"  [OK in {time.time() - st:.2f}s]", flush=True)
    print(f"\nALL_HODGE2026_CHECKS_PASSED count={len(selected)} total_elapsed_s={time.time() - t0:.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
