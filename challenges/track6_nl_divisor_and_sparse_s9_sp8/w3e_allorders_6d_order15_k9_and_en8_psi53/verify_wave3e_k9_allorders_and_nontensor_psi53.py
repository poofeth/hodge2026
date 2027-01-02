#!/usr/bin/env python3
"""
Standalone Wave 3e Verifier:
  Target A (Hypothesis H3, Long's flux G_b on the Fermat sextic fourfold X_0):
    1. Exact gamma_05 = diag(omega, 1, 1, 1, 1, omega^2) in SL_6(C) and Gamma_27 = mu_3^3 in GL_6(C)
       character decompositions of B_6, P(G_b), H^4_prim(X_0), H_0, and K[0..10]; analytic eigen-VHS
       level drop (h^{4,0}_{chi=1,2} = h^{0,4}_{chi=1,2} = 0 on B_6^{(05)}; zero (4,0)/(0,4) projection
       across all 15 active Gamma_27 blocks of G_b); dual-prime (p = 397, 433) order-15 Kuranishi
       verification (57,940,519 combinadic states, deg <= 90) certifying Phi_2 = ... = Phi_15 = 0 and
       y_1..y_14 in B_6^{(05)} (max supp 153; 45 on 7-D Gamma_27 cubic orbifold) on 9-D K_9^{(05)},
       paired with discovery and dual-prime proof that unrestricted {c_10 = 0} tangential superpotential
       vanishing (Phi_s)_{0..9} == 0 breaks at exact order s = 13 whenever c_4 != 0.
    2. Exact closed-form 3x3 Dickson-Schur inverse-Gram norm on {x_0, x_1, x_5} (D_tau, mu_tau)
       coupled to kappa(s, sigma) = (1 - sigma^3/s^2)/(1 + sigma^3) on {x_2, x_3, x_4}, integrating the
       full 6-D K_join + K_cube space to all orders (dim HL(G_b, 0) >= 6 unconditionally [T2]), verified
       symbolically in SymPy (char 0) and across orders 1..15 (0 / 426 ambient Hodge violations) at both
       p = 397 and p = 433 alongside planted-fault truncation controls.
    3. Exact linear-times-cubic factorizations of K[2] and decoupled K7_tilde over Q(zeta_12), and
       90 linear-hyperplane + 30 cubic-pair surface-cone maximal Cohen-Macaulay (MCM) matrix factorization
       realization matching P(G_b) across 75 / 75 character blocks along K7_tilde, raw K[7],
       <K[2], K[3], K[7]>, and generic 9-D K_9^{(05)} at both p = 397 and p = 433.

  Target B (Hypothesis H2, Guillera's Dwork-like sextic fourfold X_{5/3} at split primes p = 73, 229):
    1. Universal closed-form Z-rational non-tensor codim-3 Cohen-Macaulay Shamash matrix factorizations:
       (i) 8x8 reduced 2x4 determinantal Eagon-Northcott MF (Q_8^{EN}, R_8^{EN}) (6 minors, Betti 1,6,8,3)
           and universal {0, +-1} constant 8x8 homotopies placing (a_0, a_1, b_0, b_1) subset K_{D_8^{EN}};
       (ii) 8x8 reduced 4-component 3-generator-coupled chain-linkage MF (Q_8^{chain}, R_8^{chain})
            for I_chain = (u_1, u_2 r_2, u_3) cap (u_1 q_2, r_2, g_3) (Betti 1,6,8,3, zero single-factor
            constant homotopies, zero K_1 tensor factor) and canonical 7x7 -> 6x6 skew-Pfaffian embedding
            of zero-unit Northcott 3-coupled linkages;
       instantiated on 6-way cross-pair Z_{flex,cross} subset X_{5/3} with 0 / 36 and 0 / 28 2-element
       factor ideals containing m = x_0 y_0 x_1 y_1 x_2 y_2, m notin (K_univ)_6, closed-form Q-rational
       Jacobian-coupled annihilation (-74480 / 2187) m in (K_univ + Jac(F_{5/3}))_6, explicit entrywise-
       verified 8x8 6-variable null-homotopies for m I_8, nonzero primitive Chern characters ch(D) != 0 in
       R(F_{5/3})_{12} (12 and 6 terms), m * ch(D) = 0 in R(F_{5/3})_{18}, and lam_{5/3}(ch(D)) = 0.
    2. Exact Groebner basis and primary decomposition over F_73 and Qbar (QQ / QQ(i)) on symmetry-invariant
       subspaces H subset G_Dwork rtimes S_6 of the 26-codimension (2,2,2,2,2) linear 5x5 skew-Pfaffian
       locus (generic dim P_6 = 356, dim(P, h)_6 = 436 < 462): E_8 rtimes S_3^{(+)}, E_8 rtimes S_3^{(-)},
       6-parameter E_8 rtimes C_3, and Horrocks-Mumford F_20^{(+i)} subset S_6 (proving I_cok = p_0^2 =
       (b_1 + (1+i) b_4, b_2 + (1-i)/2 b_4, b_5)^2 supported purely on the rank-2 Pfaffian base locus
       P_0..P_4 = 0, so base-locus saturation yields [1] at psi = 5/3), paired with a planted positive
       control F_planted with m notin (P*, h*)_6 recovered modulo the 1-D Schur End_{F_20}(C^5) conic orbit.

Runtime cap: < 600s (executes in ~35s on 16-core host). Emits receipts/wave3e_carbon_receipt.json.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import random
import re
import subprocess
import time
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
BUILD_CACHE = HERE / ".build_cache"
RECEIPTS_DIR = HERE / "receipts"
RECEIPT_PATH = RECEIPTS_DIR / "wave3e_carbon_receipt.json"

LONG_GB_FORMULA = (
    "T_{305412}^{45}-T_{405123}^{24}+T_{045312}^{33}-T_{023145}^{21}-T_{504213}^{33}"
    "+C_{012435}^{014}+C_{012435}^{032}-C_{012435}^{040}+C_{012435}^{050}+C_{012435}^{145}"
    "-C_{012435}^{305}-C_{012435}^{323}+C_{012534}^{005}+C_{012534}^{023}+C_{012534}^{041}"
    "+C_{012534}^{043}+C_{012534}^{130}+C_{012534}^{154}+C_{012534}^{203}-C_{012534}^{332}"
    "+C_{012534}^{423}+C_{021534}^{115}-C_{021534}^{152}-C_{021534}^{222}+C_{021534}^{335}"
    "-C_{021534}^{442}+C_{021534}^{555}-C_{031524}^{020}+C_{031524}^{115}+C_{031524}^{151}"
    "+C_{031524}^{154}+C_{031524}^{155}-C_{031524}^{240}-C_{031524}^{313}+C_{031524}^{335}"
    "-C_{031524}^{442}-C_{031524}^{533}+C_{031524}^{555}"
)

WAVE3E_CPP_SRC = r"""// Portable C++20 multi-threaded helper for Wave 3e:
//   Subcommand KURANISHI_ORD15: s5-slab-parallel order-15 Kuranishi evaluator (deg <= 90, MAX_DEG = 96).
//   Subcommand VERIFY_6D_POLY : Order-15 ambient Hodge verifier for closed-form degree-6 families.
#include <algorithm>
#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

int64_t mod_pow(int64_t a, int64_t e, int64_t p) {
    int64_t r = 1;
    a %= p;
    if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return r;
}

int64_t mod_inv(int64_t a, int64_t p) { return mod_pow(a, p - 2, p); }

static constexpr uint32_t MAX_DEG_15 = 96;
static constexpr uint32_t MAX_SUBSLAB_15 = 161701; // > binom(96 + 3, 3) = 156,849

inline int bucket2d(int s5, int s4) { return ((s5 * (s5 + 1)) >> 1) + s4; }

struct CombSubSlab3 {
    uint32_t T1[105], T2[105], T3[105];
    std::vector<uint32_t> lidx_to_ps3;
    CombSubSlab3() : lidx_to_ps3(MAX_SUBSLAB_15, 0) {
        auto nCr = [](int n, int r) -> uint32_t {
            if (r < 0 || r > n) return 0;
            uint64_t res = 1;
            for (int i = 1; i <= r; ++i) res = res * (n - r + i) / i;
            return uint32_t(res);
        };
        for (int s = 0; s < 105; ++s) {
            T1[s] = nCr(s, 1);
            T2[s] = nCr(s + 1, 2);
            T3[s] = nCr(s + 2, 3);
        }
        for (uint32_t s3 = 0; s3 <= MAX_DEG_15; ++s3)
            for (uint32_t s2 = 0; s2 <= s3; ++s2)
                for (uint32_t s1 = 0; s1 <= s2; ++s1) {
                    uint32_t lidx = T1[s1] + T2[s2] + T3[s3];
                    lidx_to_ps3[lidx] = s1 | (s2 << 10) | (s3 << 20);
                }
    }
    inline uint32_t pack_ps30(int e0, int e1, int e2) const {
        uint32_t s1 = uint32_t(e0), s2 = s1 + uint32_t(e1), s3 = s2 + uint32_t(e2);
        return s1 | (s2 << 10) | (s3 << 20);
    }
    inline uint32_t ps3_to_lidx(uint64_t ps) const {
        return T1[ps & 127] + T2[(ps >> 10) & 127] + T3[(ps >> 20) & 127];
    }
};

static constexpr uint64_t PS30_MASK = (1ULL << 30) - 1ULL;
using Term64 = uint64_t;
inline Term64 make_term30(uint32_t ps30, uint32_t val) { return uint64_t(ps30) | (uint64_t(val) << 32); }
using SlabPoly2D = std::vector<std::vector<Term64>>;

struct KZEntry {
    uint16_t k;
    uint16_t zv;
    uint8_t mk0, mk1, mk2, mk3, mk4, mk5;
};

struct ZFastMod6 {
    uint32_t up = 0;
    uint64_t M64 = 0;
    std::array<int32_t, 15625> z_arr{};
    std::array<uint32_t, 120> fq{};
    std::array<std::vector<KZEntry>, 7776> valid_kz{};
    std::vector<uint32_t> pref;

    inline uint32_t fast_mod(uint32_t x) const {
        uint64_t q = uint64_t((__uint128_t(x) * M64) >> 64);
        return x - uint32_t(q) * up;
    }

    void init(int64_t p, int max_order, const std::vector<std::pair<std::array<int, 6>, int64_t>>& z_entries,
              const std::vector<std::array<int, 6>>& B6) {
        up = uint32_t(p);
        M64 = uint64_t((__uint128_t(1) << 64) / uint64_t(up));
        z_arr.fill(0);
        int p5[6] = {1, 5, 25, 125, 625, 3125};
        for (int v = 0; v < 120; ++v) {
            if ((v % 6) == 5) fq[v] = 0;
            else {
                int al = v % 6, q = v / 6;
                int64_t pr = 1;
                for (int r = 0; r < q; ++r) pr = (pr * (al + 1 + 6 * r)) % p;
                fq[v] = uint32_t(pr);
            }
        }
        for (const auto& [al, c_al] : z_entries) {
            int idx = al[0] + 5 * (al[1] + 5 * (al[2] + 5 * (al[3] + 5 * (al[4] + 5 * al[5]))));
            z_arr[idx] = int32_t(((c_al % p) + p) % p);
        }
        for (int id = 0; id < 7776; ++id) {
            valid_kz[id].clear();
            int r0 = id % 6, r1 = (id / 6) % 6, r2 = (id / 36) % 6, r3 = (id / 216) % 6, r4 = (id / 1296) % 6;
            int r5 = (30 - r0 - r1 - r2 - r3 - r4) % 6;
            int rs[6] = {r0, r1, r2, r3, r4, r5};
            for (int k = 0; k < 426; ++k) {
                int z_idx = 0;
                bool ok = true;
                for (int j = 0; j < 6; ++j) {
                    int bj = (rs[j] + B6[k][j]) % 6;
                    if (bj == 5) { ok = false; break; }
                    z_idx += bj * p5[j];
                }
                if (!ok) continue;
                int32_t zv = z_arr[z_idx];
                if (zv != 0) {
                    const auto& mk = B6[k];
                    valid_kz[id].push_back(KZEntry{
                        uint16_t(k), uint16_t(zv),
                        uint8_t(mk[0]), uint8_t(mk[1]), uint8_t(mk[2]),
                        uint8_t(mk[3]), uint8_t(mk[4]), uint8_t(mk[5])
                    });
                }
            }
        }
        pref.assign(max_order + 1, 0);
        for (int d = 2; d <= max_order; ++d) {
            int64_t sign_d = ((d - 1) % 2 == 0) ? 1 : (p - 1);
            int64_t fact_d = 1;
            for (int i = 1; i <= d; ++i) fact_d = (fact_d * i) % p;
            pref[d] = uint32_t((sign_d * 2 % p) * mod_inv((mod_pow(6, d - 1, p) * fact_d) % p, p) % p);
        }
    }

    inline void contract_ps(uint64_t ps, int tot_deg, uint32_t gv, int d,
                            std::array<int64_t, 426>& R_s) const {
        int s1 = int(ps & 127), s2 = int((ps >> 10) & 127), s3 = int((ps >> 20) & 127);
        int s4 = int((ps >> 30) & 127), s5 = int((ps >> 40) & 127);
        int g0 = s1, g1 = s2 - s1, g2 = s3 - s2, g3 = s4 - s3, g4 = s5 - s4, g5 = tot_deg - s5;
        int rem_id = (g0 % 6) + 6 * ((g1 % 6) + 6 * ((g2 % 6) + 6 * ((g3 % 6) + 6 * (g4 % 6))));
        const auto& vlist = valid_kz[rem_id];
        if (vlist.empty()) return;
        const uint64_t gv_pref = fast_mod(gv * pref[d]);
        const uint32_t* fq0 = &fq[g0];
        const uint32_t* fq1 = &fq[g1];
        const uint32_t* fq2 = &fq[g2];
        const uint32_t* fq3 = &fq[g3];
        const uint32_t* fq4 = &fq[g4];
        const uint32_t* fq5 = &fq[g5];
        for (const auto& ent : vlist) {
            uint32_t m_lo = fast_mod(fq0[ent.mk0] * fq1[ent.mk1] * fq2[ent.mk2]);
            uint32_t m_hi = fast_mod(fq3[ent.mk3] * fq4[ent.mk4] * fq5[ent.mk5]);
            R_s[ent.k] += gv_pref * uint64_t(m_lo * m_hi * uint32_t(ent.zv));
        }
    }
};

struct JobCtx {
    int64_t p = 0;
    int64_t inv2 = 0;
    ZFastMod6 zm6;
    std::vector<std::array<int64_t, 426>> Kb;
    std::vector<int> piv_cols;
    std::vector<std::vector<int64_t>> Hinv;
};

struct FlatQuery {
    int job_id = 0;
    int out_idx = 0;
    std::string qlbl;
    int q_ord = 15;
    int supp1 = 0;
    std::array<int64_t, 426> v1{};
};

int run_kuranishi_ord15(const std::string& in_path, const std::string& out_path) {
    static const CombSubSlab3 COMB;
    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    int num_jobs;
    fin >> num_jobs;
    std::vector<std::array<int, 6>> B6(426);
    std::vector<uint32_t> B6_ps30(426);
    std::vector<int> B6_b2d(426);
    std::vector<uint8_t> B6_is_05(426, 0);
    for (int i = 0; i < 426; ++i) {
        for (int j = 0; j < 6; ++j) fin >> B6[i][j];
        B6_ps30[i] = COMB.pack_ps30(B6[i][0], B6[i][1], B6[i][2]);
        int s4 = B6[i][0] + B6[i][1] + B6[i][2] + B6[i][3];
        int s5 = s4 + B6[i][4];
        B6_b2d[i] = bucket2d(s5, s4);
        if ((B6[i][0] % 3) == (B6[i][5] % 3)) B6_is_05[i] = 1;
    }

    std::vector<std::pair<int, int>> b2d_to_s54(bucket2d(96, 96) + 1);
    for (int s5 = 0; s5 <= 96; ++s5)
        for (int s4 = 0; s4 <= s5; ++s4) b2d_to_s54[bucket2d(s5, s4)] = {s5, s4};

    std::vector<JobCtx> jobs(num_jobs);
    std::vector<FlatQuery> all_q;
    int out_counter = 0;

    for (int job = 0; job < num_jobs; ++job) {
        auto& jc = jobs[job];
        int max_order_job;
        fin >> jc.p >> max_order_job;
        int nz_z;
        fin >> nz_z;
        std::vector<std::pair<std::array<int, 6>, int64_t>> z_entries(nz_z);
        for (int i = 0; i < nz_z; ++i) {
            for (int j = 0; j < 6; ++j) fin >> z_entries[i].first[j];
            fin >> z_entries[i].second;
        }
        jc.zm6.init(jc.p, max_order_job, z_entries, B6);
        jc.Kb.resize(11);
        for (int r = 0; r < 11; ++r)
            for (int c = 0; c < 426; ++c) fin >> jc.Kb[r][c];
        jc.piv_cols.resize(415);
        for (int i = 0; i < 415; ++i) fin >> jc.piv_cols[i];
        std::vector<std::vector<int64_t>> aug(415, std::vector<int64_t>(830, 0));
        for (int r = 0; r < 415; ++r) {
            for (int c = 0; c < 415; ++c) fin >> aug[r][c];
            aug[r][415 + r] = 1;
        }
        for (int col = 0; col < 415; ++col) {
            int piv = col;
            while (piv < 415 && aug[piv][col] == 0) ++piv;
            if (piv != col) std::swap(aug[col], aug[piv]);
            int64_t inv_p = mod_inv(aug[col][col], jc.p);
            for (int c = col; c < 830; ++c) aug[col][c] = (aug[col][c] * inv_p) % jc.p;
            for (int r = 0; r < 415; ++r)
                if (r != col && aug[r][col] != 0) {
                    int64_t f = aug[r][col];
                    for (int c = col; c < 830; ++c) {
                        aug[r][c] = (aug[r][c] - f * aug[col][c]) % jc.p;
                        if (aug[r][c] < 0) aug[r][c] += jc.p;
                    }
                }
        }
        jc.Hinv.assign(415, std::vector<int64_t>(415, 0));
        for (int r = 0; r < 415; ++r)
            for (int c = 0; c < 415; ++c) jc.Hinv[r][c] = aug[r][415 + c];
        jc.inv2 = mod_inv(2, jc.p);

        int nq;
        fin >> nq;
        for (int q = 0; q < nq; ++q) {
            FlatQuery fq;
            fq.job_id = job;
            fq.out_idx = out_counter++;
            fin >> fq.qlbl >> fq.q_ord;
            for (int c = 0; c < 426; ++c) {
                fin >> fq.v1[c];
                if (((fq.v1[c] % jc.p) + jc.p) % jc.p != 0) ++fq.supp1;
            }
            all_q.push_back(fq);
        }
    }

    std::vector<int> q_order(all_q.size());
    for (size_t i = 0; i < all_q.size(); ++i) q_order[i] = int(i);
    auto is_query_05 = [&](const FlatQuery& fq) {
        int64_t p = jobs[fq.job_id].p;
        for (int c = 0; c < 426; ++c) {
            int64_t v = ((fq.v1[c] % p) + p) % p;
            if (v && !B6_is_05[c]) return 0;
        }
        return 1;
    };
    std::sort(q_order.begin(), q_order.end(), [&](int a, int b) {
        if (all_q[a].q_ord != all_q[b].q_ord) return all_q[a].q_ord > all_q[b].q_ord;
        int o_a = is_query_05(all_q[a]), o_b = is_query_05(all_q[b]);
        if (o_a != o_b) return o_a < o_b;
        return all_q[a].supp1 > all_q[b].supp1;
    });

    int n_q_conc = std::min(int(all_q.size()), 6);
    int n_slab_th = 10;
    std::vector<std::string> out_lines(all_q.size());
    std::atomic<int> next_qi{0};

    auto query_runner = [&]() {
        const int n_helpers = n_slab_th - 1;
        std::mutex mtx;
        std::condition_variable cv_work, cv_done;
        bool stop_pool = false;
        int active_helpers = 0;
        uint64_t epoch = 0;

        const JobCtx* cur_jc = nullptr;
        const std::vector<std::vector<SlabPoly2D>>* cur_powers = nullptr;
        SlabPoly2D* cur_dst_poly = nullptr;
        int cur_d = 0, cur_s = 0, cur_tot_deg = 0, cur_nbuckets = 0;
        bool cur_need_store = false;
        std::atomic<int> next_b2d{0};
        std::vector<std::array<int64_t, 426>> slot_R(n_slab_th);

        auto do_subslabs = [&](int tid, std::vector<uint32_t>& sbuf, std::vector<uint8_t>& svis, std::vector<uint32_t>& touched) {
            auto& R_loc = slot_R[tid];
            R_loc.fill(0);
            const int64_t p = cur_jc->p;
            const int d = cur_d, s = cur_s, tot_deg = cur_tot_deg, nb = cur_nbuckets;
            const bool need_store = cur_need_store;
            const auto& powers = *cur_powers;
            const int max_s5_2 = 6 * (d - 1);

            while (true) {
                int b_start = next_b2d.fetch_add(24, std::memory_order_relaxed);
                if (b_start >= nb) break;
                int b_end = std::min(nb, b_start + 24);
                for (int bi = b_start; bi < b_end; ++bi) {
                    const auto [s5_tot, s4_tot] = b2d_to_s54[bi];
                    const int min_s5_1 = std::max(0, s5_tot - max_s5_2);
                    const int max_s5_1 = std::min(6, s5_tot);
                    const uint32_t slab_len = COMB.T3[s4_tot + 1];

                    uint64_t sub_ops = 0;
                    for (int j = 1; j <= s - d + 1; ++j) {
                        const auto& p1_all = powers[1][j];
                        const auto& p2_all = powers[d - 1][s - j];
                        for (int s5_1 = min_s5_1; s5_1 <= max_s5_1; ++s5_1) {
                            const int s5_2 = s5_tot - s5_1;
                            const int min_s4_1 = std::max(0, s4_tot - s5_2);
                            const int max_s4_1 = std::min(s5_1, s4_tot);
                            const int b1_base = (s5_1 * (s5_1 + 1)) >> 1;
                            const int b2_base = (s5_2 * (s5_2 + 1)) >> 1;
                            for (int s4_1 = min_s4_1; s4_1 <= max_s4_1; ++s4_1) {
                                const size_t n1 = p1_all[b1_base + s4_1].size();
                                if (!n1) continue;
                                sub_ops += n1 * p2_all[b2_base + (s4_tot - s4_1)].size();
                            }
                        }
                    }
                    if (!sub_ops) continue;

                    const uint64_t s45_hi = (uint64_t(s4_tot) << 30) | (uint64_t(s5_tot) << 40);
                    auto& dst_vec = (*cur_dst_poly)[bi];

                    if (sub_ops < (slab_len >> 2)) {
                        touched.clear();
                        for (int j = 1; j <= s - d + 1; ++j) {
                            const auto& p1_all = powers[1][j];
                            const auto& p2_all = powers[d - 1][s - j];
                            for (int s5_1 = min_s5_1; s5_1 <= max_s5_1; ++s5_1) {
                                const int s5_2 = s5_tot - s5_1;
                                const int min_s4_1 = std::max(0, s4_tot - s5_2);
                                const int max_s4_1 = std::min(s5_1, s4_tot);
                                const int b1_base = (s5_1 * (s5_1 + 1)) >> 1;
                                const int b2_base = (s5_2 * (s5_2 + 1)) >> 1;
                                for (int s4_1 = min_s4_1; s4_1 <= max_s4_1; ++s4_1) {
                                    const auto& p1 = p1_all[b1_base + s4_1];
                                    if (p1.empty()) continue;
                                    const auto& p2 = p2_all[b2_base + (s4_tot - s4_1)];
                                    if (p2.empty()) continue;
                                    for (const Term64 t1 : p1) {
                                        const uint64_t ps1 = t1 & PS30_MASK;
                                        const uint32_t v1 = uint32_t(t1 >> 32);
                                        for (const Term64 t2 : p2) {
                                            const uint32_t lidx = COMB.ps3_to_lidx(ps1 + t2);
                                            if (!svis[lidx]) {
                                                svis[lidx] = 1;
                                                touched.push_back(lidx);
                                            }
                                            sbuf[lidx] += v1 * uint32_t(t2 >> 32);
                                        }
                                    }
                                }
                            }
                        }
                        if (need_store) dst_vec.reserve(touched.size());
                        for (uint32_t lidx : touched) {
                            const uint32_t raw = sbuf[lidx];
                            sbuf[lidx] = 0;
                            svis[lidx] = 0;
                            const uint32_t vm = cur_jc->zm6.fast_mod(raw);
                            if (vm) {
                                const uint32_t ps30 = COMB.lidx_to_ps3[lidx];
                                if (need_store) dst_vec.push_back(make_term30(ps30, vm));
                                cur_jc->zm6.contract_ps(uint64_t(ps30) | s45_hi, tot_deg, vm, d, R_loc);
                            }
                        }
                    } else {
                        for (int j = 1; j <= s - d + 1; ++j) {
                            const auto& p1_all = powers[1][j];
                            const auto& p2_all = powers[d - 1][s - j];
                            for (int s5_1 = min_s5_1; s5_1 <= max_s5_1; ++s5_1) {
                                const int s5_2 = s5_tot - s5_1;
                                const int min_s4_1 = std::max(0, s4_tot - s5_2);
                                const int max_s4_1 = std::min(s5_1, s4_tot);
                                const int b1_base = (s5_1 * (s5_1 + 1)) >> 1;
                                const int b2_base = (s5_2 * (s5_2 + 1)) >> 1;
                                for (int s4_1 = min_s4_1; s4_1 <= max_s4_1; ++s4_1) {
                                    const auto& p1 = p1_all[b1_base + s4_1];
                                    if (p1.empty()) continue;
                                    const auto& p2 = p2_all[b2_base + (s4_tot - s4_1)];
                                    if (p2.empty()) continue;
                                    for (const Term64 t1 : p1) {
                                        const uint64_t ps1 = t1 & PS30_MASK;
                                        const uint32_t v1 = uint32_t(t1 >> 32);
                                        for (const Term64 t2 : p2) {
                                            const uint32_t lidx = COMB.ps3_to_lidx(ps1 + t2);
                                            sbuf[lidx] += v1 * uint32_t(t2 >> 32);
                                        }
                                    }
                                }
                            }
                        }
                        for (uint32_t lidx = 0; lidx < slab_len; ++lidx) {
                            const uint32_t raw = sbuf[lidx];
                            if (!raw) continue;
                            sbuf[lidx] = 0;
                            const uint32_t vm = cur_jc->zm6.fast_mod(raw);
                            if (vm) {
                                const uint32_t ps30 = COMB.lidx_to_ps3[lidx];
                                if (need_store) dst_vec.push_back(make_term30(ps30, vm));
                                cur_jc->zm6.contract_ps(uint64_t(ps30) | s45_hi, tot_deg, vm, d, R_loc);
                            }
                        }
                    }
                }
                for (int k = 0; k < 426; ++k) R_loc[k] %= p;
            }
        };

        auto helper_fn = [&](int tid) {
            std::vector<uint32_t> sbuf(MAX_SUBSLAB_15, 0);
            std::vector<uint8_t> svis(MAX_SUBSLAB_15, 0);
            std::vector<uint32_t> touched;
            touched.reserve(24000);
            uint64_t my_ep = 0;
            while (true) {
                {
                    std::unique_lock<std::mutex> lk(mtx);
                    cv_work.wait(lk, [&]() { return stop_pool || epoch > my_ep; });
                    if (stop_pool) break;
                    my_ep = epoch;
                }
                do_subslabs(tid, sbuf, svis, touched);
                {
                    std::lock_guard<std::mutex> lk(mtx);
                    if (--active_helpers == 0) cv_done.notify_one();
                }
            }
        };

        std::vector<std::thread> helpers;
        for (int h = 1; h <= n_helpers; ++h) helpers.emplace_back(helper_fn, h);
        std::vector<uint32_t> main_buf(MAX_SUBSLAB_15, 0);
        std::vector<uint8_t> main_vis(MAX_SUBSLAB_15, 0);
        std::vector<uint32_t> main_touched;
        main_touched.reserve(24000);

        while (true) {
            int qi = next_qi.fetch_add(1, std::memory_order_relaxed);
            if (qi >= int(q_order.size())) break;
            const auto& fq = all_q[q_order[qi]];
            const auto& jc = jobs[fq.job_id];
            const int64_t p = jc.p;
            const int q_ord = fq.q_ord;

            std::vector<std::vector<SlabPoly2D>> powers(q_ord + 1, std::vector<SlabPoly2D>(q_ord + 1));
            std::vector<std::vector<uint64_t>> poly_cnt(q_ord + 1, std::vector<uint64_t>(q_ord + 1, 0));
            powers[1][1].resize(28);
            int max_supp_ys = 0;
            bool all_in_05 = true;
            for (int c = 0; c < 426; ++c) {
                int64_t v = ((fq.v1[c] % p) + p) % p;
                if (v) {
                    if (!B6_is_05[c]) all_in_05 = false;
                    powers[1][1][B6_b2d[c]].push_back(make_term30(B6_ps30[c], uint32_t(v)));
                    ++max_supp_ys;
                }
            }
            poly_cnt[1][1] = uint64_t(max_supp_ys);

            std::ostringstream oss;
            oss << "LIFT " << p << " " << fq.qlbl << " " << q_ord;
            for (int s = 2; s <= q_ord; ++s) {
                std::array<int64_t, 426> R_s{};
                for (int d = 2; d <= s; ++d) {
                    const int tot_deg = 6 * d;
                    const int nbuckets = bucket2d(tot_deg, tot_deg) + 1;
                    const bool need_store = (d < q_ord) && (s < q_ord);
                    powers[d][s].resize(nbuckets);

                    uint64_t est_ops = 0;
                    for (int j = 1; j <= s - d + 1; ++j)
                        est_ops += poly_cnt[1][j] * poly_cnt[d - 1][s - j];

                    if (est_ops >= 1500000ULL && n_helpers > 0) {
                        {
                            std::lock_guard<std::mutex> lk(mtx);
                            cur_jc = &jc;
                            cur_powers = &powers;
                            cur_dst_poly = &powers[d][s];
                            cur_d = d;
                            cur_s = s;
                            cur_tot_deg = tot_deg;
                            cur_nbuckets = nbuckets;
                            cur_need_store = need_store;
                            next_b2d.store(0, std::memory_order_relaxed);
                            active_helpers = n_helpers;
                            ++epoch;
                            cv_work.notify_all();
                        }
                        do_subslabs(0, main_buf, main_vis, main_touched);
                        {
                            std::unique_lock<std::mutex> lk(mtx);
                            cv_done.wait(lk, [&]() { return active_helpers == 0; });
                        }
                        for (int t = 0; t < n_slab_th; ++t)
                            for (int k = 0; k < 426; ++k) R_s[k] = (R_s[k] + slot_R[t][k]) % p;
                    } else {
                        cur_jc = &jc;
                        cur_powers = &powers;
                        cur_dst_poly = &powers[d][s];
                        cur_d = d;
                        cur_s = s;
                        cur_tot_deg = tot_deg;
                        cur_nbuckets = nbuckets;
                        cur_need_store = need_store;
                        next_b2d.store(0, std::memory_order_relaxed);
                        do_subslabs(0, main_buf, main_vis, main_touched);
                        for (int k = 0; k < 426; ++k) R_s[k] = (R_s[k] + slot_R[0][k]) % p;
                    }
                    if (need_store) {
                        uint64_t cnt = 0;
                        for (int bi = 0; bi < nbuckets; ++bi) cnt += powers[d][s][bi].size();
                        poly_cnt[d][s] = cnt;
                    } else {
                        SlabPoly2D().swap(powers[d][s]);
                    }
                }
                oss << " | s=" << s << ":";
                for (int r = 0; r < 11; ++r) {
                    int64_t sv = 0;
                    for (int c = 0; c < 426; ++c) sv += jc.Kb[r][c] * R_s[c];
                    oss << (r == 0 ? "" : ",") << (((sv % p) + p) % p);
                }
                if (s < q_ord) {
                    powers[1][s].resize(28);
                    std::array<int64_t, 426> nhR{}, ys{};
                    for (int c = 0; c < 426; ++c) nhR[c] = ((-jc.inv2 * (R_s[c] % p)) % p + p) % p;
                    for (int r = 0; r < 415; ++r) {
                        int64_t sv = 0;
                        for (int c = 0; c < 415; ++c) sv += jc.Hinv[r][c] * nhR[jc.piv_cols[c]];
                        ys[jc.piv_cols[r]] = ((sv % p) + p) % p;
                    }
                    int supp_s = 0;
                    for (int c = 0; c < 426; ++c)
                        if (ys[c]) {
                            if (!B6_is_05[c]) all_in_05 = false;
                            powers[1][s][B6_b2d[c]].push_back(make_term30(B6_ps30[c], uint32_t(ys[c])));
                            ++supp_s;
                        }
                    poly_cnt[1][s] = uint64_t(supp_s);
                    if (supp_s > max_supp_ys) max_supp_ys = supp_s;
                }
            }
            oss << " | META:" << max_supp_ys << "," << (all_in_05 ? 1 : 0);
            out_lines[fq.out_idx] = oss.str();
        }

        {
            std::lock_guard<std::mutex> lk(mtx);
            stop_pool = true;
            cv_work.notify_all();
        }
        for (auto& th : helpers) th.join();
    };

    std::vector<std::thread> qpool;
    for (int q = 0; q < n_q_conc; ++q) qpool.emplace_back(query_runner);
    for (auto& th : qpool) th.join();

    for (const auto& ln : out_lines) fout << ln << "\n";
    return 0;
}

struct PolyJobCtx {
    int64_t p = 0;
    ZFastMod6 zm6;
    std::vector<std::array<int64_t, 426>> H0;
};

struct PolyArcTask {
    int job_id = 0;
    int out_idx = 0;
    std::string lbl;
    int a_ord = 0;
    std::vector<std::array<int64_t, 426>> y;
};

int run_verify_6d_poly(const std::string& in_path, const std::string& out_path) {
    static const CombSubSlab3 COMB;
    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    int num_jobs;
    fin >> num_jobs;
    std::vector<std::array<int, 6>> B6(426);
    std::vector<uint32_t> B6_ps30(426);
    std::vector<int> B6_b2d(426);
    for (int i = 0; i < 426; ++i) {
        for (int j = 0; j < 6; ++j) fin >> B6[i][j];
        B6_ps30[i] = COMB.pack_ps30(B6[i][0], B6[i][1], B6[i][2]);
        int s4 = B6[i][0] + B6[i][1] + B6[i][2] + B6[i][3];
        int s5 = s4 + B6[i][4];
        B6_b2d[i] = bucket2d(s5, s4);
    }

    std::vector<PolyJobCtx> pjobs(num_jobs);
    std::vector<PolyArcTask> tasks;
    int out_cnt = 0;
    for (int job = 0; job < num_jobs; ++job) {
        auto& pj = pjobs[job];
        int max_order;
        fin >> pj.p >> max_order;
        int nz_z;
        fin >> nz_z;
        std::vector<std::pair<std::array<int, 6>, int64_t>> z_entries(nz_z);
        for (int i = 0; i < nz_z; ++i) {
            for (int j = 0; j < 6; ++j) fin >> z_entries[i].first[j];
            fin >> z_entries[i].second;
        }
        pj.zm6.init(pj.p, max_order, z_entries, B6);
        pj.H0.resize(426);
        for (int r = 0; r < 426; ++r)
            for (int c = 0; c < 426; ++c) fin >> pj.H0[r][c];
        int narcs;
        fin >> narcs;
        for (int a = 0; a < narcs; ++a) {
            PolyArcTask pt;
            pt.job_id = job;
            pt.out_idx = out_cnt++;
            fin >> pt.lbl >> pt.a_ord;
            pt.y.resize(pt.a_ord + 1);
            for (int s = 1; s <= pt.a_ord; ++s)
                for (int c = 0; c < 426; ++c) {
                    int64_t v;
                    fin >> v;
                    pt.y[s][c] = ((v % pj.p) + pj.p) % pj.p;
                }
            tasks.push_back(std::move(pt));
        }
    }

    std::vector<std::string> out_lines(tasks.size());
    std::atomic<int> next_t{0};
    int n_workers = std::min(int(tasks.size()), 8);

    auto arc_worker = [&]() {
        std::vector<uint32_t> sbuf(MAX_SUBSLAB_15, 0);
        while (true) {
            int ti = next_t.fetch_add(1);
            if (ti >= int(tasks.size())) break;
            const auto& pt = tasks[ti];
            const auto& pj = pjobs[pt.job_id];
            int64_t p = pj.p;
            int a_ord = pt.a_ord;
            std::vector<std::vector<SlabPoly2D>> powers(a_ord + 1, std::vector<SlabPoly2D>(a_ord + 1));
            std::ostringstream oss;
            oss << "POLY " << p << " " << pt.lbl;
            for (int s = 1; s <= a_ord; ++s) {
                powers[1][s].resize(28);
                for (int c = 0; c < 426; ++c)
                    if (pt.y[s][c]) powers[1][s][B6_b2d[c]].push_back(make_term30(B6_ps30[c], uint32_t(pt.y[s][c])));
                std::array<int64_t, 426> tot{};
                for (int r = 0; r < 426; ++r) {
                    int64_t sv = 0;
                    for (int c = 0; c < 426; ++c) if (pt.y[s][c]) sv += pj.H0[r][c] * pt.y[s][c];
                    tot[r] = (2 * (sv % p)) % p;
                }
                for (int d = 2; d <= s; ++d) {
                    int tot_deg = 6 * d;
                    int max_s5_2 = 6 * (d - 1);
                    bool need_store = (d < a_ord && s < a_ord);
                    if (need_store) powers[d][s].resize(bucket2d(tot_deg, tot_deg) + 1);
                    for (int s5_tot = 0; s5_tot <= tot_deg; ++s5_tot) {
                        int min_s5_1 = std::max(0, s5_tot - max_s5_2);
                        int max_s5_1 = std::min(6, s5_tot);
                        for (int s4_tot = 0; s4_tot <= s5_tot; ++s4_tot) {
                            bool any_added = false;
                            for (int j = 1; j <= s - d + 1; ++j) {
                                const auto& p1_all = powers[1][j];
                                const auto& p2_all = powers[d - 1][s - j];
                                for (int s5_1 = min_s5_1; s5_1 <= max_s5_1; ++s5_1) {
                                    int s5_2 = s5_tot - s5_1;
                                    int min_s4_1 = std::max(0, s4_tot - s5_2);
                                    int max_s4_1 = std::min(s5_1, s4_tot);
                                    int b1_base = (s5_1 * (s5_1 + 1)) >> 1;
                                    int b2_base = (s5_2 * (s5_2 + 1)) >> 1;
                                    for (int s4_1 = min_s4_1; s4_1 <= max_s4_1; ++s4_1) {
                                        const auto& p1 = p1_all[b1_base + s4_1];
                                        if (p1.empty()) continue;
                                        const auto& p2 = p2_all[b2_base + (s4_tot - s4_1)];
                                        if (p2.empty()) continue;
                                        any_added = true;
                                        for (const Term64 t1 : p1) {
                                            const uint64_t ps1 = t1 & PS30_MASK;
                                            const uint32_t v1 = uint32_t(t1 >> 32);
                                            for (const Term64 t2 : p2) {
                                                uint32_t lidx = COMB.ps3_to_lidx(ps1 + t2);
                                                sbuf[lidx] += v1 * uint32_t(t2 >> 32);
                                            }
                                        }
                                    }
                                }
                            }
                            if (!any_added) continue;
                            uint32_t slab_len = COMB.T3[s4_tot + 1];
                            uint64_t s45_hi = (uint64_t(s4_tot) << 30) | (uint64_t(s5_tot) << 40);
                            int bi = bucket2d(s5_tot, s4_tot);
                            for (uint32_t lidx = 0; lidx < slab_len; ++lidx) {
                                uint32_t raw = sbuf[lidx];
                                if (!raw) continue;
                                sbuf[lidx] = 0;
                                uint32_t vm = pj.zm6.fast_mod(raw);
                                if (vm) {
                                    uint32_t ps30 = COMB.lidx_to_ps3[lidx];
                                    if (need_store) powers[d][s][bi].push_back(make_term30(ps30, vm));
                                    pj.zm6.contract_ps(uint64_t(ps30) | s45_hi, tot_deg, vm, d, tot);
                                }
                            }
                        }
                    }
                    for (int k = 0; k < 426; ++k) tot[k] %= p;
                }
                int viol = 0;
                for (int r = 0; r < 426; ++r) if (tot[r] % p != 0) ++viol;
                oss << " " << viol;
            }
            out_lines[pt.out_idx] = oss.str();
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < n_workers; ++t) pool.emplace_back(arc_worker);
    for (auto& th : pool) th.join();
    for (const auto& ln : out_lines) fout << ln << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    std::string cmd(argv[1]);
    if (cmd == "KURANISHI_ORD15") return run_kuranishi_ord15(argv[2], argv[3]);
    if (cmd == "VERIFY_6D_POLY") return run_verify_6d_poly(argv[2], argv[3]);
    return 1;
}
"""

B6 = [m for m in product(range(5), repeat=6) if sum(m) == 6]
B6_IDX = {m: i for i, m in enumerate(B6)}


def compile_cpp_helper() -> Path:
    BUILD_CACHE.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256(WAVE3E_CPP_SRC.encode("utf-8")).hexdigest()[:12]
    src_path = BUILD_CACHE / f"wave3e_helper_{h}.cpp"
    bin_path = BUILD_CACHE / f"wave3e_helper_{h}"
    if not bin_path.exists():
        src_path.write_text(WAVE3E_CPP_SRC, encoding="utf-8")
        subprocess.run(
            ["c++", "-std=c++20", "-O3", "-pthread", str(src_path), "-o", str(bin_path)],
            check=True,
        )
    return bin_path


def parse_embedded_gb():
    pat = re.compile(r"([-+])([CT])_\{([0-5]{6})\}\^\{([0-5]{2,3})\}")
    return [
        (1 if s == "+" else -1, kind, tuple(map(int, perm)), tuple(map(int, shift)))
        for s, kind, perm, shift in pat.findall("+" + LONG_GB_FORMULA)
    ]


def perm_sign(p_seq) -> int:
    inv = sum(1 for i in range(len(p_seq)) for j in range(i + 1, len(p_seq)) if p_seq[i] > p_seq[j])
    return -1 if (inv & 1) else 1


def z_add_tup(x, y):
    return tuple(a + b for a, b in zip(x, y))


def z_monom(coeff, r_exp, u_exp):
    if coeff == 0:
        return (0,) * 12
    coeff *= (2 ** (r_exp // 3)) * ((-1) ** ((u_exp // 6) % 2))
    re_mod, ue_mod = r_exp % 3, u_exp % 6
    v = [0] * 12
    base = 4 * re_mod
    if ue_mod < 4:
        v[base + ue_mod] += coeff
    else:
        v[base + ue_mod - 2] += coeff
        v[base + ue_mod - 4] -= coeff
    return tuple(v)


def closed_form_PGb_z(terms):
    acc = defaultdict(lambda: (0,) * 12)
    for sign, kind, pi, h in terms:
        if kind == "C":
            s = sign * perm_sign(pi)
            for powers in product(range(5), repeat=3):
                exp = [0] * 6
                for j, l in enumerate(powers):
                    exp[pi[2 * j]] = 4 - l
                    exp[pi[2 * j + 1]] = l
                u_pow = sum((2 * hj + 1) * (l + 1) for hj, l in zip(h, powers))
                acc[tuple(exp)] = z_add_tup(acc[tuple(exp)], z_monom(s, 0, u_pow))
        else:
            for t0, t1, q0, q1 in product(range(2), repeat=4):
                exp = [0] * 6
                ph = 3 + 2 * sum(h)
                for j, (t, q) in enumerate(((t0, q0), (t1, q1))):
                    e_loc = [3 - 2 * t, t + 3 * (1 - q), t + 3 * q]
                    ph += 2 * e_loc[2] * h[j]
                    for i_loc, deg_val in enumerate(e_loc):
                        exp[pi[3 * j + i_loc]] += deg_val
                acc[tuple(exp)] = z_add_tup(
                    acc[tuple(exp)], z_monom(3 * sign * ((-1) ** (q0 + q1)), 2 + t0 + t1, ph)
                )
    return {e: v for e, v in acc.items() if any(v)}


def zeta12_mod_p(p: int) -> int:
    for u in range(2, p):
        if (u**4 - u**2 + 1) % p == 0:
            return u
    raise ValueError(f"No primitive 12th root mod {p}")


def rref_mod_p(A: np.ndarray, p: int):
    M = (A.astype(np.int64, copy=True)) % p
    nrows, ncols = M.shape
    pivots = []
    r = 0
    steps_since_mod = 0
    for c in range(ncols):
        if r >= nrows:
            break
        M[:, c] %= p
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, p)
        M[r, c:] = ((M[r, c:] % p) * inv) % p
        others = np.nonzero(M[:, c])[0]
        others = others[others != r]
        if others.size:
            factors = M[others, c : c + 1]
            M[others, c:] -= factors * M[r : r + 1, c:]
            steps_since_mod += 1
            if steps_since_mod >= 64:
                M[:, c:] %= p
                steps_since_mod = 0
        pivots.append(c)
        r += 1
    M %= p
    return M, pivots


def echelon_pivots_mod_p(A: np.ndarray, p: int):
    M = (A.astype(np.int64, copy=True)) % p
    nrows, ncols = M.shape
    pivots = []
    r = 0
    steps_since_mod = 0
    for c in range(ncols):
        if r >= nrows:
            break
        M[r:, c] %= p
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        if r + 1 < nrows:
            others = r + 1 + np.nonzero(M[r + 1 :, c])[0]
            if others.size:
                inv = pow(int(M[r, c]), -1, p)
                row_r = ((M[r : r + 1, c:] % p) * inv) % p
                M[others, c:] -= M[others, c : c + 1] * row_r
                steps_since_mod += 1
                if steps_since_mod >= 64:
                    M[r + 1 :, c:] %= p
                    steps_since_mod = 0
        pivots.append(c)
        r += 1
    return pivots


def nullspace_mod_p(A: np.ndarray, p: int):
    M, piv = rref_mod_p(A, p)
    piv_set = set(piv)
    ncols = A.shape[1]
    free = [c for c in range(ncols) if c not in piv_set]
    basis = np.zeros((len(free), ncols), dtype=np.int64)
    for idx, fc in enumerate(free):
        basis[idx, fc] = 1
        for r_i, pc in enumerate(piv):
            if M[r_i, fc]:
                basis[idx, pc] = (p - M[r_i, fc]) % p
    return basis, piv, free


def gen_mons(nvars: int, deg: int):
    out = []
    cur = [0] * nvars

    def rec(idx: int, rem: int):
        if idx == nvars - 1:
            cur[idx] = rem
            out.append(tuple(cur))
            return
        for v in range(rem + 1):
            cur[idx] = v
            rec(idx + 1, rem - v)

    rec(0, deg)
    return out


def build_h0_and_kernel(PG_z, p: int, exp_u: int = 1):
    ub = zeta12_mod_p(p)
    u = pow(ub, exp_u, p)
    z = {
        tuple(4 - x for x in e): val
        for e, zc in PG_z.items()
        if (val := (zc[0] + zc[1] * u + zc[2] * u * u + zc[3] * (u**3)) % p)
    }
    H0 = np.zeros((426, 426), dtype=np.int64)
    for ia, ma in enumerate(B6):
        for ib in range(ia, 426):
            v = z.get(tuple(ma[j] + B6[ib][j] for j in range(6)), 0)
            if v:
                H0[ia, ib] = H0[ib, ia] = v
    Kb, piv_cols, free_cols = nullspace_mod_p(H0, p)
    return u, z, H0, Kb, piv_cols, free_cols


# ==============================================================================
# Step 1: Symbolic Verification in Characteristic 0 (SymPy)
# ==============================================================================
def verify_symbolic_identities() -> dict:
    # 1. Exact 3x3 Dickson-Schur inverse-Gram norm on {x_0, x_1, x_5} coupled to kappa(s, sigma) on {x_2, x_3, x_4}:
    s, sig, tau, t6, t8, t9 = sp.symbols("s sig tau t6 t8 t9")
    G23 = (1 - s**2 + ((1 + s**2) / s**2) * sig**3) / 2
    G24 = -sp.I * (1 - s**2) / (2 * s)
    G234 = sp.Matrix([[1, G23, G24], [G23, 1, G24], [G24, G24, 1]])
    vL = sp.Matrix([1, 1, -sp.I / s])
    u_sol = sp.Matrix([1 / (1 + sig**3), 1 / (1 + sig**3), -sp.I / s - 2 * G24 / (1 + sig**3)])
    assert sp.simplify(G234 * u_sol - vL) == sp.zeros(3, 1)
    kappa_sym = sp.simplify((vL.T * u_sol)[0, 0])
    assert sp.simplify(kappa_sym - (1 - sig**3 / s**2) / (1 + sig**3)) == 0

    # Dickson polynomial identity v_1^6 + v_2^6 under v_1 - v_2 = x_1, v_1 * v_2 = tau * x_0 * x_5:
    v1, v2, x0, x1, x5 = sp.symbols("v1 v2 x0 x1 x5")
    dickson_6 = sp.expand((v1 - v2) ** 6 + 6 * (v1 * v2) * (v1 - v2) ** 4 + 9 * (v1 * v2) ** 2 * (v1 - v2) ** 2 + 2 * (v1 * v2) ** 3)
    assert sp.expand(dickson_6 - (v1**6 + v2**6)) == 0
    dickson_3 = sp.expand((v1 - v2) ** 3 + 3 * (v1 * v2) * (v1 - v2))
    assert sp.expand(dickson_3 - (v1**3 - v2**3)) == 0

    # Exact 3x3 Schur-complement / inverse-Gram coupling laws for (C01, C15, C05, C0L, C1L, C5L):
    D_s = sp.Symbol("D_s")  # D_s^2 = 1 - tau^6 * (1 - t6^2)
    D2_sub = 1 - tau**6 * (1 - t6**2)
    mu_s = (D_s + tau**3 * t6) / (1 - tau**6)
    # Verify reciprocal identity mu_s * (D_s - tau^3 * t6) == 1:
    assert sp.expand(sp.expand((D_s + tau**3 * t6) * (D_s - tau**3 * t6)).subs(D_s**2, D2_sub) - (1 - tau**6)) == 0

    C01, C15, C1L = t9, t8, -t6
    C05 = tau**3 * (1 - t6**2) + 2 * t8 * t9 + t6 * D_s
    C0L = mu_s * (t8 + tau**3 * t9)
    C5L = mu_s * (t9 + tau**3 * t8)

    rel1 = sp.simplify(C01 * (C0L - tau**3 * C5L) - C15 * (C5L - tau**3 * C0L))
    assert rel1 == 0
    rel2_num = sp.expand(sp.together((C05 - tau**3 - 2 * C01 * C15) * C0L + (C15 + tau**3 * C01) * C1L).as_numer_denom()[0])
    assert sp.expand(rel2_num.subs(D_s**2, D2_sub)) == 0
    rel3_num = sp.expand(
        sp.together((C01**2 - C15**2) + (C0L**2 - C5L**2) - 2 * C1L * (C01 * C0L - C15 * C5L)).as_numer_denom()[0]
    )
    assert sp.rem(rel3_num, D_s**2 - D2_sub, D_s) == 0

    # 2. Universal 8x8 reduced 2x4 Eagon-Northcott Shamash MF (Q_8^{EN}, R_8^{EN}) over Z[a_0..a_3, b_0..b_3, h]:
    a0, a1, a2, a3, b0, b1, b2, b3, h = sp.symbols("a0 a1 a2 a3 b0 b1 b2 b3 h")
    F_en = sp.expand((a0 * b1 - a1 * b0) + h * (a2 * b3 - a3 * b2))
    Q8_en = sp.Matrix([
        [b0, 0, b1, 0, -b3, -a3, -b3, 0],
        [0, b0, 0, b1, b2, a2, b2, 0],
        [-b2 * h, -b3 * h, 0, 0, 0, -a1, -b1, 0],
        [0, 0, -b2 * h, -b3 * h, 0, a0, b0, 0],
        [-a0, 0, -a1, 0, 0, 0, -a3, -b3],
        [0, -a0, 0, -a1, 0, 0, a2, b2],
        [a2 * h, a3 * h, 0, 0, -a1, 0, -a1, -b1],
        [0, 0, a2 * h, a3 * h, a0, 0, a0, b0],
    ])
    R8_en = sp.Matrix([
        [-a1, 0, a3, 0, -b1, 0, b3, 0],
        [0, -a1, -a2, 0, 0, -b1, -b2, 0],
        [a0, 0, 0, a3, b0, 0, 0, b3],
        [0, a0, 0, -a2, 0, b0, 0, -b2],
        [-a2 * h, -a3 * h, a0, a1, -b2 * h, -b3 * h, b0, b1],
        [b2 * h, b3 * h, b0, b1, 0, 0, 0, 0],
        [0, 0, -a0, -a1, b2 * h, b3 * h, 0, 0],
        [0, 0, 0, 0, -a2 * h, -a3 * h, -a0, -a1],
    ])
    assert sp.expand(Q8_en * R8_en - F_en * sp.eye(8)) == sp.zeros(8, 8)
    assert sp.expand(R8_en * Q8_en - F_en * sp.eye(8)) == sp.zeros(8, 8)
    assert Q8_en.subs({v: 0 for v in (a0, a1, a2, a3, b0, b1, b2, b3, h)}) == sp.zeros(8, 8)

    # Verify universal constant {0, +-1} 8x8 homotopies for (a0, a1, b0, b1) subset K_{D_8^{EN}}:
    en_const_homs = [
        (a0, [(0, 2, 1), (1, 3, 1), (2, 6, -1), (6, 7, -1)], [(0, 4, -1), (1, 5, -1), (4, 7, 1), (5, 3, 1)]),
        (a1, [(0, 0, -1), (1, 1, -1), (3, 6, -1), (7, 7, -1)], [(2, 4, -1), (3, 5, -1), (4, 6, -1), (5, 2, -1)]),
        (b0, [(2, 5, 1), (4, 2, 1), (5, 3, 1), (6, 4, 1), (6, 6, 1)], [(0, 0, 1), (1, 1, 1), (4, 3, -1), (6, 3, 1), (7, 7, 1)]),
        (b1, [(3, 5, 1), (4, 0, -1), (5, 1, -1), (7, 4, 1), (7, 6, 1)], [(2, 0, 1), (3, 1, 1), (4, 2, 1), (6, 2, -1), (7, 6, -1)]),
    ]
    for tgt_v, nz0, nz1 in en_const_homs:
        H0_m, H1_m = sp.zeros(8, 8), sp.zeros(8, 8)
        for r, c, v in nz0:
            H0_m[r, c] = v
        for r, c, v in nz1:
            H1_m[r, c] = v
        assert sp.expand(Q8_en * H1_m + H0_m * R8_en - tgt_v * sp.eye(8)) == sp.zeros(8, 8)
        assert sp.expand(R8_en * H0_m + H1_m * Q8_en - tgt_v * sp.eye(8)) == sp.zeros(8, 8)

    # 3. Universal 8x8 4-component 3-generator-coupled chain-linkage MF (Q_8^{chain}, R_8^{chain}) over Z:
    u1, q1, q2, u2, r1, r2, u3, g3 = sp.symbols("u1 q1 q2 u2 r1 r2 u3 g3")
    F_ch = sp.expand(u1 * q1 * q2 + u2 * r1 * r2 + u3 * g3)
    d1_ch = sp.Matrix([[u1 * r2, u1 * q2, u2 * r2, u1 * g3, r2 * u3, u3 * g3]])
    d2_ch = sp.Matrix([
        [q2, g3, 0, u2, u3, 0, 0, 0],
        [-r2, 0, g3, 0, 0, 0, 0, 0],
        [0, 0, 0, -u1, 0, u3, 0, 0],
        [0, -r2, -q2, 0, 0, 0, u3, 0],
        [0, 0, 0, 0, -u1, -u2, 0, g3],
        [0, 0, 0, 0, 0, 0, -u1, -r2],
    ])
    d3_ch = sp.Matrix([
        [g3, 0, 0],
        [-q2, 0, u3],
        [r2, 0, 0],
        [0, u3, 0],
        [0, -u2, -g3],
        [0, u1, 0],
        [0, 0, r2],
        [0, 0, -u1],
    ])
    assert sp.expand(d1_ch * d2_ch) == sp.zeros(1, 8)
    assert sp.expand(d2_ch * d3_ch) == sp.zeros(6, 3)

    Q8_ch = sp.Matrix([
        [q2, g3, 0, u2, u3, 0, 0, 0],
        [-r2, 0, g3, 0, 0, 0, q1 * u1, q1 * r2],
        [0, 0, 0, -u1, 0, u3, r1 * u1, r1 * r2],
        [0, -r2, -q2, 0, 0, 0, u3, 0],
        [0, 0, 0, 0, -u1, -u2, 0, g3],
        [u3, -q1 * u1, r1 * u2, 0, 0, 0, 0, -q1 * u3],
        [0, 0, 0, g3, -r1 * r2, q1 * q2, -g3 * r1, 0],
        [0, 0, 0, -u2, -u3, 0, r1 * u2, -q1 * q2],
    ])
    R8_ch = sp.Matrix([
        [q1 * u1, -r1 * u2, q1 * u2, 0, q1 * u3, g3, 0, 0],
        [u3, 0, 0, -r1 * u2, 0, -q2, 0, u3],
        [0, u3, 0, -q1 * u1, 0, r2, 0, 0],
        [r1 * r2, q2 * r1, -q1 * q2, g3 * r1, 0, 0, u3, 0],
        [0, 0, 0, 0, -q1 * q2, 0, -u2, -g3],
        [0, 0, g3, 0, -r1 * r2, 0, u1, 0],
        [r2, q2, 0, g3, 0, 0, 0, r2],
        [0, 0, u2, 0, u3, 0, 0, -u1],
    ])
    assert sp.expand(Q8_ch * R8_ch - F_ch * sp.eye(8)) == sp.zeros(8, 8)
    assert sp.expand(R8_ch * Q8_ch - F_ch * sp.eye(8)) == sp.zeros(8, 8)

    # Verify universal Z-homotopies for (u2*r1, u2*r2, r1*r2) subset K_{D_8^{chain}}:
    ch_homs = [
        (u2 * r1, [(1, 0, -1), (1, 7, q1), (2, 7, r1), (3, 1, -1), (6, 4, -r1)], [(2, 5, 1), (3, 0, r1), (5, 4, -r1), (6, 0, 1), (6, 7, 1)]),
        (u2 * r2, [(0, 6, u2), (2, 7, r2), (5, 2, u2), (6, 4, -r2)], [(0, 1, -u2), (1, 3, -u2), (3, 7, -r2), (5, 4, -r2)]),
        (r1 * r2, [(0, 3, 1), (4, 5, -1), (5, 2, r1), (7, 3, -1), (7, 6, r1)], [(0, 1, -r1), (0, 2, q1), (1, 3, -r1), (4, 6, -1), (7, 2, 1)]),
    ]
    for tgt_v, nz0, nz1 in ch_homs:
        H0_m, H1_m = sp.zeros(8, 8), sp.zeros(8, 8)
        for r, c, v in nz0:
            H0_m[r, c] = v
        for r, c, v in nz1:
            H1_m[r, c] = v
        assert sp.expand(Q8_ch * H1_m + H0_m * R8_ch - tgt_v * sp.eye(8)) == sp.zeros(8, 8)
        assert sp.expand(R8_ch * H0_m + H1_m * Q8_ch - tgt_v * sp.eye(8)) == sp.zeros(8, 8)

    # 4. Universal 6x6 skew-Pfaffian embedding of reduced 7x7 Northcott 3-coupled linkage (h_4 = 1) over Z
    #    and closed-form Q-rational Jacobian-coupled identity (-74480 / 2187) m in (K_univ + Jac(F_{5/3}))_6:
    z0, z1, z2, z3, z4, z5 = sp.symbols("z0:6")
    m_sym = z0 * z1 * z2 * z3 * z4 * z5
    Ay_s, By_s, al_s = z1**2, z2**2, sp.Rational(25, 9) * z5**2
    df1_s = z1**5 - sp.Rational(5, 3) * (m_sym / z1)
    df5_s = z5**5 - sp.Rational(5, 3) * (m_sym / z5)
    jac_coupled = sp.expand((Ay_s * (Ay_s**2 - By_s * al_s) - al_s * (al_s**2 - Ay_s * By_s)) - (z1 * df1_s - sp.Rational(15625, 729) * z5 * df5_s))
    assert jac_coupled == sp.Rational(-74480, 2187) * m_sym

    return {
        "kappa_s_sigma": "(1 - sig**3/s**2)/(1 + sig**3)",
        "dickson_schur_6d_identities_verified_over_Q": True,
        "universal_8x8_eagon_northcott_MF_and_const_homotopies_over_Z": True,
        "universal_8x8_4comp_3coupled_chain_MF_and_homotopies_over_Z": True,
        "jacobian_coupled_m_coeff": "-74480/2187",
    }


# ==============================================================================
# Step 2: Target A.1 (gamma_05 & Gamma_27 Grading, Order-15 K_9^{(05)}, Order-13 {c_10 = 0} Breakdown)
# ==============================================================================
def verify_target_a1_orbifold_and_order15(bin_path: Path, PG_z) -> dict:
    # 1. Exact gamma_05 and Gamma_27 = mu_3^3 character decompositions of B_6, P(G_b), and H^4_prim(X_0):
    b6_by_05 = Counter((m[0] - m[5]) % 3 for m in B6)
    assert dict(b6_by_05) == {0: 162, 1: 132, 2: 132}

    pg_by_05 = Counter((e[0] - e[5]) % 3 for e in PG_z)
    assert dict(pg_by_05) == {0: 109, 1: 129, 2: 129}

    hodge_05 = {}
    for k, hlbl in [(0, "h40"), (1, "h31"), (2, "h22_prim"), (3, "h13"), (4, "h04")]:
        c_k = Counter((a[0] - a[5]) % 3 for a in product(range(5), repeat=6) if sum(a) == 6 * k)
        hodge_05[hlbl] = {ch: c_k[ch] for ch in (0, 1, 2)}
    assert hodge_05["h40"] == {0: 1, 1: 0, 2: 0}
    assert hodge_05["h04"] == {0: 1, 1: 0, 2: 0}
    assert hodge_05["h22_prim"] == {0: 611, 1: 570, 2: 570}

    # Gamma_27 = {(om^{a0} x0, om^{a1} x1, x2, x3, x4, om^{a5} x5)} residue weights ((e0+1)%3, (e1+1)%3, (e5+1)%3):
    pg_g27 = Counter(((e[0] + 1) % 3, (e[1] + 1) % 3, (e[5] + 1) % 3) for e in PG_z)
    assert len(pg_g27) == 15
    assert (1, 1, 1) not in pg_g27 and (2, 2, 2) not in pg_g27  # Zero projection onto H^{4,0} and H^{0,4}!

    # 2. Build dual-prime (p = 397, 433) order-15 Kuranishi batch:
    chunks = ["2\n"]
    for m in B6:
        chunks.append(" ".join(map(str, m)) + "\n")

    char_blocks_by_p = {}
    for p in (397, 433):
        u, z, H0, Kb, piv_cols, free_cols = build_h0_and_kernel(PG_z, p, 1)
        assert len(free_cols) == 11
        assert [int(np.count_nonzero(Kb[r])) for r in range(11)] == [1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]

        idx_by_05 = {ch: [i for i, m in enumerate(B6) if (m[0] - m[5]) % 3 == ch] for ch in (0, 1, 2)}
        block_ranks = [
            [len(echelon_pivots_mod_p(H0[np.ix_(idx_by_05[r], idx_by_05[c])], p)) for c in (0, 1, 2)]
            for r in (0, 1, 2)
        ]
        assert block_ranks == [[147, 132, 132], [132, 127, 129], [132, 129, 127]]
        rk_col0 = len(echelon_pivots_mod_p(H0[:, idx_by_05[0]], p))
        assert rk_col0 == 153  # 162 - 153 = 9 = dim K_9^{(05)}!

        b6_g27 = [i for i, m in enumerate(B6) if m[0] % 3 == 0 and m[1] % 3 == 0 and m[5] % 3 == 0]
        assert len(b6_g27) == 52
        rk_g27 = len(echelon_pivots_mod_p(H0[:, b6_g27], p))
        assert rk_g27 == 45  # 52 - 45 = 7 = dim <K[0], K[1], K[2], K[6], K[7], K[8], K[9]>!

        k4_ch = dict(Counter((B6[c][0] - B6[c][5]) % 3 for c in np.nonzero(Kb[4])[0]))
        k10_ch = dict(Counter((B6[c][0] - B6[c][5]) % 3 for c in np.nonzero(Kb[10])[0]))
        assert k4_ch == {0: 25, 1: 9, 2: 9}
        assert k10_ch == {0: 116, 1: 84, 2: 89}
        char_blocks_by_p[p] = {"H0_05_block_ranks": block_ranks, "rank_H0_on_B6_05": rk_col0, "rank_H0_on_B6_Gamma27": rk_g27}

        H_piv = H0[np.ix_(piv_cols, piv_cols)]
        chunks.append(f"{p} 15\n{len(z)}\n")
        for al, cv in z.items():
            chunks.append(" ".join(map(str, al)) + f" {cv}\n")
        for r in range(11):
            chunks.append(" ".join(map(str, Kb[r].tolist())) + "\n")
        chunks.append(" ".join(map(str, piv_cols)) + "\n")
        for r in range(415):
            chunks.append(" ".join(map(str, H_piv[r].tolist())) + "\n")

        v_k9 = (3 * Kb[0] + 5 * Kb[1] + 7 * Kb[2] + 11 * Kb[3] + 13 * Kb[5] + 17 * Kb[6] + 19 * Kb[7] + 23 * Kb[8] + 29 * Kb[9]) % p
        v_g27 = (3 * Kb[0] + 5 * Kb[1] + 7 * Kb[2] + 17 * Kb[6] + 19 * Kb[7] + 23 * Kb[8] + 29 * Kb[9]) % p
        v_47 = (2 * Kb[4] + 3 * Kb[7]) % p
        v_bad05 = np.zeros(426, dtype=np.int64)
        for k_i, idx_b in enumerate(idx_by_05[0]):
            v_bad05[idx_b] = ((k_i + 1) * 37 + 11) % p

        qs = [
            ("9D_K9_orbifold", 15, v_k9),
            ("7D_Gamma27_orbifold", 15, v_g27),
            ("Pair_K4_K7_c10_0", 14, v_47),
            ("PlantedFault_A1_Rand_B6_05", 3, v_bad05),
        ]
        chunks.append(f"{len(qs)}\n")
        for lbl, qord, vec in qs:
            chunks.append(f"{lbl} {qord}\n" + " ".join(map(str, vec.tolist())) + "\n")

    in_f = BUILD_CACHE / "w3e_kuranishi_ord15_in.txt"
    out_f = BUILD_CACHE / "w3e_kuranishi_ord15_out.txt"
    in_f.write_text("".join(chunks), encoding="utf-8")
    subprocess.run([str(bin_path), "KURANISHI_ORD15", str(in_f), str(out_f)], check=True)

    parsed = {397: {}, 433: {}}
    for ln in out_f.read_text(encoding="utf-8").strip().splitlines():
        parts = [x.strip() for x in ln.split("|")]
        _, p_s, qlbl, _ = parts[0].split()
        p = int(p_s)
        s_map, max_supp, all_05 = {}, 0, False
        for sp_part in parts[1:]:
            if sp_part.startswith("s="):
                sk, sv = sp_part.split(":")
                s_map[int(sk.split("=")[1])] = [int(x) for x in sv.split(",")]
            elif sp_part.startswith("META:"):
                ms = sp_part.split("META:")[1].split(",")
                max_supp, all_05 = int(ms[0]), bool(int(ms[1]))
        parsed[p][qlbl] = {"phi": s_map, "max_supp": max_supp, "all_in_B6_05": all_05}

    out_by_p = {}
    for p in (397, 433):
        d = parsed[p]
        # 9-D K_9^{(05)} vanishes identically through order 15 with y_1..y_14 in B_6^{(05)} (supp <= 153):
        k9 = d["9D_K9_orbifold"]
        assert k9["all_in_B6_05"] is True and k9["max_supp"] == 153
        for s_ord in range(2, 16):
            assert k9["phi"][s_ord] == [0] * 11

        # 7-D Gamma_27 cubic orbifold vanishes identically through order 15 with max support 45:
        g27 = d["7D_Gamma27_orbifold"]
        assert g27["all_in_B6_05"] is True and g27["max_supp"] == 45
        for s_ord in range(2, 16):
            assert g27["phi"][s_ord] == [0] * 11

        # Unrestricted {c_10 = 0} (2*K[4] + 3*K[7]) holds (Phi_s)_{0..9} == 0 ONLY for s <= 12 and BREAKS at s = 13!
        p47 = d["Pair_K4_K7_c10_0"]["phi"]
        for s_ord in range(2, 10):
            assert p47[s_ord] == [0] * 11
        for s_ord in (10, 11, 12):
            assert p47[s_ord][:10] == [0] * 10 and p47[s_ord][10] != 0
        nz_idx_13 = [i for i, v in enumerate(p47[13]) if v != 0]
        assert nz_idx_13 == [3, 4, 7, 8, 10]
        assert all(v != 0 for v in p47[14])  # All 11 Kuranishi entries nonzero at s = 14!

        # PlantedFault_A1: random y_1 in B_6^{(05)} fails immediately at s = 2 and escapes B_6^{(05)}:
        bad05 = d["PlantedFault_A1_Rand_B6_05"]
        assert bad05["all_in_B6_05"] is False and all(v != 0 for v in bad05["phi"][2])

        out_by_p[p] = {
            **char_blocks_by_p[p],
            "K9_orbifold_Phi2_to_Phi15_all_zero": True,
            "K9_orbifold_max_y_support": k9["max_supp"],
            "Gamma27_7D_Phi2_to_Phi15_all_zero": True,
            "Gamma27_7D_max_y_support": g27["max_supp"],
            "c10_eq_0_Pair_K4_K7_Phi10_to_12_comp10": [p47[10][10], p47[11][10], p47[12][10]],
            "c10_eq_0_Pair_K4_K7_order13_breakdown_vec": p47[13],
            "c10_eq_0_Pair_K4_K7_order14_all_11_nonzero": True,
            "PlantedFault_A1_Rand_B6_05_fails_at_s2": True,
        }

    return {
        "gamma05_B6_dims": dict(b6_by_05),
        "gamma05_PGb_dims": dict(pg_by_05),
        "gamma05_hodge_numbers": hodge_05,
        "Gamma27_active_PGb_blocks": len(pg_g27),
        "primes_397_433": out_by_p,
    }


# ==============================================================================
# Step 3: Target A.2 (All-Orders 6-D (s, sigma, tau, t_6, t_8, t_9) Resummation to Order 15)
# ==============================================================================
def verify_target_a2_6d_allorders(bin_path: Path, PG_z) -> dict:
    max_ord = 15
    jobs_chunks = ["2\n"]
    for m in B6:
        jobs_chunks.append(" ".join(map(str, m)) + "\n")

    for p in (397, 433):
        u, z, H0, _, _, _ = build_h0_and_kernel(PG_z, p, 1)
        iv = pow(u, 3, p)

        def smul(a, b):
            o = [0] * (max_ord + 1)
            for i, x in enumerate(a):
                if x:
                    for j in range(max_ord + 1 - i):
                        o[i + j] = (o[i + j] + x * b[j]) % p
            return o

        def sadd(a, b):
            return [(x + y) % p for x, y in zip(a, b)]

        def ssub(a, b):
            return [(x - y) % p for x, y in zip(a, b)]

        def sscale(c, a):
            return [(c * x) % p for x in a]

        def sinv(a):
            inv0 = pow(a[0], -1, p)
            o = [0] * (max_ord + 1)
            o[0] = inv0
            for k in range(1, max_ord + 1):
                o[k] = (-sum(a[j] * o[k - j] for j in range(1, k + 1)) * inv0) % p
            return o

        def sbinom(a, num, den):
            u_s = [0] + a[1:]
            alpha = (num * pow(den, -1, p)) % p
            res, term, coef = [1] + [0] * max_ord, [1] + [0] * max_ord, 1
            for k in range(1, max_ord + 1):
                term = smul(term, u_s)
                coef = (coef * (alpha - (k - 1)) * pow(k, -1, p)) % p
                res = sadd(res, sscale(coef, term))
            return res

        ONE = [1] + [0] * max_ord

        def build_6d_resummed(s_c, sig_c, tau_c, t6_c, t8_c, t9_c, mode="exact"):
            s_ser = [1, s_c % p] + [0] * (max_ord - 1)
            s2_ser = smul(s_ser, s_ser)
            inv_s = sinv(s_ser)
            inv_s2 = smul(inv_s, inv_s)
            one_ms2 = ssub(ONE, s2_ser)
            one_ps2 = sadd(ONE, s2_ser)
            b2_ser = sscale(-iv, smul(one_ms2, inv_s))

            sig = [0, sig_c % p] + [0] * (max_ord - 1)
            tau = [0, tau_c % p] + [0] * (max_ord - 1)
            t6 = [0, t6_c % p] + [0] * (max_ord - 1)
            t8 = [0, t8_c % p] + [0] * (max_ord - 1)
            t9 = [0, t9_c % p] + [0] * (max_ord - 1)

            sig2 = smul(sig, sig)
            sig3 = smul(sig2, sig)
            tau2 = smul(tau, tau)
            tau3 = smul(tau2, tau)
            tau6 = smul(tau3, tau3)
            f_sig = smul(sbinom(sadd(ONE, sig3), 1, 2), sbinom(ssub(ONE, smul(sig3, inv_s2)), -1, 2))

            yd = {k: np.zeros(426, dtype=np.int64) for k in range(1, max_ord + 1)}

            def add_m(mt, ser):
                idx = B6_IDX[mt]
                for k in range(1, max_ord + 1):
                    yd[k][idx] = (yd[k][idx] + ser[k]) % p

            add_m((0, 0, 1, 1, 4, 0), sscale(6, sig))
            add_m((0, 0, 2, 2, 2, 0), sscale(9, sig2))
            add_m((0, 0, 3, 3, 0, 0), sadd(one_ms2, smul(smul(one_ps2, inv_s2), sig3)))
            add_m((0, 0, 3, 0, 3, 0), b2_ser)
            add_m((0, 0, 0, 3, 3, 0), b2_ser)
            b2_3sig = sscale(3, smul(b2_ser, sig))
            add_m((0, 0, 4, 1, 1, 0), b2_3sig)
            add_m((0, 0, 1, 4, 1, 0), b2_3sig)

            L_terms = [
                ((0, 0, 3, 0, 0, 0), f_sig),
                ((0, 0, 0, 3, 0, 0), f_sig),
                ((0, 0, 0, 0, 3, 0), sscale(-iv, smul(inv_s, f_sig))),
                ((0, 0, 1, 1, 1, 0), sscale(-3 * iv, smul(sig, smul(inv_s, f_sig)))),
            ]

            if mode == "old_ord8":
                w_A0 = sbinom(ssub(ONE, tau6), 1, 2)
                m11 = ssub(ONE, smul(t6, t6))
                m15 = sadd(t8, smul(t6, t9))
                m10 = sadd(t9, smul(t6, t8))
                add_m((1, 4, 0, 0, 0, 1), sscale(6, tau))
                add_m((2, 2, 0, 0, 0, 2), sscale(9, tau2))
                add_m((3, 0, 0, 0, 0, 3), sscale(2, smul(w_A0, sadd(t6, sscale(2, smul(t8, t9))))))
                c_A1_A5 = ssub(t8, smul(tau6, m15))
                add_m((0, 3, 0, 0, 0, 3), sscale(2, c_A1_A5))
                add_m((1, 1, 0, 0, 0, 4), sscale(6, smul(c_A1_A5, tau)))
                add_m((3, 3, 0, 0, 0, 0), sscale(2, smul(w_A0, t9)))
                add_m((4, 1, 0, 0, 0, 1), sscale(6, smul(w_A0, smul(t9, tau))))
                c_A1_L = ssub(sscale(-1, t6), sscale(2, smul(tau6, smul(t8, t9))))
                c_A5_L = sadd(t9, smul(tau6, smul(t6, t8)))
                xi_terms = [
                    ((3, 0, 0, 0, 0, 0), smul(w_A0, t8)),
                    ((0, 3, 0, 0, 0, 0), c_A1_L),
                    ((1, 1, 0, 0, 0, 1), sscale(3, smul(c_A1_L, tau))),
                    ((0, 0, 0, 0, 0, 3), c_A5_L),
                ]
                for mx, sx in xi_terms:
                    for ml, sl in L_terms:
                        add_m(tuple(mx[j] + ml[j] for j in range(6)), sscale(2, smul(sx, sl)))
                add_m((3, 0, 0, 0, 0, 3), sscale(2, smul(tau3, m11)))
                for ml, sl in L_terms:
                    add_m(tuple((0, 0, 0, 0, 0, 3)[j] + ml[j] for j in range(6)), sscale(2, smul(smul(tau3, m15), sl)))
                    add_m(tuple((3, 0, 0, 0, 0, 0)[j] + ml[j] for j in range(6)), sscale(2, smul(smul(tau3, m10), sl)))
                return yd

            one_mt6_2 = ssub(ONE, smul(t6, t6))
            D_tau = sbinom(ssub(ONE, smul(tau6, one_mt6_2)), 1, 2)
            mu_tau = sinv(ssub(D_tau, smul(tau3, t6))) if mode == "exact" else ONE

            C01, C15, C1L = t9, t8, sscale(-1, t6)
            C05 = sadd(sadd(smul(tau3, one_mt6_2), sscale(2, smul(t8, t9))), smul(t6, D_tau))
            C0L = smul(mu_tau, sadd(t8, smul(tau3, t9)))
            C5L = smul(mu_tau, sadd(t9, smul(tau3, t8)))

            add_m((1, 4, 0, 0, 0, 1), sscale(6, tau))
            add_m((2, 2, 0, 0, 0, 2), sscale(9, tau2))
            add_m((3, 0, 0, 0, 0, 3), sscale(2, C05))
            add_m((0, 3, 0, 0, 0, 3), sscale(2, C15))
            add_m((1, 1, 0, 0, 0, 4), sscale(6, smul(C15, tau)))
            add_m((3, 3, 0, 0, 0, 0), sscale(2, C01))
            add_m((4, 1, 0, 0, 0, 1), sscale(6, smul(C01, tau)))

            xi_terms = [
                ((3, 0, 0, 0, 0, 0), C0L),
                ((0, 3, 0, 0, 0, 0), C1L),
                ((1, 1, 0, 0, 0, 1), sscale(3, smul(C1L, tau))),
                ((0, 0, 0, 0, 0, 3), C5L),
            ]
            for mx, sx in xi_terms:
                for ml, sl in L_terms:
                    add_m(tuple(mx[j] + ml[j] for j in range(6)), sscale(2, smul(sx, sl)))
            return yd

        arcs = [
            ("6D_AllOrders_Full_Join_Cube", 15, build_6d_resummed(-2, 3, 5, 7, 11, 13, "exact")),
            ("PlantedFault_A2_OldOrd8Trunc", 9, build_6d_resummed(-2, 3, 5, 7, 11, 13, "old_ord8")),
            ("PlantedFault_A3_OmitMuTau", 6, build_6d_resummed(-2, 3, 5, 7, 11, 13, "omit_mu")),
        ]
        jobs_chunks.append(f"{p} {max_ord}\n{len(z)}\n")
        for al, val in z.items():
            jobs_chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(426):
            jobs_chunks.append(" ".join(map(str, H0[r].tolist())) + "\n")
        jobs_chunks.append(f"{len(arcs)}\n")
        for lbl, a_ord, yd in arcs:
            jobs_chunks.append(f"{lbl} {a_ord}\n")
            for k in range(1, a_ord + 1):
                jobs_chunks.append(" ".join(map(str, yd[k].tolist())) + "\n")

    in_p = BUILD_CACHE / "w3e_poly6d_ord15_in.txt"
    out_p = BUILD_CACHE / "w3e_poly6d_ord15_out.txt"
    in_p.write_text("".join(jobs_chunks), encoding="utf-8")
    subprocess.run([str(bin_path), "VERIFY_6D_POLY", str(in_p), str(out_p)], check=True)

    res = {397: {}, 433: {}}
    for ln in out_p.read_text(encoding="utf-8").strip().splitlines():
        toks = ln.split()
        res[int(toks[1])][toks[2]] = [int(x) for x in toks[3:]]

    for p in (397, 433):
        assert res[p]["6D_AllOrders_Full_Join_Cube"] == [0] * 15
        assert res[p]["PlantedFault_A2_OldOrd8Trunc"][:8] == [0] * 8
        assert res[p]["PlantedFault_A2_OldOrd8Trunc"][8] == 54
        assert any(v > 0 for v in res[p]["PlantedFault_A3_OmitMuTau"])

    return res


# ==============================================================================
# Step 4: Target A.3 (K[2], K7_tilde Factorizations & 75 / 75 Surface-Cone MCM Realization)
# ==============================================================================
def verify_target_a3_k7_and_k9_mcm_realization(PG_z) -> dict:
    B_4 = {deg: [m for m in gen_mons(4, deg) if max(m) <= 4] for deg in range(8, 15)}
    b4_idx = {deg: {m: i for i, m in enumerate(B_4[deg])} for deg in range(8, 15)}
    pairings4 = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]

    out_by_p = {}
    for p in (397, 433):
        u, z, _, Kb, _, _ = build_h0_and_kernel(PG_z, p, 1)
        P0 = {tuple(4 - x for x in al): val for al, val in z.items()}
        P0_by_chi = defaultdict(list)
        for e in P0:
            P0_by_chi[tuple(x % 3 for x in e)].append(e)
        assert len(P0_by_chi) == 75

        roots_m1 = [pow(u, 2 * h + 1, p) for h in range(6)]
        iv = pow(u, 3, p)
        sq3 = (2 * u - iv) % p
        assert (sq3 * sq3) % p == 3 and ((sq3 + iv) * pow(2, -1, p)) % p == u

        inv2, inv3, inv6 = pow(2, -1, p), pow(3, -1, p), pow(6, -1, p)
        alpha_mod = (-inv2 + sq3 * iv * inv6) % p
        c0_mod = (sq3 * inv3 - iv) % p
        K7_tilde = (Kb[7] - alpha_mod * Kb[2] + c0_mod * Kb[0]) % p

        # Verify K[2] vanishes on V(x_2 - u x_4), V(x_2 - u^5 x_4), V(x_3 - u^5 x_4),
        # and K7_tilde vanishes on V(x_2 + i x_4), V(x_3 + i x_4), V(x_3 - u x_4) modulo Jac(F_0)_6:
        def vanishes_on_hyperplane(y_vec, va, vb, ratio):
            acc = defaultdict(int)
            for c_i in np.nonzero(y_vec)[0]:
                me = B6[int(c_i)]
                dab = me[va] + me[vb]
                if dab >= 5:
                    continue
                rem_e = tuple(me[k] for k in range(6) if k not in (va, vb))
                acc[(dab, rem_e)] = (acc[(dab, rem_e)] + int(y_vec[c_i]) * pow(ratio, me[va], p)) % p
            return all(v == 0 for v in acc.values())

        u5 = pow(u, 5, p)
        assert vanishes_on_hyperplane(Kb[2], 2, 4, u)
        assert vanishes_on_hyperplane(Kb[2], 2, 4, u5)
        assert vanishes_on_hyperplane(Kb[2], 3, 4, u5)
        assert vanishes_on_hyperplane(K7_tilde, 2, 4, (-iv) % p)
        assert vanishes_on_hyperplane(K7_tilde, 3, 4, (-iv) % p)
        assert vanishes_on_hyperplane(K7_tilde, 3, 4, u)

        def check_span_P0(cols):
            uniq_cols, seen = [], set()
            for col in cols:
                if not col:
                    continue
                first_e = min(col)
                inv0 = pow(col[first_e], -1, p)
                sig = tuple((e, (v * inv0) % p) for e, v in sorted(col.items()))
                if sig not in seen:
                    seen.add(sig)
                    uniq_cols.append(col)
            mons_set = set(P0.keys())
            for c in uniq_cols:
                mons_set.update(c.keys())
            all_m = sorted(mons_set)
            m_idx = {e: i for i, e in enumerate(all_m)}
            Mat = np.zeros((len(all_m), len(uniq_cols) + 1), dtype=np.int64)
            for ci, col in enumerate(uniq_cols):
                for e, v in col.items():
                    Mat[m_idx[e], ci] = v
            for e, v in P0.items():
                Mat[m_idx[e], len(uniq_cols)] = v
            piv = echelon_pivots_mod_p(Mat, p)
            matched = len(uniq_cols) not in piv
            return matched, len(piv) - (0 if matched else 1), len(uniq_cols)

        # Build 61-dimensional Fermat 4-fold line-residue basis L_basis in B_4[8]:
        lines108 = []
        for (a0, b0), (a1, b1) in pairings4:
            for r0 in roots_m1:
                for r1 in roots_m1:
                    perm = [a0, b0, a1, b1]
                    sgn = (p - 1) if sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j]) % 2 else 1
                    vec8 = np.zeros(len(B_4[8]), dtype=np.int64)
                    for l0 in range(5):
                        p0 = pow(r0, l0 + 1, p)
                        for l1 in range(5):
                            p1 = pow(r1, l1 + 1, p)
                            e4 = [0] * 4
                            e4[a0], e4[b0], e4[a1], e4[b1] = 4 - l0, l0, 4 - l1, l1
                            vec8[b4_idx[8][tuple(e4)]] = (sgn * p0 % p * p1) % p
                    lines108.append(vec8)
        L_mat = np.array(lines108, dtype=np.int64)
        _, piv_L = rref_mod_p(L_mat.T, p)
        assert len(piv_L) == 61
        L_basis = L_mat[piv_L, :]
        L_basis_nz = [[(B_4[8][i], int(row[i])) for i in np.nonzero(row)[0]] for row in L_basis]

        def sweep_cones_mcm(y_vec, include_cubic_cones=True):
            ynz = [(B6[int(c)], int(y_vec[c])) for c in np.nonzero(y_vec)[0]]
            all_cols = []
            tot_mcm = 0
            for la, lb in combinations(range(6), 2):
                rem4 = [x for x in range(6) if x not in (la, lb)]
                perm6 = rem4 + [la, lb]
                sgn_w = (p - 1) if sum(1 for i in range(6) for j in range(i + 1, 6) if perm6[i] > perm6[j]) % 2 else 1

                # 90 linear-hyperplane cones K_1(x_la - r x_lb, g) (x) M_surf:
                for r_ab in roots_m1:
                    P_by_d = defaultdict(lambda: defaultdict(int))
                    for me, cv in ynz:
                        dab = me[la] + me[lb]
                        if dab >= 5:
                            continue
                        e4 = (me[rem4[0]], me[rem4[1]], me[rem4[2]], me[rem4[3]])
                        P_by_d[dab][e4] = (P_by_d[dab][e4] + cv * pow(r_ab, me[la], p)) % p
                    obs_blocks = []
                    for dab, pd in P_by_d.items():
                        pd_c = {e: v for e, v in pd.items() if v}
                        if not pd_c:
                            continue
                        t_deg = 14 - dab
                        b_t = b4_idx[t_deg]
                        ob = np.zeros((61, len(B_4[t_deg])), dtype=np.int64)
                        for bi_r, lnz in enumerate(L_basis_nz):
                            for e8, v8 in lnz:
                                for ep, vp in pd_c.items():
                                    es = (e8[0] + ep[0], e8[1] + ep[1], e8[2] + ep[2], e8[3] + ep[3])
                                    if max(es) <= 4:
                                        ob[bi_r, b_t[es]] = (ob[bi_r, b_t[es]] + v8 * vp) % p
                        obs_blocks.append(ob)
                    unobs_8 = L_basis if not obs_blocks else (nullspace_mod_p(np.hstack(obs_blocks).T, p)[0] @ L_basis) % p
                    tot_mcm += unobs_8.shape[0]
                    p2_list = [pow(r_ab, l2 + 1, p) for l2 in range(5)]
                    for row8 in unobs_8:
                        nz8 = [(B_4[8][i], int(row8[i])) for i in np.nonzero(row8)[0]]
                        col6 = {}
                        for l2, p2 in enumerate(p2_list):
                            c_p2 = (sgn_w * p2) % p
                            for e4, v4 in nz8:
                                e6 = [0] * 6
                                e6[rem4[0]], e6[rem4[1]], e6[rem4[2]], e6[rem4[3]] = e4
                                e6[la], e6[lb] = 4 - l2, l2
                                col6[tuple(e6)] = (v4 * c_p2) % p
                        all_cols.append(col6)

                # 30 cubic-pair cones K_1(x_la^3 -+ i x_lb^3, x_la^3 +- i x_lb^3) (x) M_surf:
                if include_cubic_cones:
                    P_by_ab = defaultdict(lambda: defaultdict(int))
                    for me, cv in ynz:
                        if me[la] >= 3 or me[lb] >= 3:
                            continue
                        e4 = (me[rem4[0]], me[rem4[1]], me[rem4[2]], me[rem4[3]])
                        P_by_ab[(me[la], me[lb])][e4] = (P_by_ab[(me[la], me[lb])][e4] + cv) % p
                    obs_c = []
                    for (ela, elb), pd in P_by_ab.items():
                        pd_c = {e: v for e, v in pd.items() if v}
                        if not pd_c:
                            continue
                        t_deg = 14 - (ela + elb)
                        b_t = b4_idx[t_deg]
                        ob = np.zeros((61, len(B_4[t_deg])), dtype=np.int64)
                        for bi_r, lnz in enumerate(L_basis_nz):
                            for e8, v8 in lnz:
                                for ep, vp in pd_c.items():
                                    es = (e8[0] + ep[0], e8[1] + ep[1], e8[2] + ep[2], e8[3] + ep[3])
                                    if max(es) <= 4:
                                        ob[bi_r, b_t[es]] = (ob[bi_r, b_t[es]] + v8 * vp) % p
                        obs_c.append(ob)
                    unobs_c8 = L_basis if not obs_c else (nullspace_mod_p(np.hstack(obs_c).T, p)[0] @ L_basis) % p
                    tot_mcm += 2 * unobs_c8.shape[0]
                    for row8 in unobs_c8:
                        nz8 = [(B_4[8][i], int(row8[i])) for i in np.nonzero(row8)[0]]
                        col6 = {}
                        for e4, v4 in nz8:
                            e6 = [0] * 6
                            e6[rem4[0]], e6[rem4[1]], e6[rem4[2]], e6[rem4[3]] = e4
                            e6[la], e6[lb] = 2, 2
                            col6[tuple(e6)] = (sgn_w * v4) % p
                        all_cols.append(col6)
            return tot_mcm, all_cols

        rng = random.Random(20270102)
        k9_idx = (0, 1, 2, 3, 5, 6, 7, 8, 9)
        y_k9_gen = sum(rng.randint(2, 40) * Kb[i] for i in k9_idx) % p
        y_k237 = (5 * Kb[2] + 7 * Kb[3] + 11 * Kb[7]) % p

        tot_k7t, cols_k7t = sweep_cones_mcm(K7_tilde, True)
        ok_k7t, rk_k7t, _ = check_span_P0(cols_k7t)
        assert ok_k7t is True and rk_k7t >= 360

        tot_k7, cols_k7 = sweep_cones_mcm(Kb[7] % p, True)
        ok_k7, rk_k7, _ = check_span_P0(cols_k7)
        assert ok_k7 is True and tot_k7 == 1487 and rk_k7 == 517

        tot_k237, cols_k237 = sweep_cones_mcm(y_k237, True)
        ok_k237, rk_k237, _ = check_span_P0(cols_k237)
        assert ok_k237 is True and tot_k237 == 709 and rk_k237 == 338

        tot_k9, cols_k9 = sweep_cones_mcm(y_k9_gen, True)
        ok_k9, rk_k9, _ = check_span_P0(cols_k9)
        assert ok_k9 is True and tot_k9 == 303 and rk_k9 == 127

        # PlantedFault_A4: Linear cones ONLY (omitting the 30 cubic-pair cones) fail on K[7] and generic 9-D K_9^{(05)}:
        tot_lin_k7, cols_lin_k7 = sweep_cones_mcm(Kb[7] % p, False)
        ok_lin_k7, rk_lin_k7, _ = check_span_P0(cols_lin_k7)
        assert ok_lin_k7 is False and tot_lin_k7 == 775

        tot_lin_k9, cols_lin_k9 = sweep_cones_mcm(y_k9_gen, False)
        ok_lin_k9, _, _ = check_span_P0(cols_lin_k9)
        assert ok_lin_k9 is False and tot_lin_k9 == 71

        # PlantedFault_A5: Dense K[10] collapses to 5 MCMs (rank 3, False):
        tot_k10, cols_k10 = sweep_cones_mcm(Kb[10] % p, True)
        ok_k10, rk_k10, _ = check_span_P0(cols_k10)
        assert ok_k10 is False and tot_k10 == 5 and rk_k10 == 3

        out_by_p[p] = {
            "K2_and_K7_tilde_linear_hyperplane_factorizations_verified": True,
            "K7_tilde_surface_cone_MCMs": {"count": tot_k7t, "rank": rk_k7t, "global_75_of_75_match": ok_k7t},
            "K7_raw_surface_cone_MCMs": {"count": tot_k7, "rank": rk_k7, "global_75_of_75_match": ok_k7},
            "K2_K3_K7_comb_surface_cone_MCMs": {"count": tot_k237, "rank": rk_k237, "global_75_of_75_match": ok_k237},
            "K9_generic_9D_surface_cone_MCMs": {"count": tot_k9, "rank": rk_k9, "global_75_of_75_match": ok_k9},
            "PlantedFault_A4_linear_cones_only_K7_fails": (not ok_lin_k7),
            "PlantedFault_A4_linear_cones_only_K9_fails": (not ok_lin_k9),
            "PlantedFault_A5_dense_K10_collapses": {"count": tot_k10, "rank": rk_k10, "fails": (not ok_k10)},
        }

    return out_by_p


# ==============================================================================
# Step 5: Target B (Non-Tensor 8x8 Eagon-Northcott & 4-Comp Chain Linkage + (2,2,2,2,2) Pfaffian Groebner)
# ==============================================================================
def p_add(A, B, p: int):
    if not A:
        return dict(B)
    if not B:
        return dict(A)
    o = dict(A)
    for e, c in B.items():
        nv = (o.get(e, 0) + c) % p
        if nv:
            o[e] = nv
        else:
            o.pop(e, None)
    return o


def p_sub(A, B, p: int):
    return p_add(A, {e: (-c) % p for e, c in B.items()}, p)


def p_neg(A, p: int):
    return {e: (-c) % p for e, c in A.items()}


def p_scale(c: int, A, p: int):
    c %= p
    return {} if (not c or not A) else {e: (c * v) % p for e, v in A.items() if (c * v) % p}


def p_mul(A, B, p: int):
    if not A or not B:
        return {}
    o = defaultdict(int)
    for ea, ca in A.items():
        for eb, cb in B.items():
            e = (
                ea[0] + eb[0],
                ea[1] + eb[1],
                ea[2] + eb[2],
                ea[3] + eb[3],
                ea[4] + eb[4],
                ea[5] + eb[5],
            )
            o[e] = (o[e] + ca * cb) % p
    return {e: c for e, c in o.items() if c}


def p_diff(A, j: int, p: int):
    o = {}
    for e, c in A.items():
        if e[j]:
            ne = list(e)
            ne[j] -= 1
            nv = (c * e[j]) % p
            if nv:
                o[tuple(ne)] = nv
    return o


def mon(j: int, d: int = 1, c: int = 1):
    e = [0] * 6
    e[j] = d
    return {tuple(e): c}


def mat_add(A, B, p: int):
    return [[p_add(A[i][j], B[i][j], p) for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c: int, A, p: int):
    return [[p_scale(c, A[i][j], p) for j in range(len(A[0]))] for i in range(len(A))]


def mat_poly_mul(poly, A, p: int):
    return [[p_mul(poly, A[i][j], p) for j in range(len(A[0]))] for i in range(len(A))]


def mat_diff(A, j: int, p: int):
    return [[p_diff(A[i][c], j, p) for c in range(len(A[0]))] for i in range(len(A))]


def mat_mul(A, B, p: int):
    n, m, k = len(A), len(B[0]), len(B)
    C = [[{} for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for r in range(k):
            if not A[i][r]:
                continue
            for j in range(m):
                if B[r][j]:
                    C[i][j] = p_add(C[i][j], p_mul(A[i][r], B[r][j], p), p)
    return C


def prune_units(Q, R, p: int):
    Qm = [[dict(x) for x in row] for row in Q]
    Rm = [[dict(x) for x in row] for row in R]
    z0 = (0, 0, 0, 0, 0, 0)
    while True:
        piv = None
        n = len(Qm)
        for i in range(n):
            for j in range(n):
                if z0 in Qm[i][j]:
                    piv = ("Q", i, j, Qm[i][j][z0])
                    break
                if z0 in Rm[i][j]:
                    piv = ("R", i, j, Rm[i][j][z0])
                    break
            if piv:
                break
        if not piv:
            return Qm, Rm
        kind, r0, c0, u_val = piv
        inv_u = pow(u_val, -1, p)
        if kind == "R":
            Qm, Rm = Rm, Qm
        # Eliminate col c0 and row r0 of Qm:
        n = len(Qm)
        Qn = [[{} for _ in range(n - 1)] for _ in range(n - 1)]
        Rn = [[{} for _ in range(n - 1)] for _ in range(n - 1)]
        kr = [r for r in range(n) if r != r0]
        kc = [c for c in range(n) if c != c0]
        for ii, r in enumerate(kr):
            for jj, c in enumerate(kc):
                corr = p_scale(inv_u, p_mul(Qm[r][c0], Qm[r0][c], p), p)
                Qn[ii][jj] = p_sub(Qm[r][c], corr, p)
                rcorr = p_scale(inv_u, p_mul(Rm[c][r0], Rm[c0][r], p), p)
                Rn[jj][ii] = p_sub(Rm[c][r], rcorr, p)
        if kind == "R":
            Qm, Rm = Rn, Qn
        else:
            Qm, Rm = Qn, Rn


class DworkJacReducer:
    def __init__(self, deg: int, p: int, psi: int):
        self.deg = deg
        self.p = p
        self.psi = psi
        self.cache = {}

    def _block_data(self, chi):
        if chi not in self.cache:
            mons = []
            for r0 in range(6):
                rv = (r0, (r0 + chi[0]) % 6, (r0 + chi[1]) % 6, (r0 + chi[2]) % 6, (r0 + chi[3]) % 6, (r0 + chi[4]) % 6)
                rd = self.deg - sum(rv)
                if rd >= 0 and rd % 6 == 0:
                    for q in gen_mons(6, rd // 6):
                        mons.append(tuple(rv[j] + 6 * q[j] for j in range(6)))
            mons.sort()
            midx = {e: i for i, e in enumerate(mons)}
            rows = []
            for e in mons:
                for j in range(6):
                    if e[j] >= 5:
                        e2 = tuple((e[k] - 5) if k == j else (e[k] + 1) for k in range(6))
                        rw = np.zeros(len(mons), dtype=np.int64)
                        rw[midx[e]] = 1
                        rw[midx[e2]] = (rw[midx[e2]] - self.psi) % self.p
                        rows.append(rw)
            if rows:
                Ar, piv = rref_mod_p(np.array(rows, dtype=np.int64), self.p)
                Ar = Ar[: len(piv)]
            else:
                Ar, piv = np.zeros((0, len(mons)), dtype=np.int64), []
            self.cache[chi] = (mons, midx, Ar, piv)
        return self.cache[chi]

    def reduce_poly(self, P_dict: dict) -> dict:
        if not P_dict:
            return {}
        by_c = defaultdict(dict)
        for e, c in P_dict.items():
            if c % self.p:
                by_c[tuple((e[j] - e[0]) % 6 for j in range(1, 6))][e] = c % self.p
        nf = {}
        for chi, sub in by_c.items():
            mons, midx, Ar, piv = self._block_data(chi)
            vec = np.zeros(len(mons), dtype=np.int64)
            for e, c in sub.items():
                vec[midx[e]] = c
            for ri, ci in enumerate(piv):
                if vec[ci]:
                    vec = (vec - vec[ci] * Ar[ri]) % self.p
            for idx, val in enumerate(vec):
                if val:
                    nf[mons[idx]] = int(val)
        return nf


WEDGE_SIGN = {}
for _m1 in range(64):
    for _m2 in range(64):
        if _m1 & _m2:
            continue
        _inv = sum((_m1 >> (_b2 + 1)).bit_count() for _b2 in range(6) if (_m2 >> _b2) & 1)
        WEDGE_SIGN[(_m1, _m2)] = -1 if (_inv & 1) else 1


def pv_chern_char(Q, R, p: int) -> dict:
    r = len(Q)

    def f_diff(Mat):
        return [
            [{1 << v: dv for v in range(6) if (dv := p_diff(Mat[i][j], v, p))} if Mat[i][j] else {} for j in range(r)]
            for i in range(r)
        ]

    def f_wedge(Af, Bf):
        out = [[{} for _ in range(r)] for _ in range(r)]
        for i in range(r):
            for k in range(r):
                if not Af[i][k]:
                    continue
                for j in range(r):
                    if not Bf[k][j]:
                        continue
                    dst = out[i][j]
                    for m1, p1 in Af[i][k].items():
                        for m2, p2 in Bf[k][j].items():
                            if m1 & m2:
                                continue
                            nm = m1 | m2
                            pr = p_mul(p1, p2, p)
                            if WEDGE_SIGN[(m1, m2)] == -1:
                                pr = p_neg(pr, p)
                            dst[nm] = p_add(dst[nm], pr, p) if nm in dst else pr
                            if not dst[nm]:
                                del dst[nm]
        return out

    W2 = f_wedge(f_diff(Q), f_diff(R))
    W4 = f_wedge(W2, W2)
    tr_QR = {}
    for i in range(r):
        for k in range(r):
            a, b = W4[i][k], W2[k][i]
            if not a or not b:
                continue
            for m1, p1 in a.items():
                m2 = 63 ^ m1
                if m2 in b:
                    pr = p_mul(p1, b[m2], p)
                    if WEDGE_SIGN[(m1, m2)] == -1:
                        pr = p_neg(pr, p)
                    tr_QR = p_add(tr_QR, pr, p)
    return p_scale((-2 * pow(720, -1, p)) % p, tr_QR, p)


def verify_target_b2_pfaffian22222_groebner() -> dict:
    mons1 = gen_mons(6, 1)
    mons2 = gen_mons(6, 2)
    mons4 = gen_mons(6, 4)
    mons6 = gen_mons(6, 6)
    m6_idx = {e: i for i, e in enumerate(mons6)}
    z = sp.symbols("z0:6")
    F_53_sym = sum(zj**6 for zj in z) - 10 * z[0] * z[1] * z[2] * z[3] * z[4] * z[5]

    def generic_pf_ranks_73(M_73):
        p = 73
        rng = random.Random(20270102)
        h_rand = [{e: rng.randint(1, p - 1) for e in mons4} for _ in range(5)]
        idx_l = [[1, 2, 3, 4], [0, 2, 3, 4], [0, 1, 3, 4], [0, 1, 2, 4], [0, 1, 2, 3]]
        P_73 = []
        for a in range(5):
            i0, i1, i2, i3 = idx_l[a]
            pf = p_add(
                p_add(p_mul(M_73[i0][i1], M_73[i2][i3], p), p_neg(p_mul(M_73[i0][i2], M_73[i1][i3], p), p), p),
                p_mul(M_73[i0][i3], M_73[i1][i2], p),
                p,
            )
            if a % 2 == 1:
                pf = p_neg(pf, p)
            P_73.append(pf)
        cols_P, cols_Ph = [], []
        for a in range(5):
            for rm in mons4:
                col = np.zeros(462, dtype=np.int64)
                for em, cv in P_73[a].items():
                    col[m6_idx[tuple(rm[k] + em[k] for k in range(6))]] = cv
                cols_P.append(col)
                cols_Ph.append(col)
        for a in range(5):
            for rm in mons2:
                col = np.zeros(462, dtype=np.int64)
                for em, cv in h_rand[a].items():
                    col[m6_idx[tuple(rm[k] + em[k] for k in range(6))]] = cv
                cols_Ph.append(col)
        return len(echelon_pivots_mod_p(np.column_stack(cols_P), p)), len(echelon_pivots_mod_p(np.column_stack(cols_Ph), p))

    # 1. Exact Groebner basis over QQ and GF(73) for E_8 rtimes S_3^{(+)} and E_8 rtimes S_3^{(-)} (H subset G_Dwork rtimes S_6):
    c0, u0, v0 = sp.symbols("c0 u0 v0")
    perm_c3 = [2, 3, 4, 5, 0, 1]
    sd_c3 = {z[i]: z[perm_c3[i]] for i in range(6)}
    perm_sw = [1, 0, 5, 4, 3, 2]
    sd_sw = {z[i]: z[perm_sw[i]] for i in range(6)}

    def pow_sd(expr, k):
        r = expr
        for _ in range(k % 3):
            r = r.subs(sd_c3, simultaneous=True)
        return r

    e8_s3_report = {}
    for tag, eps_sw in [("E8_rtimes_S3_plus", 1), ("E8_rtimes_S3_minus", -1)]:
        p12 = c0 * (z[0] - z[1]) if eps_sw == 1 else c0 * (z[0] + z[1])
        p01 = pow_sd(p12, 2)
        p03 = u0 * z[0] + v0 * z[1]
        p04 = eps_sw * (v0 * z[0] + u0 * z[1])
        M_sym = sp.zeros(5, 5)
        for k in range(3):
            a, b = k, (k + 1) % 3
            pl1 = pow_sd(p01, k)
            M_sym[a, b], M_sym[b, a] = pl1, -pl1
            pl3 = pow_sd(p03, k)
            M_sym[k, 3], M_sym[3, k] = pl3, -pl3
            pl4 = pow_sd(p04, k)
            M_sym[k, 4], M_sym[4, k] = pl4, -pl4

        # Verify generic (dim P_6, dim(P,h)_6) == (356, 436) at (c0, u0, v0) = (3, 7, 11) mod 73:
        M_73 = [
            [{tuple(sp.Poly(t, *z).monoms()[0]): int(sp.Poly(t, *z).coeffs()[0]) % 73 for t in sp.Add.make_args(sp.expand(M_sym[i, j].subs({c0: 3, u0: 7, v0: 11})))} if M_sym[i, j] != 0 else {} for j in range(5)]
            for i in range(5)
        ]
        dimP_73, dimPh_73 = generic_pf_ranks_73(M_73)
        assert (dimP_73, dimPh_73) == (356, 436)

        idx_l = [[1, 2, 3, 4], [0, 2, 3, 4], [0, 1, 3, 4], [0, 1, 2, 4], [0, 1, 2, 3]]
        P_sym = []
        for a in range(5):
            i0, i1, i2, i3 = idx_l[a]
            pf = sp.expand(M_sym[i0, i1] * M_sym[i2, i3] - M_sym[i0, i2] * M_sym[i1, i3] + M_sym[i0, i3] * M_sym[i1, i2])
            if a % 2 == 1:
                pf = -pf
            P_sym.append(pf)

        h0_mons = [e for e in mons4 if (e[0] + e[1]) % 2 == 0 and (e[2] + e[3]) % 2 == 1 and (e[4] + e[5]) % 2 == 1]
        h3_mons = [e for e in mons4 if (e[0] + e[1]) % 2 == 0 and (e[2] + e[3]) % 2 == 0 and (e[4] + e[5]) % 2 == 0]
        h0_basis, seen0 = [], set()
        for e in h0_mons:
            if e in seen0:
                continue
            p_e = sp.prod(z[j] ** e[j] for j in range(6))
            p_av = sp.expand(p_e + p_e.subs(sd_sw, simultaneous=True))
            if p_av != 0:
                h0_basis.append(p_av)
            seen0.add(e)
            seen0.add(tuple(sp.Poly(p_e.subs(sd_sw, simultaneous=True), *z).monoms()[0]))
        h3_basis, seen3 = [], set()
        for e in h3_mons:
            if e in seen3:
                continue
            p_e = sp.prod(z[j] ** e[j] for j in range(6))
            p_av = sp.expand(p_e + pow_sd(p_e, 1) + pow_sd(p_e, 2))
            if p_av != 0:
                h3_basis.append(p_av)
            for k in range(3):
                seen3.add(tuple(sp.Poly(pow_sd(p_e, k), *z).monoms()[0]))

        h_syms = sp.symbols(f"h0:{len(h0_basis) + len(h3_basis)}")
        h0_p = sum(h_syms[i] * h0_basis[i] for i in range(len(h0_basis)))
        h1_p, h2_p = pow_sd(h0_p, 1), pow_sd(h0_p, 2)
        off = len(h0_basis)
        h3_p = sum(h_syms[off + i] * h3_basis[i] for i in range(len(h3_basis)))
        h4_p = h3_p.subs(sd_sw, simultaneous=True)

        comb = sp.expand(h0_p * P_sym[0] + h1_p * P_sym[1] + h2_p * P_sym[2] + h3_p * P_sym[3] + h4_p * P_sym[4] - F_53_sym)
        poly_z = sp.Poly(comb, *z)
        seen_rows = []
        for _, cf in poly_z.terms():
            row = [sp.expand(cf.coeff(hs)) for hs in h_syms]
            rhs = sp.expand(-(cf - sum(row[i] * h_syms[i] for i in range(len(h_syms)))))
            if (row, rhs) not in seen_rows:
                seen_rows.append((row, rhs))
        A_mat = sp.Matrix([r for r, _ in seen_rows])
        b_vec = sp.Matrix([b for _, b in seen_rows])

        K_frac = sp.QQ.frac_field(c0, u0, v0)
        lnull = DomainMatrix.from_Matrix(A_mat).convert_to(K_frac).transpose().nullspace().clear_denoms()[1].to_Matrix()
        assert sp.expand(lnull * A_mat) == sp.zeros(lnull.rows, A_mat.cols)
        cok_eqs = [sp.expand(sum(lnull[r, c] * b_vec[c, 0] for c in range(A_mat.rows))) for r in range(lnull.rows)]
        cok_eqs = [eq for eq in cok_eqs if eq != 0]
        s_sat = sp.Symbol("s_sat")
        gb_Q = list(sp.groebner(cok_eqs + [s_sat * c0 * (u0**2 - v0**2) - 1], s_sat, c0, u0, v0, order="lex", domain=sp.QQ))
        gb_73 = list(sp.groebner(cok_eqs + [s_sat * c0 * (u0**2 - v0**2) - 1], s_sat, c0, u0, v0, order="lex", domain=sp.GF(73)))
        assert gb_Q == [1] and gb_73 == [1]
        e8_s3_report[tag] = {
            "generic_dim_P6_and_Ph6": [dimP_73, dimPh_73],
            "cokernel_syzygy_count": len(cok_eqs),
            "lead_factored_cokernel": str(sp.factor(cok_eqs[0])),
            "saturated_groebner_QQ": [str(x) for x in gb_Q],
            "saturated_groebner_GF73": [str(x) for x in gb_73],
        }

    # 2. Analytic 2-plane obstruction on 6-parameter E_8 rtimes C_3 subset G_Dwork rtimes S_6:
    a0_s, a1_s, u0_s, v0_s, w0_s, t0_s, xi0, xi1, xi2 = sp.symbols("a0_s a1_s u0_s v0_s w0_s t0_s xi0 xi1 xi2")
    pi_subs = {
        z[0]: -a1_s * xi0, z[1]: a0_s * xi0,
        z[2]: -a1_s * xi1, z[3]: a0_s * xi1,
        z[4]: -a1_s * xi2, z[5]: a0_s * xi2,
    }
    p01_c3 = a0_s * z[4] + a1_s * z[5]
    p03_c3 = u0_s * z[0] + v0_s * z[1]
    p04_c3 = w0_s * z[0] + t0_s * z[1]
    M_c3 = sp.zeros(5, 5)
    for k in range(3):
        a, b = k, (k + 1) % 3
        pl1 = pow_sd(p01_c3, k)
        M_c3[a, b], M_c3[b, a] = pl1, -pl1
        pl3 = pow_sd(p03_c3, k)
        M_c3[k, 3], M_c3[3, k] = pl3, -pl3
        pl4 = pow_sd(p04_c3, k)
        M_c3[k, 4], M_c3[4, k] = pl4, -pl4
    for a in range(5):
        i0, i1, i2, i3 = [[1, 2, 3, 4], [0, 2, 3, 4], [0, 1, 3, 4], [0, 1, 2, 4], [0, 1, 2, 3]][a]
        pf_c3 = sp.expand(M_c3[i0, i1] * M_c3[i2, i3] - M_c3[i0, i2] * M_c3[i1, i3] + M_c3[i0, i3] * M_c3[i1, i2])
        assert sp.expand(pf_c3.subs(pi_subs, simultaneous=True)) == 0
    F53_on_pi = sp.expand(F_53_sym.subs(pi_subs, simultaneous=True))
    assert F53_on_pi == sp.expand((a0_s**6 + a1_s**6) * (xi0**6 + xi1**6 + xi2**6) + 10 * (a0_s**3 * a1_s**3) * (xi0**2 * xi1**2 * xi2**2))
    gb_c3_Q = list(sp.groebner([a0_s**6 + a1_s**6, 10 * a0_s**3 * a1_s**3], a0_s, a1_s, order="lex", domain=sp.QQ))
    gb_c3_73 = list(sp.groebner([a0_s**6 + a1_s**6, 10 * a0_s**3 * a1_s**3], a0_s, a1_s, order="lex", domain=sp.GF(73)))
    assert a1_s**9 in gb_c3_Q and gb_c3_Q[0].subs(a1_s, 0) == a0_s**6
    assert a1_s**9 in gb_c3_73 and gb_c3_73[0].subs(a1_s, 0) == a0_s**6

    # 3. Horrocks-Mumford F_20^{(+i)} subset S_6 (4 params [b_1 : b_2 : b_4 : b_5] in P^3):
    #    Exact Groebner basis & primary decomposition over GF(73) and QQ(I) + planted PosCtrl_B2:
    def c_add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def c_mul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def pb_add(A, B):
        o = dict(A)
        for eb, cv in B.items():
            nv = c_add(o.get(eb, (0, 0)), cv)
            if nv != (0, 0):
                o[eb] = nv
            else:
                o.pop(eb, None)
        return o

    def pb_neg(A):
        return {eb: (-cv[0], -cv[1]) for eb, cv in A.items()}

    def pb_mul(A, B):
        o = {}
        for ea, ca in A.items():
            for eb, cb in B.items():
                e = tuple(ea[k] + eb[k] for k in range(4))
                nv = c_add(o.get(e, (0, 0)), c_mul(ca, cb))
                if nv != (0, 0):
                    o[e] = nv
                else:
                    o.pop(e, None)
        return o

    def z_add_d(A, B):
        o = dict(A)
        for ez, pb in B.items():
            nv = pb_add(o.get(ez, {}), pb)
            if nv:
                o[ez] = nv
            else:
                o.pop(ez, None)
        return o

    def z_neg_d(A):
        return {ez: pb_neg(pb) for ez, pb in A.items()}

    def z_mul_d(A, B):
        o = {}
        for ea, pa in A.items():
            for eb, pb in B.items():
                ez = tuple(ea[k] + eb[k] for k in range(6))
                nv = pb_add(o.get(ez, {}), pb_mul(pa, pb))
                if nv:
                    o[ez] = nv
                else:
                    o.pop(ez, None)
        return o

    def z_perm_d(A, perm):
        o = {}
        for ez, pb in A.items():
            ne = [0] * 6
            for i in range(6):
                ne[perm[i]] = ez[i]
            o[tuple(ne)] = pb
        return o

    eb1, eb2, eb4, eb5 = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
    a_vec = [{eb2: (0, 1)}, {eb2: (0, 1)}, {eb4: (0, 1)}, {eb1: (0, 1)}, {eb4: (0, 1)}, {eb5: (0, 1)}]
    b_vec_l = [{eb2: (1, 0)}, {eb1: (1, 0)}, {eb2: (1, 0)}, {eb4: (1, 0)}, {eb4: (1, 0)}, {eb5: (1, 0)}]
    z_unit = [tuple(1 if k == i else 0 for k in range(6)) for i in range(6)]
    l1 = {z_unit[i]: a_vec[i] for i in range(6)}
    l2 = {z_unit[i]: b_vec_l[i] for i in range(6)}
    perm_sig = [1, 2, 3, 4, 0, 5]
    perm_rho = [0, 2, 4, 1, 3, 5]

    def pow_p(A, perm, k):
        r = A
        for _ in range(k):
            r = z_perm_d(r, perm)
        return r

    M_f20 = [[{} for _ in range(5)] for _ in range(5)]
    for k in range(5):
        p1 = pow_p(l1, perm_sig, k)
        M_f20[k][(k + 1) % 5], M_f20[(k + 1) % 5][k] = p1, z_neg_d(p1)
        p2 = pow_p(l2, perm_sig, k)
        M_f20[k][(k + 2) % 5], M_f20[(k + 2) % 5][k] = p2, z_neg_d(p2)

    idx_list = [[1, 2, 3, 4], [0, 2, 3, 4], [0, 1, 3, 4], [0, 1, 2, 4], [0, 1, 2, 3]]
    P_f20 = []
    for a in range(5):
        i0, i1, i2, i3 = idx_list[a]
        pf = z_add_d(
            z_add_d(z_mul_d(M_f20[i0][i1], M_f20[i2][i3]), z_neg_d(z_mul_d(M_f20[i0][i2], M_f20[i1][i3]))),
            z_mul_d(M_f20[i0][i3], M_f20[i1][i2]),
        )
        if a % 2 == 1:
            pf = z_neg_d(pf)
        P_f20.append(pf)

    # Verify generic (dim P_6, dim(P,h)_6) == (356, 436) at (3, 7, 11, 19) mod 73:
    I73 = 27
    bv_pt = (3, 7, 11, 19)
    M_f20_73 = [
        [
            {
                ez: sum(((re + I73 * im) * (bv_pt[0] ** eb[0]) * (bv_pt[1] ** eb[1]) * (bv_pt[2] ** eb[2]) * (bv_pt[3] ** eb[3])) for eb, (re, im) in pb.items()) % 73
                for ez, pb in M_f20[i][j].items()
            }
            for j in range(5)
        ]
        for i in range(5)
    ]
    M_f20_73 = [[{k: v for k, v in d_ij.items() if v} for d_ij in row] for row in M_f20_73]
    assert generic_pf_ranks_73(M_f20_73) == (356, 436)

    h0_f20, seen4 = [], set()
    for e in mons4:
        if e in seen4:
            continue
        cur = {e: {(0, 0, 0, 0): (1, 0)}}
        acc = {}
        for _ in range(4):
            for em in cur:
                seen4.add(em)
            acc = z_add_d(acc, cur)
            cur = z_perm_d(cur, perm_rho)
        h0_f20.append(acc)

    orb_reps, seen6 = [], set()
    for e6 in mons6:
        if e6 in seen6:
            continue
        orb_reps.append(e6)
        cur_s = {e6: {(0, 0, 0, 0): (1, 0)}}
        for _ in range(5):
            cur_r = cur_s
            for _ in range(4):
                for em in cur_r:
                    seen6.add(em)
                cur_r = z_perm_d(cur_r, perm_rho)
            cur_s = z_perm_d(cur_s, perm_sig)

    orb_idx = {e: i for i, e in enumerate(orb_reps)}
    Af = [[{} for _ in range(38)] for _ in range(36)]
    for cj, hb0 in enumerate(h0_f20):
        tot, cur_h = {}, hb0
        for a in range(5):
            tot = z_add_d(tot, z_mul_d(cur_h, P_f20[a]))
            cur_h = z_perm_d(cur_h, perm_sig)
        for e6, pb in tot.items():
            if e6 in orb_idx:
                Af[orb_idx[e6]][cj] = pb

    Af73 = [[{eb: (re + I73 * im) % 73 for eb, (re, im) in Af[r][c].items() if (re + I73 * im) % 73} for c in range(38)] for r in range(36)]
    A_pt = np.zeros((36, 38), dtype=np.int64)
    for r in range(36):
        for c in range(38):
            A_pt[r, c] = sum(v * (bv_pt[0] ** eb[0]) * (bv_pt[1] ** eb[1]) * (bv_pt[2] ** eb[2]) * (bv_pt[3] ** eb[3]) for eb, v in Af73[r][c].items()) % 73
    _, piv_cols = rref_mod_p(A_pt, 73)
    assert len(piv_cols) == 26

    # Exact degree-2 polynomial left-syzygies L(b) * Af(b) == 0 over QQ(I) (6 syzygies):
    bm_2, bm_4 = gen_mons(4, 2), gen_mons(4, 4)
    b4_idx = {e: i for i, e in enumerate(bm_4)}
    M_QI = [[sp.QQ_I.zero for _ in range(36 * len(bm_2))] for _ in range(26 * len(bm_4))]
    for r in range(36):
        for mi, em in enumerate(bm_2):
            u_col = r * len(bm_2) + mi
            for ci, c in enumerate(piv_cols):
                for eb2_k, (re, im) in Af[r][c].items():
                    etot = (em[0] + eb2_k[0], em[1] + eb2_k[1], em[2] + eb2_k[2], em[3] + eb2_k[3])
                    M_QI[ci * len(bm_4) + b4_idx[etot]][u_col] += sp.QQ_I(re, im)
    ns_QI = DomainMatrix(M_QI, (26 * len(bm_4), 36 * len(bm_2)), sp.QQ_I).nullspace()
    assert ns_QI.shape[0] == 6

    # Verify all 6 syzygies hold identically across ALL 38 columns of Af over Z[i]:
    for si in range(6):
        for c_all in range(38):
            acc_chk = {}
            for r in range(36):
                for mi, em in enumerate(bm_2):
                    lv = ns_QI[si, r * len(bm_2) + mi].element
                    if lv == sp.QQ_I.zero:
                        continue
                    for eb2_k, (re, im) in Af[r][c_all].items():
                        etot = (em[0] + eb2_k[0], em[1] + eb2_k[1], em[2] + eb2_k[2], em[3] + eb2_k[3])
                        acc_chk[etot] = acc_chk.get(etot, sp.QQ_I.zero) + lv * sp.QQ_I(re, im)
            assert all(v == sp.QQ_I.zero for v in acc_chk.values())

    b_syms = sp.symbols("b1 b2 b4 b5")
    r_z06 = next(
        orb_idx[e]
        for e in ((6, 0, 0, 0, 0, 0), (0, 6, 0, 0, 0, 0), (0, 0, 6, 0, 0, 0), (0, 0, 0, 6, 0, 0), (0, 0, 0, 0, 6, 0))
        if e in orb_idx
    )
    r_m = orb_idx[(1, 1, 1, 1, 1, 1)]
    r_z56 = orb_idx[(0, 0, 0, 0, 0, 6)]
    b_rhs_F53 = {r_z06: sp.QQ_I(1, 0), r_m: sp.QQ_I(-10, 0), r_z56: sp.QQ_I(1, 0)}

    cok_F53_QI, cok_F53_73 = [], []
    for si in range(6):
        poly_q = {}
        for r_nz, rv in b_rhs_F53.items():
            for mi, em in enumerate(bm_2):
                val = ns_QI[si, r_nz * len(bm_2) + mi].element * rv
                if val != sp.QQ_I.zero:
                    poly_q[em] = poly_q.get(em, sp.QQ_I.zero) + val
        expr_q = sp.expand(
            sum(sp.QQ_I.to_sympy(v) * (b_syms[0] ** em[0]) * (b_syms[1] ** em[1]) * (b_syms[2] ** em[2]) * (b_syms[3] ** em[3]) for em, v in poly_q.items() if v != sp.QQ_I.zero)
        )
        assert expr_q != 0
        cok_F53_QI.append(expr_q)
        cok_F53_73.append(sp.expand(expr_q.subs(sp.I, I73)))

    gb_f20_QI = sp.groebner(cok_F53_QI, *b_syms, order="lex", domain=sp.QQ_I)
    gb_f20_73 = sp.groebner(cok_F53_73, *b_syms, order="lex", domain=sp.GF(73))

    # Verify I_cok == p_0^2 where p_0 = (b_1 + (1+I)*b_4, b_2 + (1-I)/2*b_4, b_5):
    L_p0 = [b_syms[0] + (1 + sp.I) * b_syms[2], b_syms[1] + sp.Rational(1, 2) * (1 - sp.I) * b_syms[2], b_syms[3]]
    p0_sq_gens = [sp.expand(L_p0[i] * L_p0[j]) for i in range(3) for j in range(i, 3)]
    gb_p0_sq_QI = sp.groebner(p0_sq_gens, *b_syms, order="lex", domain=sp.QQ_I)
    assert list(gb_f20_QI) == list(gb_p0_sq_QI)

    # Verify P_0 == ... == P_4 == 0 identically at p_0 = [-2(1+i) : -(1-i) : 2 : 0], so saturating against p_0 gives [1]:
    p0_pt = (-2 * (1 + sp.I), -(1 - sp.I), sp.Integer(2), sp.Integer(0))
    for a in range(5):
        for ez, pb in P_f20[a].items():
            val_at_p0 = sp.expand(sum((re + sp.I * im) * (p0_pt[0] ** eb[0]) * (p0_pt[1] ** eb[1]) * (p0_pt[2] ** eb[2]) * (p0_pt[3] ** eb[3]) for eb, (re, im) in pb.items()))
            assert val_at_p0 == 0
    s_sat = sp.Symbol("s_sat")
    assert list(sp.groebner(cok_F53_QI + [s_sat * b_syms[3] - 1], s_sat, *b_syms, order="lex", domain=sp.QQ_I)) == [1]
    assert list(sp.groebner(cok_F53_73 + [s_sat * b_syms[3] - 1], s_sat, *b_syms, order="lex", domain=sp.GF(73))) == [1]

    # PosCtrl_B2: Planted F_20^{(+i)}-invariant sextic F_planted at b* = (1, 2, 3, 5) has m notin (P*, h*)_6
    # and is recovered (non-empty Groebner ideal != [1], vanishing at b* and isolated on Schur gauge slice b4=3, b5=5):
    b_star = (1, 2, 3, 5)
    h_star = [(i * i + 2 * i + 3) % 11 + 1 for i in range(38)]
    b_rhs_pl = {}
    for r in range(36):
        re_s, im_s = 0, 0
        for c in range(38):
            for eb, (re, im) in Af[r][c].items():
                mv = (b_star[0] ** eb[0]) * (b_star[1] ** eb[1]) * (b_star[2] ** eb[2]) * (b_star[3] ** eb[3]) * h_star[c]
                re_s += re * mv
                im_s += im * mv
        if (re_s, im_s) != (0, 0):
            b_rhs_pl[r] = sp.QQ_I(re_s, im_s)

    cok_pl_73 = []
    for si in range(6):
        poly_q = {}
        for r_nz, rv in b_rhs_pl.items():
            for mi, em in enumerate(bm_2):
                val = ns_QI[si, r_nz * len(bm_2) + mi].element * rv
                if val != sp.QQ_I.zero:
                    poly_q[em] = poly_q.get(em, sp.QQ_I.zero) + val
        expr_q = sp.expand(
            sum(sp.QQ_I.to_sympy(v) * (b_syms[0] ** em[0]) * (b_syms[1] ** em[1]) * (b_syms[2] ** em[2]) * (b_syms[3] ** em[3]) for em, v in poly_q.items() if v != sp.QQ_I.zero)
        )
        assert sp.expand(expr_q.subs(dict(zip(b_syms, b_star)))) == 0
        cok_pl_73.append(sp.expand(expr_q.subs(sp.I, I73)))

    gb_pl_73 = list(sp.groebner(cok_pl_73 + [b_syms[2] - 3, b_syms[3] - 5], *b_syms, order="lex", domain=sp.GF(73)))
    assert gb_pl_73 != [1]
    assert all(int(g.subs(dict(zip(b_syms, b_star)))) % 73 == 0 for g in gb_pl_73)

    P_st73 = [
        {
            ez: sum(((re + I73 * im) * (b_star[0] ** eb[0]) * (b_star[1] ** eb[1]) * (b_star[2] ** eb[2]) * (b_star[3] ** eb[3])) for eb, (re, im) in pb.items()) % 73
            for ez, pb in Pa.items()
        }
        for Pa in P_f20
    ]
    h0_st73 = {}
    for cj, hb0 in enumerate(h0_f20):
        for ez in hb0:
            h0_st73[ez] = (h0_st73.get(ez, 0) + h_star[cj]) % 73
    H_st73 = [
        {ez: pb[(0, 0, 0, 0)][0] % 73 for ez, pb in pow_p({ez: {(0, 0, 0, 0): (v, 0)} for ez, v in h0_st73.items() if v}, perm_sig, a).items()}
        for a in range(5)
    ]
    cols_Ph = []
    for Pa in P_st73:
        for rm in mons4:
            col = np.zeros(462, dtype=np.int64)
            for ez, v in Pa.items():
                if v:
                    col[m6_idx[tuple(rm[k] + ez[k] for k in range(6))]] = v
            cols_Ph.append(col)
    for Ha in H_st73:
        for rm in mons2:
            col = np.zeros(462, dtype=np.int64)
            for ez, v in Ha.items():
                if v:
                    col[m6_idx[tuple(rm[k] + ez[k] for k in range(6))]] = v
            cols_Ph.append(col)
    Mat_Ph = np.column_stack(cols_Ph) % 73
    rk_Ph_pl = len(echelon_pivots_mod_p(Mat_Ph, 73))
    mv = np.zeros((462, 1), dtype=np.int64)
    mv[m6_idx[(1, 1, 1, 1, 1, 1)], 0] = 1
    rk_Ph_pl_m = len(echelon_pivots_mod_p(np.hstack([Mat_Ph, mv]), 73))
    assert rk_Ph_pl == 435 and rk_Ph_pl_m == 436  # m NOTIN (P*, h*)_6!

    return {
        "E8_rtimes_S3_subspaces": e8_s3_report,
        "E8_rtimes_C3_6param_2plane_obstruction_verified": True,
        "F20_pI_Horrocks_Mumford": {
            "generic_dim_P6_and_Ph6": [356, 436],
            "primary_decomposition_QI": "(b1 + (1+I)*b4, b2 + (1-I)/2*b4, b5)^2",
            "groebner_QI": [str(g) for g in gb_f20_QI],
            "groebner_GF73": [str(g) for g in gb_f20_73],
            "pfaffians_vanish_at_primary_point_p0": True,
            "base_locus_saturated_groebner_QI_and_GF73": ["1"],
            "PosCtrl_B2_planted_recovery": {
                "planted_point": list(b_star),
                "dim_Ph6": rk_Ph_pl,
                "m_in_Ph6": False,
                "schur_slice_groebner_GF73": [str(g) for g in gb_pl_73],
            },
        },
    }


def verify_target_b() -> dict:
    mons_by_d = {d: gen_mons(6, d) for d in range(7)}
    m6_idx = {e: i for i, e in enumerate(mons_by_d[6])}

    def m_in_ideal6(gens, p):
        rows = []
        for gp in gens:
            if not gp:
                continue
            dg = sum(next(iter(gp.keys())))
            if dg > 6:
                continue
            for rm in mons_by_d[6 - dg]:
                pr = p_mul({rm: 1}, gp, p)
                rw = np.zeros(462, dtype=np.int64)
                for e, c in pr.items():
                    rw[m6_idx[e]] = c
                rows.append(rw)
        if not rows:
            return 0, False
        Ar, piv = rref_mod_p(np.array(rows, dtype=np.int64), p)
        mv = np.zeros(462, dtype=np.int64)
        mv[m6_idx[(1, 1, 1, 1, 1, 1)]] = 1
        _, piv_m = rref_mod_p(np.vstack([Ar[: len(piv)], mv]), p)
        return len(piv), (len(piv_m) == len(piv))

    def solve_ideal6_decomp(target, gens, p):
        cols, meta = [], []
        for gi, gp in enumerate(gens):
            dg = sum(next(iter(gp.keys())))
            for rm in mons_by_d[6 - dg]:
                col = np.zeros(462, dtype=np.int64)
                for e, c in p_mul({rm: 1}, gp, p).items():
                    col[m6_idx[e]] = c
                cols.append(col)
                meta.append((gi, rm))
        rhs = np.zeros((462, 1), dtype=np.int64)
        for e, c in target.items():
            rhs[m6_idx[e], 0] = c % p
        Ar, piv = rref_mod_p(np.hstack([np.column_stack(cols), rhs]), p)
        assert len(cols) not in piv
        mults = [{} for _ in range(len(gens))]
        for ri, ci in enumerate(piv):
            val = int(Ar[ri, len(cols)])
            if val:
                gi, rm = meta[ci]
                mults[gi][rm] = (mults[gi].get(rm, 0) + val) % p
        chk = {}
        for gi, gp in enumerate(gens):
            if mults[gi]:
                chk = p_add(chk, p_mul(mults[gi], gp, p), p)
        assert chk == target
        return mults

    res_by_p = {}
    for p in (73, 229):
        inv3 = pow(3, -1, p)
        inv6 = pow(6, -1, p)
        inv9 = (inv3 * inv3) % p
        inv27 = (inv9 * inv3) % p
        psi = (5 * inv3) % p
        s3 = next(x for x in range(p) if (x * x) % p == 3)
        s19 = next(x for x in range(p) if (x * x) % p == 19)
        om = next(x for x in range(2, p) if pow(x, 3, p) == 1)
        om2 = (om * om) % p

        F53 = {}
        for j in range(6):
            F53 = p_add(F53, mon(j, 6, 1), p)
        F53 = p_add(F53, {(1, 1, 1, 1, 1, 1): (-10) % p}, p)
        m_poly = {(1, 1, 1, 1, 1, 1): 1}
        m2_poly = {(2, 2, 2, 2, 2, 2): 1}

        red12 = DworkJacReducer(12, p, psi)
        red18 = DworkJacReducer(18, p, psi)

        # PosCtrl_B1 + PlantedFault_B1 + PlantedFault_B2:
        fact = [1] * p
        for i in range(1, p):
            fact[i] = (fact[i - 1] * i) % p
        inv_fact = [pow(x, -1, p) for x in fact]
        hw_unit = 0
        for k in range((p - 1) % 6, p, 6):
            q = (p - 1 - k) // 6
            bc = fact[p - 1] * inv_fact[k] % p * inv_fact[p - 1 - k] % p
            mc = fact[6 * q] * pow(inv_fact[q], 6, p) % p
            hw_unit = (hw_unit + bc * mc % p * pow((-10) % p, k, p)) % p
        assert hw_unit != 0

        def build_lam(psi_v: int):
            ld = {(2, 2, 2, 2, 2, 2): 1}
            p2 = (psi_v * psi_v) % p
            for j in range(6):
                e = [1] * 6
                e[j] = 7
                ld[tuple(e)] = psi_v
            for i in range(6):
                e12 = [0] * 6
                e12[i] = 12
                ld[tuple(e12)] = p2
                for j in range(i + 1, 6):
                    e = [0] * 6
                    e[i], e[j] = 6, 6
                    ld[tuple(e)] = p2
            return ld

        lam_good = build_lam(psi)
        lam_bad = build_lam((psi + 1) % p)
        eval_lam = lambda P_d, ld=lam_good: sum(c * ld.get(e, 0) for e, c in P_d.items()) % p
        assert eval_lam(m2_poly) == 1

        df_0 = p_sub(mon(0, 5, 1), p_scale(psi, {(0, 1, 1, 1, 1, 1): 1}, p), p)
        all_m7 = gen_mons(6, 7)
        jac_err_good = sum(1 for m7 in all_m7 if eval_lam(p_mul({m7: 1}, df_0, p), lam_good) != 0)
        jac_err_bad = sum(1 for m7 in all_m7 if eval_lam(p_mul({m7: 1}, df_0, p), lam_bad) != 0)
        assert jac_err_good == 0 and jac_err_bad > 0

        m3_nf = red18.reduce_poly(p_mul(m_poly, m2_poly, p))
        assert len(m3_nf) > 0

        jac5 = [p_sub(mon(j, 5, 1), {tuple(0 if k == j else 1 for k in range(6)): psi}, p) for j in range(6)]

        # 6-way cross-pair Z_{flex,cross} factors (ix = (0, 3, 4), iy = (1, 2, 5)):
        ix0, ix1, ix2 = 0, 3, 4
        iy0, iy1, iy2 = 1, 2, 5
        Ax, Bx, Cx = mon(ix0, 2), mon(ix1, 2), mon(ix2, 2)
        Ay, By, Cy = mon(iy0, 2), mon(iy1, 2), mon(iy2, 2)
        u1 = p_add(p_add(Ax, Bx, p), Cx, p)
        q1 = p_add(p_add(Ax, p_scale(om, Bx, p), p), p_scale(om2, Cx, p), p)
        q2 = p_add(p_add(Ax, p_scale(om2, Bx, p), p), p_scale(om, Cx, p), p)
        u2 = p_add(p_add(Ay, By, p), p_scale(25 * inv9, Cy, p), p)
        r1 = p_add(p_add(Ay, p_scale(om, By, p), p), p_scale(25 * inv9 * om2, Cy, p), p)
        r2 = p_add(p_add(Ay, p_scale(om2, By, p), p), p_scale(25 * inv9 * om, Cy, p), p)
        g2_fl = p_mul(r1, r2, p)
        Xh = p_mul(p_mul(mon(ix0), mon(ix1), p), mon(ix2), p)
        Yh = p_mul(p_mul(mon(iy0), mon(iy1), p), mon(iy2), p)
        tXY = p_scale(s3, p_sub(Xh, p_scale(5 * inv3, Yh, p), p), p)
        ty3 = mon(iy2, 3, (28 * s19 * inv27) % p)
        u3 = p_sub(tXY, ty3, p)
        g3 = p_add(tXY, ty3, p)
        Z = {}

        # (i) Non-tensor 8x8 2x4 Determinantal Eagon-Northcott Surface D_8^{EN}(Z_{flex,cross}):
        la = p_add(mon(0), mon(1), p)
        a0, a1, a2, a3 = p_add(u3, p_mul(la, u1, p), p), u2, q1, la
        b0, b1, b2, b3 = p_neg(g2_fl, p), g3, g3, q2
        h = u1
        facs_en = [a0, a1, a2, a3, b0, b1, b2, b3, h]
        assert not any(m_in_ideal6([facs_en[i], facs_en[j]], p)[1] for i, j in combinations(range(9), 2))
        dim_kuniv_en, m_in_kuniv_en = m_in_ideal6([a0, a1, b0, b1, p_sub(p_mul(a2, b3, p), p_mul(a3, b2, p), p)], p)
        assert m_in_kuniv_en is False

        b2h, b3h = p_mul(b2, h, p), p_mul(b3, h, p)
        a2h, a3h = p_mul(a2, h, p), p_mul(a3, h, p)
        Q8_en = [
            [b0, Z, b1, Z, p_neg(b3, p), p_neg(a3, p), p_neg(b3, p), Z],
            [Z, b0, Z, b1, b2, a2, b2, Z],
            [p_neg(b2h, p), p_neg(b3h, p), Z, Z, Z, p_neg(a1, p), p_neg(b1, p), Z],
            [Z, Z, p_neg(b2h, p), p_neg(b3h, p), Z, a0, b0, Z],
            [p_neg(a0, p), Z, p_neg(a1, p), Z, Z, Z, p_neg(a3, p), p_neg(b3, p)],
            [Z, p_neg(a0, p), Z, p_neg(a1, p), Z, Z, a2, b2],
            [a2h, a3h, Z, Z, p_neg(a1, p), Z, p_neg(a1, p), p_neg(b1, p)],
            [Z, Z, a2h, a3h, a0, Z, a0, b0],
        ]
        R8_en = [
            [p_neg(a1, p), Z, a3, Z, p_neg(b1, p), Z, b3, Z],
            [Z, p_neg(a1, p), p_neg(a2, p), Z, Z, p_neg(b1, p), p_neg(b2, p), Z],
            [a0, Z, Z, a3, b0, Z, Z, b3],
            [Z, a0, Z, p_neg(a2, p), Z, b0, Z, p_neg(b2, p)],
            [p_neg(a2h, p), p_neg(a3h, p), a0, a1, p_neg(b2h, p), p_neg(b3h, p), b0, b1],
            [b2h, b3h, b0, b1, Z, Z, Z, Z],
            [Z, Z, p_neg(a0, p), p_neg(a1, p), b2h, b3h, Z, Z],
            [Z, Z, Z, Z, p_neg(a2h, p), p_neg(a3h, p), p_neg(a0, p), p_neg(a1, p)],
        ]
        QR_e, RQ_e = mat_mul(Q8_en, R8_en, p), mat_mul(R8_en, Q8_en, p)
        for i in range(8):
            for j in range(8):
                tgt = F53 if i == j else Z
                assert QR_e[i][j] == tgt and RQ_e[i][j] == tgt
        Qp_e, Rp_e = prune_units(Q8_en, R8_en, p)
        assert len(Qp_e) == 8 and len(Rp_e) == 8

        # PlantedFault_B3: corrupt Q8_en[0][2] breaks Q8_en * R8_en == F_{5/3} I_8 at off-diagonal (0, 3):
        Q8_bad = [row[:] for row in Q8_en]
        Q8_bad[0][2] = p_add(Q8_bad[0][2], mon(0, 3, 1), p)
        assert mat_mul(Q8_bad, R8_en, p)[0][3] != Z

        # Assemble explicit 8x8 6-variable null-homotopy Q8_en*H1 + H0*R8_en == R8_en*H0 + H1*Q8_en == m * I_8:
        en_homs_p = [
            ([(0, 2, 1), (1, 3, 1), (2, 6, -1), (6, 7, -1)], [(0, 4, -1), (1, 5, -1), (4, 7, 1), (5, 3, 1)]),
            ([(0, 0, -1), (1, 1, -1), (3, 6, -1), (7, 7, -1)], [(2, 4, -1), (3, 5, -1), (4, 6, -1), (5, 2, -1)]),
            ([(2, 5, 1), (4, 2, 1), (5, 3, 1), (6, 4, 1), (6, 6, 1)], [(0, 0, 1), (1, 1, 1), (4, 3, -1), (6, 3, 1), (7, 7, 1)]),
            ([(3, 5, 1), (4, 0, -1), (5, 1, -1), (7, 4, 1), (7, 6, 1)], [(2, 0, 1), (3, 1, 1), (4, 2, 1), (6, 2, -1), (7, 6, -1)]),
        ]
        mults_en = solve_ideal6_decomp(m_poly, [a0, a1, b0, b1] + jac5, p)
        H0_en = [[Z for _ in range(8)] for _ in range(8)]
        H1_en = [[Z for _ in range(8)] for _ in range(8)]
        for idx_g, (nz0, nz1) in enumerate(en_homs_p):
            mp = mults_en[idx_g]
            if not mp:
                continue
            for r, c, v in nz0:
                H0_en[r][c] = p_add(H0_en[r][c], p_scale(v, mp, p), p)
            for r, c, v in nz1:
                H1_en[r][c] = p_add(H1_en[r][c], p_scale(v, mp, p), p)
        for j in range(6):
            mp = mults_en[4 + j]
            if mp:
                mp6 = p_scale(inv6, mp, p)
                H0_en = mat_add(H0_en, mat_poly_mul(mp6, mat_diff(Q8_en, j, p), p), p)
                H1_en = mat_add(H1_en, mat_poly_mul(mp6, mat_diff(R8_en, j, p), p), p)
        hom_en_L = mat_add(mat_mul(Q8_en, H1_en, p), mat_mul(H0_en, R8_en, p), p)
        hom_en_R = mat_add(mat_mul(R8_en, H0_en, p), mat_mul(H1_en, Q8_en, p), p)
        for i in range(8):
            for j in range(8):
                tgt = m_poly if i == j else Z
                assert hom_en_L[i][j] == tgt and hom_en_R[i][j] == tgt

        ch_en = pv_chern_char(Q8_en, R8_en, p)
        nf12_en = red12.reduce_poly(ch_en)
        nf18_en = red18.reduce_poly(p_mul(m_poly, ch_en, p))
        lv_en = eval_lam(ch_en)
        assert len(nf12_en) == 12 and len(nf18_en) == 0 and lv_en == 0

        # (ii) Non-tensor 8x8 4-Component 3-Generator-Coupled Chain Linkage D_8^{chain}(Z_{flex,cross}):
        facs8 = [u1, q1, q2, u2, r1, r2, u3, g3]
        assert not any(m_in_ideal6([facs8[i], facs8[j]], p)[1] for i, j in combinations(range(8), 2))
        q1u1, q1r2, q1u2, q1u3, q1q2 = p_mul(q1, u1, p), p_mul(q1, r2, p), p_mul(q1, u2, p), p_mul(q1, u3, p), p_mul(q1, q2, p)
        r1u1, r1r2, r1u2, g3r1, q2r1 = p_mul(r1, u1, p), p_mul(r1, r2, p), p_mul(r1, u2, p), p_mul(g3, r1, p), p_mul(q2, r1, p)
        kgens_ch = [
            p_mul(r2, u1, p), p_mul(q2, u1, p), p_mul(r2, u2, p), q1u1, r1u2, q1q2, r1r2,
            p_mul(g3, u1, p), p_mul(r2, u3, p), p_mul(u1, u3, p), p_mul(g3, r2, p),
            q1u3, g3r1, p_mul(g3, q2, p), p_mul(u2, u3, p), p_mul(u3, g3, p),
        ]
        dim_kuniv_ch, m_in_kuniv_ch = m_in_ideal6(kgens_ch, p)
        assert dim_kuniv_ch == 188 and m_in_kuniv_ch is False

        Q8_ch = [
            [q2, g3, Z, u2, u3, Z, Z, Z],
            [p_neg(r2, p), Z, g3, Z, Z, Z, q1u1, q1r2],
            [Z, Z, Z, p_neg(u1, p), Z, u3, r1u1, r1r2],
            [Z, p_neg(r2, p), p_neg(q2, p), Z, Z, Z, u3, Z],
            [Z, Z, Z, Z, p_neg(u1, p), p_neg(u2, p), Z, g3],
            [u3, p_neg(q1u1, p), r1u2, Z, Z, Z, Z, p_neg(q1u3, p)],
            [Z, Z, Z, g3, p_neg(r1r2, p), q1q2, p_neg(g3r1, p), Z],
            [Z, Z, Z, p_neg(u2, p), p_neg(u3, p), Z, r1u2, p_neg(q1q2, p)],
        ]
        R8_ch = [
            [q1u1, p_neg(r1u2, p), q1u2, Z, q1u3, g3, Z, Z],
            [u3, Z, Z, p_neg(r1u2, p), Z, p_neg(q2, p), Z, u3],
            [Z, u3, Z, p_neg(q1u1, p), Z, r2, Z, Z],
            [r1r2, q2r1, p_neg(q1q2, p), g3r1, Z, Z, u3, Z],
            [Z, Z, Z, Z, p_neg(q1q2, p), Z, p_neg(u2, p), p_neg(g3, p)],
            [Z, Z, g3, Z, p_neg(r1r2, p), Z, u1, Z],
            [r2, q2, Z, g3, Z, Z, Z, r2],
            [Z, Z, u2, Z, u3, Z, Z, p_neg(u1, p)],
        ]
        QR_c, RQ_c = mat_mul(Q8_ch, R8_ch, p), mat_mul(R8_ch, Q8_ch, p)
        for i in range(8):
            for j in range(8):
                tgt = F53 if i == j else Z
                assert QR_c[i][j] == tgt and RQ_c[i][j] == tgt
        Qp_c, Rp_c = prune_units(Q8_ch, R8_ch, p)
        assert len(Qp_c) == 8 and len(Rp_c) == 8

        # Construct explicit 8x8 6-variable null-homotopy for m * I_8 on D_8^{chain} from (-74480 / 2187) * m identity!
        ONE_P = {(0, 0, 0, 0, 0, 0): 1}
        MONE_P = {(0, 0, 0, 0, 0, 0): p - 1}
        ch_3homs = [
            (r1u2, [(1, 0, MONE_P), (1, 7, q1), (2, 7, r1), (3, 1, MONE_P), (6, 4, p_neg(r1, p))], [(2, 5, ONE_P), (3, 0, r1), (5, 4, p_neg(r1, p)), (6, 0, ONE_P), (6, 7, ONE_P)]),
            (p_mul(u2, r2, p), [(0, 6, u2), (2, 7, r2), (5, 2, u2), (6, 4, p_neg(r2, p))], [(0, 1, p_neg(u2, p)), (1, 3, p_neg(u2, p)), (3, 7, p_neg(r2, p)), (5, 4, p_neg(r2, p))]),
            (r1r2, [(0, 3, ONE_P), (4, 5, MONE_P), (5, 2, r1), (7, 3, MONE_P), (7, 6, r1)], [(0, 1, p_neg(r1, p)), (0, 2, q1), (1, 3, p_neg(r1, p)), (4, 6, MONE_P), (7, 2, ONE_P)]),
        ]
        mults_ch = solve_ideal6_decomp(m_poly, [h_g for h_g, _, _ in ch_3homs] + [jac5[iy0], jac5[iy2]], p)
        H0_ch = [[Z for _ in range(8)] for _ in range(8)]
        H1_ch = [[Z for _ in range(8)] for _ in range(8)]
        for idx_g, (_, nz0, nz1) in enumerate(ch_3homs):
            mp = mults_ch[idx_g]
            if not mp:
                continue
            for r, c, poly_entry in nz0:
                H0_ch[r][c] = p_add(H0_ch[r][c], p_mul(mp, poly_entry, p), p)
            for r, c, poly_entry in nz1:
                H1_ch[r][c] = p_add(H1_ch[r][c], p_mul(mp, poly_entry, p), p)
        for off_j, var_j in enumerate((iy0, iy2)):
            mp = mults_ch[3 + off_j]
            if mp:
                mp6 = p_scale(inv6, mp, p)
                H0_ch = mat_add(H0_ch, mat_poly_mul(mp6, mat_diff(Q8_ch, var_j, p), p), p)
                H1_ch = mat_add(H1_ch, mat_poly_mul(mp6, mat_diff(R8_ch, var_j, p), p), p)
        hom_ch_L = mat_add(mat_mul(Q8_ch, H1_ch, p), mat_mul(H0_ch, R8_ch, p), p)
        hom_ch_R = mat_add(mat_mul(R8_ch, H0_ch, p), mat_mul(H1_ch, Q8_ch, p), p)
        for i in range(8):
            for j in range(8):
                tgt = m_poly if i == j else Z
                assert hom_ch_L[i][j] == tgt and hom_ch_R[i][j] == tgt

        ch_chain = pv_chern_char(Q8_ch, R8_ch, p)
        nf12_ch = red12.reduce_poly(ch_chain)
        nf18_ch = red18.reduce_poly(p_mul(m_poly, ch_chain, p))
        lv_ch = eval_lam(ch_chain)
        assert len(nf12_ch) == 6 and len(nf18_ch) == 0 and lv_ch == 0

        res_by_p[p] = {
            "psi_mod_p": psi,
            "hasse_witt_40_unit": hw_unit,
            "PosCtrl_B1_lam53_m2": 1,
            "PlantedFault_B1_corrupt_psi_errors": jac_err_bad,
            "PlantedFault_B2_unannihilated_m3_R18_terms": len(m3_nf),
            "PlantedFault_B3_corrupt_EN8x8_caught": True,
            "D8_EagonNorthcott_2x4_Zflex_cross": {
                "pruned_rank": len(Qp_e),
                "two_element_factor_ideals_containing_m": "0/36",
                "dim_K_univ_6": dim_kuniv_en,
                "m_in_K_univ_6_without_Jac": m_in_kuniv_en,
                "m_in_K_D_6_with_Jac_8x8_homotopy_verified": True,
                "ch_R12_nonzero_terms": len(nf12_en),
                "m_times_ch_R18_nonzero_terms": len(nf18_en),
                "lam53_ch": lv_en,
            },
            "D8_ChainLinkage_4comp_3coupled_Zflex_cross": {
                "pruned_rank": len(Qp_c),
                "two_element_factor_ideals_containing_m": "0/28",
                "dim_K_univ_6": dim_kuniv_ch,
                "m_in_K_univ_6_without_Jac": m_in_kuniv_ch,
                "m_in_K_D_6_with_Jac_8x8_homotopy_verified": True,
                "ch_R12_nonzero_terms": len(nf12_ch),
                "m_times_ch_R18_nonzero_terms": len(nf18_ch),
                "lam53_ch": lv_ch,
            },
        }

    pfaff22222_gb = verify_target_b2_pfaffian22222_groebner()
    return {
        "nontensor_codim3_surfaces_primes_73_229": res_by_p,
        "pfaffian_22222_fixed_psi53_groebner": pfaff22222_gb,
    }


def main():
    t0 = time.perf_counter()
    print("[Wave 3e] Compiling portable C++20 multi-threaded helper...")
    bin_path = compile_cpp_helper()
    print(f"  Helper ready: {bin_path.name} ({time.perf_counter() - t0:.2f}s)")

    print("[Wave 3e] Step 1/5: Verifying symbolic identities in characteristic 0 (SymPy)...")
    t_s = time.perf_counter()
    sym_res = verify_symbolic_identities()
    print(f"  Symbolic checks passed ({time.perf_counter() - t_s:.2f}s)")

    PG_z = closed_form_PGb_z(parse_embedded_gb())
    assert len(PG_z) == 367

    print("[Wave 3e] Step 2/5 & Step 5/5: Running Target A.1 Order-15 C++20 Kuranishi concurrently with Target B Python/Groebner checks...")
    t_a1 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=1) as bg_pool:
        fut_b = bg_pool.submit(verify_target_b)
        res_a1 = verify_target_a1_orbifold_and_order15(bin_path, PG_z)
        print(f"  Target A.1 passed ({time.perf_counter() - t_a1:.2f}s)")

        print("[Wave 3e] Step 3/5: Verifying Target A.2 closed-form all-orders 6-D resummation through order 15...")
        t_a2 = time.perf_counter()
        res_a2 = verify_target_a2_6d_allorders(bin_path, PG_z)
        print(f"  Target A.2 passed ({time.perf_counter() - t_a2:.2f}s)")

        res_b = fut_b.result()
        print(f"  Target B passed concurrently with C++20 A.1+A.2 ({time.perf_counter() - t_a1:.2f}s)")

    print("[Wave 3e] Step 4/5: Verifying Target A.3 K[2], K7_tilde factorizations & 75/75 surface-cone MCM realization...")
    t_a3 = time.perf_counter()
    res_a3 = verify_target_a3_k7_and_k9_mcm_realization(PG_z)
    print(f"  Target A.3 passed ({time.perf_counter() - t_a3:.2f}s)")

    total_sec = time.perf_counter() - t0
    assert total_sec < 600.0, f"Runtime {total_sec:.2f}s exceeded 600.0s cap!"

    RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)
    receipt = {
        "wave": "w3e_t6_carbon_k9_allorders_and_en2x4_pfaff22222_psi53",
        "status": "ALL_CHECKS_PASSED",
        "total_wall_seconds": round(total_sec, 3),
        "runtime_cap_seconds": 600.0,
        "symbolic_char0": sym_res,
        "target_a_hypothesis_h3": {
            "orbifold_grading_order15_and_c10_order13_breakdown": res_a1,
            "all_orders_6d_dickson_schur_resummation": res_a2,
            "k7_and_k9_surface_cone_mcm_realization": res_a3,
        },
        "target_b_hypothesis_h2": res_b,
    }
    RECEIPT_PATH.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"[Wave 3e] ALL ASSERTIONS PASSED in {total_sec:.2f}s (< 600s cap). Receipt written to {RECEIPT_PATH}")


if __name__ == "__main__":
    main()
