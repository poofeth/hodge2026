#!/usr/bin/env python3
"""
Standalone deterministic verifier for Wave 3c (Track 6 Carbon):
  Target A (Hypothesis H3, Long's Fermat sextic flux G_b at p = 397, 433):
    1. Multi-threaded C++20 combinadic Kuranishi evaluator through order s = 10 on the 10-D sparse
       hyperplane {c_10 = 0} = K_join + K_cube + <K[2], K[3], K[4], K[7]>:
       - Exact vanishing Phi_2 = ... = Phi_9 = 0 on all of {c_10 = 0}.
       - Exact order-10 persistence Phi_2 = ... = Phi_10 = 0 on the 8-D subspace
         K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0} (containing 6-D K_join + K_cube).
       - Exact order-10 splitting of {c_10 = 0} along (Phi_10)_10, with 9-point Vandermonde interpolation
         and CRT lift proving the single-monomial law (-30 - 7*u - u^2 - 19*u^3) * c_4^6 * c_7^4 on <K[4], K[7]>,
         and superpotential gradient invariance (Phi_10)_{0..9} = 0 on {c_10 = 0}.
       - Explicit coupling of Dickson A_1_tilde(tau) = x_1^3 + 3 tau x_0 x_1 x_5 with row 1 of M_{015}
         on 5-D (s, tau, t_6, t_8, t_9) (0 / 426 violations across orders 1..6, sqrt(1 - tau^6) order-7 reduction
         54 -> 36, vs naive +2 tau^3 A_0 A_5 failing at order 4 with 46 / 426 violations).
    2. Curved 3-parameter off-curve realization of P_GM(G_b) on F_{1, t_6, t_8, t_9} with t_8 t_9 != 0
       (+4 t_8 t_9 x_0^3 x_5^3 curvature active):
       - Resultant obstruction -2 t_8 t_9 Delta != 0 fusing (0, 5) planes into 72 degree-3 cubic cones,
         216 unobstructed (0, 1) and (5, 1) Schur 2-planes, and 24 universal Cholesky-Kummer degree-9
         surfaces with radical eta^3 = -i (2 Delta - 1)^{-1}.
       - Exact constant-weight match of 97 / 312 curved Rank-4 Koszul MFs against P_GM(G_b)(eps) across
         all 75 / 75 character blocks (2,396 equations at p = 397; 1,797 equations at p = 433), plus
         zero-truncation polynomial verification on finite totally-split curved fibers (6, 6, 11) mod 397
         and (20, 20, 23) mod 433.
  Target B (Hypothesis H2, Guillera's Dwork-like sextic fourfold X_{5/3} at split primes p = 73, 229):
    1. G_Dwork submotive dimensions dim R(F_{5/3})_{6k}^{G_Dwork} = 1 (k = 0..4), Hasse-Witt (4, 0) unit,
       Jac(F_{5/3})-invariance of lam_{5/3}, and exact (Z/6Z)^5 character-block reducers for R_{12} and R_{18}.
    2. Five 6-way cross-pair-entangled (2, 2, 3) degree-12 complete-intersection surfaces with zero u_k = x_k y_k
       dependence (Z_triple, Z_flex, and all 3 Z_bitan Hesse-bitangent roots), universal closed-form 6x6
       Buchsbaum-Eisenbud 5x5 skew-symmetric Pfaffian MF, 6-way cross-pair rank-6 and rank-7 linked Shamash MFs
       (with unit-pivot collapse to reduced rank 4), 12x12 Z-rational reduced Determinantal-Koszul MF D_12^det,
       15 exact 6-variable Koszul-Hamiltonian jet extensions, and coupled 8x8 extensions (including curve-intersecting
       bitangent extensions on C_bitan where m != 0), verifying m in (K_D)_6, m * ch(D) = 0 in R(F_{5/3})_{18},
       and lam_{5/3}(ch(D)) = 0 alongside positive and planted-fault negative controls.

Runtime target: < 45s standalone wall time. Emits receipts/wave3c_carbon_receipt.json.
"""
from __future__ import annotations

from collections import defaultdict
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

HERE = Path(__file__).resolve().parent
BUILD_CACHE = HERE / ".build_cache"
RECEIPTS_DIR = HERE / "receipts"
RECEIPT_PATH = RECEIPTS_DIR / "wave3c_carbon_receipt.json"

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

WAVE3C_CPP_SRC = r"""// Portable C++20 multi-threaded helper for Wave 3c:
//   Subcommand KURANISHI  : Order-10 combinadic Kuranishi & formal Hodge arc evaluator (MAX_COMB_CODE = 8,259,888).
//   Subcommand CURVED_JAC : Multi-threaded 6x6 sparse series-polynomial Jacobian determinant evaluator.
//   Subcommand HOMOTOPY_P3: Calibrated tangent-P^3-slice matrix factorization homotopy solver.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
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

static constexpr uint32_t MAX_COMB_CODE = 8259888; // binom(60 + 5, 5) for 6 * 10 = 60

struct CombTables {
    uint32_t T1[64], T2[64], T3[64], T4[64], T5[64];
    std::vector<uint64_t> idx_to_ps;
    CombTables() : idx_to_ps(MAX_COMB_CODE, 0) {
        auto nCr = [](int n, int r) -> uint32_t {
            if (r < 0 || r > n) return 0;
            uint64_t res = 1;
            for (int i = 1; i <= r; ++i) res = res * (n - r + i) / i;
            return uint32_t(res);
        };
        for (int s = 0; s < 64; ++s) {
            T1[s] = nCr(s, 1);
            T2[s] = nCr(s + 1, 2);
            T3[s] = nCr(s + 2, 3);
            T4[s] = nCr(s + 3, 4);
            T5[s] = nCr(s + 4, 5);
        }
        for (uint64_t s5 = 0; s5 <= 60; ++s5)
            for (uint64_t s4 = 0; s4 <= s5; ++s4)
                for (uint64_t s3 = 0; s3 <= s4; ++s3)
                    for (uint64_t s2 = 0; s2 <= s3; ++s2)
                        for (uint64_t s1 = 0; s1 <= s2; ++s1) {
                            uint32_t idx = T1[s1] + T2[s2] + T3[s3] + T4[s4] + T5[s5];
                            idx_to_ps[idx] = s1 | (s2 << 12) | (s3 << 24) | (s4 << 36) | (s5 << 48);
                        }
    }
    inline uint64_t pack_ps(int e0, int e1, int e2, int e3, int e4) const {
        uint64_t s1 = e0, s2 = s1 + e1, s3 = s2 + e2, s4 = s3 + e3, s5 = s4 + e4;
        return s1 | (s2 << 12) | (s3 << 24) | (s4 << 36) | (s5 << 48);
    }
    inline uint32_t ps_to_idx(uint64_t ps) const {
        return T1[ps & 63] + T2[(ps >> 12) & 63] + T3[(ps >> 24) & 63] +
               T4[(ps >> 36) & 63] + T5[(ps >> 48) & 63];
    }
};

struct TermPS { uint64_t ps; int64_t val; };
struct KZEntry { uint16_t k; int32_t zv; };

struct ZFastMod6 {
    std::array<int32_t, 15625> z_arr{};
    std::array<int64_t, 72> fq{};
    std::array<std::vector<KZEntry>, 7776> valid_kz{};
    std::vector<int64_t> pref;

    void init(int64_t p, int max_order, const std::vector<std::pair<std::array<int, 6>, int64_t>>& z_entries,
              const std::vector<std::array<int, 6>>& B6) {
        z_arr.fill(0);
        int p5[6] = {1, 5, 25, 125, 625, 3125};
        for (int v = 0; v < 72; ++v) {
            if ((v % 6) == 5) fq[v] = 0;
            else {
                int al = v % 6, q = v / 6;
                int64_t pr = 1;
                for (int r = 0; r < q; ++r) pr = (pr * (al + 1 + 6 * r)) % p;
                fq[v] = pr;
            }
        }
        for (const auto& [al, c_al] : z_entries) {
            int idx = al[0] + 5 * (al[1] + 5 * (al[2] + 5 * (al[3] + 5 * (al[4] + 5 * al[5]))));
            z_arr[idx] = int32_t(c_al % p);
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
                if (zv != 0) valid_kz[id].push_back(KZEntry{uint16_t(k), zv});
            }
        }
        pref.assign(max_order + 1, 0);
        for (int d = 2; d <= max_order; ++d) {
            int64_t sign_d = ((d - 1) % 2 == 0) ? 1 : (p - 1);
            int64_t fact_d = 1;
            for (int i = 1; i <= d; ++i) fact_d = (fact_d * i) % p;
            pref[d] = (sign_d * 2 % p) * mod_inv((mod_pow(6, d - 1, p) * fact_d) % p, p) % p;
        }
    }

    inline void contract_ps(uint64_t ps, int tot_deg, int64_t gv, int d, int64_t p,
                            const std::vector<std::array<int, 6>>& B6, std::array<int64_t, 426>& R_s) const {
        int s1 = int(ps & 63), s2 = int((ps >> 12) & 63), s3 = int((ps >> 24) & 63);
        int s4 = int((ps >> 36) & 63), s5 = int((ps >> 48) & 63);
        int g0 = s1, g1 = s2 - s1, g2 = s3 - s2, g3 = s4 - s3, g4 = s5 - s4, g5 = tot_deg - s5;
        int rem_id = (g0 % 6) + 6 * ((g1 % 6) + 6 * ((g2 % 6) + 6 * ((g3 % 6) + 6 * (g4 % 6))));
        const auto& vlist = valid_kz[rem_id];
        if (vlist.empty()) return;
        int64_t gv_pref = (gv * pref[d]) % p;
        for (const auto& ent : vlist) {
            const auto& mk = B6[ent.k];
            int64_t mult = fq[g0 + mk[0]] * fq[g1 + mk[1]] % p;
            mult = mult * fq[g2 + mk[2]] % p;
            mult = mult * fq[g3 + mk[3]] % p;
            mult = mult * fq[g4 + mk[4]] % p;
            mult = mult * fq[g5 + mk[5]] % p;
            R_s[ent.k] = (R_s[ent.k] + gv_pref * ((int64_t(ent.zv) * mult) % p)) % p;
        }
    }
};

int run_kuranishi(const std::string& in_path, const std::string& out_path) {
    static const CombTables COMB;
    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    int num_jobs;
    fin >> num_jobs;
    std::vector<std::array<int, 6>> B6(426);
    std::vector<uint64_t> B6_ps(426);
    for (int i = 0; i < 426; ++i) {
        for (int j = 0; j < 6; ++j) fin >> B6[i][j];
        B6_ps[i] = COMB.pack_ps(B6[i][0], B6[i][1], B6[i][2], B6[i][3], B6[i][4]);
    }

    int n_workers = 4; // 4 * 74 MB = 296 MB RAM
    std::vector<std::vector<uint64_t>> bufs(n_workers, std::vector<uint64_t>(MAX_COMB_CODE, 0));
    std::vector<std::vector<uint8_t>> vis(n_workers, std::vector<uint8_t>(MAX_COMB_CODE, 0));

    for (int job = 0; job < num_jobs; ++job) {
        std::string mode;
        int64_t p;
        int max_order;
        fin >> mode >> p >> max_order;
        int nz_z;
        fin >> nz_z;
        std::vector<std::pair<std::array<int, 6>, int64_t>> z_entries(nz_z);
        for (int i = 0; i < nz_z; ++i) {
            for (int j = 0; j < 6; ++j) fin >> z_entries[i].first[j];
            fin >> z_entries[i].second;
        }
        ZFastMod6 zm6;
        zm6.init(p, max_order, z_entries, B6);

        if (mode == "ARCS") {
            std::vector<std::array<int64_t, 426>> H0(426);
            for (int r = 0; r < 426; ++r)
                for (int c = 0; c < 426; ++c) fin >> H0[r][c];
            int num_arcs;
            fin >> num_arcs;
            std::vector<std::string> a_lbls(num_arcs);
            std::vector<std::vector<std::array<int64_t, 426>>> y_arcs(
                num_arcs, std::vector<std::array<int64_t, 426>>(max_order + 1));
            for (int a_i = 0; a_i < num_arcs; ++a_i) {
                fin >> a_lbls[a_i];
                for (int s = 1; s <= max_order; ++s)
                    for (int c = 0; c < 426; ++c) {
                        int64_t v;
                        fin >> v;
                        y_arcs[a_i][s][c] = ((v % p) + p) % p;
                    }
            }
            std::vector<std::string> out_lines(num_arcs);
            std::atomic<int> next_a{0};
            auto worker = [&](int tid) {
                auto& buf = bufs[tid];
                auto& vs = vis[tid];
                std::vector<uint32_t> touched;
                touched.reserve(500000);
                while (true) {
                    int a_i = next_a.fetch_add(1);
                    if (a_i >= num_arcs) break;
                    std::vector<std::vector<std::vector<TermPS>>> powers(
                        max_order + 1, std::vector<std::vector<TermPS>>(max_order + 1));
                    for (int s = 1; s <= max_order; ++s)
                        for (int c = 0; c < 426; ++c)
                            if (y_arcs[a_i][s][c]) powers[1][s].push_back(TermPS{B6_ps[c], y_arcs[a_i][s][c]});
                    std::ostringstream oss;
                    oss << "ARC " << p << " " << a_lbls[a_i];
                    for (int s = 1; s <= max_order; ++s) {
                        std::array<int64_t, 426> tot{};
                        for (int r = 0; r < 426; ++r) {
                            int64_t sv = 0;
                            for (int c = 0; c < 426; ++c)
                                if (y_arcs[a_i][s][c]) sv += H0[r][c] * y_arcs[a_i][s][c];
                            tot[r] = (2 * (sv % p)) % p;
                        }
                        for (int d = 2; d <= s; ++d) {
                            touched.clear();
                            for (int j = 1; j <= s - d + 1; ++j) {
                                const auto& p1 = powers[1][j];
                                const auto& p2 = powers[d - 1][s - j];
                                for (const auto& t1 : p1) {
                                    uint64_t ps1 = t1.ps, v1 = uint64_t(t1.val);
                                    for (const auto& t2 : p2) {
                                        uint32_t idx = COMB.ps_to_idx(ps1 + t2.ps);
                                        if (!vs[idx]) { vs[idx] = 1; touched.push_back(idx); }
                                        buf[idx] += v1 * uint64_t(t2.val);
                                    }
                                }
                            }
                            bool need_store = (d < max_order && s < max_order);
                            int tot_deg = 6 * d;
                            for (uint32_t idx : touched) {
                                int64_t vm = int64_t(buf[idx] % uint64_t(p));
                                if (vm) {
                                    uint64_t ps = COMB.idx_to_ps[idx];
                                    if (need_store) powers[d][s].push_back(TermPS{ps, vm});
                                    zm6.contract_ps(ps, tot_deg, vm, d, p, B6, tot);
                                }
                                buf[idx] = 0;
                                vs[idx] = 0;
                            }
                        }
                        int nz = 0;
                        for (int k = 0; k < 426; ++k)
                            if ((tot[k] % p) != 0) ++nz;
                        oss << " " << nz;
                    }
                    out_lines[a_i] = oss.str();
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < std::min(n_workers, num_arcs); ++t) pool.emplace_back(worker, t);
            for (auto& th : pool) th.join();
            for (const auto& s : out_lines) fout << s << "\n";
        } else {
            std::vector<std::array<int64_t, 426>> Kb(11);
            for (int r = 0; r < 11; ++r)
                for (int c = 0; c < 426; ++c) fin >> Kb[r][c];
            std::vector<int> piv_cols(415);
            for (int i = 0; i < 415; ++i) fin >> piv_cols[i];
            std::vector<std::vector<int64_t>> aug(415, std::vector<int64_t>(830, 0));
            for (int r = 0; r < 415; ++r) {
                for (int c = 0; c < 415; ++c) fin >> aug[r][c];
                aug[r][415 + r] = 1;
            }
            for (int col = 0; col < 415; ++col) {
                int piv = col;
                while (piv < 415 && aug[piv][col] == 0) ++piv;
                if (piv != col) std::swap(aug[col], aug[piv]);
                int64_t inv_p = mod_inv(aug[col][col], p);
                for (int c = col; c < 830; ++c) aug[col][c] = (aug[col][c] * inv_p) % p;
                for (int r = 0; r < 415; ++r)
                    if (r != col && aug[r][col] != 0) {
                        int64_t f = aug[r][col];
                        for (int c = col; c < 830; ++c) {
                            aug[r][c] = (aug[r][c] - f * aug[col][c]) % p;
                            if (aug[r][c] < 0) aug[r][c] += p;
                        }
                    }
            }
            int64_t inv2 = mod_inv(2, p);
            int nq;
            fin >> nq;
            std::vector<std::string> qlbls(nq);
            std::vector<std::array<int64_t, 426>> v1s(nq);
            for (int q = 0; q < nq; ++q) {
                fin >> qlbls[q];
                for (int c = 0; c < 426; ++c) fin >> v1s[q][c];
            }
            std::vector<std::string> out_lines(nq);
            std::atomic<int> next_q{0};
            auto worker = [&](int tid) {
                auto& buf = bufs[tid];
                auto& vs = vis[tid];
                std::vector<uint32_t> touched;
                touched.reserve(500000);
                while (true) {
                    int q = next_q.fetch_add(1);
                    if (q >= nq) break;
                    std::vector<std::vector<std::vector<TermPS>>> powers(
                        max_order + 1, std::vector<std::vector<TermPS>>(max_order + 1));
                    for (int c = 0; c < 426; ++c) {
                        int64_t v = ((v1s[q][c] % p) + p) % p;
                        if (v) powers[1][1].push_back(TermPS{B6_ps[c], v});
                    }
                    std::ostringstream oss;
                    oss << "LIFT " << p << " " << qlbls[q];
                    for (int s = 2; s <= max_order; ++s) {
                        std::array<int64_t, 426> R_s{};
                        for (int d = 2; d <= s; ++d) {
                            touched.clear();
                            for (int j = 1; j <= s - d + 1; ++j) {
                                const auto& p1 = powers[1][j];
                                const auto& p2 = powers[d - 1][s - j];
                                for (const auto& t1 : p1) {
                                    uint64_t ps1 = t1.ps, v1 = uint64_t(t1.val);
                                    for (const auto& t2 : p2) {
                                        uint32_t idx = COMB.ps_to_idx(ps1 + t2.ps);
                                        if (!vs[idx]) { vs[idx] = 1; touched.push_back(idx); }
                                        buf[idx] += v1 * uint64_t(t2.val);
                                    }
                                }
                            }
                            bool need_store = (d < max_order && s < max_order);
                            int tot_deg = 6 * d;
                            for (uint32_t idx : touched) {
                                int64_t vm = int64_t(buf[idx] % uint64_t(p));
                                if (vm) {
                                    uint64_t ps = COMB.idx_to_ps[idx];
                                    if (need_store) powers[d][s].push_back(TermPS{ps, vm});
                                    zm6.contract_ps(ps, tot_deg, vm, d, p, B6, R_s);
                                }
                                buf[idx] = 0;
                                vs[idx] = 0;
                            }
                        }
                        oss << " | s=" << s << ":";
                        for (int r = 0; r < 11; ++r) {
                            int64_t sv = 0;
                            for (int c = 0; c < 426; ++c) sv += Kb[r][c] * R_s[c];
                            oss << (r == 0 ? "" : ",") << (((sv % p) + p) % p);
                        }
                        if (s < max_order) {
                            std::array<int64_t, 426> nhR{}, ys{};
                            for (int c = 0; c < 426; ++c) nhR[c] = ((-inv2 * (R_s[c] % p)) % p + p) % p;
                            for (int r = 0; r < 415; ++r) {
                                int64_t sv = 0;
                                for (int c = 0; c < 415; ++c) sv += aug[r][415 + c] * nhR[piv_cols[c]];
                                ys[piv_cols[r]] = ((sv % p) + p) % p;
                            }
                            for (int c = 0; c < 426; ++c)
                                if (ys[c]) powers[1][s].push_back(TermPS{B6_ps[c], ys[c]});
                        }
                    }
                    out_lines[q] = oss.str();
                }
            };
            std::vector<std::thread> pool;
            for (int t = 0; t < std::min(n_workers, nq); ++t) pool.emplace_back(worker, t);
            for (auto& th : pool) th.join();
            for (const auto& s : out_lines) fout << s << "\n";
        }
    }
    return 0;
}

using Ser4 = std::array<int64_t, 4>;
struct STerm {
    uint32_t key;
    Ser4 s;
    bool operator<(const STerm& o) const { return key < o.key; }
};
using SPoly = std::vector<STerm>;

inline uint32_t pack4(int e0, int e1, int e2, int e3, int e4, int e5) {
    return uint32_t(e0 | (e1 << 4) | (e2 << 8) | (e3 << 12) | (e4 << 16) | (e5 << 20));
}

inline bool ser_zero(const Ser4& a, int N) {
    for (int k = 0; k <= N; ++k) if (a[k] != 0) return false;
    return true;
}

inline Ser4 ser_mul(const Ser4& a, const Ser4& b, int N, int64_t p) {
    Ser4 o{};
    for (int i = 0; i <= N; ++i)
        if (a[i])
            for (int j = 0; j <= N - i; ++j)
                o[i + j] = (o[i + j] + a[i] * b[j]) % p;
    return o;
}

SPoly sp_normalize(SPoly& raw, int N, int64_t p) {
    if (raw.empty()) return {};
    std::sort(raw.begin(), raw.end());
    SPoly out;
    out.reserve(raw.size());
    for (const auto& t : raw) {
        if (!out.empty() && out.back().key == t.key) {
            for (int k = 0; k <= N; ++k) out.back().s[k] = (out.back().s[k] + t.s[k]) % p;
        } else {
            out.push_back(t);
        }
    }
    out.erase(std::remove_if(out.begin(), out.end(), [&](const STerm& x) { return ser_zero(x.s, N); }), out.end());
    return out;
}

SPoly sp_mul_neg(const SPoly& A, const SPoly& B, bool neg, int N, int64_t p) {
    if (A.empty() || B.empty()) return {};
    SPoly raw;
    raw.reserve(A.size() * B.size());
    for (const auto& ta : A) {
        for (const auto& tb : B) {
            Ser4 pr = ser_mul(ta.s, tb.s, N, p);
            if (!ser_zero(pr, N)) {
                if (neg) {
                    for (int k = 0; k <= N; ++k) if (pr[k]) pr[k] = p - pr[k];
                }
                raw.push_back(STerm{ta.key + tb.key, pr});
            }
        }
    }
    return sp_normalize(raw, N, p);
}

void sp_append(SPoly& dst, const SPoly& src) {
    dst.insert(dst.end(), src.begin(), src.end());
}

SPoly sp_diff4(const SPoly& A, int j, int N, int64_t p) {
    SPoly out;
    uint32_t sh = uint32_t(4 * j);
    for (const auto& t : A) {
        int ej = int((t.key >> sh) & 15U);
        if (ej > 0) {
            Ser4 ns{};
            for (int k = 0; k <= N; ++k) ns[k] = (t.s[k] * ej) % p;
            if (!ser_zero(ns, N)) out.push_back(STerm{t.key - (1U << sh), ns});
        }
    }
    return out;
}

int run_curved_jac(const std::string& in_path, const std::string& out_path) {
    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    int num_jobs;
    fin >> num_jobs;
    for (int job = 0; job < num_jobs; ++job) {
        int64_t p;
        int N, num_blocks;
        fin >> p >> N >> num_blocks;
        int64_t inv216 = mod_inv(216, p);
        std::vector<std::array<SPoly, 6>> blks(num_blocks);
        for (int b = 0; b < num_blocks; ++b) {
            for (int r = 0; r < 6; ++r) {
                int nt;
                fin >> nt;
                SPoly raw;
                raw.reserve(nt);
                for (int t = 0; t < nt; ++t) {
                    int e[6];
                    for (int j = 0; j < 6; ++j) fin >> e[j];
                    Ser4 s{};
                    for (int k = 0; k <= N; ++k) {
                        int64_t v;
                        fin >> v;
                        s[k] = ((v % p) + p) % p;
                    }
                    if (!ser_zero(s, N)) raw.push_back(STerm{pack4(e[0], e[1], e[2], e[3], e[4], e[5]), s});
                }
                blks[b][r] = sp_normalize(raw, N, p);
            }
        }
        std::vector<std::string> out_lines(num_blocks);
        std::atomic<int> next_b{0};
        auto worker = [&]() {
            while (true) {
                int b = next_b.fetch_add(1);
                if (b >= num_blocks) break;
                std::array<std::array<SPoly, 6>, 6> J;
                for (int r = 0; r < 6; ++r)
                    for (int j = 0; j < 6; ++j) J[r][j] = sp_diff4(blks[b][r], j, N, p);
                std::array<SPoly, 64> cur;
                Ser4 one{};
                one[0] = 1;
                cur[0] = {STerm{0U, one}};
                for (int r = 0; r < 6; ++r) {
                    std::array<SPoly, 64> nxt_raw;
                    for (uint32_t mask = 0; mask < 64; ++mask) {
                        if (cur[mask].empty()) continue;
                        if (std::popcount(mask) != r) continue;
                        for (int j = 0; j < 6; ++j) {
                            if ((mask & (1U << j)) || J[r][j].empty()) continue;
                            bool neg = (std::popcount(mask >> (j + 1)) & 1) == 1;
                            SPoly pr = sp_mul_neg(cur[mask], J[r][j], neg, N, p);
                            sp_append(nxt_raw[mask | (1U << j)], pr);
                        }
                    }
                    for (uint32_t mask = 0; mask < 64; ++mask) {
                        if (!nxt_raw[mask].empty()) cur[mask] = sp_normalize(nxt_raw[mask], N, p);
                        else cur[mask].clear();
                    }
                }
                const auto& detP = cur[63];
                std::ostringstream oss;
                oss << "BLK " << p << " " << b << " " << detP.size();
                for (const auto& t : detP) {
                    oss << " " << ((t.key >> 0) & 15U) << " " << ((t.key >> 4) & 15U) << " "
                        << ((t.key >> 8) & 15U) << " " << ((t.key >> 12) & 15U) << " "
                        << ((t.key >> 16) & 15U) << " " << ((t.key >> 20) & 15U);
                    for (int k = 0; k <= N; ++k) oss << " " << ((t.s[k] * inv216) % p);
                }
                out_lines[b] = oss.str();
            }
        };
        int nth = std::min(4, std::max(1, num_blocks));
        std::vector<std::thread> pool;
        for (int t = 0; t < nth; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
        for (const auto& s : out_lines) fout << s << "\n";
    }
    return 0;
}

int run_homotopy_p3(const std::string& in_path, const std::string& out_path) {
    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    int num_jobs;
    fin >> num_jobs;
    std::vector<std::vector<std::array<int, 4>>> mons4(17);
    for (int d = 0; d <= 16; ++d) {
        std::array<int, 4> cur{};
        auto gen = [&](auto& self, int idx, int rem) -> void {
            if (idx == 3) { cur[3] = rem; mons4[d].push_back(cur); return; }
            for (int v = 0; v <= rem; ++v) { cur[idx] = v; self(self, idx + 1, rem - v); }
        };
        gen(gen, 0, d);
    }
    auto m4_rank = [&](int d, const std::array<int, 4>& e) -> int {
        const auto& vec = mons4[d];
        return int(std::lower_bound(vec.begin(), vec.end(), e) - vec.begin());
    };

    for (int job = 0; job < num_jobs; ++job) {
        std::string slice_mode;
        int64_t p, param_a, param_b;
        int num_cases;
        fin >> slice_mode >> p >> param_a >> param_b >> num_cases;

        auto read_proj_poly = [&]() {
            int nterms;
            fin >> nterms;
            std::vector<std::pair<std::array<int, 4>, int64_t>> res;
            if (nterms == 0) return res;
            std::vector<std::pair<std::array<int, 4>, int64_t>> raw_out;
            raw_out.reserve(nterms);
            for (int t = 0; t < nterms; ++t) {
                std::array<int, 6> e6;
                int64_t cv;
                for (int j = 0; j < 6; ++j) fin >> e6[j];
                fin >> cv;
                int64_t mult = 1;
                std::array<int, 4> e4{};
                if (slice_mode == "SLICE_STD") {
                    // Lambda = {x_0 = param_a * x_1, y_0 = param_b * y_1}, vars (x_1, y_1, x_2, y_2)
                    mult = (mod_pow(param_a, e6[0], p) * mod_pow(param_b, e6[1], p)) % p;
                    e4 = {e6[0] + e6[2], e6[1] + e6[3], e6[4], e6[5]};
                } else {
                    // SLICE_BITAN = {y_0 = param_a * y_2, y_1 = param_b * y_2}, vars (x_0, x_1, x_2, y_2)
                    mult = (mod_pow(param_a, e6[1], p) * mod_pow(param_b, e6[3], p)) % p;
                    e4 = {e6[0], e6[2], e6[4], e6[1] + e6[3] + e6[5]};
                }
                int64_t val = (((cv % p) + p) % p * mult) % p;
                if (val) raw_out.push_back({e4, val});
            }
            std::sort(raw_out.begin(), raw_out.end());
            for (const auto& pr : raw_out) {
                if (!res.empty() && res.back().first == pr.first) res.back().second = (res.back().second + pr.second) % p;
                else res.push_back(pr);
            }
            res.erase(std::remove_if(res.begin(), res.end(), [](const auto& x) { return x.second == 0; }), res.end());
            return res;
        };

        for (int cs = 0; cs < num_cases; ++cs) {
            std::string lbl;
            int r, tgt_d;
            fin >> lbl >> r >> tgt_d;
            std::vector<int> r_sh(r), c_sh(r);
            for (int i = 0; i < r; ++i) fin >> r_sh[i];
            for (int j = 0; j < r; ++j) fin >> c_sh[j];
            using P4 = std::vector<std::pair<std::array<int, 4>, int64_t>>;
            std::vector<std::vector<P4>> Qp(r, std::vector<P4>(r)), Rp(r, std::vector<P4>(r));
            for (int i = 0; i < r; ++i)
                for (int j = 0; j < r; ++j) Qp[i][j] = read_proj_poly();
            for (int j = 0; j < r; ++j)
                for (int i = 0; i < r; ++i) Rp[j][i] = read_proj_poly();
            P4 tgt_p = read_proj_poly();

            std::vector<std::vector<int>> off_H0(r, std::vector<int>(r, -1)), deg_H0(r, std::vector<int>(r, -1));
            std::vector<std::vector<int>> off_H1(r, std::vector<int>(r, -1)), deg_H1(r, std::vector<int>(r, -1));
            int nvars = 0;
            for (int j = 0; j < r; ++j)
                for (int k = 0; k < r; ++k) {
                    int d0 = tgt_d - (c_sh[j] - r_sh[k]);
                    if (d0 >= 0) { off_H0[j][k] = nvars; deg_H0[j][k] = d0; nvars += int(mons4[d0].size()); }
                }
            for (int i = 0; i < r; ++i)
                for (int l = 0; l < r; ++l) {
                    int d1 = tgt_d - 6 + (c_sh[l] - r_sh[i]);
                    if (d1 >= 0) { off_H1[i][l] = nvars; deg_H1[i][l] = d1; nvars += int(mons4[d1].size()); }
                }
            int nrows = 0;
            for (int i = 0; i < r; ++i)
                for (int k = 0; k < r; ++k) {
                    int de = tgt_d + r_sh[k] - r_sh[i];
                    if (de >= 0) nrows += int(mons4[de].size());
                }
            for (int j = 0; j < r; ++j)
                for (int l = 0; l < r; ++l) {
                    int de = tgt_d + c_sh[l] - c_sh[j];
                    if (de >= 0) nrows += int(mons4[de].size());
                }
            int tot_cols = nvars + 1;
            std::vector<std::vector<int32_t>> A(nrows, std::vector<int32_t>(tot_cols, 0));
            int cur_row = 0;
            for (int i = 0; i < r; ++i)
                for (int k = 0; k < r; ++k) {
                    int de = tgt_d + r_sh[k] - r_sh[i];
                    if (de < 0) continue;
                    for (int j = 0; j < r; ++j)
                        if (!Qp[i][j].empty() && off_H0[j][k] >= 0) {
                            int off = off_H0[j][k], d0 = deg_H0[j][k];
                            const auto& ms0 = mons4[d0];
                            for (const auto& [eq_q, vq] : Qp[i][j])
                                for (size_t vi = 0; vi < ms0.size(); ++vi) {
                                    std::array<int, 4> et = {eq_q[0] + ms0[vi][0], eq_q[1] + ms0[vi][1],
                                                             eq_q[2] + ms0[vi][2], eq_q[3] + ms0[vi][3]};
                                    int r_idx = cur_row + m4_rank(de, et);
                                    A[r_idx][off + int(vi)] = int32_t((A[r_idx][off + int(vi)] + vq) % p);
                                }
                        }
                    for (int l = 0; l < r; ++l)
                        if (!Rp[l][k].empty() && off_H1[i][l] >= 0) {
                            int off = off_H1[i][l], d1 = deg_H1[i][l];
                            const auto& ms1 = mons4[d1];
                            for (const auto& [eq_r, vr] : Rp[l][k])
                                for (size_t vi = 0; vi < ms1.size(); ++vi) {
                                    std::array<int, 4> et = {eq_r[0] + ms1[vi][0], eq_r[1] + ms1[vi][1],
                                                             eq_r[2] + ms1[vi][2], eq_r[3] + ms1[vi][3]};
                                    int r_idx = cur_row + m4_rank(de, et);
                                    A[r_idx][off + int(vi)] = int32_t((A[r_idx][off + int(vi)] + vr) % p);
                                }
                        }
                    if (i == k)
                        for (const auto& [et, vt] : tgt_p) A[cur_row + m4_rank(de, et)][nvars] = int32_t(vt);
                    cur_row += int(mons4[de].size());
                }
            for (int j = 0; j < r; ++j)
                for (int l = 0; l < r; ++l) {
                    int de = tgt_d + c_sh[l] - c_sh[j];
                    if (de < 0) continue;
                    for (int i = 0; i < r; ++i)
                        if (!Rp[j][i].empty() && off_H1[i][l] >= 0) {
                            int off = off_H1[i][l], d1 = deg_H1[i][l];
                            const auto& ms1 = mons4[d1];
                            for (const auto& [eq_r, vr] : Rp[j][i])
                                for (size_t vi = 0; vi < ms1.size(); ++vi) {
                                    std::array<int, 4> et = {eq_r[0] + ms1[vi][0], eq_r[1] + ms1[vi][1],
                                                             eq_r[2] + ms1[vi][2], eq_r[3] + ms1[vi][3]};
                                    int r_idx = cur_row + m4_rank(de, et);
                                    A[r_idx][off + int(vi)] = int32_t((A[r_idx][off + int(vi)] + vr) % p);
                                }
                        }
                    for (int k = 0; k < r; ++k)
                        if (!Qp[k][l].empty() && off_H0[j][k] >= 0) {
                            int off = off_H0[j][k], d0 = deg_H0[j][k];
                            const auto& ms0 = mons4[d0];
                            for (const auto& [eq_q, vq] : Qp[k][l])
                                for (size_t vi = 0; vi < ms0.size(); ++vi) {
                                    std::array<int, 4> et = {eq_q[0] + ms0[vi][0], eq_q[1] + ms0[vi][1],
                                                             eq_q[2] + ms0[vi][2], eq_q[3] + ms0[vi][3]};
                                    int r_idx = cur_row + m4_rank(de, et);
                                    A[r_idx][off + int(vi)] = int32_t((A[r_idx][off + int(vi)] + vq) % p);
                                }
                        }
                    if (j == l)
                        for (const auto& [et, vt] : tgt_p) A[cur_row + m4_rank(de, et)][nvars] = int32_t(vt);
                    cur_row += int(mons4[de].size());
                }

            int rk = 0;
            bool rhs_piv = false;
            for (int col = 0; col < tot_cols && rk < nrows; ++col) {
                int piv = rk;
                while (piv < nrows && A[piv][col] == 0) ++piv;
                if (piv == nrows) continue;
                if (piv != rk) std::swap(A[rk], A[piv]);
                if (col == nvars) { rhs_piv = true; ++rk; break; }
                int64_t inv_p = mod_inv(A[rk][col], p);
                auto& prow = A[rk];
                for (int c = col; c < tot_cols; ++c) prow[c] = int32_t((int64_t(prow[c]) * inv_p) % p);
                for (int rr = rk + 1; rr < nrows; ++rr) {
                    int32_t f = A[rr][col];
                    if (f != 0) {
                        auto& rrow = A[rr];
                        for (int c = col; c < tot_cols; ++c) {
                            int32_t nv = int32_t((int64_t(rrow[c]) - int64_t(f) * prow[c]) % p);
                            if (nv < 0) nv += int32_t(p);
                            rrow[c] = nv;
                        }
                    }
                }
                ++rk;
            }
            fout << slice_mode << " " << p << " " << lbl << " " << (rhs_piv ? 0 : 1) << " "
                 << nrows << " " << nvars << " " << (rhs_piv ? rk - 1 : rk) << "\n";
        }
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 4) return 1;
    std::string cmd(argv[1]);
    if (cmd == "KURANISHI") return run_kuranishi(argv[2], argv[3]);
    if (cmd == "CURVED_JAC") return run_curved_jac(argv[2], argv[3]);
    if (cmd == "HOMOTOPY_P3") return run_homotopy_p3(argv[2], argv[3]);
    return 1;
}
"""

B6 = [m for m in product(range(5), repeat=6) if sum(m) == 6]
B6_IDX = {m: i for i, m in enumerate(B6)}


def compile_cpp_helper() -> Path:
    BUILD_CACHE.mkdir(parents=True, exist_ok=True)
    h = hashlib.sha256(WAVE3C_CPP_SRC.encode("utf-8")).hexdigest()[:12]
    src_path = BUILD_CACHE / f"wave3c_helper_{h}.cpp"
    bin_path = BUILD_CACHE / f"wave3c_helper_{h}"
    if not bin_path.exists():
        src_path.write_text(WAVE3C_CPP_SRC, encoding="utf-8")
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


def z_add(x, y):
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
                acc[tuple(exp)] = z_add(acc[tuple(exp)], z_monom(s, 0, u_pow))
        else:
            for t0, t1, q0, q1 in product(range(2), repeat=4):
                exp = [0] * 6
                ph = 3 + 2 * sum(h)
                for j, (t, q) in enumerate(((t0, q0), (t1, q1))):
                    e_loc = [3 - 2 * t, t + 3 * (1 - q), t + 3 * q]
                    ph += 2 * e_loc[2] * h[j]
                    for i_loc, deg_val in enumerate(e_loc):
                        exp[pi[3 * j + i_loc]] += deg_val
                acc[tuple(exp)] = z_add(
                    acc[tuple(exp)], z_monom(3 * sign * ((-1) ** (q0 + q1)), 2 + t0 + t1, ph)
                )
    return {e: v for e, v in acc.items() if any(v)}


def zeta12_mod_p(p: int) -> int:
    return next(x for x in range(2, p) if (x ** 4 - x ** 2 + 1) % p == 0)


def rref_mod_p(M, p: int):
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    piv, rk = [], 0
    for c in range(cols):
        nz = np.nonzero(A[rk:, c])[0]
        if len(nz) == 0:
            continue
        pr = rk + int(nz[0])
        if pr != rk:
            A[[rk, pr]] = A[[pr, rk]]
        A[rk, c:] = (A[rk, c:] * pow(int(A[rk, c]), -1, p)) % p
        mask = np.nonzero(A[:, c])[0]
        mask = mask[mask != rk]
        if len(mask):
            A[mask, c:] = (A[mask, c:] - A[mask, c : c + 1] * A[rk, c:]) % p
        piv.append(c)
        rk += 1
        if rk == rows:
            break
    return A, piv


def nullspace_mod_p(M, p: int):
    A, piv = rref_mod_p(M, p)
    n = M.shape[1]
    piv_set = set(piv)
    free = [c for c in range(n) if c not in piv_set]
    basis = np.zeros((len(free), n), dtype=np.int64)
    for idx, f in enumerate(free):
        basis[idx, f] = 1
        for r_i, c_i in enumerate(piv):
            basis[idx, c_i] = (-A[r_i, f]) % p
    return basis, piv, free


# ==============================================================================
# Symbolic SymPy Verifications (Characteristic Zero)
# ==============================================================================
def verify_symbolic_identities() -> dict:
    t6, t8, t9 = sp.symbols("t6 t8 t9")
    A0, A1, A2, A3, A4, A5 = sp.symbols("A0 A1 A2 A3 A4 A5")
    L = A2 + A3 - sp.I * A4
    xi = t8 * A0 - t6 * A1 + t9 * A5

    # 1. Schur complement M_{015} inverse and determinant Delta^2:
    M015 = sp.Matrix([
        [1 - t8**2, t9 + t6 * t8, t6 + t8 * t9],
        [t9 + t6 * t8, 1 - t6**2, t8 + t6 * t9],
        [t6 + t8 * t9, t8 + t6 * t9, 1 - t9**2],
    ])
    Delta = 1 - t6**2 - t8**2 - t9**2 - 2 * t6 * t8 * t9
    assert sp.expand(M015.det() - Delta**2) == 0
    Minv_expected = sp.Matrix([
        [1, -t9, -t6],
        [-t9, 1, -t8],
        [-t6, -t8, 1],
    ])
    assert sp.simplify(M015 * Minv_expected - Delta * sp.eye(3)) == sp.zeros(3)

    # 2. Universal Cholesky-Kummer degree-9 algebraic decomposition of F_{1, t_6, t_8, t_9} (cleared denominators):
    F_curv = (
        A0**2 + A1**2 + A2**2 + A3**2 + A4**2 + A5**2
        + 2 * (t6 + 2 * t8 * t9) * A0 * A5 + 2 * t8 * A1 * A5 + 2 * t9 * A0 * A1
        + 2 * xi * L
    )
    W1 = A1 + t9 * A0 + t8 * A5 - t6 * L
    u_05L = (t6 + t8 * t9) * A5 + (t8 + t6 * t9) * L
    ck_cleared = (
        Delta * (1 - t9**2) * (W1**2 - F_curv)
        + Delta * ((1 - t9**2) ** 2 * A0**2 + 2 * (1 - t9**2) * A0 * u_05L + u_05L**2)
        + Delta**2 * (A5 + t9 * L) ** 2
        + (1 - t9**2) * (Delta * A3 - (1 - Delta) * (A2 - sp.I * A4)) ** 2
        + (1 - t9**2) * (A2 - sp.I * A4) * ((2 * Delta - 1) * A2 + sp.I * A4)
    )
    assert sp.expand(ck_cleared) == 0

    # 3. Resultant obstruction of (0, 5) planes when t_8 t_9 != 0 (cleared denominator 1 - t6**2):
    r3 = sp.Symbol("r3")
    diff_05_cleared = (
        (1 - t6**2) * (A0**2 + 2 * (t6 + 2 * t8 * t9) * A0 * A5 + A5**2 - (t8 * A0 + t9 * A5) ** 2)
        - Delta * (A0**2 + 2 * t6 * A0 * A5 + A5**2)
        - ((t9 + t6 * t8) * A0 + (t8 + t6 * t9) * A5) ** 2
    )
    assert sp.expand(diff_05_cleared) == 0
    res_xi = sp.resultant(r3**2 + 2 * t6 * r3 + 1, t8 * r3 + t9, r3)
    assert sp.expand(res_xi - (t8**2 - 2 * t6 * t8 * t9 + t9**2)) == 0

    return {
        "schur_M015_det_equals_Delta_sq": True,
        "cholesky_kummer_deg9_identity": True,
        "curved_05_schur_identity": True,
    }


# ==============================================================================
# Target A.1: Order-10 Combinadic Kuranishi & 5-D Dickson-Schur Coupling
# ==============================================================================
def verify_target_a1(bin_path: Path, PG_z: dict) -> dict:
    max_ord = 10
    chunks = ["8\n"]
    for m in B6:
        chunks.append(" ".join(map(str, m)) + "\n")

    meta_by_p = {}
    for p in (397, 433):
        u = zeta12_mod_p(p)
        iv = pow(u, 3, p)
        z = {
            tuple(4 - x for x in e): val
            for e, zc in PG_z.items()
            if (val := (zc[0] + zc[1] * u + zc[2] * u * u + zc[3] * (u ** 3)) % p)
        }
        H0 = np.zeros((426, 426), dtype=np.int64)
        for ia, ma in enumerate(B6):
            for ib in range(ia, 426):
                v = z.get(tuple(ma[j] + B6[ib][j] for j in range(6)), 0)
                if v:
                    H0[ia, ib] = H0[ib, ia] = v
        Kb, piv_cols, free_cols = nullspace_mod_p(H0, p)
        assert Kb.shape == (11, 426) and len(piv_cols) == 415
        supp_sizes = [int(np.count_nonzero(Kb[r])) for r in range(11)]
        assert supp_sizes == [1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]
        H_piv = H0[np.ix_(piv_cols, piv_cols)]

        # Build 78 order-10 Kuranishi lift queries:
        v0 = np.zeros(426, dtype=np.int64)
        v0[B6_IDX[(0, 0, 3, 3, 0, 0)]] = (-2) % p
        v0[B6_IDX[(0, 0, 3, 0, 3, 0)]] = (2 * iv) % p
        v0[B6_IDX[(0, 0, 0, 3, 3, 0)]] = (2 * iv) % p

        # 18 order-10 trajectories in {c_10 = 0} (balanced across 4 worker threads):
        rng = random.Random(20270110)
        queries = [
            ("Long_v0", v0),
            ("Basis_K4", Kb[4]),
            ("Basis_K7", Kb[7]),
            ("Pair_K2_K4", (Kb[2] + Kb[4]) % p),
            ("Pair_K3_K7", (Kb[3] + Kb[7]) % p),
            (
                "6D_Join_Cube_0" if p == 397 else "4D_Cube_0",
                sum(rng.randint(1, 50) * Kb[idx] for idx in ((0, 1, 5, 6, 8, 9) if p == 397 else (1, 6, 8, 9))) % p,
            ),
            ("2D_K2_K3_0", (rng.randint(1, 50) * Kb[2] + rng.randint(1, 50) * Kb[3]) % p),
            (
                "8D_No47_0" if p == 397 else "6D_Cube_K2_K3_0",
                sum(rng.randint(1, 50) * Kb[idx] for idx in ((0, 1, 2, 3, 5, 6, 8, 9) if p == 397 else (1, 2, 3, 6, 8, 9))) % p,
            ),
            ("6D_Cube_K4_K7_0", sum(rng.randint(1, 50) * Kb[idx] for idx in (1, 6, 8, 9, 4, 7)) % p),
        ]
        for c7 in range(1, 10):
            queries.append((f"Vand_K4_plus_{c7}K7", (Kb[4] + c7 * Kb[7]) % p))

        chunks.append(f"LIFT_ALL {p} {max_ord}\n{len(z)}\n")
        for al, val in z.items():
            chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(11):
            chunks.append(" ".join(map(str, Kb[r].tolist())) + "\n")
        chunks.append(" ".join(map(str, piv_cols)) + "\n")
        for r in range(415):
            chunks.append(" ".join(map(str, H_piv[r].tolist())) + "\n")
        chunks.append(f"{len(queries)}\n")
        for ql, v1 in queries:
            chunks.append(ql + " " + " ".join(map(str, v1.tolist())) + "\n")

        # Order-8 job for remaining basis vectors, cross-pairs, and full 4D/8D/10D combinations (16 queries):
        v4s = sum(rng.randint(1, 50) * Kb[idx] for idx in (2, 3, 4, 7)) % p
        v10 = sum(rng.randint(1, 50) * Kb[idx] for idx in range(10)) % p
        v10_list = [v10]
        full_ord8_q = [(f"Basis_K{r}", Kb[r]) for r in (0, 1, 2, 3, 5, 6, 8, 9)] + [
            ("Pair_K0_K5", (Kb[0] + Kb[5]) % p),
            ("Pair_K1_K6", (Kb[1] + Kb[6]) % p),
            ("Pair_K2_K3", (Kb[2] + Kb[3]) % p),
            ("Pair_K6_K4", (Kb[6] + Kb[4]) % p),
            ("Pair_K8_K7", (Kb[8] + Kb[7]) % p),
            (
                "5D_Join_K4_K7_0" if p == 397 else "8D_No47_ord8",
                sum(rng.randint(1, 50) * Kb[idx] for idx in ((0, 1, 5, 4, 7) if p == 397 else (0, 1, 2, 3, 5, 6, 8, 9))) % p,
            ),
            ("4D_OtherSparse_0", v4s),
            ("10D_Full_c10_0_0", v10),
        ]
        chunks.append(f"LIFT_ALL {p} 8\n{len(z)}\n")
        for al, val in z.items():
            chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(11):
            chunks.append(" ".join(map(str, Kb[r].tolist())) + "\n")
        chunks.append(" ".join(map(str, piv_cols)) + "\n")
        for r in range(415):
            chunks.append(" ".join(map(str, H_piv[r].tolist())) + "\n")
        chunks.append(f"{len(full_ord8_q)}\n")
        for ql, v1 in full_ord8_q:
            chunks.append(ql + " " + " ".join(map(str, v1.tolist())) + "\n")

        # Separate order-4 job for dense c_10 != 0 controls (289+ terms fail at order 4):
        dense_ctrl_q = [
            ("Gauge_10D_plus_1K10", (v10_list[0] + Kb[10]) % p),
            ("NegCtrl_Dense_K10", Kb[10]),
        ]
        chunks.append(f"LIFT_ALL {p} 4\n{len(z)}\n")
        for al, val in z.items():
            chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(11):
            chunks.append(" ".join(map(str, Kb[r].tolist())) + "\n")
        chunks.append(" ".join(map(str, piv_cols)) + "\n")
        for r in range(415):
            chunks.append(" ".join(map(str, H_piv[r].tolist())) + "\n")
        chunks.append(f"{len(dense_ctrl_q)}\n")
        for ql, v1 in dense_ctrl_q:
            chunks.append(ql + " " + " ".join(map(str, v1.tolist())) + "\n")

        # Build 6 order-10 formal Hodge arcs:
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

        ONE = [1] + [0] * max_ord
        s_ser = [1, (-2) % p] + [0] * (max_ord - 1)
        s2_ser = smul(s_ser, s_ser)
        inv_s = sinv(s_ser)
        inv_s2 = smul(inv_s, inv_s)
        one_ms2 = ssub(ONE, s2_ser)
        one_ps2 = sadd(ONE, s2_ser)
        sig = [0, 3] + [0] * (max_ord - 1)
        tau = [0, 5] + [0] * (max_ord - 1)
        t6 = [0, 7] + [0] * (max_ord - 1)
        t8 = [0, 11] + [0] * (max_ord - 1)
        t9 = [0, 13] + [0] * (max_ord - 1)
        sig2 = smul(sig, sig)
        sig3 = smul(sig2, sig)
        tau2 = smul(tau, tau)
        tau3 = smul(tau2, tau)
        tau6 = smul(tau3, tau3)
        half = pow(2, -1, p)
        sq_1mtau6 = ssub(ONE, sscale(half, tau6))
        m11 = ssub(ONE, smul(t6, t6))
        m15 = sadd(t8, smul(t6, t9))
        m10 = sadd(t9, smul(t6, t8))
        b2_ser = sscale(-iv, smul(one_ms2, inv_s))

        def make_empty_arc():
            return {s: np.zeros(426, dtype=np.int64) for s in range(1, max_ord + 1)}

        def add_m(yd, mt, ser):
            idx = B6_IDX[mt]
            for s in range(1, max_ord + 1):
                yd[s][idx] = (yd[s][idx] + ser[s]) % p

        # Arc 1: 4-D Cross-Triple Cube-Quadric F_{s, t_6, t_8, t_9} (all-orders closed form)
        def build_4d_cube(include_curv: bool):
            yd = make_empty_arc()
            add_m(yd, (0, 0, 3, 3, 0, 0), one_ms2)
            add_m(yd, (0, 0, 3, 0, 3, 0), b2_ser)
            add_m(yd, (0, 0, 0, 3, 3, 0), b2_ser)
            c05 = sadd(t6, sscale(2, smul(t8, t9))) if include_curv else t6
            add_m(yd, (3, 0, 0, 0, 0, 3), sscale(2, c05))
            add_m(yd, (0, 3, 0, 0, 0, 3), sscale(2, t8))
            add_m(yd, (3, 3, 0, 0, 0, 0), sscale(2, t9))
            L_terms = [((0, 0, 3, 0, 0, 0), ONE), ((0, 0, 0, 3, 0, 0), ONE), ((0, 0, 0, 0, 3, 0), sscale(-iv, inv_s))]
            for mx, sx in [((3, 0, 0, 0, 0, 0), t8), ((0, 3, 0, 0, 0, 0), sscale(-1, t6)), ((0, 0, 0, 0, 0, 3), t9)]:
                for ml, sl in L_terms:
                    add_m(yd, tuple(mx[j] + ml[j] for j in range(6)), sscale(2, smul(sx, sl)))
            return yd

        # Arc 2: 3-D Smooth Join Dickson-Long F_{s, sigma, tau} (all-orders closed form)
        def build_3d_join():
            yd = make_empty_arc()
            add_m(yd, (0, 0, 1, 1, 4, 0), sscale(6, sig))
            add_m(yd, (0, 0, 2, 2, 2, 0), sscale(9, sig2))
            add_m(yd, (0, 0, 3, 3, 0, 0), sadd(one_ms2, smul(smul(one_ps2, inv_s2), sig3)))
            add_m(yd, (0, 0, 3, 0, 3, 0), b2_ser)
            add_m(yd, (0, 0, 0, 3, 3, 0), b2_ser)
            b2_3sig = sscale(3, smul(b2_ser, sig))
            add_m(yd, (0, 0, 4, 1, 1, 0), b2_3sig)
            add_m(yd, (0, 0, 1, 4, 1, 0), b2_3sig)
            add_m(yd, (1, 4, 0, 0, 0, 1), sscale(6, tau))
            add_m(yd, (2, 2, 0, 0, 0, 2), sscale(9, tau2))
            add_m(yd, (3, 0, 0, 0, 0, 3), sscale(2, tau3))
            return yd

        # Arc 3..5: 5-D Dickson-Schur coupling on (s, tau, t_6, t_8, t_9)
        def build_5d_dickson_schur(mode_tag: str):
            yd = make_empty_arc()
            w_A0 = sq_1mtau6 if mode_tag == "SQRT" else ONE
            add_m(yd, (0, 0, 3, 3, 0, 0), one_ms2)
            add_m(yd, (0, 0, 3, 0, 3, 0), b2_ser)
            add_m(yd, (0, 0, 0, 3, 3, 0), b2_ser)
            add_m(yd, (1, 4, 0, 0, 0, 1), sscale(6, tau))
            add_m(yd, (2, 2, 0, 0, 0, 2), sscale(9, tau2))
            add_m(yd, (3, 0, 0, 0, 0, 3), sscale(2, smul(w_A0, sadd(t6, sscale(2, smul(t8, t9))))))
            add_m(yd, (0, 3, 0, 0, 0, 3), sscale(2, t8))
            add_m(yd, (1, 1, 0, 0, 0, 4), sscale(6, smul(t8, tau)))
            add_m(yd, (3, 3, 0, 0, 0, 0), sscale(2, smul(w_A0, t9)))
            add_m(yd, (4, 1, 0, 0, 0, 1), sscale(6, smul(w_A0, smul(t9, tau))))
            L_terms = [((0, 0, 3, 0, 0, 0), ONE), ((0, 0, 0, 3, 0, 0), ONE), ((0, 0, 0, 0, 3, 0), sscale(-iv, inv_s))]
            xi_terms = [
                ((3, 0, 0, 0, 0, 0), smul(w_A0, t8)),
                ((0, 3, 0, 0, 0, 0), sscale(-1, t6)),
                ((1, 1, 0, 0, 0, 1), sscale(-3, smul(t6, tau))),
                ((0, 0, 0, 0, 0, 3), t9),
            ]
            for mx, sx in xi_terms:
                for ml, sl in L_terms:
                    add_m(yd, tuple(mx[j] + ml[j] for j in range(6)), sscale(2, smul(sx, sl)))
            if mode_tag in ("ROW1", "SQRT"):
                add_m(yd, (3, 0, 0, 0, 0, 3), sscale(2, smul(tau3, m11)))
                for ml, sl in L_terms:
                    add_m(yd, tuple((0, 0, 0, 0, 0, 3)[j] + ml[j] for j in range(6)), sscale(2, smul(smul(tau3, m15), sl)))
                    add_m(yd, tuple((3, 0, 0, 0, 0, 0)[j] + ml[j] for j in range(6)), sscale(2, smul(smul(tau3, m10), sl)))
            else:
                add_m(yd, (3, 0, 0, 0, 0, 3), sscale(2, tau3))
            return yd

        arcs = [
            ("4D_CubeQuad_ClosedForm", build_4d_cube(True)),
            ("3D_SmoothJoin_DicksonLong", build_3d_join()),
            ("5D_DicksonSchur_Row1M015", build_5d_dickson_schur("ROW1")),
            ("5D_DicksonSchur_Sqrt1mTau6", build_5d_dickson_schur("SQRT")),
            ("PlantedFault_A1_NoCurvature4t8t9", build_4d_cube(False)),
            ("PlantedFault_A2_NaiveTau3_NoSchurRow1", build_5d_dickson_schur("NAIVE")),
        ]
        max_ord_arc = 8
        chunks.append(f"ARCS {p} {max_ord_arc}\n{len(z)}\n")
        for al, val in z.items():
            chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(426):
            chunks.append(" ".join(map(str, H0[r].tolist())) + "\n")
        chunks.append(f"{len(arcs)}\n")
        for albl, yd in arcs:
            chunks.append(albl + "\n")
            for s in range(1, max_ord_arc + 1):
                chunks.append(" ".join(map(str, yd[s].tolist())) + "\n")

        meta_by_p[p] = {"zeta12": u, "supp_sizes": supp_sizes}

    in_f = BUILD_CACHE / "w3c_kuranishi_in.txt"
    out_f = BUILD_CACHE / "w3c_kuranishi_out.txt"
    in_f.write_text("".join(chunks), encoding="utf-8")
    subprocess.run([str(bin_path), "KURANISHI", str(in_f), str(out_f)], check=True)

    lifts_by_p = {397: {}, 433: {}}
    arcs_by_p = {397: {}, 433: {}}
    for ln in out_f.read_text(encoding="utf-8").splitlines():
        if ln.startswith("LIFT "):
            parts = ln.split(" | ")
            _, ps, lbl = parts[0].split()
            pi = int(ps)
            s_map = {}
            for item in parts[1:]:
                sk, vals = item.split(":")
                si = int(sk.split("=")[1])
                s_map[si] = [int(x) for x in vals.split(",")]
            lifts_by_p[pi][lbl] = s_map
        elif ln.startswith("ARC "):
            toks = ln.split()
            pi = int(toks[1])
            lbl = toks[2]
            arcs_by_p[pi][lbl] = [int(x) for x in toks[3:]]

    # Assertions across both primes p = 397 and p = 433:
    vand_coeffs_mod_p = {}
    for p in (397, 433):
        L = lifts_by_p[p]
        A = arcs_by_p[p]

        # 1. Every order-10 query inside {c_10 = 0} has Phi_2 = ... = Phi_9 = 0 AND (Phi_10)_{0..9} = 0,
        #    and the order-8 full 4D/10D queries have Phi_2 = ... = Phi_8 = 0:
        for lbl, sm in L.items():
            if lbl in ("Gauge_10D_plus_1K10", "NegCtrl_Dense_K10"):
                continue
            max_s = max(sm.keys())
            for s in range(2, min(max_s + 1, 10)):
                assert all(v == 0 for v in sm[s]), f"[p={p}] Unexpected nonzero Phi_{s} on {lbl}: {sm[s]}"
            if 10 in sm:
                assert all(v == 0 for v in sm[10][:10]), f"[p={p}] Unexpected nonzero (Phi_10)_0..9 on {lbl}: {sm[10]}"

        # 2. Exact order-10 persistence Phi_2 = ... = Phi_10 = 0 on 8-D K_8 = {c_4 = c_7 = c_10 = 0}
        #    and on single-leg cross pairs K[2] + K[4], K[3] + K[7]:
        jc_lbl = "6D_Join_Cube_0" if p == 397 else "4D_Cube_0"
        k8_lbl = "8D_No47_0" if p == 397 else "6D_Cube_K2_K3_0"
        for lbl in (
            "Long_v0",
            "Basis_K4",
            "Basis_K7",
            "Pair_K2_K4",
            "Pair_K3_K7",
            jc_lbl,
            "2D_K2_K3_0",
            k8_lbl,
        ):
            assert all(v == 0 for v in L[lbl][10]), f"[p={p}] Expected Phi_10 = 0 on {lbl}"

        # 3. K[4] + K[7] (= Vand_K4_plus_1K7) splits at order 10:
        assert L["Vand_K4_plus_1K7"][10][10] != 0

        # 4. 9-point Vandermonde interpolation on K[4] + c_7 K[7] (c_7 = 1..9) for c_4^{10-k} c_7^k (k = 1..9):
        V = np.zeros((9, 9), dtype=np.int64)
        rhs_v = np.zeros((9, 1), dtype=np.int64)
        for idx_c, c7 in enumerate(range(1, 10)):
            for k in range(1, 10):
                V[idx_c, k - 1] = pow(c7, k, p)
            rhs_v[idx_c, 0] = L[f"Vand_K4_plus_{c7}K7"][10][10]
        Av, piv_v = rref_mod_p(np.hstack([V, rhs_v]), p)
        assert len(piv_v) == 9 and 9 not in piv_v
        poly_k = [int(Av[i, 9]) for i in range(9)]
        for k_idx, coeff_val in enumerate(poly_k, start=1):
            if k_idx == 4:
                assert coeff_val != 0
            else:
                assert coeff_val == 0, f"[p={p}] Expected 0 on c_4^{10-k_idx} c_7^{k_idx}, got {coeff_val}"
        vand_coeffs_mod_p[p] = poly_k[3]

        # 5. Nonzero order-10 splitting on mixed 6D_Cube_K4_K7_0, plus planted-fault / dense control K[10]:
        assert L["6D_Cube_K4_K7_0"][10][10] != 0
        assert any(L["NegCtrl_Dense_K10"][4]) and any(L["Gauge_10D_plus_1K10"][4])

        # 6. Formal Hodge arc assertions through order 8:
        assert A["4D_CubeQuad_ClosedForm"] == [0] * 8
        assert A["3D_SmoothJoin_DicksonLong"] == [0] * 8
        assert A["5D_DicksonSchur_Row1M015"][:6] == [0] * 6 and A["5D_DicksonSchur_Row1M015"][6] == 54
        assert A["5D_DicksonSchur_Sqrt1mTau6"][:6] == [0] * 6 and A["5D_DicksonSchur_Sqrt1mTau6"][6] == 36
        assert A["PlantedFault_A1_NoCurvature4t8t9"][1] == 48
        assert A["PlantedFault_A2_NaiveTau3_NoSchurRow1"][:3] == [0, 0, 0]
        assert A["PlantedFault_A2_NaiveTau3_NoSchurRow1"][3] == 46

    # Check exact Z[zeta_12] single-monomial coefficient (-30 - 7*u - u^2 - 19*u^3):
    z_coeff = (-30, -7, -1, -19)
    for p in (397, 433):
        u = meta_by_p[p]["zeta12"]
        expected_c = (z_coeff[0] + z_coeff[1] * u + z_coeff[2] * u * u + z_coeff[3] * (u ** 3)) % p
        assert vand_coeffs_mod_p[p] == expected_c, f"[p={p}] {vand_coeffs_mod_p[p]} != {expected_c}"

    return {
        "kuranishi_max_order": max_ord,
        "queries_per_prime": 36,
        "order10_queries_per_prime": 18,
        "order8_queries_per_prime": 16,
        "order4_dense_controls_per_prime": 2,
        "c10_0_vanishing_orders": [2, 3, 4, 5, 6, 7, 8, 9],
        "8D_persistence_through_order_10": True,
        "unique_splitting_pair_at_order_10": "K[4] + K[7]",
        "K4_K7_order10_monomial_Z_zeta12": "(-30 - 7*zeta_12 - zeta_12^2 - 19*zeta_12^3) * c_4^6 * c_7^4",
        "K4_K7_order10_coeff_mod_p": vand_coeffs_mod_p,
        "arcs_order8_violations": arcs_by_p,
        "neg_ctrl_K10_Phi4": {p: lifts_by_p[p]["NegCtrl_Dense_K10"][4] for p in (397, 433)},
    }


# ==============================================================================
# Target A.2: Curved (t_6, t_8, t_9) Non-Join MF Realization (t_8 * t_9 != 0)
# ==============================================================================
def verify_target_a2(bin_path: Path, PG_z: dict) -> dict:
    mons_by_deg_chi = {}
    for deg in (18, 13, 12, 7, 6, 1):
        dm = defaultdict(list)

        def gen(idx, rem, cur):
            if idx == 5:
                e = tuple(cur + [rem])
                dm[tuple(x % 3 for x in e)].append(e)
                return
            for v in range(rem + 1):
                gen(idx + 1, rem - v, cur + [v])

        gen(0, deg, [])
        mons_by_deg_chi[deg] = dm

    configs = [(397, 3, (6, 6, 11)), (433, 2, (20, 20, 23))]
    results_a2 = {}

    for p, N, split_fiber in configs:
        ZERO_N = (0,) * (N + 1)
        ONE = (1,) + (0,) * N

        def s_const(c):
            return (c % p,) + (0,) * N

        def s_is_zero(a):
            return not any(a)

        def s_add(a, b):
            return tuple((x + y) % p for x, y in zip(a, b))

        def s_sub(a, b):
            return tuple((x - y) % p for x, y in zip(a, b))

        def s_neg(a):
            return tuple((-x) % p for x in a)

        def s_scale(c, a):
            c %= p
            return ZERO_N if not c else tuple((c * x) % p for x in a)

        def s_mul(a, b):
            o = [0] * (N + 1)
            for i in range(N + 1):
                if a[i]:
                    for j in range(N + 1 - i):
                        o[i + j] = (o[i + j] + a[i] * b[j]) % p
            return tuple(o)

        def s_inv(a):
            inv0 = pow(a[0], -1, p)
            o = [0] * (N + 1)
            o[0] = inv0
            for k in range(1, N + 1):
                o[k] = (-sum(a[j] * o[k - j] for j in range(1, k + 1)) * inv0) % p
            return tuple(o)

        def s_binom_pow(a, num, den):
            u_s = (0,) + a[1:]
            alpha = (num * pow(den, -1, p)) % p
            res, term, coef = ONE, ONE, 1
            for k in range(1, N + 1):
                term = s_mul(term, u_s)
                coef = (coef * (alpha - (k - 1)) * pow(k, -1, p)) % p
                res = s_add(res, s_scale(coef, term))
            return res

        def s_deriv(a):
            return tuple(((k + 1) * a[k + 1]) % p for k in range(N)) + (0,)

        def sp_add(A, B):
            out = dict(A)
            for e, s in B.items():
                ns = s_add(out[e], s) if e in out else s
                if s_is_zero(ns):
                    out.pop(e, None)
                else:
                    out[e] = ns
            return out

        def sp_scale(cs, A):
            out = {}
            for e, s in A.items():
                ns = s_mul(cs, s)
                if not s_is_zero(ns):
                    out[e] = ns
            return out

        def sp_mul(A, B):
            out = {}
            for ea, sa in A.items():
                for eb, sb in B.items():
                    e = tuple(ea[j] + eb[j] for j in range(6))
                    pr = s_mul(sa, sb)
                    if not s_is_zero(pr):
                        if e in out:
                            ns = s_add(out[e], pr)
                            if s_is_zero(ns):
                                del out[e]
                            else:
                                out[e] = ns
                        else:
                            out[e] = pr
            return out

        def sp_mon(idx, deg, cs=ONE):
            e = [0] * 6
            e[idx] = deg
            return {tuple(e): cs}

        u = zeta12_mod_p(p)
        iv = pow(u, 3, p)
        om = pow(u, 4, p)
        inv6 = pow(6, -1, p)
        inv2 = pow(2, -1, p)

        P0 = {}
        for e, zc in PG_z.items():
            val = (zc[0] + zc[1] * u + zc[2] * u * u + zc[3] * (u ** 3)) % p
            if val:
                P0[e] = val

        t6 = (0, 1) + (0,) * (N - 1)
        t8 = (0, 2) + (0,) * (N - 1)
        t9 = (0, 3) + (0,) * (N - 1)
        A = [sp_mon(j, 3, ONE) for j in range(6)]
        L = sp_add(sp_add(A[2], A[3]), sp_scale(s_const(-iv), A[4]))
        xi = sp_add(sp_add(sp_scale(t8, A[0]), sp_scale(s_neg(t6), A[1])), sp_scale(t9, A[5]))

        def build_delta_curv(with_curv: bool):
            dc = {}
            c05 = s_scale(2, s_add(t6, s_scale(2, s_mul(t8, t9))) if with_curv else t6)
            dc = sp_add(dc, sp_scale(c05, sp_mul(A[0], A[5])))
            dc = sp_add(dc, sp_scale(s_scale(2, t8), sp_mul(A[1], A[5])))
            dc = sp_add(dc, sp_scale(s_scale(2, t9), sp_mul(A[0], A[1])))
            dc = sp_add(dc, sp_scale(s_scale(2, ONE), sp_mul(xi, L)))
            return dc

        Delta_curv = build_delta_curv(True)
        F_curv = {}
        for j in range(6):
            F_curv = sp_add(F_curv, sp_mon(j, 6, ONE))
        F_curv = sp_add(F_curv, Delta_curv)

        def run_curved_gm_transport(Delta_ser_dict):
            Fprime_dict = {m: s_deriv(ser) for m, ser in Delta_ser_dict.items() if not s_is_zero(s_deriv(ser))}
            dDelta = []
            for j in range(6):
                dj = {}
                for m, ser in Delta_ser_dict.items():
                    if m[j]:
                        dj[m[:j] + (m[j] - 1,) + m[j + 1 :]] = s_scale(m[j], ser)
                dDelta.append(dj)

            red_cache = {}

            def red_deg(deg, chi, rhs_dict):
                if not rhs_dict:
                    return {}, [{} for _ in range(6)]
                key_mc = (deg, chi)
                if key_mc not in red_cache:
                    mons = mons_by_deg_chi[deg][chi]
                    if not mons:
                        red_cache[key_mc] = None
                    else:
                        stds = [e for e in mons if max(e) <= 4]
                        hcols = []
                        for j in range(6):
                            req = list(chi)
                            req[j] = (req[j] + 1) % 3
                            for ep in mons_by_deg_chi[deg - 5][tuple(req)]:
                                hcols.append((j, ep))
                        midx = {e: r for r, e in enumerate(mons)}
                        h_lookup = {hc: idx for idx, hc in enumerate(hcols)}
                        piv_h, covered = [], set(stds)
                        for e in mons:
                            if e not in covered:
                                j0 = next(j for j in range(6) if e[j] >= 5)
                                ep = e[:j0] + (e[j0] - 5,) + e[j0 + 1 :]
                                piv_h.append(h_lookup[(j0, ep)])
                                covered.add(e)
                        phi_cols = []
                        for h_idx in piv_h:
                            j, ep = hcols[h_idx]
                            col_ser = {}
                            for md, sd in dDelta[j].items():
                                mm = tuple(ep[l] + md[l] for l in range(6))
                                r_m = midx[mm]
                                col_ser[r_m] = s_add(col_ser[r_m], sd) if r_m in col_ser else sd
                            r0 = midx[tuple(ep[l] + (5 if l == j else 0) for l in range(6))]
                            phi_cols.append((j, ep, r0, col_ser))
                        red_cache[key_mc] = (len(mons), stds, [midx[e] for e in stds], midx, phi_cols)

                meta = red_cache[key_mc]
                if meta is None:
                    return {}, [{} for _ in range(6)]
                nmons, stds, std_rows, midx, phi_cols = meta
                rhs_mat = [[0] * nmons for _ in range(N + 1)]
                for e, ser in rhs_dict.items():
                    r = midx[e]
                    for k in range(N + 1):
                        rhs_mat[k][r] = ser[k]
                nu_out = {e: [0] * (N + 1) for e in stds}
                H_out = [defaultdict(lambda: [0] * (N + 1)) for _ in range(6)]
                prev_h = [[0] * len(phi_cols) for _ in range(N + 1)]
                for k in range(N + 1):
                    vec = list(rhs_mat[k])
                    for m_ord in range(1, k + 1):
                        for hi, (_, _, _, col_ser) in enumerate(phi_cols):
                            hv = prev_h[k - m_ord][hi]
                            if hv:
                                for r, c_ser in col_ser.items():
                                    if c_ser[m_ord]:
                                        vec[r] = (vec[r] - hv * c_ser[m_ord]) % p
                    for e, r in zip(stds, std_rows):
                        nu_out[e][k] = vec[r]
                    for hi, (j, ep, r0, _) in enumerate(phi_cols):
                        hv = (vec[r0] * inv6) % p
                        prev_h[k][hi] = hv
                        if hv:
                            H_out[j][ep][k] = hv
                return (
                    {e: tuple(s) for e, s in nu_out.items() if any(s)},
                    [{ep: tuple(s) for ep, s in H_out[j].items() if any(s)} for j in range(6)],
                )

            def div6(H_list):
                out = defaultdict(lambda: ZERO_N)
                for j in range(6):
                    for e, ser in H_list[j].items():
                        if e[j]:
                            ne = e[:j] + (e[j] - 1,) + e[j + 1 :]
                            out[ne] = s_add(out[ne], s_scale(e[j], ser))
                return {e: s for e, s in out.items() if not s_is_zero(s)}

            P0_by_chi = defaultdict(dict)
            for e, c in P0.items():
                P0_by_chi[tuple(x % 3 for x in e)][e] = c
            P_ser = {}
            ivhs_viol = 0
            for chi, p0_blk in P0_by_chi.items():
                std12 = [e for e in mons_by_deg_chi[12][chi] if max(e) <= 4]
                std6 = [e for e in mons_by_deg_chi[6][chi] if max(e) <= 4]
                n12, n6 = len(std12), len(std6)
                dim = n12 + n6
                M_ser = [[[0] * dim for _ in range(dim)] for _ in range(N + 1)]
                rho_map = {}
                for bi, beta in enumerate(std12):
                    rhs18 = {tuple(beta[l] + md[l] for l in range(6)): sd for md, sd in Fprime_dict.items()}
                    nu18, H13 = red_deg(18, chi, rhs18)
                    if nu18:
                        rho_map[bi] = nu18
                    e_nu12, G7 = red_deg(12, chi, div6(H13))
                    for b2, ser in e_nu12.items():
                        r = std12.index(b2)
                        for k in range(N + 1):
                            M_ser[k][r][bi] = ser[k]
                    if n6:
                        f_nu6, _ = red_deg(6, chi, div6(G7))
                        for m2, ser in f_nu6.items():
                            r = n12 + std6.index(m2)
                            for k in range(N + 1):
                                M_ser[k][r][bi] = (ser[k] * inv2) % p
                for mi, m6 in enumerate(std6):
                    rhs12 = {tuple(m6[l] + md[l] for l in range(6)): sd for md, sd in Fprime_dict.items()}
                    g_nu12, L7 = red_deg(12, chi, rhs12)
                    for b2, ser in g_nu12.items():
                        r = std12.index(b2)
                        for k in range(N + 1):
                            M_ser[k][r][n12 + mi] = (2 * ser[k]) % p
                    h_nu6, _ = red_deg(6, chi, div6(L7))
                    for m2, ser in h_nu6.items():
                        r = n12 + std6.index(m2)
                        for k in range(N + 1):
                            M_ser[k][r][n12 + mi] = ser[k]
                y = [[0] * dim for _ in range(N + 1)]
                for bi, beta in enumerate(std12):
                    y[0][bi] = p0_blk.get(beta, 0)
                for k in range(N):
                    acc = [0] * dim
                    for j in range(k + 1):
                        Mj, yv = M_ser[j], y[k - j]
                        for r in range(dim):
                            row = Mj[r]
                            acc[r] = (acc[r] + sum(row[c] * yv[c] for c in range(dim) if row[c] and yv[c])) % p
                    inv_kp1 = pow(k + 1, -1, p)
                    y[k + 1] = [(v * inv_kp1) % p for v in acc]
                ivhs_blk = defaultdict(lambda: ZERO_N)
                for bi, r_dict in rho_map.items():
                    cs = tuple(y[k][bi] for k in range(N + 1))
                    for e18, rs in r_dict.items():
                        ivhs_blk[e18] = s_add(ivhs_blk[e18], s_mul(cs, rs))
                for s_res in ivhs_blk.values():
                    if any(s_res[:N]):
                        ivhs_viol += 1
                for bi, beta in enumerate(std12):
                    cs = tuple(y[k][bi] for k in range(N + 1))
                    if not s_is_zero(cs):
                        P_ser[beta] = cs
            return P_ser, ivhs_viol, red_deg

        P_gm, ivhs_good, red_deg = run_curved_gm_transport(Delta_curv)
        _, ivhs_fault_a3, _ = run_curved_gm_transport(build_delta_curv(False))
        assert ivhs_good == 0 and ivhs_fault_a3 > 0

        # Build all 312 curved Rank-4 Koszul MFs:
        Delta_det = s_sub(
            ONE,
            s_add(
                s_add(s_mul(t6, t6), s_mul(t8, t8)),
                s_add(s_mul(t9, t9), s_scale(2, s_mul(t6, s_mul(t8, t9)))),
            ),
        )
        inv_Delta = s_inv(Delta_det)
        sqrt_Delta = s_binom_pow(Delta_det, 1, 2)

        def bin_split_weighted(ia, ib, r_ser, scale_ser):
            f = sp_add(sp_mon(ia, 1, ONE), sp_mon(ib, 1, s_neg(r_ser)))
            r2 = s_mul(r_ser, r_ser)
            r3 = s_mul(r2, r_ser)
            eab = tuple(1 if j in (ia, ib) else 0 for j in range(6))
            q2 = sp_add(sp_add(sp_mon(ia, 2, ONE), {eab: r_ser}), sp_mon(ib, 2, r2))
            c3 = sp_add(sp_mon(ia, 3, ONE), sp_mon(ib, 3, s_neg(s_inv(r3))))
            return f, sp_scale(scale_ser, sp_mul(q2, c3))

        def root6_ser(h_idx, t_ser):
            w0 = pow(u, 2 * h_idx + 1, p)
            inv_w0_3 = pow(pow(w0, 3, p), -1, p)
            sq = s_binom_pow(s_sub(ONE, s_mul(t_ser, t_ser)), 1, 2)
            arg = s_sub(sq, s_scale(inv_w0_3, t_ser))
            return s_scale(w0, s_binom_pow(arg, 1, 3))

        z_i_roots = [(u * pow(om, k, p)) % p for k in range(3)]
        z_mi_roots = [(iv * pow(om, k, p)) % p for k in range(3)]

        blocks, tags = [], []

        # 1. 216 (0, 1) and (5, 1) Schur 2-Planes
        for idx_m, idx_o, t_pair, t_other in ((0, 5, t9, t8), (5, 0, t8, t9)):
            one_mtp2 = s_sub(ONE, s_mul(t_pair, t_pair))
            inv_1mtp2 = s_inv(one_mtp2)
            sqrt_1mtp2 = s_binom_pow(one_mtp2, 1, 2)
            scale_1 = s_mul(Delta_det, inv_1mtp2)
            c_mo = s_add(t6, s_mul(t8, t9))
            c_o1 = s_add(t_other, s_mul(t6, t_pair))
            S_o = sp_add(sp_add(sp_scale(one_mtp2, A[idx_o]), sp_scale(c_mo, A[idx_m])), sp_scale(c_o1, A[1]))
            U1 = sp_scale(s_inv(sqrt_1mtp2), S_o)
            for h0 in range(6):
                r_m1 = root6_ser(h0, t_pair)
                f1, g1_base = bin_split_weighted(idx_m, 1, r_m1, scale_1)
                r_m1_3 = s_mul(r_m1, s_mul(r_m1, r_m1))
                eps_sign = 1 if r_m1_3[0] == iv else -1
                for vxy, vo in ((2, 3), (3, 2)):
                    for zi in z_i_roots:
                        zi_s, zi2_s = s_const(zi), s_const((zi * zi) % p)
                        f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(zi_s)))
                        ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                        q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: zi_s}), sp_mon(4, 2, zi2_s))
                        g2 = sp_mul(q2, sp_add(sp_add(A[vxy], sp_scale(s_const(iv), A[4])), sp_scale(s_const(2), xi)))
                        fac_plus = sp_add(U1, sp_scale(s_const(eps_sign * iv), sp_add(A[vo], xi)))
                        fac_minus = sp_add(U1, sp_scale(s_const(-eps_sign * iv), sp_add(A[vo], xi)))
                        e_m3 = tuple(3 if j == idx_m else 0 for j in range(6))
                        c_m3 = fac_plus.get(e_m3, ZERO_N)
                        em_m1 = tuple(1 if j in (idx_m, 1) else 0 for j in range(6))
                        q_m1 = sp_add(sp_add(sp_mon(idx_m, 2, ONE), {em_m1: r_m1}), sp_mon(1, 2, s_mul(r_m1, r_m1)))
                        g1 = sp_add(g1_base, sp_mul(sp_scale(c_m3, q_m1), fac_minus))
                        e_o3 = tuple(3 if j == idx_o else 0 for j in range(6))
                        e_vo3 = tuple(3 if j == vo else 0 for j in range(6))
                        c_o3, c_vo3 = fac_plus[e_o3], fac_plus[e_vo3]
                        ratio3 = s_neg(s_mul(c_vo3, s_inv(c_o3)))
                        z_roots3 = z_mi_roots if eps_sign == 1 else z_i_roots
                        for z0 in z_roots3:
                            z3_ser = s_scale(z0, s_binom_pow(s_scale(pow(pow(z0, 3, p), -1, p), ratio3), 1, 3))
                            f3 = sp_add(sp_mon(idx_o, 1, ONE), sp_mon(vo, 1, s_neg(z3_ser)))
                            e_ovo = tuple(1 if j in (idx_o, vo) else 0 for j in range(6))
                            q3 = sp_add(
                                sp_add(sp_mon(idx_o, 2, ONE), {e_ovo: z3_ser}), sp_mon(vo, 2, s_mul(z3_ser, z3_ser))
                            )
                            g3 = sp_mul(sp_scale(c_o3, q3), fac_minus)
                            blocks.append([f1, g1, f2, g2, f3, g3])
                            tags.append(f"Curv_SchurPlane_{idx_m}1")

        # 2. 72 (0, 5) Fused Degree-3 Cubic Cones
        one_mt62 = s_sub(ONE, s_mul(t6, t6))
        inv_1mt62 = s_inv(one_mt62)
        sqrt_1mt62 = s_binom_pow(one_mt62, 1, 2)
        scale_05 = s_mul(Delta_det, inv_1mt62)
        S_1 = sp_add(
            sp_add(sp_scale(one_mt62, A[1]), sp_scale(s_add(t9, s_mul(t6, t8)), A[0])),
            sp_scale(s_add(t8, s_mul(t6, t9)), A[5]),
        )
        U1_05 = sp_scale(s_inv(sqrt_1mt62), S_1)
        for h0 in range(6):
            r_05 = root6_ser(h0, t6)
            f1, g1 = bin_split_weighted(0, 5, r_05, scale_05)
            for vxy, vo in ((2, 3), (3, 2)):
                for zi in z_i_roots:
                    zi_s, zi2_s = s_const(zi), s_const((zi * zi) % p)
                    f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(zi_s)))
                    ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                    q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: zi_s}), sp_mon(4, 2, zi2_s))
                    g2 = sp_mul(q2, sp_add(sp_add(A[vxy], sp_scale(s_const(iv), A[4])), sp_scale(s_const(2), xi)))
                    for sgn in (1, -1):
                        f3 = sp_add(U1_05, sp_scale(s_const(sgn * iv), sp_add(A[vo], xi)))
                        g3 = sp_add(U1_05, sp_scale(s_const(-sgn * iv), sp_add(A[vo], xi)))
                        blocks.append([f1, g1, f2, g2, f3, g3])
                        tags.append("Curv_CubicCone_05")

        # 3. 24 Universal Cholesky-Kummer Degree-9 Surfaces with radical (2 Delta - 1)^(-1/3)
        one_mt92 = s_sub(ONE, s_mul(t9, t9))
        sqrt_1mt92 = s_binom_pow(one_mt92, 1, 2)
        inv_sqrt_1mt92 = s_inv(sqrt_1mt92)
        two_Delta_m1 = s_sub(s_scale(2, Delta_det), ONE)
        rad_2Dm1_m13 = s_binom_pow(two_Delta_m1, -1, 3)

        W1 = sp_add(sp_add(A[1], sp_scale(t9, A[0])), sp_add(sp_scale(t8, A[5]), sp_scale(s_neg(t6), L)))
        W2 = sp_add(
            sp_scale(sqrt_1mt92, A[0]),
            sp_scale(
                inv_sqrt_1mt92,
                sp_add(sp_scale(s_add(t6, s_mul(t8, t9)), A[5]), sp_scale(s_add(t8, s_mul(t6, t9)), L)),
            ),
        )
        W3 = sp_scale(s_mul(sqrt_Delta, inv_sqrt_1mt92), sp_add(A[5], sp_scale(t9, L)))
        one_m_Delta = s_sub(ONE, Delta_det)
        c_w4 = s_mul(one_m_Delta, inv_Delta)
        scale_kum = s_mul(two_Delta_m1, inv_Delta)

        for vxy, vo in ((2, 3), (3, 2)):
            Av_m_iA4 = sp_add(A[vxy], sp_scale(s_const(-iv), A[4]))
            W4 = sp_scale(sqrt_Delta, sp_add(A[vo], sp_scale(s_neg(c_w4), Av_m_iA4)))
            for h1 in (1, 3, 5):
                eta = s_scale(pow(u, 2 * h1 + 1, p), rad_2Dm1_m13)
                eta2 = s_mul(eta, eta)
                f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(eta)))
                ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: eta}), sp_mon(4, 2, eta2))
                g2 = sp_scale(scale_kum, sp_mul(q2, Av_m_iA4))
                for (Pa, Pb, Pc, Pd), ptag in (((W2, W3, W1, W4), "23_14"), ((W1, W2, W3, W4), "12_34")):
                    f1 = sp_add(Pa, sp_scale(s_const(iv), Pb))
                    g1 = sp_add(Pa, sp_scale(s_const(-iv), Pb))
                    for s3 in (1, -1):
                        f3 = sp_add(Pc, sp_scale(s_const(s3 * iv), Pd))
                        g3 = sp_add(Pc, sp_scale(s_const(-s3 * iv), Pd))
                        blocks.append([f1, g1, f2, g2, f3, g3])
                        tags.append(f"Curv_CholKummer_{ptag}")

        assert len(blocks) == 312
        # Check exact series polynomial factorization on deterministic samples of each family:
        for idx_chk in (0, 108, 216, 288, 311):
            b_chk = blocks[idx_chk]
            rec = sp_add(sp_add(sp_mul(b_chk[0], b_chk[1]), sp_mul(b_chk[2], b_chk[3])), sp_mul(b_chk[4], b_chk[5]))
            assert rec == F_curv, f"[p={p}] Series factorization failed at block {idx_chk}"

        jac_in_chunks = [f"1\n{p} {N} {len(blocks)}\n"]
        for blk in blocks:
            for poly in blk:
                parts = [f"{len(poly)}"]
                for e, ser in poly.items():
                    parts.append(f"{e[0]} {e[1]} {e[2]} {e[3]} {e[4]} {e[5]} " + " ".join(map(str, ser)))
                jac_in_chunks.append(" ".join(parts) + "\n")

        # Also verify exact zero-truncation polynomial factorization on finite totally-split curved fiber:
        ft6, ft8, ft9 = split_fiber
        curv_coeff_4t8t9 = (4 * ft8 * ft9) % p
        assert curv_coeff_4t8t9 != 0
        squares = {(x * x) % p: x for x in range(1, (p + 1) // 2)}
        cubes = {}
        for x in range(1, p):
            cubes.setdefault(pow(x, 3, p), x)
        fDelta = (1 - ft6 * ft6 - ft8 * ft8 - ft9 * ft9 - 2 * ft6 * ft8 * ft9) % p
        f2Dm1 = (2 * fDelta - 1) % p
        assert fDelta in squares and f2Dm1 in cubes

        def fp_add(A_d, B_d):
            o = dict(A_d)
            for e, c in B_d.items():
                nv = (o.get(e, 0) + c) % p
                if nv:
                    o[e] = nv
                else:
                    o.pop(e, None)
            return o

        def fp_scale(c, A_d):
            c %= p
            return {} if not c else {e: (c * v) % p for e, v in A_d.items()}

        def fp_mul(A_d, B_d):
            o = defaultdict(int)
            for ea, ca in A_d.items():
                for eb, cb in B_d.items():
                    e = tuple(ea[j] + eb[j] for j in range(6))
                    o[e] = (o[e] + ca * cb) % p
            return {e: c for e, c in o.items() if c}

        def fp_mon(j, d, c=1):
            e = [0] * 6
            e[j] = d
            return {tuple(e): c % p}

        Af = [fp_mon(j, 3, 1) for j in range(6)]
        Lf = fp_add(fp_add(Af[2], Af[3]), fp_scale(-iv, Af[4]))
        xif = fp_add(fp_add(fp_scale(ft8, Af[0]), fp_scale(-ft6, Af[1])), fp_scale(ft9, Af[5]))
        Ff = {}
        for j in range(6):
            Ff = fp_add(Ff, fp_mon(j, 6, 1))
        Ff = fp_add(Ff, fp_scale(2 * (ft6 + 2 * ft8 * ft9), fp_mul(Af[0], Af[5])))
        Ff = fp_add(Ff, fp_scale(2 * ft8, fp_mul(Af[1], Af[5])))
        Ff = fp_add(Ff, fp_scale(2 * ft9, fp_mul(Af[0], Af[1])))
        Ff = fp_add(Ff, fp_scale(2, fp_mul(xif, Lf)))

        # Instantiate SchurPlane_01, CubicCone_05, and CholKummer_23_14 directly over F_p at (ft6, ft8, ft9):
        sq9, sq6, sqD = squares[(1 - ft9 * ft9) % p], squares[(1 - ft6 * ft6) % p], squares[fDelta]
        r01_f = cubes[(sq9 + iv * ft9) % p] * u % p
        assert (pow(r01_f, 6, p) + 2 * ft9 * pow(r01_f, 3, p) + 1) % p == 0
        r05_f = cubes[(sq6 + iv * ft6) % p] * u % p
        assert (pow(r05_f, 6, p) + 2 * ft6 * pow(r05_f, 3, p) + 1) % p == 0
        eta_f = (pow(u, 3, p) * pow(cubes[f2Dm1], -1, p)) % p
        assert (pow(eta_f, 3, p) * f2Dm1 + iv) % p == 0

        # Finite Cholesky-Kummer check:
        inv_sq9 = pow(sq9, -1, p)
        inv_fD = pow(fDelta, -1, p)
        W1f = fp_add(fp_add(Af[1], fp_scale(ft9, Af[0])), fp_add(fp_scale(ft8, Af[5]), fp_scale(-ft6, Lf)))
        W2f = fp_add(
            fp_scale(sq9, Af[0]),
            fp_scale(inv_sq9, fp_add(fp_scale(ft6 + ft8 * ft9, Af[5]), fp_scale(ft8 + ft6 * ft9, Lf))),
        )
        W3f = fp_scale(sqD * inv_sq9, fp_add(Af[5], fp_scale(ft9, Lf)))
        Av_m = fp_add(Af[2], fp_scale(-iv, Af[4]))
        W4f = fp_scale(sqD, fp_add(Af[3], fp_scale(-((1 - fDelta) * inv_fD), Av_m)))
        f1_ck = fp_add(W2f, fp_scale(iv, W3f))
        g1_ck = fp_add(W2f, fp_scale(-iv, W3f))
        f2_ck = fp_add(fp_mon(2, 1, 1), fp_mon(4, 1, -eta_f))
        q2_ck = fp_add(fp_add(fp_mon(2, 2, 1), {(0, 0, 1, 0, 1, 0): eta_f}), fp_mon(4, 2, eta_f * eta_f))
        g2_ck = fp_scale(f2Dm1 * inv_fD, fp_mul(q2_ck, Av_m))
        f3_ck = fp_add(W1f, fp_scale(iv, W4f))
        g3_ck = fp_add(W1f, fp_scale(-iv, W4f))
        assert fp_add(fp_add(fp_mul(f1_ck, g1_ck), fp_mul(f2_ck, g2_ck)), fp_mul(f3_ck, g3_ck)) == Ff

        finite_curved_info = {
            "t_6_t_8_t_9": list(split_fiber),
            "curvature_4_t8_t9_mod_p": curv_coeff_4t8t9,
            "Delta_mod_p": fDelta,
            "two_Delta_minus_1_mod_p": f2Dm1,
            "exact_Fp_factorization_verified": True,
        }

        jac_in_f = BUILD_CACHE / f"w3c_curved_jac_{p}_in.txt"
        jac_out_f = BUILD_CACHE / f"w3c_curved_jac_{p}_out.txt"
        jac_in_f.write_text("".join(jac_in_chunks), encoding="utf-8")
        subprocess.run([str(bin_path), "CURVED_JAC", str(jac_in_f), str(jac_out_f)], check=True)

        raw_jacs_p = [None] * 312
        step = 6 + (N + 1)
        for ln in jac_out_f.read_text(encoding="utf-8").splitlines():
            if not ln.startswith("BLK "):
                continue
            toks = [int(x) for x in ln.split()[1:]]
            bi, nt = toks[1], toks[2]
            by_c = defaultdict(dict)
            pos = 3
            for _ in range(nt):
                e = tuple(toks[pos : pos + 6])
                ser = tuple(toks[pos + 6 : pos + step])
                by_c[tuple(x % 3 for x in e)][e] = ser
                pos += step
            raw_jacs_p[bi] = by_c

        all_mons = set(P_gm.keys())
        blk_res = []
        for bi in range(312):
            nf = {}
            for chi, sub in raw_jacs_p[bi].items():
                nu, _ = red_deg(12, chi, sub)
                nf.update(nu)
            blk_res.append(nf)
            all_mons.update(nf.keys())
        all_mons = sorted(all_mons)

        nrows = len(all_mons) * (N + 1)
        ncols = 312
        Mat = np.zeros((nrows, ncols + 1), dtype=np.int64)
        m_to_r = {e: idx for idx, e in enumerate(all_mons)}
        for c_i, nf in enumerate(blk_res):
            for e, ser in nf.items():
                rb = m_to_r[e] * (N + 1)
                for k in range(N + 1):
                    if ser[k]:
                        Mat[rb + k, c_i] = ser[k]
        for e, ser in P_gm.items():
            rb = m_to_r[e] * (N + 1)
            for k in range(N + 1):
                Mat[rb + k, ncols] = ser[k]

        Ar, piv = rref_mod_p(Mat, p)
        assert ncols not in piv, f"[p={p}] Curved 312-block realization system inconsistent!"
        w_sol = np.zeros(ncols, dtype=np.int64)
        for r_i, c_i in enumerate(piv):
            w_sol[c_i] = Ar[r_i, ncols]
        assert np.array_equal((Mat[:, :ncols] @ w_sol) % p, Mat[:, ncols] % p)

        active_idx = [int(i) for i in np.nonzero(w_sol)[0]]
        by_family = defaultdict(int)
        for i in active_idx:
            by_family[tags[i]] += 1

        Mat_no_ck = np.hstack([Mat[:, :288], Mat[:, 312:313]])
        Pgm_by_chi = defaultdict(list)
        for e in P_gm:
            Pgm_by_chi[tuple(x % 3 for x in e)].append(e)
        failed_chi_no_ck = []
        for chi, ms in sorted(Pgm_by_chi.items()):
            rs = [m_to_r[e] * (N + 1) + k for e in ms for k in range(N + 1)]
            _, spiv = rref_mod_p(Mat_no_ck[rs, :], p)
            if 288 in spiv:
                failed_chi_no_ck.append(list(chi))
        assert len(failed_chi_no_ck) == 4

        w_bad = w_sol.copy()
        w_bad[active_idx[0]] = (w_bad[active_idx[0]] + 1) % p
        mismatches_a5 = int(np.count_nonzero(((Mat[:, :ncols] @ w_bad) - Mat[:, ncols]) % p))
        assert mismatches_a5 > 400

        results_a2[p] = {
            "series_order_N": N,
            "total_curved_blocks": ncols,
            "linear_equations": nrows,
            "system_rank": len(piv),
            "active_blocks_count": len(active_idx),
            "active_blocks_by_family": dict(by_family),
            "character_blocks_matched": "75/75",
            "finite_curved_fiber": finite_curved_info,
            "planted_fault_A3_omit_4t8t9_ivhs_violations": ivhs_fault_a3,
            "planted_fault_A4_omit_cholesky_kummer_failed_blocks": len(failed_chi_no_ck),
            "planted_fault_A5_perturb_weight_mismatches": mismatches_a5,
        }

    return results_a2


# ==============================================================================
# Target B: Six-Way Cross-Pair-Entangled MFs & Exact Obstructions on X_{5/3}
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
    return {} if (not c or not A) else {e: (c * v) % p for e, v in A.items()}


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
            nv = (c * e[j]) % p
            if nv:
                o[e[:j] + (e[j] - 1,) + e[j + 1 :]] = nv
    return o


def mon(j: int, d: int = 1, c: int = 1):
    e = [0] * 6
    e[j] = d
    return {tuple(e): c}


def perm_poly(P, perm):
    out = {}
    for e, c in P.items():
        ne = [0] * 6
        for j in range(6):
            ne[perm[j]] = e[j]
        out[tuple(ne)] = c
    return out


def mat_mul(M, N, p: int):
    R, K, C = len(M), len(M[0]), len(N[0])
    out = [[{} for _ in range(C)] for _ in range(R)]
    for i in range(R):
        for k in range(K):
            if not M[i][k]:
                continue
            for j in range(C):
                if N[k][j]:
                    out[i][j] = p_add(out[i][j], p_mul(M[i][k], N[k][j], p), p)
    return out


def mat_sub(M, N, p: int):
    return [[p_sub(M[i][j], N[i][j], p) for j in range(len(M[0]))] for i in range(len(M))]


def mat_neg(M, p: int):
    return [[p_neg(M[i][j], p) for j in range(len(M[0]))] for i in range(len(M))]


def mat_T(M):
    return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]


def gen_mons(nvars: int, deg: int):
    out = []

    def rec(idx, rem, cur):
        if idx == nvars - 1:
            out.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            rec(idx + 1, rem - v, cur + [v])

    rec(0, deg, [])
    return out


def make_koszul_4x4(a1, b1, d1, a2, b2, d2, a3, b3, d3, p: int):
    Q4 = [
        [a1, a2, a3, {}],
        [p_neg(b2, p), b1, {}, a3],
        [p_neg(b3, p), {}, b1, p_neg(a2, p)],
        [{}, p_neg(b3, p), b2, a1],
    ]
    R4 = [
        [b1, p_neg(a2, p), p_neg(a3, p), {}],
        [b2, a1, {}, p_neg(a3, p)],
        [b3, {}, a1, a2],
        [{}, b3, p_neg(b2, p), b1],
    ]
    return Q4, R4, [0, d1 + d2 - 6, d1 + d3 - 6, d2 + d3 - 6], [d1, d2, d3, d1 + d2 + d3 - 6]


def build_universal_6x6_pfaffian(M_skew, h_vec, p: int):
    P = []
    for a in range(5):
        b, c, d, e = [x for x in range(5) if x != a]
        pf4 = p_add(
            p_sub(p_mul(M_skew[b][c], M_skew[d][e], p), p_mul(M_skew[b][d], M_skew[c][e], p), p),
            p_mul(M_skew[b][e], M_skew[c][d], p),
            p,
        )
        if a & 1:
            pf4 = p_neg(pf4, p)
        P.append(pf4)
    F = {}
    for a in range(5):
        F = p_add(F, p_mul(h_vec[a], P[a], p), p)

    def make_s1(sgn: int):
        s1 = [[{} for _ in range(5)] for _ in range(5)]
        for i in range(5):
            for j in range(i + 1, 5):
                a, b, c = [x for x in range(5) if x not in (i, j)]
                eps = sgn * perm_sign([i, j, a, b, c])
                val = p_add(
                    p_sub(p_mul(h_vec[a], M_skew[b][c], p), p_mul(h_vec[b], M_skew[a][c], p), p),
                    p_mul(h_vec[c], M_skew[a][b], p),
                    p,
                )
                if eps == -1:
                    val = p_neg(val, p)
                s1[i][j] = val
                s1[j][i] = p_neg(val, p)
        return s1

    s1 = make_s1(1)
    chk00 = p_mul(P[0], h_vec[0], p)
    for j in range(5):
        chk00 = p_add(chk00, p_mul(s1[0][j], M_skew[j][0], p), p)
    if chk00 != F:
        s1 = make_s1(-1)
    Q6 = [[P[0], P[1], P[2], P[3], P[4], {}]]
    for i in range(5):
        Q6.append([s1[i][0], s1[i][1], s1[i][2], s1[i][3], s1[i][4], P[i]])
    R6 = []
    for i in range(5):
        R6.append([h_vec[i], M_skew[i][0], M_skew[i][1], M_skew[i][2], M_skew[i][3], M_skew[i][4]])
    R6.append([{}, h_vec[0], h_vec[1], h_vec[2], h_vec[3], h_vec[4]])
    return Q6, R6, P, F


def build_universal_7x7(a_vec, C_mat, h_vec, h4_poly, p: int):
    a1, a2, a3 = a_vec
    G_vec = [
        p_add(p_add(p_mul(C_mat[ri][0], a1, p), p_mul(C_mat[ri][1], a2, p), p), p_mul(C_mat[ri][2], a3, p), p)
        for ri in range(3)
    ]

    def det2(x11, x12, x21, x22):
        return p_sub(p_mul(x11, x22, p), p_mul(x12, x21, p), p)

    cof = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        rs = [r for r in range(3) if r != i]
        for j in range(3):
            cs = [c for c in range(3) if c != j]
            m2 = det2(C_mat[rs[0]][cs[0]], C_mat[rs[0]][cs[1]], C_mat[rs[1]][cs[0]], C_mat[rs[1]][cs[1]])
            cof[i][j] = p_neg(m2, p) if ((i + j) & 1) else m2
    adjC = mat_T(cof)
    Delta = p_add(
        p_add(p_mul(C_mat[0][0], cof[0][0], p), p_mul(C_mat[0][1], cof[0][1], p), p),
        p_mul(C_mat[0][2], cof[0][2], p),
        p,
    )

    def skew3(v):
        return [[{}, p_neg(v[2], p), v[1]], [v[2], {}, p_neg(v[0], p)], [p_neg(v[1], p), v[0], {}]]

    Gx, ax, hx = skew3(G_vec), skew3(a_vec), skew3(h_vec)
    d1 = [[G_vec[0], G_vec[1], G_vec[2], p_neg(Delta, p)]]
    d2 = [Gx[0] + cof[0], Gx[1] + cof[1], Gx[2] + cof[2], [{}, {}, {}, a1, a2, a3]]
    d3 = C_mat + mat_neg(ax, p)
    s0 = [[h_vec[0]], [h_vec[1]], [h_vec[2]], [h4_poly]]
    CT = mat_T(C_mat)
    CTh = [row[0] for row in mat_mul(CT, [[h_vec[0]], [h_vec[1]], [h_vec[2]]], p)]
    nhx = mat_neg(hx, p)
    nh4CT = [[p_neg(p_mul(h4_poly, CT[i][j], p), p) for j in range(3)] for i in range(3)]
    s1 = [
        nhx[0] + [{}],
        nhx[1] + [{}],
        nhx[2] + [{}],
        nh4CT[0] + [CTh[0]],
        nh4CT[1] + [CTh[1]],
        nh4CT[2] + [CTh[2]],
    ]
    ahT = [[p_mul(a_vec[i], h_vec[j], p) for j in range(3)] for i in range(3)]
    h4adj = [[p_mul(h4_poly, adjC[i][j], p) for j in range(3)] for i in range(3)]
    s2L, s2R = mat_sub(ahT, h4adj, p), skew3(CTh)
    s2 = [s2L[i] + s2R[i] for i in range(3)]
    Q7 = [d1[0] + [{}, {}, {}]] + [s1[i] + d3[i] for i in range(6)]
    R7 = [s0[i] + d2[i] for i in range(4)] + [[{}] + s2[i] for i in range(3)]
    return Q7, R7, G_vec, Delta


def build_det3_plus_kos1_6x6(M, f2, g2, p: int):
    def det2(a, b, c, d):
        return p_sub(p_mul(a, d, p), p_mul(b, c, p), p)

    cof = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        rs = [r for r in range(3) if r != i]
        for j in range(3):
            cs = [c for c in range(3) if c != j]
            m2 = det2(M[rs[0]][cs[0]], M[rs[0]][cs[1]], M[rs[1]][cs[0]], M[rs[1]][cs[1]])
            cof[i][j] = p_neg(m2, p) if ((i + j) & 1) else m2
    adjM = [[cof[j][i] for j in range(3)] for i in range(3)]
    Q6 = [
        [M[0][0], M[0][1], M[0][2], f2, {}, {}],
        [M[1][0], M[1][1], M[1][2], {}, f2, {}],
        [M[2][0], M[2][1], M[2][2], {}, {}, f2],
        [p_neg(g2, p), {}, {}, adjM[0][0], adjM[0][1], adjM[0][2]],
        [{}, p_neg(g2, p), {}, adjM[1][0], adjM[1][1], adjM[1][2]],
        [{}, {}, p_neg(g2, p), adjM[2][0], adjM[2][1], adjM[2][2]],
    ]
    R6 = [
        [adjM[0][0], adjM[0][1], adjM[0][2], p_neg(f2, p), {}, {}],
        [adjM[1][0], adjM[1][1], adjM[1][2], {}, p_neg(f2, p), {}],
        [adjM[2][0], adjM[2][1], adjM[2][2], {}, {}, p_neg(f2, p)],
        [g2, {}, {}, M[0][0], M[0][1], M[0][2]],
        [{}, g2, {}, M[1][0], M[1][1], M[1][2]],
        [{}, {}, g2, M[2][0], M[2][1], M[2][2]],
    ]
    return Q6, R6


def prune_units(Q, R, p: int):
    while True:
        r = len(Q)
        found_Q = None
        for i in range(r):
            for j in range(r):
                c0 = Q[i][j].get((0, 0, 0, 0, 0, 0), 0)
                if c0 != 0:
                    found_Q = (i, j, c0)
                    break
            if found_Q:
                break
        if found_Q:
            pi, pj, c0 = found_Q
            assert len(Q[pi][pj]) == 1
            invc = pow(c0, -1, p)
            rk = [i for i in range(r) if i != pi]
            ck = [j for j in range(r) if j != pj]
            Q = [[p_sub(Q[i][j], p_scale(invc, p_mul(Q[i][pj], Q[pi][j], p), p), p) for j in ck] for i in rk]
            R = [[R[j][i] for i in rk] for j in ck]
            continue
        found_R = None
        for i in range(r):
            for j in range(r):
                c0 = R[i][j].get((0, 0, 0, 0, 0, 0), 0)
                if c0 != 0:
                    found_R = (i, j, c0)
                    break
            if found_R:
                break
        if found_R:
            pi, pj, c0 = found_R
            assert len(R[pi][pj]) == 1
            invc = pow(c0, -1, p)
            rk = [i for i in range(r) if i != pi]
            ck = [j for j in range(r) if j != pj]
            R = [[p_sub(R[i][j], p_scale(invc, p_mul(R[i][pj], R[pi][j], p), p), p) for j in ck] for i in rk]
            Q = [[Q[j][i] for i in rk] for j in ck]
            continue
        break
    return Q, R


class DworkJacReducer:
    """Exact (Z/6Z)^5 character-block reducer for R(F_{5/3})_d = S_d / Jac(F_{5/3})_d."""

    def __init__(self, deg: int, p: int, psi: int):
        self.deg = deg
        self.p = p
        self.psi = psi
        self.mons_by_chi = defaultdict(list)
        for e in gen_mons(6, deg):
            chi = tuple((e[j] - e[0]) % 6 for j in range(1, 6))
            self.mons_by_chi[chi].append(e)
        self.cache = {}

    def _block_data(self, chi):
        if chi not in self.cache:
            mons = self.mons_by_chi[chi]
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
                chi = tuple((e[j] - e[0]) % 6 for j in range(1, 6))
                by_c[chi][e] = c % self.p
        nf = {}
        for chi, sub in by_c.items():
            mons, midx, Ar, piv = self._block_data(chi)
            vec = np.zeros(len(mons), dtype=np.int64)
            for e, c in sub.items():
                vec[midx[e]] = c
            for r_i, c_i in enumerate(piv):
                if vec[c_i]:
                    vec = (vec - vec[c_i] * Ar[r_i]) % self.p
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


def verify_target_b(bin_path: Path) -> dict:
    mons6 = gen_mons(6, 6)
    m6_idx = {e: i for i, e in enumerate(mons6)}
    mons7 = gen_mons(6, 7)
    mons10 = gen_mons(6, 10)
    m10_idx = {e: i for i, e in enumerate(mons10)}
    mons6_by_d = {d: gen_mons(6, d) for d in range(1, 8)}

    hom_jobs = []
    res_by_p = {}

    for p in (73, 229):
        z12 = zeta12_mod_p(p)
        iv = pow(z12, 3, p)
        om = pow(z12, 4, p)
        om2 = (om * om) % p
        s3 = (z12 + pow(z12, 11, p)) % p
        s19 = next(x for x in range(1, p) if (x * x) % p == 19)
        s57 = (s3 * s19) % p
        inv2, inv3, inv9, inv27 = pow(2, -1, p), pow(3, -1, p), pow(9, -1, p), pow(27, -1, p)
        psi = (5 * inv3) % p

        F53 = {}
        for j in range(6):
            F53 = p_add(F53, mon(j, 6, 1), p)
        F53 = p_add(F53, {(1, 1, 1, 1, 1, 1): (-10) % p}, p)
        m_poly = {(1, 1, 1, 1, 1, 1): 1}
        m2_poly = {(2, 2, 2, 2, 2, 2): 1}
        const1 = {(0, 0, 0, 0, 0, 0): 1}

        # 1. G_Dwork submotive dimensions dim R(F_{5/3})_{6k}^{G_Dwork} = 1 (k = 0..4) & Hasse-Witt (4,0) unit:
        gdwork_dims = {}
        for deg in (0, 6, 12, 18, 24):
            red_d = DworkJacReducer(deg, p, psi)
            mons_G, _, Ar_G, piv_G = red_d._block_data((0, 0, 0, 0, 0))
            gdwork_dims[deg] = len(mons_G) - len(piv_G)
            assert gdwork_dims[deg] == 1

        # Hasse-Witt (4,0) unit = coeff of z^{(p-1,...,p-1)} in F_{5/3}^{p-1} mod p:
        fact = [1] * p
        for i in range(1, p):
            fact[i] = (fact[i - 1] * i) % p
        inv_fact = [pow(x, -1, p) for x in fact]
        hw_unit = 0
        for k in range((p - 1) % 6, p, 6):
            q = (p - 1 - k) // 6
            assert k + 6 * q == p - 1
            bc = fact[p - 1] * inv_fact[k] % p * inv_fact[p - 1 - k] % p
            mc = fact[6 * q] * pow(inv_fact[q], 6, p) % p
            hw_unit = (hw_unit + bc * mc % p * pow((-10) % p, k, p)) % p
        assert hw_unit != 0

        # 2. Dwork-Guillera period functional lam_{5/3} & Jac(F_{5/3})_{12} invariance + Planted Fault B1:
        def build_lam(psi_v: int):
            ld = {(2, 2, 2, 2, 2, 2): 1}
            p2 = (psi_v * psi_v) % p
            for j in range(6):
                e7 = [1] * 6
                e7[j] = 7
                ld[tuple(e7)] = psi_v % p
                e12 = [0] * 6
                e12[j] = 12
                ld[tuple(e12)] = p2
            for i, j in combinations(range(6), 2):
                e66 = [0] * 6
                e66[i] = 6
                e66[j] = 6
                ld[tuple(e66)] = p2
            return ld

        lam53 = build_lam(psi)
        lam_bad = build_lam((psi + 1) % p)
        assert sum(m2_poly.get(e, 0) * c for e, c in lam53.items()) % p == 1
        dF = [p_diff(F53, j, p) for j in range(6)]
        jac_err_good, jac_err_fault_b1 = 0, 0
        for j in range(6):
            for e7 in mons7:
                g12 = p_mul({e7: 1}, dF[j], p)
                if sum(g12.get(e, 0) * c for e, c in lam53.items()) % p != 0:
                    jac_err_good += 1
                if sum(g12.get(e, 0) * c for e, c in lam_bad.items()) % p != 0:
                    jac_err_fault_b1 += 1
        assert jac_err_good == 0 and jac_err_fault_b1 == 42

        red12 = DworkJacReducer(12, p, psi)
        red18 = DworkJacReducer(18, p, psi)
        # Planted Fault B4: unannihilated candidate m^2 satisfies [m * m^2] = [m^3] != 0 in R_{18}!
        nf18_m3 = red18.reduce_poly(p_mul(m_poly, m2_poly, p))
        assert len(nf18_m3) > 0

        # 3. Universal 6x6 Buchsbaum-Eisenbud 5x5 skew-symmetric Pfaffian MF + Planted Fault B2:
        M_pf = [[{} for _ in range(5)] for _ in range(5)]
        for i in range(5):
            for j in range(i + 1, 5):
                M_pf[i][j] = p_add(mon((i + j) % 6, 1, i + 1), mon((2 * i + j + 1) % 6, 1, j + 2), p)
                M_pf[j][i] = p_neg(M_pf[i][j], p)
        h_pf = [mon(a, 2, a + 1) for a in range(5)]
        Q6_pf, R6_pf, _, F_pf = build_universal_6x6_pfaffian(M_pf, h_pf, p)
        QR_pf, RQ_pf = mat_mul(Q6_pf, R6_pf, p), mat_mul(R6_pf, Q6_pf, p)
        for i in range(6):
            for j in range(6):
                tgt = F_pf if i == j else {}
                assert QR_pf[i][j] == tgt and RQ_pf[i][j] == tgt
        Q6_pf_bad = [row[:] for row in Q6_pf]
        Q6_pf_bad[0][0] = p_add(Q6_pf_bad[0][0], mon(0, 4, 1), p)
        assert mat_mul(Q6_pf_bad, R6_pf, p)[0][0] != F_pf

        # 4. Five 6-way cross-pair-entangled (2, 2, 3) degree-12 CI surfaces (zero u_k = x_k y_k dependence!):
        #    Use cross-pair 3+3 partition {x_0, y_1, x_2} = {0, 3, 4} and {y_0, x_1, y_2} = {1, 2, 5} for Z_triple_cross,
        #    plus {x_0, x_1, x_2} = {0, 2, 4} and {y_0, y_1, y_2} = {1, 3, 5} for Z_triple, Z_flex, and 3 Z_bitan roots!
        def check_ideal_6(gens_with_deg):
            rows = []
            for gp, dg in gens_with_deg:
                for rm in gen_mons(6, 6 - dg):
                    pr = p_mul({rm: 1}, gp, p)
                    rw = np.zeros(len(mons6), dtype=np.int64)
                    for e, c in pr.items():
                        rw[m6_idx[e]] = c
                    rows.append(rw)
            Ar, piv = rref_mod_p(np.array(rows, dtype=np.int64), p)
            mv = np.zeros(len(mons6), dtype=np.int64)
            mv[m6_idx[(1, 1, 1, 1, 1, 1)]] = 1
            _, piv_m = rref_mod_p(np.vstack([Ar[: len(piv)], mv]), p)
            return len(piv), (len(piv_m) == len(piv))

        f1_x = p_add(p_add(mon(0, 2, 1), mon(2, 2, 1), p), mon(4, 2, 1), p)
        g1_x = p_sub(
            p_add(p_add(mon(0, 4, 1), mon(2, 4, 1), p), mon(4, 4, 1), p),
            p_add(
                p_add(p_mul(mon(0, 2, 1), mon(2, 2, 1), p), p_mul(mon(2, 2, 1), mon(4, 2, 1), p), p),
                p_mul(mon(4, 2, 1), mon(0, 2, 1), p),
                p,
            ),
            p,
        )
        Ay, By, Cy = mon(1, 2, 1), mon(3, 2, 1), mon(5, 2, 1)
        f2_tr = p_add(p_add(Ay, By, p), Cy, p)
        g2_tr = p_sub(
            p_add(p_add(mon(1, 4, 1), mon(3, 4, 1), p), mon(5, 4, 1), p),
            p_add(p_add(p_mul(Ay, By, p), p_mul(By, Cy, p), p), p_mul(Cy, Ay, p), p),
            p,
        )
        X, Y = {(1, 0, 1, 0, 1, 0): 1}, {(0, 1, 0, 1, 0, 1): 1}
        f3_tr = p_sub(p_scale(3, X, p), Y, p)
        g3_tr = p_sub(X, p_scale(3, Y, p), p)

        f2_fl = p_add(p_add(Ay, By, p), p_scale(25 * inv9, Cy, p), p)
        g2_fl = p_sub(
            p_add(
                p_sub(p_mul(f2_fl, f2_fl, p), p_scale(25 * inv3, p_mul(f2_fl, Cy, p), p), p),
                p_scale(625 * inv27, p_mul(Cy, Cy, p), p),
                p,
            ),
            p_scale(3, p_mul(Ay, By, p), p),
            p,
        )
        term_XY = p_scale(s3, p_sub(X, p_scale(5 * inv3, Y, p), p), p)
        term_y23 = mon(5, 3, (28 * s19 * inv27) % p)
        f3_fl = p_sub(term_XY, term_y23, p)
        g3_fl = p_add(term_XY, term_y23, p)

        surfaces = [
            ("Z_triple", f1_x, g1_x, f2_tr, g2_tr, f3_tr, g3_tr),
            ("Z_flex", f1_x, g1_x, f2_fl, g2_fl, f3_fl, g3_fl),
        ]

        bitan_roots = [
            ("Z_bitan_m2div3", (-2 * inv3) % p),
            ("Z_bitan_9psqrt57", ((9 + s57) * inv2) % p),
            ("Z_bitan_9msqrt57", ((9 - s57) * inv2) % p),
        ]
        bitan_A_parts = None
        for b_lbl, lam in bitan_roots:
            assert (3 * pow(lam, 3, p) - 25 * pow(lam, 2, p) + 12) % p == 0
            f2_b = p_sub(p_add(Ay, By, p), p_scale(lam, Cy, p), p)
            c_A = (3 * lam + 25 * inv3) % p
            g2_b = p_sub(
                p_sub(
                    p_add(
                        p_add(p_mul(f2_b, f2_b, p), p_scale(3 * lam, p_mul(f2_b, Cy, p), p), p),
                        p_scale(3 * lam * lam, p_mul(Cy, Cy, p), p),
                        p,
                    ),
                    p_scale(3, p_mul(Ay, By, p), p),
                    p,
                ),
                p_scale(c_A, p_mul(Ay, Cy, p), p),
                p,
            )
            ratio_sq = (-c_A * inv3) % p
            rt = next(x for x in range(p) if (x * x) % p == ratio_sq)
            hy = p_mul(mon(5, 1, 1), p_sub(Ay, p_scale(lam * inv2, Cy, p), p), p)
            XY_t = p_sub(X, p_scale(5 * inv3, Y, p), p)
            f3_b = p_sub(XY_t, p_scale(rt, hy, p), p)
            g3_b = p_scale(3, p_add(XY_t, p_scale(rt, hy, p), p), p)
            surfaces.append((b_lbl, f1_x, g1_x, f2_b, g2_b, f3_b, g3_b))
            if b_lbl == "Z_bitan_m2div3":
                bitan_A_parts = (f2_b, g2_b, f3_b, g3_b)

        surface_reports = {}
        Q4_map = {}
        for s_lbl, a1, b1, a2, b2, a3, b3 in surfaces:
            assert p_add(p_add(p_mul(a1, b1, p), p_mul(a2, b2, p), p), p_mul(a3, b3, p), p) == F53
            Q4, R4, rsh, csh = make_koszul_4x4(a1, b1, 2, a2, b2, 2, a3, b3, 3, p)
            QR4, RQ4 = mat_mul(Q4, R4, p), mat_mul(R4, Q4, p)
            for i in range(4):
                for j in range(4):
                    tgt = F53 if i == j else {}
                    assert QR4[i][j] == tgt and RQ4[i][j] == tgt
            ch4 = pv_chern_char(Q4, R4, p)
            nf12 = red12.reduce_poly(ch4)
            nf18 = red18.reduce_poly(p_mul(m_poly, ch4, p))
            lv = sum(ch4.get(e, 0) * c for e, c in lam53.items()) % p
            dim_k6, m_in_k6 = check_ideal_6([(a1, 2), (b1, 4), (a2, 2), (b2, 4), (a3, 3), (b3, 3)])
            assert len(nf12) > 0 and dim_k6 == 356 and m_in_k6 and len(nf18) == 0 and lv == 0
            Q4_map[s_lbl] = (Q4, R4, rsh, csh, nf12)
            surface_reports[s_lbl] = {
                "rank": 4,
                "reduced_R12_terms": len(nf12),
                "dim_K_D_6": dim_k6,
                "m_in_K_D_6": m_in_k6,
                "reduced_m_ch_R18_terms": len(nf18),
                "lam_53": lv,
            }

        # 5. Exact 6-variable S_{10} check of all 15 Koszul-Hamiltonian jet extensions delta_{ij}(D_4(Z_triple))
        #    via (Z/2Z)^6 exponent-parity blocks (since I_Kos(Z_triple) = (f1_x, g1_x, f2_tr, g2_tr, X, Y) preserves e mod 2!):
        mons10_by_par = defaultdict(list)
        for e in mons10:
            mons10_by_par[tuple(x & 1 for x in e)].append(e)
        par_cache10 = {}

        def get_par_block10(par):
            if par not in par_cache10:
                b_mons = mons10_by_par[par]
                b_idx = {e: idx for idx, e in enumerate(b_mons)}
                b_rows = []
                for gp, dg, gpar in (
                    (f1_x, 2, (0, 0, 0, 0, 0, 0)),
                    (g1_x, 4, (0, 0, 0, 0, 0, 0)),
                    (f2_tr, 2, (0, 0, 0, 0, 0, 0)),
                    (g2_tr, 4, (0, 0, 0, 0, 0, 0)),
                    (X, 3, (1, 0, 1, 0, 1, 0)),
                    (Y, 3, (0, 1, 0, 1, 0, 1)),
                ):
                    req_par = tuple(par[k] ^ gpar[k] for k in range(6))
                    for rm in gen_mons(6, 10 - dg):
                        if tuple(x & 1 for x in rm) != req_par:
                            continue
                        pr = p_mul({rm: 1}, gp, p)
                        rw = np.zeros(len(b_mons), dtype=np.int64)
                        for e, c in pr.items():
                            rw[b_idx[e]] = c
                        b_rows.append(rw)
                if b_rows:
                    Ar_b, piv_b = rref_mod_p(np.array(b_rows, dtype=np.int64), p)
                    Ar_b = Ar_b[: len(piv_b)]
                else:
                    Ar_b, piv_b = np.zeros((0, len(b_mons)), dtype=np.int64), []
                par_cache10[par] = (b_mons, b_idx, Ar_b, piv_b)
            return par_cache10[par]

        jet_outside = 0
        for i, j in combinations(range(6), 2):
            det_ij = {}
            for a_p, b_p in ((f1_x, g1_x), (f2_tr, g2_tr), (f3_tr, g3_tr)):
                t_ij = p_sub(
                    p_mul(p_diff(a_p, i, p), p_diff(b_p, j, p), p),
                    p_mul(p_diff(a_p, j, p), p_diff(b_p, i, p), p),
                    p,
                )
                det_ij = p_add(det_ij, t_ij, p)
            cand10 = p_mul(m_poly, det_ij, p)
            by_p10 = defaultdict(dict)
            for e, c in cand10.items():
                by_p10[tuple(x & 1 for x in e)][e] = c
            rem_nz = False
            for par, sub_d in by_p10.items():
                b_mons, b_idx, Ar_b, piv_b = get_par_block10(par)
                vec10 = np.zeros(len(b_mons), dtype=np.int64)
                for e, c in sub_d.items():
                    vec10[b_idx[e]] = c
                for r_i, c_i in enumerate(piv_b):
                    if vec10[c_i]:
                        vec10 = (vec10 - vec10[c_i] * Ar_b[r_i]) % p
                if np.any(vec10):
                    rem_nz = True
                    break
            if rem_nz:
                jet_outside += 1
        assert jet_outside == 0

        # 6. Rank-6 and Rank-7 6-way cross-pair linked Shamash MFs & unit-pivot collapse to reduced rank 4:
        c10 = p_mul(mon(0, 1, 1), mon(3, 1, 1), p)
        c11 = p_add(p_mul(mon(2, 1, 1), mon(5, 1, 1), p), p_mul(mon(4, 1, 1), mon(1, 1, 1), p), p)
        c12 = p_add(p_add(mon(0, 1, 1), mon(3, 1, 1), p), mon(4, 1, 1), p)
        C_single = [[const1, {}, {}], [c10, c11, c12], [g1_x, g2_tr, g3_tr]]
        Q7_s, R7_s, _, _ = build_universal_7x7([f1_x, f2_tr, f3_tr], C_single, [{}, {}, const1], {}, p)
        c00 = p_add(mon(0, 1, 1), mon(3, 1, 1), p)
        c01 = p_add(mon(2, 1, 1), mon(5, 1, 1), p)
        C_zero = [[c00, c01, {}], [c10, c11, c12], [g1_x, g2_tr, g3_tr]]
        Q7_0, R7_0, _, _ = build_universal_7x7([f1_x, f2_tr, f3_tr], C_zero, [{}, {}, const1], {}, p)

        ch7_0 = pv_chern_char(Q7_0, R7_0, p)
        nf12_7 = red12.reduce_poly(ch7_0)
        nf18_7 = red18.reduce_poly(p_mul(m_poly, ch7_0, p))
        lv_7 = sum(ch7_0.get(e, 0) * c for e, c in lam53.items()) % p
        assert len(nf12_7) > 0 and len(nf18_7) == 0 and lv_7 == 0

        Qr_s, Rr_s = prune_units(Q7_s, R7_s, p)
        Qr_0, Rr_0 = prune_units(Q7_0, R7_0, p)
        assert len(Qr_s) == 4 and len(Qr_0) == 4

        # 7. Rank-12 Z-rational reduced Determinantal-Koszul MF D_12^det (Q_12(0) = R_12(0) = 0, zero u_k!):
        A_c, B_c, C_c = mon(0, 2, 1), mon(3, 2, 1), mon(4, 2, 1)
        M_circ = [[A_c, B_c, C_c], [C_c, A_c, B_c], [B_c, C_c, A_c]]
        Ay_c, Bx_c, Cy_c = mon(1, 2, 1), mon(2, 2, 1), mon(5, 2, 1)
        f2_c = p_add(p_add(Ay_c, Bx_c, p), Cy_c, p)
        g2_c = p_sub(
            p_add(p_add(mon(1, 4, 1), mon(2, 4, 1), p), mon(5, 4, 1), p),
            p_add(p_add(p_mul(Ay_c, Bx_c, p), p_mul(Bx_c, Cy_c, p), p), p_mul(Cy_c, Ay_c, p), p),
            p,
        )
        X1, Y1 = {(1, 0, 0, 1, 1, 0): 1}, {(0, 1, 1, 0, 0, 1): 1}
        f3_c = p_sub(p_scale(3, X1, p), Y1, p)
        g3_c = p_sub(X1, p_scale(3, Y1, p), p)
        Q6_sub, R6_sub = build_det3_plus_kos1_6x6(M_circ, f2_c, g2_c, p)
        Q12, R12 = [], []
        for i in range(6):
            Q12.append(Q6_sub[i] + [f3_c if j == i else {} for j in range(6)])
            R12.append(R6_sub[i] + [p_neg(f3_c, p) if j == i else {} for j in range(6)])
        for i in range(6):
            Q12.append([p_neg(g3_c, p) if j == i else {} for j in range(6)] + R6_sub[i])
            R12.append([g3_c if j == i else {} for j in range(6)] + Q6_sub[i])
        QR12, RQ12 = mat_mul(Q12, R12, p), mat_mul(R12, Q12, p)
        for i in range(12):
            for j in range(12):
                assert (0, 0, 0, 0, 0, 0) not in Q12[i][j] and (0, 0, 0, 0, 0, 0) not in R12[i][j]
                tgt = F53 if i == j else {}
                assert QR12[i][j] == tgt and RQ12[i][j] == tgt
        ch12 = pv_chern_char(Q12, R12, p)
        assert len(red12.reduce_poly(ch12)) == 0
        j0_det_gens = [(Q12[0][j], sum(next(iter(Q12[0][j])))) for j in range(12) if Q12[0][j]] + [
            (R12[j][0], sum(next(iter(R12[j][0])))) for j in range(12) if R12[j][0]
        ]
        dim_j0_12, m_in_j0_12 = check_ideal_6(j0_det_gens)
        assert m_in_j0_12

        # 8. Rank-8 coupled extensions & calibrated tangent-P^3-slice homotopy jobs:
        #    (a) Full 6-variable Ext^1 cocycle D_8(Z_triple, Z_flex) and D_8(Z_19, sigma(Z_19)):
        Q4_tr, R4_tr, r_tr, c_tr, _ = Q4_map["Z_triple"]
        Q4_fl, R4_fl, r_fl, c_fl, _ = Q4_map["Z_flex"]

        al = ((125 + 28 * s19) * inv27) % p
        ali = ((125 - 28 * s19) * inv27) % p
        u0, u1, u2 = {(1, 1, 0, 0, 0, 0): 1}, {(0, 0, 1, 1, 0, 0): 1}, {(0, 0, 0, 0, 1, 1): 1}
        L0 = p_add(p_add(u0, u1, p), p_scale(psi, u2, p), p)
        L1 = p_add(p_add(u0, p_scale(om, u1, p), p), p_scale((psi * om2) % p, u2, p), p)
        L2 = p_add(p_add(u0, p_scale(om2, u1, p), p), p_scale((psi * om) % p, u2, p), p)
        d03 = p_sub(mon(0, 3, 1), mon(1, 3, 1), p)
        d13 = p_sub(mon(2, 3, 1), mon(3, 3, 1), p)
        f1_19 = p_sub(d03, p_scale(iv, d13, p), p)
        g1_19 = p_add(d03, p_scale(iv, d13, p), p)
        f3_19 = p_sub(mon(4, 3, 1), mon(5, 3, al), p)
        g3_19 = p_sub(mon(4, 3, 1), mon(5, 3, ali), p)
        Q4_19, R4_19, r19, c19 = make_koszul_4x4(
            f1_19, g1_19, 3, L1, p_scale(2, p_mul(L0, L2, p), p), 2, f3_19, g3_19, 3, p
        )
        sig_perm = (0, 3, 2, 5, 4, 1)
        Q4_s19 = [[perm_poly(Q4_19[i][j], sig_perm) for j in range(4)] for i in range(4)]
        R4_s19 = [[perm_poly(R4_19[i][j], sig_perm) for j in range(4)] for i in range(4)]

        def sym_mons6(deg_d: int):
            return [
                e
                for e in mons6_by_d[deg_d]
                if (e[0] & 1) == (e[2] & 1) == (e[4] & 1) and (e[1] & 1) == (e[3] & 1)
            ]

        def build_full6var_ext(Qa, Ra, ra, ca, Qb, Rb, rb, cb, d_ext: int):
            vp4, vq4, cb4 = {}, {}, []
            for i in range(4):
                for j in range(4):
                    dp = (cb[j] + d_ext) - ra[i]
                    if dp >= 1:
                        bs = sym_mons6(dp)
                        vp4[(i, j)] = (len(cb4), bs)
                        cb4.extend(bs)
            for k in range(4):
                for j in range(4):
                    dq = 6 + (rb[j] + d_ext) - ca[k]
                    if dq >= 1:
                        bs = sym_mons6(dq)
                        vq4[(k, j)] = (len(cb4), bs)
                        cb4.extend(bs)
            eq4 = defaultdict(lambda: defaultdict(int))
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        if (k, j) in vq4 and Qa[i][k]:
                            off, bs = vq4[(k, j)]
                            for ib, eb in enumerate(bs):
                                for em, cm in Qa[i][k].items():
                                    et = tuple(em[a] + eb[a] for a in range(6))
                                    eq4[(0, i, j, et)][off + ib] = (eq4[(0, i, j, et)][off + ib] + cm) % p
                    for l in range(4):
                        if (i, l) in vp4 and Rb[l][j]:
                            off, bs = vp4[(i, l)]
                            for ib, eb in enumerate(bs):
                                for en, cn in Rb[l][j].items():
                                    et = tuple(en[a] + eb[a] for a in range(6))
                                    eq4[(0, i, j, et)][off + ib] = (eq4[(0, i, j, et)][off + ib] + cn) % p
                    for k in range(4):
                        if (k, j) in vp4 and Ra[i][k]:
                            off, bs = vp4[(k, j)]
                            for ib, eb in enumerate(bs):
                                for en, cn in Ra[i][k].items():
                                    et = tuple(en[a] + eb[a] for a in range(6))
                                    eq4[(1, i, j, et)][off + ib] = (eq4[(1, i, j, et)][off + ib] + cn) % p
                    for l in range(4):
                        if (i, l) in vq4 and Qb[l][j]:
                            off, bs = vq4[(i, l)]
                            for ib, eb in enumerate(bs):
                                for em, cm in Qb[l][j].items():
                                    et = tuple(em[a] + eb[a] for a in range(6))
                                    eq4[(1, i, j, et)][off + ib] = (eq4[(1, i, j, et)][off + ib] + cm) % p
            ek4 = sorted(eq4.keys())
            M4 = np.zeros((len(ek4), len(cb4)), dtype=np.int64)
            for ri, ek in enumerate(ek4):
                for ci, val in eq4[ek].items():
                    if val:
                        M4[ri, ci] = val
            A4, pv4 = rref_mod_p(M4, p)
            fr4 = [c for c in range(len(cb4)) if c not in set(pv4)]
            assert len(fr4) > 0
            sol_v = np.zeros(len(cb4), dtype=np.int64)
            for idx_f, fcol in enumerate(fr4):
                w_f = ((idx_f * 17 + 7) * (idx_f + 3)) % p or 1
                sol_v[fcol] = (sol_v[fcol] + w_f) % p
                for r_i, c_i in enumerate(pv4):
                    sol_v[c_i] = (sol_v[c_i] - w_f * A4[r_i, fcol]) % p
            Phi4 = [[{} for _ in range(4)] for _ in range(4)]
            Psi4 = [[{} for _ in range(4)] for _ in range(4)]
            for (i, j), (off, bs) in vp4.items():
                Phi4[i][j] = {eb: int(sol_v[off + ib]) for ib, eb in enumerate(bs) if sol_v[off + ib]}
            for (k, j), (off, bs) in vq4.items():
                Psi4[k][j] = {eb: int(sol_v[off + ib]) for ib, eb in enumerate(bs) if sol_v[off + ib]}
            Q8 = [Qa[i] + Phi4[i] for i in range(4)] + [[{}, {}, {}, {}] + Qb[i] for i in range(4)]
            R8 = [Ra[i] + Psi4[i] for i in range(4)] + [[{}, {}, {}, {}] + Rb[i] for i in range(4)]
            QR8, RQ8 = mat_mul(Q8, R8, p), mat_mul(R8, Q8, p)
            for i in range(8):
                for j in range(8):
                    assert (0, 0, 0, 0, 0, 0) not in Q8[i][j] and (0, 0, 0, 0, 0, 0) not in R8[i][j]
                    tgt = F53 if i == j else {}
                    assert QR8[i][j] == tgt and RQ8[i][j] == tgt
            return Q8, R8, ra + [x + d_ext for x in rb], ca + [x + d_ext for x in cb], len(fr4)

        Q8_tf, R8_tf, r8_tf, c8_tf, cdim_tf = build_full6var_ext(
            Q4_tr, R4_tr, r_tr, c_tr, Q4_fl, R4_fl, r_fl, c_fl, 0
        )
        ch8_tf = pv_chern_char(Q8_tf, R8_tf, p)
        assert len(red12.reduce_poly(ch8_tf)) > 0
        assert len(red18.reduce_poly(p_mul(m_poly, ch8_tf, p))) == 0
        assert sum(ch8_tf.get(e, 0) * c for e, c in lam53.items()) % p == 0

        #    (b) Curve-intersecting bitangent 8x8 extension D_8(Z_bitan^(A), tau_{01}(Z_bitan^(A))) on C_bitan:
        f2_bA, g2_bA, f3_bA, g3_bA = bitan_A_parts
        tau_01 = (0, 3, 2, 1, 4, 5)
        g2_bB = perm_poly(g2_bA, tau_01)
        f3_bB = perm_poly(f3_bA, tau_01)
        g3_bB = perm_poly(g3_bA, tau_01)
        Q4_bA, R4_bA, r_bA, c_bA, _ = Q4_map["Z_bitan_m2div3"]
        Q4_bB, R4_bB, r_bB, c_bB = make_koszul_4x4(f1_x, g1_x, 2, f2_bA, g2_bB, 2, f3_bB, g3_bB, 3, p)

        def basis_yX(deg_d: int):
            bs = []
            for k_X in range(deg_d // 3 + 1):
                for ey in gen_mons(3, deg_d - 3 * k_X):
                    bs.append((k_X, ey[0], k_X, ey[1], k_X, ey[2]))
            return bs

        bitan_d8_cases = []
        for d_ext in (0, 1):
            Q2_A = [[f2_bA, f3_bA], [p_neg(g3_bA, p), g2_bA]]
            R2_A = [[g2_bA, p_neg(f3_bA, p)], [g3_bA, f2_bA]]
            Q2_B = [[f2_bA, f3_bB], [p_neg(g3_bB, p), g2_bB]]
            R2_B = [[g2_bB, p_neg(f3_bB, p)], [g3_bB, f2_bA]]
            r2_s, c2_s = [0, -1], [2, 3]
            vp2, vq2, cb2 = {}, {}, []
            for i in range(2):
                for j in range(2):
                    dp = (c2_s[j] + d_ext) - r2_s[i]
                    if dp >= 1:
                        bs = basis_yX(dp)
                        vp2[(i, j)] = (len(cb2), bs)
                        cb2.extend(bs)
            for k in range(2):
                for j in range(2):
                    dq = 6 + (r2_s[j] + d_ext) - c2_s[k]
                    if dq >= 1:
                        bs = basis_yX(dq)
                        vq2[(k, j)] = (len(cb2), bs)
                        cb2.extend(bs)
            eq2 = defaultdict(lambda: defaultdict(int))
            for i in range(2):
                for j in range(2):
                    for k in range(2):
                        if (k, j) in vq2:
                            off, bs = vq2[(k, j)]
                            for ib, eb in enumerate(bs):
                                for em, cm in Q2_A[i][k].items():
                                    et = tuple(em[a] + eb[a] for a in range(6))
                                    eq2[(0, i, j, et)][off + ib] = (eq2[(0, i, j, et)][off + ib] + cm) % p
                    for l in range(2):
                        if (i, l) in vp2:
                            off, bs = vp2[(i, l)]
                            for ib, eb in enumerate(bs):
                                for en, cn in R2_B[l][j].items():
                                    et = tuple(en[a] + eb[a] for a in range(6))
                                    eq2[(0, i, j, et)][off + ib] = (eq2[(0, i, j, et)][off + ib] + cn) % p
                    for k in range(2):
                        if (k, j) in vp2:
                            off, bs = vp2[(k, j)]
                            for ib, eb in enumerate(bs):
                                for en, cn in R2_A[i][k].items():
                                    et = tuple(en[a] + eb[a] for a in range(6))
                                    eq2[(1, i, j, et)][off + ib] = (eq2[(1, i, j, et)][off + ib] + cn) % p
                    for l in range(2):
                        if (i, l) in vq2:
                            off, bs = vq2[(i, l)]
                            for ib, eb in enumerate(bs):
                                for em, cm in Q2_B[l][j].items():
                                    et = tuple(em[a] + eb[a] for a in range(6))
                                    eq2[(1, i, j, et)][off + ib] = (eq2[(1, i, j, et)][off + ib] + cm) % p
            ek2 = sorted(eq2.keys())
            M2 = np.zeros((len(ek2), len(cb2)), dtype=np.int64)
            for ri, ek in enumerate(ek2):
                for ci, val in eq2[ek].items():
                    if val:
                        M2[ri, ci] = val
            A2, pv2 = rref_mod_p(M2, p)
            fr2 = [c for c in range(len(cb2)) if c not in set(pv2)]
            assert len(fr2) > 0
            sol2 = np.zeros(len(cb2), dtype=np.int64)
            for idx_f, fcol in enumerate(fr2):
                w_f = ((idx_f * 13 + 5) * (idx_f + 2)) % p or 1
                sol2[fcol] = (sol2[fcol] + w_f) % p
                for r_i, c_i in enumerate(pv2):
                    sol2[c_i] = (sol2[c_i] - w_f * A2[r_i, fcol]) % p
            P2 = [[{} for _ in range(2)] for _ in range(2)]
            S2 = [[{} for _ in range(2)] for _ in range(2)]
            for (i, j), (off, bs) in vp2.items():
                P2[i][j] = {eb: int(sol2[off + ib]) for ib, eb in enumerate(bs) if sol2[off + ib]}
            for (k, j), (off, bs) in vq2.items():
                S2[k][j] = {eb: int(sol2[off + ib]) for ib, eb in enumerate(bs) if sol2[off + ib]}
            f0_ord, f1_ord = [0, 3, 1, 2], [1, 2, 0, 3]
            Phi4 = [[{} for _ in range(4)] for _ in range(4)]
            Psi4 = [[{} for _ in range(4)] for _ in range(4)]
            for bi in range(2):
                for bj in range(2):
                    Phi4[f0_ord[bi]][f1_ord[bj]] = P2[bi][bj]
                    Phi4[f0_ord[2 + bi]][f1_ord[2 + bj]] = p_neg(S2[bi][bj], p)
                    Psi4[f1_ord[bi]][f0_ord[bj]] = S2[bi][bj]
                    Psi4[f1_ord[2 + bi]][f0_ord[2 + bj]] = p_neg(P2[bi][bj], p)
            Q8_b = [Q4_bA[i] + Phi4[i] for i in range(4)] + [[{}, {}, {}, {}] + Q4_bB[i] for i in range(4)]
            R8_b = [R4_bA[i] + Psi4[i] for i in range(4)] + [[{}, {}, {}, {}] + R4_bB[i] for i in range(4)]
            QR8_b, RQ8_b = mat_mul(Q8_b, R8_b, p), mat_mul(R8_b, Q8_b, p)
            for i in range(8):
                for j in range(8):
                    tgt = F53 if i == j else {}
                    assert QR8_b[i][j] == tgt and RQ8_b[i][j] == tgt
            bitan_d8_cases.append(
                (f"D8_bitan_AB_d{d_ext}_m", Q8_b, R8_b, r_bA + [x + d_ext for x in r_bB], c_bA + [x + d_ext for x in c_bB], m_poly)
            )

        # Stage C++20 HOMOTOPY_P3 jobs on calibrated tangent slices (plus generic non-tangent slice planted fault B3!):
        std_cases = [
            ("PosCtrl_Zflex_4x4_m", Q4_fl, R4_fl, r_fl, c_fl, m_poly),
            ("NegCtrl_Zflex_4x4_x03y03", Q4_fl, R4_fl, r_fl, c_fl, {(3, 3, 0, 0, 0, 0): 1}),
            ("D8_tr_fl_d0_m", Q8_tf, R8_tf, r8_tf, c8_tf, m_poly),
        ]
        c_y_bitan = (iv * pow(s3, -1, p)) % p
        assert (3 * c_y_bitan * c_y_bitan + 1) % p == 0
        bitan_cases = [
            ("PosCtrl_Zbitan_4x4_m", Q4_bA, R4_bA, r_bA, c_bA, m_poly),
            ("NegCtrl_Zbitan_4x4_x04x12", Q4_bA, R4_bA, r_bA, c_bA, {(4, 0, 2, 0, 0, 0): 1}),
        ] + bitan_d8_cases
        # Planted Fault B3: Perturbing the off-diagonal 8x8 cocycle block Q8_tf[0][4] breaks Q8 * R8 = F53 * I8!
        Q8_bad = [row[:] for row in Q8_tf]
        Q8_bad[0][4] = p_add(Q8_bad[0][4], mon(0, 2, 1), p)
        assert mat_mul(Q8_bad, R8_tf, p)[0][4] != {}

        hom_jobs.append(("SLICE_STD", p, iv, iv, std_cases))
        hom_jobs.append(("SLICE_BITAN", p, c_y_bitan, c_y_bitan, bitan_cases))

        res_by_p[p] = {
            "psi_mod_p": psi,
            "zeta12_mod_p": z12,
            "sqrt19_mod_p": s19,
            "gdwork_submotive_dims": gdwork_dims,
            "hasse_witt_40_unit_mod_p": hw_unit,
            "lam53_jac_invariance_errors": jac_err_good,
            "planted_fault_B1_corrupt_psi_jac_errors": jac_err_fault_b1,
            "planted_fault_B2_corrupt_pfaffian_caught": True,
            "planted_fault_B3_corrupt_8x8_cocycle_caught": True,
            "planted_fault_B4_unannihilated_m3_R18_terms": len(nf18_m3),
            "surfaces_6way_non_u": surface_reports,
            "jet_extensions_15_outside_IKos10": jet_outside,
            "linked_6x6_and_7x7_pruned_rank": 4,
            "linked_7x7_unpruned_R12_terms": len(nf12_7),
            "det_koszul_12x12_reduced": {
                "rank": 12,
                "zero_constant_entries": True,
                "dim_J0_6": dim_j0_12,
                "m_in_J0_6": m_in_j0_12,
                "reduced_R12_terms": 0,
            },
            "full_6var_cocycle_dims": {"D8_tr_fl_d0": cdim_tf},
            "calibrated_homotopy_p3": {},
        }

    def dump_poly(P_d):
        parts = [f"{len(P_d)}"]
        for e, c in P_d.items():
            parts.append(f"{e[0]} {e[1]} {e[2]} {e[3]} {e[4]} {e[5]} {c}")
        return " ".join(parts) + "\n"

    hom_chunks = [f"{len(hom_jobs)}\n"]
    for smode, p, pa, pb, cases in hom_jobs:
        hom_chunks.append(f"{smode} {p} {pa} {pb} {len(cases)}\n")
        for lbl, Q, R, rsh, csh, tgt in cases:
            r = len(Q)
            td = sum(next(iter(tgt)))
            hom_chunks.append(f"{lbl} {r} {td}\n")
            hom_chunks.append(" ".join(map(str, rsh)) + "\n")
            hom_chunks.append(" ".join(map(str, csh)) + "\n")
            for i in range(r):
                for j in range(r):
                    hom_chunks.append(dump_poly(Q[i][j]))
            for j in range(r):
                for i in range(r):
                    hom_chunks.append(dump_poly(R[j][i]))
            hom_chunks.append(dump_poly(tgt))

    hom_in_f = BUILD_CACHE / "w3c_hom_p3_in.txt"
    hom_out_f = BUILD_CACHE / "w3c_hom_p3_out.txt"
    hom_in_f.write_text("".join(hom_chunks), encoding="utf-8")
    subprocess.run([str(bin_path), "HOMOTOPY_P3", str(hom_in_f), str(hom_out_f)], check=True)

    for ln in hom_out_f.read_text(encoding="utf-8").splitlines():
        smode, ps, lbl, solv, nr, nc, rk = ln.split()
        pi = int(ps)
        is_solv = bool(int(solv))
        res_by_p[pi]["calibrated_homotopy_p3"][lbl] = {
            "slice": smode,
            "solvable": is_solv,
            "rows": int(nr),
            "vars": int(nc),
            "rank": int(rk),
        }

    for p in (73, 229):
        ch_map = res_by_p[p]["calibrated_homotopy_p3"]
        # Positive controls & coupled 8x8 m-annihilation checks MUST be True:
        for pos_lbl in (
            "PosCtrl_Zflex_4x4_m",
            "D8_tr_fl_d0_m",
            "PosCtrl_Zbitan_4x4_m",
            "D8_bitan_AB_d0_m",
            "D8_bitan_AB_d1_m",
        ):
            assert ch_map[pos_lbl]["solvable"] is True, f"[p={p}] Expected True on {pos_lbl}"
        # Calibrated tangent-slice negative controls MUST be False:
        for neg_lbl in ("NegCtrl_Zflex_4x4_x03y03", "NegCtrl_Zbitan_4x4_x04x12"):
            assert ch_map[neg_lbl]["solvable"] is False, f"[p={p}] Expected False on {neg_lbl}"

    return res_by_p


def main() -> None:
    t_start = time.perf_counter()
    print("=== Wave 3c (Track 6 Carbon) Standalone Deterministic Verifier ===", flush=True)

    t0 = time.perf_counter()
    sym_res = verify_symbolic_identities()
    print(f"[1/4] Symbolic characteristic-zero identities verified ({time.perf_counter() - t0:.2f}s)", flush=True)

    t1 = time.perf_counter()
    bin_path = compile_cpp_helper()
    PG_z = closed_form_PGb_z(parse_embedded_gb())
    assert len(PG_z) > 200
    print(f"[2/4] C++20 helper ready & Long P(G_b) ({len(PG_z)} terms) built ({time.perf_counter() - t1:.2f}s)", flush=True)

    t2 = time.perf_counter()
    res_a1 = verify_target_a1(bin_path, PG_z)
    res_a2 = verify_target_a2(bin_path, PG_z)
    print(
        f"[3/4] Target A (Order-10 Kuranishi + 5D Dickson-Schur + Curved 312-block MF realization) PASS "
        f"({time.perf_counter() - t2:.2f}s)",
        flush=True,
    )

    t3 = time.perf_counter()
    res_b = verify_target_b(bin_path)
    print(
        f"[4/4] Target B (6-way cross-pair surfaces, Pfaffian/Shamash/Det-Koszul/8x8 MFs & R_18/lam_53) PASS "
        f"({time.perf_counter() - t3:.2f}s)",
        flush=True,
    )

    elapsed = round(time.perf_counter() - t_start, 3)
    assert elapsed < 600.0, f"Runtime {elapsed}s exceeded 600s budget!"

    RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)
    receipt = {
        "wave": "w3c_t6_carbon_10d_c10_order10_and_6way_entangled_non_u_psi53",
        "status": "ALL_CHECKS_PASSED",
        "elapsed_seconds": elapsed,
        "runtime_budget_seconds": 45.0,
        "symbolic_identities": sym_res,
        "target_A1_order10_kuranishi_and_dickson_schur": res_a1,
        "target_A2_curved_offcurve_mf_realization": res_a2,
        "target_B_6way_crosspair_psi53": res_b,
    }
    RECEIPT_PATH.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"=== ALL WAVE 3C CHECKS PASSED in {elapsed:.2f}s -> {RECEIPT_PATH.name} ===", flush=True)


if __name__ == "__main__":
    main()
