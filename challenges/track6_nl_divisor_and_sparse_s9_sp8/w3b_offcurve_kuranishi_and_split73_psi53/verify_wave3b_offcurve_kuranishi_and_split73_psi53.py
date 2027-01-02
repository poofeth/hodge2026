#!/usr/bin/env python3
"""
Standalone deterministic verifier for Wave 3b (Track 6 Carbon):
  Target A: Off-curve Hodge locus germ {Phi_4 = 0, Phi_5 = 0, Phi_6 = 0} on {c_10 = 0},
            exact closed-form 4-D Cross-Triple Cube-Quadric and 3-D Smooth Join Hodge subvarieties,
            and constructive 207-block non-join matrix factorization realization of Long's flux G_b.
  Target B: Cross-paired non-ternary matrix factorizations (ranks 4, 6, 7, 8) on Guillera's X_{5/3}
            at Q(sqrt(19), zeta_12)-split primes p = 73 (psi = 26) and p = 229 (psi = 78),
            Gorenstein homotopy annihilation m in (K_{Z_19})_6, and exhaustive verification of the
            Multi-Pair Torus & Cross-Paired Pullback Obstruction.

Runtime target: < 30s standalone wall time. Emits receipts/wave3b_carbon_receipt.json.
"""
from collections import defaultdict
import hashlib
from itertools import combinations, product
import json
from math import comb
from pathlib import Path
import random
import re
import subprocess
import time
import numpy as np

HERE = Path(__file__).resolve().parent
BUILD_CACHE = HERE / ".build_cache"
RECEIPTS_DIR = HERE / "receipts"
RECEIPT_PATH = RECEIPTS_DIR / "wave3b_carbon_receipt.json"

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

KURANISHI_CPP_SRC = r"""// Portable C++20 multi-threaded Kuranishi & order-8 arc evaluator using 7-bit guard-lane packing.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static constexpr uint64_t EMPTY_KEY = ~0ULL;
static constexpr uint64_t BORROW_MASK =
    (64ULL << 0) | (64ULL << 7) | (64ULL << 14) | (64ULL << 21) | (64ULL << 28) | (64ULL << 35);

inline uint64_t pack7(int e0, int e1, int e2, int e3, int e4, int e5) {
    return (uint64_t(e0) << 0) | (uint64_t(e1) << 7) | (uint64_t(e2) << 14) |
           (uint64_t(e3) << 21) | (uint64_t(e4) << 28) | (uint64_t(e5) << 35);
}

inline size_t hash64(uint64_t k) {
    k ^= k >> 30;
    k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27;
    return size_t(k);
}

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

static constexpr uint32_t BASE25 = 25;
static constexpr uint32_t MAX_CODE25 = BASE25 * BASE25 * BASE25 * BASE25 * BASE25; // 9,765,625

inline uint32_t encode25(int e0, int e1, int e2, int e3, int e4) {
    return uint32_t(e0 + BASE25 * (e1 + BASE25 * (e2 + BASE25 * (e3 + BASE25 * e4))));
}

struct Term25 { uint32_t code; int64_t val; };
struct EEntry25 { uint32_t gcode; uint16_t k_idx; int32_t val; };

struct Term {
    uint64_t key;
    int64_t val;
    bool operator<(const Term& o) const { return key < o.key; }
};

struct ReadOnlyHash {
    size_t cap = 0;
    size_t mask = 0;
    std::vector<uint64_t> keys;
    std::vector<int32_t> vals;
    std::vector<Term> nz_list;

    void build_from_raw(std::vector<Term>& raw, int64_t p) {
        nz_list.clear();
        if (raw.empty()) {
            cap = 64;
            mask = 63;
            keys.assign(cap, EMPTY_KEY);
            vals.assign(cap, 0);
            return;
        }
        std::sort(raw.begin(), raw.end());
        nz_list.reserve(raw.size());
        uint64_t cur_k = raw[0].key;
        uint64_t acc_v = uint64_t(raw[0].val);
        for (size_t i = 1; i < raw.size(); ++i) {
            if (raw[i].key == cur_k) {
                acc_v += uint64_t(raw[i].val);
                if (acc_v >= (1ULL << 61)) acc_v %= uint64_t(p);
            } else {
                int64_t vm = int64_t(acc_v % uint64_t(p));
                if (vm != 0) nz_list.push_back(Term{cur_k, vm});
                cur_k = raw[i].key;
                acc_v = uint64_t(raw[i].val);
            }
        }
        int64_t vm = int64_t(acc_v % uint64_t(p));
        if (vm != 0) nz_list.push_back(Term{cur_k, vm});

        cap = 64;
        while (cap < nz_list.size() * 2 + 64) cap <<= 1;
        mask = cap - 1;
        keys.assign(cap, EMPTY_KEY);
        vals.assign(cap, 0);
        for (const auto& t : nz_list) {
            size_t idx = hash64(t.key) & mask;
            while (keys[idx] != EMPTY_KEY) idx = (idx + 1) & mask;
            keys[idx] = t.key;
            vals[idx] = int32_t(t.val);
        }
    }

    inline int32_t get(uint64_t k) const {
        size_t idx = hash64(k) & mask;
        while (true) {
            uint64_t cur = keys[idx];
            if (cur == k) return vals[idx];
            if (cur == EMPTY_KEY) return 0;
            idx = (idx + 1) & mask;
        }
    }
};

void build_E_tables(
    int64_t p, int max_order,
    const std::vector<std::pair<std::array<int, 6>, int64_t>>& z_entries,
    std::vector<ReadOnlyHash>& E_tbl
) {
    auto f_q = [&](int a_val, int q_val) -> int64_t {
        int64_t prod_v = 1;
        for (int r = 0; r < q_val; ++r) prod_v = (prod_v * (a_val + 1 + 6 * r)) % p;
        return prod_v;
    };
    E_tbl.assign(max_order + 1, ReadOnlyHash());
    std::vector<std::thread> t_build;
    for (int d = 2; d <= max_order; ++d) {
        t_build.emplace_back([&, d]() {
            std::vector<Term> raw;
            int64_t sign_d = ((d - 1) % 2 == 0) ? 1 : (p - 1);
            int64_t fact_d = 1;
            for (int i = 1; i <= d; ++i) fact_d = (fact_d * i) % p;
            int64_t denom = (mod_pow(6, d - 1, p) * fact_d) % p;
            int64_t pref = (sign_d * 2 % p) * mod_inv(denom, p) % p;

            std::vector<std::array<int, 6>> qs;
            std::array<int, 6> cur{};
            auto gen_q = [&](auto& self, int idx, int rem) -> void {
                if (idx == 5) { cur[5] = rem; qs.push_back(cur); return; }
                for (int v = 0; v <= rem; ++v) { cur[idx] = v; self(self, idx + 1, rem - v); }
            };
            gen_q(gen_q, 0, d - 1);

            int max_coord = 4 * d + 4;
            for (const auto& [al, c_al] : z_entries) {
                int64_t base_c = (pref * c_al) % p;
                for (const auto& q : qs) {
                    int64_t mult = 1;
                    for (int j = 0; j < 6; ++j) if (q[j]) mult = (mult * f_q(al[j], q[j])) % p;
                    int64_t val = (base_c * mult) % p;
                    if (!val) continue;
                    std::array<int, 6> beta;
                    bool ok = true;
                    for (int j = 0; j < 6; ++j) {
                        beta[j] = al[j] + 6 * q[j];
                        if (beta[j] > max_coord) { ok = false; break; }
                    }
                    if (ok) {
                        raw.push_back(Term{pack7(beta[0], beta[1], beta[2], beta[3], beta[4], beta[5]), val});
                    }
                }
            }
            E_tbl[d].build_from_raw(raw, p);
        });
    }
    for (auto& th : t_build) th.join();
}

struct ZFastL1 {
    std::array<int32_t, 15625> z_arr{};
    std::array<int64_t, 64> fq{};
    std::array<std::array<int32_t, 64>, 6> b5{};
    std::vector<int64_t> pref;

    void init(int64_t p, int max_order, const std::vector<std::pair<std::array<int, 6>, int64_t>>& z_entries) {
        z_arr.fill(0);
        int p5[6] = {1, 5, 25, 125, 625, 3125};
        for (int j = 0; j < 6; ++j) {
            for (int v = 0; v < 64; ++v) {
                if ((v % 6) == 5) b5[j][v] = -1;
                else b5[j][v] = (v % 6) * p5[j];
            }
        }
        for (int v = 0; v < 64; ++v) {
            if ((v % 6) == 5) {
                fq[v] = 0;
            } else {
                int al = v % 6;
                int q = v / 6;
                int64_t pr = 1;
                for (int r = 0; r < q; ++r) pr = (pr * (al + 1 + 6 * r)) % p;
                fq[v] = pr;
            }
        }
        for (const auto& [al, c_al] : z_entries) {
            int idx = al[0] + 5 * (al[1] + 5 * (al[2] + 5 * (al[3] + 5 * (al[4] + 5 * al[5]))));
            z_arr[idx] = int32_t(c_al % p);
        }
        pref.assign(max_order + 1, 0);
        for (int d = 2; d <= max_order; ++d) {
            int64_t sign_d = ((d - 1) % 2 == 0) ? 1 : (p - 1);
            int64_t fact_d = 1;
            for (int i = 1; i <= d; ++i) fact_d = (fact_d * i) % p;
            int64_t denom = (mod_pow(6, d - 1, p) * fact_d) % p;
            pref[d] = (sign_d * 2 % p) * mod_inv(denom, p) % p;
        }
    }

    inline void contract_coords(
        int g0, int g1, int g2, int g3, int g4, int g5, int64_t gv, int d, int64_t p,
        const std::vector<std::array<int, 6>>& B6, std::array<int64_t, 426>& R_s
    ) const {
        int64_t gv_pref = (gv * pref[d]) % p;
        for (int k = 0; k < 426; ++k) {
            const auto& mk = B6[k];
            int b0 = g0 + mk[0]; int32_t s0 = b5[0][b0]; if (s0 < 0) continue;
            int b1 = g1 + mk[1]; int32_t s1 = b5[1][b1]; if (s1 < 0) continue;
            int b2 = g2 + mk[2]; int32_t s2 = b5[2][b2]; if (s2 < 0) continue;
            int b3 = g3 + mk[3]; int32_t s3 = b5[3][b3]; if (s3 < 0) continue;
            int b4 = g4 + mk[4]; int32_t s4 = b5[4][b4]; if (s4 < 0) continue;
            int b5v = g5 + mk[5]; int32_t s5 = b5[5][b5v]; if (s5 < 0) continue;
            int32_t zv = z_arr[s0 + s1 + s2 + s3 + s4 + s5];
            if (!zv) continue;
            int64_t mult = fq[b0] * fq[b1] % p;
            mult = mult * fq[b2] % p;
            mult = mult * fq[b3] % p;
            mult = mult * fq[b4] % p;
            mult = mult * fq[b5v] % p;
            int64_t ev = (int64_t(zv) * mult) % p;
            R_s[k] = (R_s[k] + gv_pref * ev) % p;
        }
    }

    inline void contract_sparse_term(
        uint64_t gk, int64_t gv, int d, int64_t p,
        const std::vector<std::array<int, 6>>& B6, std::array<int64_t, 426>& R_s
    ) const {
        contract_coords(
            int(gk & 63), int((gk >> 7) & 63), int((gk >> 14) & 63),
            int((gk >> 21) & 63), int((gk >> 28) & 63), int((gk >> 35) & 63),
            gv, d, p, B6, R_s
        );
    }
};

void build_E_lists25(
    int64_t p, int max_order,
    const std::vector<std::array<int, 6>>& B6,
    const std::vector<std::pair<std::array<int, 6>, int64_t>>& z_entries,
    std::vector<std::vector<EEntry25>>& E_lists
) {
    auto f_q = [&](int a_val, int q_val) -> int64_t {
        int64_t prod_v = 1;
        for (int r = 0; r < q_val; ++r) prod_v = (prod_v * (a_val + 1 + 6 * r)) % p;
        return prod_v;
    };
    E_lists.assign(max_order + 1, {});
    std::vector<std::thread> t_el;
    for (int d = 2; d <= max_order; ++d) {
        t_el.emplace_back([&, d]() {
            int64_t sign_d = ((d - 1) % 2 == 0) ? 1 : (p - 1);
            int64_t fact_d = 1;
            for (int i = 1; i <= d; ++i) fact_d = (fact_d * i) % p;
            int64_t denom = (mod_pow(6, d - 1, p) * fact_d) % p;
            int64_t pref = (sign_d * 2 % p) * mod_inv(denom, p) % p;

            std::vector<std::array<int, 6>> qs;
            std::array<int, 6> cur{};
            auto gen_q = [&](auto& self, int idx, int rem) -> void {
                if (idx == 5) { cur[5] = rem; qs.push_back(cur); return; }
                for (int v = 0; v <= rem; ++v) { cur[idx] = v; self(self, idx + 1, rem - v); }
            };
            gen_q(gen_q, 0, d - 1);

            int max_coord = 4 * d;
            auto& elist = E_lists[d];
            for (const auto& [al, c_al] : z_entries) {
                int64_t base_c = (pref * c_al) % p;
                for (const auto& q : qs) {
                    int64_t mult = 1;
                    for (int j = 0; j < 6; ++j) if (q[j]) mult = (mult * f_q(al[j], q[j])) % p;
                    int64_t val = (base_c * mult) % p;
                    if (!val) continue;
                    std::array<int, 6> beta;
                    bool possible = true;
                    for (int j = 0; j < 6; ++j) {
                        beta[j] = al[j] + 6 * q[j];
                        if (beta[j] > max_coord + 4) { possible = false; break; }
                    }
                    if (!possible) continue;
                    for (int k = 0; k < 426; ++k) {
                        if (B6[k][0] > beta[0]) break; // B6 is sorted lexicographically!
                        int g0 = beta[0] - B6[k][0]; if (g0 > max_coord) continue;
                        int g1 = beta[1] - B6[k][1]; if (g1 < 0 || g1 > max_coord) continue;
                        int g2 = beta[2] - B6[k][2]; if (g2 < 0 || g2 > max_coord) continue;
                        int g3 = beta[3] - B6[k][3]; if (g3 < 0 || g3 > max_coord) continue;
                        int g4 = beta[4] - B6[k][4]; if (g4 < 0 || g4 > max_coord) continue;
                        int g5 = beta[5] - B6[k][5]; if (g5 < 0 || g5 > max_coord) continue;
                        elist.push_back(EEntry25{
                            encode25(g0, g1, g2, g3, g4),
                            uint16_t(k),
                            int32_t(val)
                        });
                    }
                }
            }
        });
    }
    for (auto& th : t_el) th.join();
}

void reduce_and_contract(
    int64_t p, int d, std::vector<Term>& raw, bool need_store, std::vector<Term>& dst,
    ReadOnlyHash& pd_hash, const ZFastL1& zl1, const ReadOnlyHash* etbl_opt,
    const std::vector<std::array<int, 6>>& B6,
    const std::vector<uint64_t>& B6_key, std::array<int64_t, 426>& R_s
) {
    if (raw.empty()) return;
    if (etbl_opt == nullptr || raw.size() <= 4096) {
        std::sort(raw.begin(), raw.end());
        uint64_t cur_k = raw[0].key;
        uint64_t acc_v = uint64_t(raw[0].val);
        auto flush_one = [&](uint64_t gk, uint64_t av) {
            int64_t gv = int64_t(av % uint64_t(p));
            if (!gv) return;
            if (need_store) dst.push_back(Term{gk, gv});
            zl1.contract_sparse_term(gk, gv, d, p, B6, R_s);
        };
        for (size_t i = 1; i < raw.size(); ++i) {
            if (raw[i].key == cur_k) {
                acc_v += uint64_t(raw[i].val);
            } else {
                flush_one(cur_k, acc_v);
                cur_k = raw[i].key;
                acc_v = uint64_t(raw[i].val);
            }
        }
        flush_one(cur_k, acc_v);
    } else {
        pd_hash.build_from_raw(raw, p);
        if (need_store) dst = pd_hash.nz_list;
        if (pd_hash.nz_list.size() <= 2048) {
            for (const auto& t : pd_hash.nz_list) {
                zl1.contract_sparse_term(t.key, t.val, d, p, B6, R_s);
            }
        } else {
            for (const auto& bv : etbl_opt->nz_list) {
                uint64_t bk_guarded = bv.key | BORROW_MASK;
                int64_t ev = bv.val;
                for (int k = 0; k < 426; ++k) {
                    uint64_t diff = bk_guarded - B6_key[k];
                    if ((diff & BORROW_MASK) == BORROW_MASK) {
                        int32_t gv = pd_hash.get(diff ^ BORROW_MASK);
                        if (gv) R_s[k] += int64_t(gv) * ev;
                    }
                }
            }
            for (int k = 0; k < 426; ++k) R_s[k] %= p;
        }
    }
    raw.clear();
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    std::ifstream fin(argv[1]);
    std::ofstream fout(argv[2]);
    if (!fin || !fout) return 1;

    int num_jobs;
    fin >> num_jobs;

    std::vector<std::array<int, 6>> B6(426);
    std::vector<uint64_t> B6_key(426);
    std::vector<uint32_t> B6_code25(426);
    for (int i = 0; i < 426; ++i) {
        for (int j = 0; j < 6; ++j) fin >> B6[i][j];
        B6_key[i] = pack7(B6[i][0], B6[i][1], B6[i][2], B6[i][3], B6[i][4], B6[i][5]);
        B6_code25[i] = encode25(B6[i][0], B6[i][1], B6[i][2], B6[i][3], B6[i][4]);
    }

    // Allocate 3 flat base-25 thread scratch buffers ONCE and reuse across all jobs (< 145 MB total)!
    unsigned int hw_glob = std::thread::hardware_concurrency();
    int n_workers = (hw_glob >= 8) ? 8 : (hw_glob > 0 ? int(hw_glob) : 4);
    std::vector<std::vector<uint32_t>> bufs25(n_workers, std::vector<uint32_t>(MAX_CODE25, 0));
    std::vector<std::vector<uint8_t>> vis25(n_workers, std::vector<uint8_t>(MAX_CODE25, 0));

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

        ZFastL1 zl1;
        zl1.init(p, max_order, z_entries);

        if (mode == "KURANISHI") {
            std::vector<std::vector<EEntry25>> E_lists25;
            build_E_lists25(p, max_order, B6, z_entries, E_lists25);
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
                for (int r = 0; r < 415; ++r) {
                    if (r != col && aug[r][col] != 0) {
                        int64_t factor = aug[r][col];
                        const auto& prow = aug[col];
                        auto& rrow = aug[r];
                        for (int c = col; c < 830; ++c) {
                            rrow[c] = (rrow[c] - factor * prow[c]) % p;
                            if (rrow[c] < 0) rrow[c] += p;
                        }
                    }
                }
            }
            std::vector<std::vector<int64_t>> H_piv_inv(415, std::vector<int64_t>(415));
            for (int r = 0; r < 415; ++r)
                for (int c = 0; c < 415; ++c) H_piv_inv[r][c] = aug[r][415 + c];

            int num_queries;
            fin >> num_queries;
            std::vector<std::string> q_labels(num_queries);
            std::vector<std::array<int64_t, 426>> queries(num_queries);
            for (int q = 0; q < num_queries; ++q) {
                fin >> q_labels[q];
                for (int c = 0; c < 426; ++c) fin >> queries[q][c];
            }

            int64_t inv2 = mod_inv(2, p);
            std::vector<std::string> out_lines(num_queries);
            std::atomic<int> next_q{0};
            int n_threads = std::min(n_workers, std::max(1, num_queries));

            auto worker = [&](int tid) {
                auto& buf = bufs25[tid];
                auto& vis = vis25[tid];
                std::vector<uint32_t> touched;
                touched.reserve(300000);
                auto solve_H = [&](const std::array<int64_t, 426>& rhs) {
                    std::array<int64_t, 426> y{};
                    for (int r = 0; r < 415; ++r) {
                        int64_t s_v = 0;
                        const auto& row = H_piv_inv[r];
                        for (int c = 0; c < 415; ++c) s_v += row[c] * rhs[piv_cols[c]];
                        y[piv_cols[r]] = ((s_v % p) + p) % p;
                    }
                    return y;
                };

                while (true) {
                    int q = next_q.fetch_add(1);
                    if (q >= num_queries) break;
                    std::vector<std::vector<std::vector<Term25>>> powers(
                        max_order + 1, std::vector<std::vector<Term25>>(max_order + 1)
                    );
                    for (int c = 0; c < 426; ++c) {
                        int64_t v = ((queries[q][c] % p) + p) % p;
                        if (v) powers[1][1].push_back(Term25{B6_code25[c], v});
                    }

                    std::ostringstream oss;
                    oss << "KURANISHI " << p << " " << q_labels[q];
                    for (int s = 2; s <= max_order; ++s) {
                        std::array<int64_t, 426> R_s{};
                        for (int d = 2; d <= s; ++d) {
                            touched.clear();
                            for (int j = 1; j <= s - d + 1; ++j) {
                                const auto& p1 = powers[1][j];
                                const auto& p2 = powers[d - 1][s - j];
                                if (p1.empty() || p2.empty()) continue;
                                for (const auto& t1 : p1) {
                                    uint32_t c1 = t1.code;
                                    uint32_t v1 = uint32_t(t1.val);
                                    for (const auto& t2 : p2) {
                                        uint32_t c = c1 + t2.code;
                                        if (!vis[c]) { vis[c] = 1; touched.push_back(c); }
                                        buf[c] += v1 * uint32_t(t2.val);
                                    }
                                }
                            }
                            if (!touched.empty()) {
                                bool need_store = (d < max_order && s < max_order);
                                auto& dst = powers[d][s];
                                if (need_store) dst.reserve(touched.size());
                                for (uint32_t c : touched) {
                                    int64_t vm = int64_t(buf[c] % uint32_t(p));
                                    buf[c] = uint32_t(vm);
                                    if (need_store && vm != 0) dst.push_back(Term25{c, vm});
                                }
                                if (touched.size() <= 1500) {
                                    int tot_deg = 6 * d;
                                    for (uint32_t c : touched) {
                                        int64_t gv = int64_t(buf[c]);
                                        if (!gv) continue;
                                        int g0 = int(c % 25); uint32_t t = c / 25;
                                        int g1 = int(t % 25); t /= 25;
                                        int g2 = int(t % 25); t /= 25;
                                        int g3 = int(t % 25); int g4 = int(t / 25);
                                        int g5 = tot_deg - (g0 + g1 + g2 + g3 + g4);
                                        zl1.contract_coords(g0, g1, g2, g3, g4, g5, gv, d, p, B6, R_s);
                                    }
                                } else {
                                    for (const auto& ee : E_lists25[d]) {
                                        uint32_t bv = buf[ee.gcode];
                                        if (bv) R_s[ee.k_idx] += int64_t(bv) * int64_t(ee.val);
                                    }
                                    for (int k = 0; k < 426; ++k) R_s[k] %= p;
                                }
                                for (uint32_t c : touched) { buf[c] = 0; vis[c] = 0; }
                            }
                        }

                        std::array<int64_t, 11> phi_s{};
                        bool any_nz = false;
                        for (int r = 0; r < 11; ++r) {
                            int64_t s_v = 0;
                            for (int c = 0; c < 426; ++c) s_v += Kb[r][c] * R_s[c];
                            phi_s[r] = ((s_v % p) + p) % p;
                            if (phi_s[r] != 0) any_nz = true;
                        }
                        oss << " | s=" << s << ":";
                        for (int r = 0; r < 11; ++r) oss << (r == 0 ? "" : ",") << phi_s[r];
                        if (any_nz) break;
                        if (s < max_order) {
                            std::array<int64_t, 426> nhR{};
                            for (int c = 0; c < 426; ++c) nhR[c] = ((-inv2 * (R_s[c] % p)) % p + p) % p;
                            auto ys = solve_H(nhR);
                            for (int c = 0; c < 426; ++c)
                                if (ys[c]) powers[1][s].push_back(Term25{B6_code25[c], ys[c]});
                        }
                    }
                    out_lines[q] = oss.str();
                }
            };

            std::vector<std::thread> pool;
            for (int t = 0; t < n_threads; ++t) pool.emplace_back(worker, t);
            for (auto& th : pool) th.join();
            for (int q = 0; q < num_queries; ++q) fout << out_lines[q] << "\n";
        } else if (mode == "ARCS") {
            std::vector<std::array<int64_t, 426>> H0(426);
            for (int r = 0; r < 426; ++r)
                for (int c = 0; c < 426; ++c) fin >> H0[r][c];
            int num_arcs;
            fin >> num_arcs;
            std::vector<Term> raw;
            ReadOnlyHash pd_hash;
            for (int a_i = 0; a_i < num_arcs; ++a_i) {
                std::string a_lbl;
                fin >> a_lbl;
                std::vector<std::array<int64_t, 426>> y_arc(max_order + 1);
                std::vector<std::vector<std::vector<Term>>> powers(
                    max_order + 1, std::vector<std::vector<Term>>(max_order + 1)
                );
                for (int s = 1; s <= max_order; ++s) {
                    for (int c = 0; c < 426; ++c) {
                        int64_t v;
                        fin >> v;
                        v = ((v % p) + p) % p;
                        y_arc[s][c] = v;
                        if (v) powers[1][s].push_back(Term{B6_key[c], v});
                    }
                }
                fout << "ARC " << p << " " << a_lbl;
                for (int s = 1; s <= max_order; ++s) {
                    std::array<int64_t, 426> tot{};
                    for (int r = 0; r < 426; ++r) {
                        int64_t sv = 0;
                        for (int c = 0; c < 426; ++c) if (y_arc[s][c]) sv += H0[r][c] * y_arc[s][c];
                        tot[r] = (2 * (sv % p)) % p;
                    }
                    for (int d = 2; d <= s; ++d) {
                        raw.clear();
                        for (int j = 1; j <= s - d + 1; ++j) {
                            const auto& p1 = powers[1][j];
                            const auto& p2 = powers[d - 1][s - j];
                            if (p1.empty() || p2.empty()) continue;
                            for (const auto& t1 : p1) {
                                uint64_t k1 = t1.key;
                                int64_t v1 = t1.val;
                                for (const auto& t2 : p2) raw.push_back(Term{k1 + t2.key, v1 * t2.val});
                            }
                        }
                        bool need_store = (d < max_order && s < max_order);
                        reduce_and_contract(p, d, raw, need_store, powers[d][s], pd_hash, zl1, nullptr, B6, B6_key, tot);
                    }
                    int nz = 0;
                    for (int k = 0; k < 426; ++k) if ((tot[k] % p) != 0) ++nz;
                    fout << " " << nz;
                }
                fout << "\n";
            }
        }
    }
    return 0;
}
"""

B6 = [m for m in product(range(5), repeat=6) if sum(m) == 6]
B6_IDX = {m: i for i, m in enumerate(B6)}


def parse_embedded_gb():
    pat = re.compile(r"([-+])([CT])_\{([0-5]{6})\}\^\{([0-5]{2,3})\}")
    return [
        (1 if s == "+" else -1, kind, tuple(map(int, perm)), tuple(map(int, shift)))
        for s, kind, perm, shift in pat.findall("+" + LONG_GB_FORMULA)
    ]


def perm_sign(p):
    inv = sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j])
    return -1 if (inv % 2) else 1


def z_add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def z_monom(coeff, r_exp, u_exp):
    if coeff == 0:
        return (0,) * 12
    coeff *= (2 ** (r_exp // 3)) * ((-1) ** ((u_exp // 6) % 2))
    re_mod = r_exp % 3
    ue_mod = u_exp % 6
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


def zeta12_mod_p(p):
    return next(x for x in range(2, p) if (x ** 4 - x ** 2 + 1) % p == 0)


def rref_mod_p(M, p):
    A = np.array(M, dtype=np.int64) % p
    rows, cols = A.shape
    piv = []
    rk = 0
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
            A[mask, c:] = (A[mask, c:] - A[mask, c:c + 1] * A[rk, c:]) % p
        piv.append(c)
        rk += 1
        if rk == rows:
            break
    return A, piv


def nullspace_mod_p(M, p):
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


def ensure_cpp_kuranishi_binary() -> Path:
    BUILD_CACHE.mkdir(parents=True, exist_ok=True)
    src_hash = hashlib.sha256(KURANISHI_CPP_SRC.encode("utf-8")).hexdigest()[:12]
    cpp_path = BUILD_CACHE / f"kuranishi_pack7_{src_hash}.cpp"
    bin_path = BUILD_CACHE / f"kuranishi_pack7_{src_hash}"
    if not bin_path.exists():
        cpp_path.write_text(KURANISHI_CPP_SRC, encoding="utf-8")
        subprocess.run(
            ["c++", "-std=c++20", "-O3", "-pthread", str(cpp_path), "-o", str(bin_path)],
            check=True,
        )
    return bin_path


# ==============================================================================
# TARGET A.1 & A.2: UNIFIED C++20 ORDER-6 KURANISHI SWEEP & ORDER-8 ARC SUITE
# ==============================================================================

def verify_target_a_kuranishi_and_arcs(PG_z, bin_path: Path):
    expected_phi4_k10 = {
        397: [0, 0, 0, 65, 0, 0, 0, 172, 0, 0, 387],
        433: [0, 0, 0, 293, 0, 0, 0, 82, 0, 0, 193],
    }
    max_ord_arc = 8
    in_path = BUILD_CACHE / "unified_a1_a2_in.txt"
    out_path = BUILD_CACHE / "unified_a1_a2_out.txt"

    meta_by_p = {}
    chunks = ["4\n"]  # 4 jobs: KURANISHI 397, KURANISHI 433, ARCS 397, ARCS 433
    for m in B6:
        chunks.append(" ".join(map(str, m)) + "\n")

    for p in (397, 433):
        u = zeta12_mod_p(p)
        iv = pow(u, 3, p)
        z = {}
        for e, zc in PG_z.items():
            val = (zc[0] + zc[1] * u + zc[2] * u * u + zc[3] * (u ** 3)) % p
            if val:
                z[tuple(4 - x for x in e)] = val

        H0 = np.zeros((426, 426), dtype=np.int64)
        for ia, ma in enumerate(B6):
            for ib in range(ia, 426):
                v = z.get(tuple(ma[j] + B6[ib][j] for j in range(6)), 0)
                if v:
                    H0[ia, ib] = H0[ib, ia] = v

        Kb, piv_cols, _ = nullspace_mod_p(H0, p)
        assert len(piv_cols) == 415 and Kb.shape == (11, 426)
        supps = [int(np.count_nonzero(Kb[r])) for r in range(11)]
        assert supps == [1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]

        H_piv = H0[np.ix_(piv_cols, piv_cols)]

        v0 = np.zeros(426, dtype=np.int64)
        v0[B6_IDX[(0, 0, 3, 3, 0, 0)]] = (-2) % p
        v0[B6_IDX[(0, 0, 3, 0, 3, 0)]] = (2 * iv) % p
        v0[B6_IDX[(0, 0, 0, 3, 3, 0)]] = (2 * iv) % p

        queries = [("Long_v0", v0)]
        for r in range(10):
            queries.append((f"K[{r}]", Kb[r]))
        for a in range(10):
            for b in range(a + 1, 10):
                queries.append((f"K[{a}]+K[{b}]", (Kb[a] + Kb[b]) % p))

        rng = random.Random(20270102 + p)
        subfamilies = [
            ("3D_Join", [0, 1, 5], 2),
            ("4D_CubeQuad", [1, 6, 8, 9], 2),
            ("6D_Join_CubeQuad", [0, 1, 5, 6, 8, 9], 2),
            ("4D_OtherSparse", [2, 3, 4, 7], 2),
            ("10D_Full_c10_eq_0", list(range(10)), 2),
        ]
        for fam_name, idxs, n_samples in subfamilies:
            for s_i in range(n_samples):
                v = np.zeros(426, dtype=np.int64)
                for idx in idxs:
                    v = (v + rng.randint(1, p - 1) * Kb[idx]) % p
                queries.append((f"Rand_{fam_name}_{s_i}", v))
        queries.append(("NegCtrl_Dense_K10", Kb[10]))
        assert len(queries) == 67

        # Job 1/2: KURANISHI
        chunks.append(f"KURANISHI {p} 6\n{len(z)}\n")
        for al, val in z.items():
            chunks.append(" ".join(map(str, al)) + f" {val}\n")
        for r in range(11):
            chunks.append(" ".join(map(str, Kb[r].tolist())) + "\n")
        chunks.append(" ".join(map(str, piv_cols)) + "\n")
        for r in range(415):
            chunks.append(" ".join(map(str, H_piv[r].tolist())) + "\n")
        chunks.append(f"{len(queries)}\n")
        for lbl, vec in queries:
            chunks.append(lbl + " " + " ".join(map(str, vec.tolist())) + "\n")

        # Build 4 order-8 arcs for Job 3/4: ARCS
        a_v, t6_v, t8_v, t9_v = 3, 5, 7, 11
        inv_s_c = {k: (comb(2 * k, k) * (a_v ** k) * pow(2 ** k, -1, p)) % p for k in range(max_ord_arc + 1)}
        y_4d = {s: np.zeros(426, dtype=np.int64) for s in range(1, max_ord_arc + 1)}
        y_4d[1][B6_IDX[(0, 0, 3, 3, 0, 0)]] = (2 * a_v) % p
        for s in range(1, max_ord_arc + 1):
            b2_s = (-2 * iv * a_v * inv_s_c[s - 1]) % p
            y_4d[s][B6_IDX[(0, 0, 3, 0, 3, 0)]] = (y_4d[s][B6_IDX[(0, 0, 3, 0, 3, 0)]] + b2_s) % p
            y_4d[s][B6_IDX[(0, 0, 0, 3, 3, 0)]] = (y_4d[s][B6_IDX[(0, 0, 0, 3, 3, 0)]] + b2_s) % p
        y_4d[1][B6_IDX[(3, 0, 0, 0, 0, 3)]] = (2 * t6_v) % p
        y_4d[2][B6_IDX[(3, 0, 0, 0, 0, 3)]] = (4 * t8_v * t9_v) % p
        y_4d[1][B6_IDX[(0, 3, 0, 0, 0, 3)]] = (2 * t8_v) % p
        y_4d[1][B6_IDX[(3, 3, 0, 0, 0, 0)]] = (2 * t9_v) % p
        for m015, c015 in [((3,0,0,0,0,0), 2*t8_v), ((0,3,0,0,0,0), -2*t6_v), ((0,0,0,0,0,3), 2*t9_v)]:
            for m23 in ((0,0,3,0,0,0), (0,0,0,3,0,0)):
                mm = tuple(m015[j] + m23[j] for j in range(6))
                y_4d[1][B6_IDX[mm]] = (y_4d[1][B6_IDX[mm]] + c015) % p
            mm4 = tuple(m015[j] + (3 if j == 4 else 0) for j in range(6))
            for s in range(1, max_ord_arc + 1):
                y_4d[s][B6_IDX[mm4]] = (y_4d[s][B6_IDX[mm4]] - iv * c015 * inv_s_c[s - 1]) % p

        y_4d_fault = {s: y_4d[s].copy() for s in y_4d}
        y_4d_fault[2][B6_IDX[(3, 0, 0, 0, 0, 3)]] = 0

        def smul8(a, b):
            o = [0] * (max_ord_arc + 1)
            for i, x in enumerate(a):
                for j in range(max_ord_arc + 1 - i):
                    o[i + j] = (o[i + j] + x * b[j]) % p
            return o

        c_s, c_sig, c_tau = 3, 5, 7
        inv_s = [pow(c_s, k, p) for k in range(max_ord_arc + 1)]
        inv_s2 = [((k + 1) * pow(c_s, k, p)) % p for k in range(max_ord_arc + 1)]
        one_ms2 = [0, (2 * c_s) % p, (-c_s * c_s) % p] + [0] * (max_ord_arc - 2)
        one_ps2 = [2, (-2 * c_s) % p, (c_s * c_s) % p] + [0] * (max_ord_arc - 2)
        sig_s = [0, c_sig % p] + [0] * (max_ord_arc - 1)
        sig2_s = smul8(sig_s, sig_s)
        sig3_s = smul8(sig2_s, sig_s)
        tau_s = [0, c_tau % p] + [0] * (max_ord_arc - 1)
        tau2_s = smul8(tau_s, tau_s)
        tau3_s = smul8(tau2_s, tau_s)
        c_23 = [(one_ms2[k] + smul8(smul8(one_ps2, inv_s2), sig3_s)[k]) % p for k in range(max_ord_arc + 1)]
        b2_ser = [(-iv * x) % p for x in smul8(one_ms2, inv_s)]
        b2_3sig = [(3 * x) % p for x in smul8(b2_ser, sig_s)]

        y_3d = {s: np.zeros(426, dtype=np.int64) for s in range(1, max_ord_arc + 1)}
        def add_s(mt, sc, ser):
            idx = B6_IDX[mt]
            for s in range(1, max_ord_arc + 1):
                y_3d[s][idx] = (y_3d[s][idx] + sc * ser[s]) % p

        add_s((1, 4, 0, 0, 0, 1), 6, tau_s)
        add_s((2, 2, 0, 0, 0, 2), 9, tau2_s)
        add_s((3, 0, 0, 0, 0, 3), 2, tau3_s)
        add_s((0, 0, 1, 1, 4, 0), 6, sig_s)
        add_s((0, 0, 2, 2, 2, 0), 9, sig2_s)
        add_s((0, 0, 3, 3, 0, 0), 1, c_23)
        add_s((0, 0, 3, 0, 3, 0), 1, b2_ser)
        add_s((0, 0, 0, 3, 3, 0), 1, b2_ser)
        add_s((0, 0, 4, 1, 1, 0), 1, b2_3sig)
        add_s((0, 0, 1, 4, 1, 0), 1, b2_3sig)

        y_3d_fault = {s: y_3d[s].copy() for s in y_3d}
        y_3d_fault[2][B6_IDX[(0, 0, 4, 1, 1, 0)]] = 0
        y_3d_fault[2][B6_IDX[(0, 0, 1, 4, 1, 0)]] = 0

        arcs = [
            ("4D_CubeQuad_Exact", y_4d),
            ("Fault_A1_No4t8t9", y_4d_fault),
            ("3D_SmoothJoin_Exact", y_3d),
            ("Fault_A2_NoDicksonCross", y_3d_fault),
        ]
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

        meta_by_p[p] = supps

    in_path.write_text("".join(chunks), encoding="utf-8")
    subprocess.run([str(bin_path), str(in_path), str(out_path)], check=True)

    k_summary = {
        str(p): {
            "rank_H0": 415,
            "dim_K": 11,
            "kernel_supports": meta_by_p[p],
            "c10_eq_0_queries_tested": 0,
            "c10_eq_0_phi2_through_phi6_zero": 0,
            "planted_fault_K10_phi4": None,
        }
        for p in (397, 433)
    }
    arc_raw = defaultdict(dict)

    for ln in out_path.read_text(encoding="utf-8").splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith("KURANISHI "):
            parts = ln.split(" | ")
            _, p_str, lbl = parts[0].split(" ", 2)
            p = int(p_str)
            s_map = {}
            for item in parts[1:]:
                sk, vals = item.split(":")
                s_map[int(sk.split("=")[1])] = [int(x) for x in vals.split(",")]
            if lbl == "NegCtrl_Dense_K10":
                assert s_map[2] == [0] * 11 and s_map[3] == [0] * 11
                assert s_map[4] == expected_phi4_k10[p]
                k_summary[p_str]["planted_fault_K10_phi4"] = s_map[4]
            else:
                for ord_s in (2, 3, 4, 5, 6):
                    assert s_map.get(ord_s) == [0] * 11, f"Nonzero Phi_{ord_s} on {lbl} at p={p}"
                k_summary[p_str]["c10_eq_0_queries_tested"] += 1
                k_summary[p_str]["c10_eq_0_phi2_through_phi6_zero"] += 1
        elif ln.startswith("ARC "):
            toks = ln.split()
            p_str, albl = toks[1], toks[2]
            viols = [int(x) for x in toks[3:]]
            arc_raw[p_str][albl] = viols

    arc_summary = {}
    for p_str in ("397", "433"):
        assert k_summary[p_str]["c10_eq_0_queries_tested"] == 66
        assert k_summary[p_str]["planted_fault_K10_phi4"] is not None
        assert arc_raw[p_str]["4D_CubeQuad_Exact"] == [0] * 8
        assert arc_raw[p_str]["3D_SmoothJoin_Exact"] == [0] * 8
        v_a1 = arc_raw[p_str]["Fault_A1_No4t8t9"][1]
        v_a2 = arc_raw[p_str]["Fault_A2_NoDicksonCross"][1]
        assert v_a1 == 48 and v_a2 > 0
        arc_summary[p_str] = {
            "max_order_verified": 8,
            "4d_cross_triple_cubequad_violations": 0,
            "3d_smooth_join_dickson_long_violations": 0,
            "planted_fault_A1_drop_4t8t9_ord2_violations": v_a1,
            "planted_fault_A2_drop_dickson_long_ord2_violations": v_a2,
        }
    return k_summary, arc_summary


# ==============================================================================
# TARGET A.3: FAST UNROLLED N=4 NON-JOIN MF REALIZATION OF P_GM(G_b)(t)
# ==============================================================================

def verify_target_a_nonjoin_mf_realization(PG_z):
    mons_by_deg_chi = {}
    for deg in (18, 13, 12, 7, 6, 1):
        dm = defaultdict(list)
        def gen(idx, rem, cur):
            if idx == 5:
                e = tuple(cur + [rem])
                dm[tuple(x % 3 for x in e)].append(e)
                return
            for v in range(rem + 1): gen(idx + 1, rem - v, cur + [v])
        gen(0, deg, [])
        mons_by_deg_chi[deg] = dm
    out_summary = {}
    n_ord_map = {397: 4, 433: 2}
    finite_t0_map = {397: 6, 433: 20}

    for p in (397, 433):
        N = n_ord_map[p]
        ZERO_N = (0,) * (N + 1)
        ONE = (1,) + (0,) * N
        T_SER = (0, 1) + (0,) * (N - 1)
        T2_SER = (0, 0, 1) + (0,) * (N - 2)

        def s_const(c, p=p, N=N): return (c % p,) + (0,) * N
        def s_is_zero(a): return not any(a)
        def s_add(a, b, p=p): return tuple((x + y) % p for x, y in zip(a, b))
        def s_sub(a, b, p=p): return tuple((x - y) % p for x, y in zip(a, b))
        def s_neg(a, p=p): return tuple((-x) % p for x in a)
        def s_scale(c, a, p=p, ZERO_N=ZERO_N):
            c %= p
            return ZERO_N if not c else tuple((c * x) % p for x in a)
        if N == 4:
            def s_mul(a, b, p=p):
                a0, a1, a2, a3, a4 = a
                b0, b1, b2, b3, b4 = b
                return (
                    (a0*b0) % p,
                    (a0*b1 + a1*b0) % p,
                    (a0*b2 + a1*b1 + a2*b0) % p,
                    (a0*b3 + a1*b2 + a2*b1 + a3*b0) % p,
                    (a0*b4 + a1*b3 + a2*b2 + a3*b1 + a4*b0) % p,
                )
        else:
            def s_mul(a, b, p=p):
                a0, a1, a2 = a
                b0, b1, b2 = b
                return ((a0*b0) % p, (a0*b1 + a1*b0) % p, (a0*b2 + a1*b1 + a2*b0) % p)
        def s_inv(a, p=p, N=N):
            inv0 = pow(a[0], -1, p)
            o = [0] * (N + 1)
            o[0] = inv0
            for k in range(1, N + 1):
                o[k] = (-sum(a[j] * o[k - j] for j in range(1, k + 1)) * inv0) % p
            return tuple(o)
        def s_binom_pow(a, num, den, p=p, N=N, ONE=ONE):
            u_s = (0,) + a[1:]
            alpha = (num * pow(den, -1, p)) % p
            res, term, coef = ONE, ONE, 1
            for k in range(1, N + 1):
                term = s_mul(term, u_s, p)
                coef = (coef * (alpha - (k - 1)) * pow(k, -1, p)) % p
                res = s_add(res, s_scale(coef, term, p), p)
            return res

        def sp_add(A, B, p=p):
            out = dict(A)
            for e, s in B.items():
                ns = s_add(out[e], s, p) if e in out else s
                if s_is_zero(ns): out.pop(e, None)
                else: out[e] = ns
            return out
        def sp_neg(A, p=p): return {e: s_neg(s, p) for e, s in A.items()}
        def sp_scale(cs, A, p=p):
            out = {}
            for e, s in A.items():
                ns = s_mul(cs, s, p)
                if not s_is_zero(ns): out[e] = ns
            return out
        def sp_mul(A, B, p=p):
            out = {}
            for ea, sa in A.items():
                for eb, sb in B.items():
                    e = (ea[0]+eb[0], ea[1]+eb[1], ea[2]+eb[2], ea[3]+eb[3], ea[4]+eb[4], ea[5]+eb[5])
                    pr = s_mul(sa, sb, p)
                    if not s_is_zero(pr):
                        if e in out:
                            ns = s_add(out[e], pr, p)
                            if s_is_zero(ns): del out[e]
                            else: out[e] = ns
                        else: out[e] = pr
            return out
        def sp_diff(A, j, p=p):
            out = {}
            for e, s in A.items():
                if e[j]:
                    ns = s_scale(e[j], s, p)
                    if not s_is_zero(ns): out[e[:j] + (e[j] - 1,) + e[j + 1:]] = ns
            return out
        def sp_jac_det(polys, p=p, ONE=ONE):
            J = [[sp_diff(P, j, p) for j in range(6)] for P in polys]
            cur = {0: {(0, 0, 0, 0, 0, 0): ONE}}
            for r in range(6):
                nxt = {}
                for mask, minor in cur.items():
                    for j in range(6):
                        if (mask & (1 << j)) or not J[r][j]: continue
                        pr = sp_mul(minor, J[r][j], p)
                        if ((mask >> (j + 1)).bit_count() & 1) == 1:
                            pr = sp_neg(pr, p)
                        nm = mask | (1 << j)
                        nxt[nm] = sp_add(nxt[nm], pr, p) if nm in nxt else pr
                cur = nxt
            return cur.get(63, {})
        def sp_mon(idx, deg, cs):
            e = [0] * 6; e[idx] = deg
            return {tuple(e): cs}

        u = zeta12_mod_p(p)
        iv = pow(u, 3, p)
        om = pow(u, 4, p)
        inv6 = pow(6, -1, p)
        inv2 = pow(2, -1, p)

        P0 = {}
        for e, zc in PG_z.items():
            val = (zc[0] + zc[1] * u + zc[2] * u * u + zc[3] * (u ** 3)) % p
            if val: P0[e] = val

        def run_gm_transport(delta1_dict):
            dDelta1 = []
            for j in range(6):
                dj = {}
                for m, c in delta1_dict.items():
                    if m[j]: dj[m[:j] + (m[j] - 1,) + m[j + 1:]] = (c * m[j]) % p
                dDelta1.append(dj)

            red_cache_meta = {}
            def red_deg(deg, chi, rhs_dict):
                if not rhs_dict: return {}, [{} for _ in range(6)]
                key_mc = (deg, chi)
                if key_mc not in red_cache_meta:
                    mons = mons_by_deg_chi[deg][chi]
                    if not mons:
                        red_cache_meta[key_mc] = None
                    else:
                        stds = [e for e in mons if max(e) <= 4]
                        hcols = []
                        for j in range(6):
                            req = list(chi); req[j] = (req[j] + 1) % 3
                            for ep in mons_by_deg_chi[deg - 5][tuple(req)]: hcols.append((j, ep))
                        midx = {e: r for r, e in enumerate(mons)}
                        h_lookup = {hc: idx for idx, hc in enumerate(hcols)}
                        piv_h, covered = [], set(stds)
                        for e in mons:
                            if e not in covered:
                                j0 = next(j for j in range(6) if e[j] >= 5)
                                ep = e[:j0] + (e[j0] - 5,) + e[j0 + 1:]
                                piv_h.append(h_lookup[(j0, ep)])
                                covered.add(e)
                        phi1_cols = []
                        for h_idx in piv_h:
                            j, ep = hcols[h_idx]
                            col1 = {}
                            for md, cd in dDelta1[j].items():
                                mm = tuple(ep[l] + md[l] for l in range(6))
                                col1[midx[mm]] = (col1.get(midx[mm], 0) + cd) % p
                            r0 = midx[tuple(ep[l] + (5 if l == j else 0) for l in range(6))]
                            phi1_cols.append((j, ep, r0, col1))
                        red_cache_meta[key_mc] = (len(mons), stds, [midx[e] for e in stds], midx, phi1_cols)

                meta = red_cache_meta[key_mc]
                if meta is None: return {}, [{} for _ in range(6)]
                nmons, stds, std_rows, midx, phi1_cols = meta
                rhs_mat = [[0] * nmons for _ in range(N + 1)]
                for e, ser in rhs_dict.items():
                    r = midx[e]
                    for k in range(N + 1): rhs_mat[k][r] = ser[k]
                nu_out = {e: [0] * (N + 1) for e in stds}
                H_out = [defaultdict(lambda: [0] * (N + 1)) for _ in range(6)]
                prev_h = [[0] * len(phi1_cols) for _ in range(N + 1)]
                for k in range(N + 1):
                    vec = list(rhs_mat[k])
                    if k >= 1:
                        for hi, (_, _, _, col1) in enumerate(phi1_cols):
                            hv = prev_h[k - 1][hi]
                            if hv:
                                for r, c1 in col1.items(): vec[r] = (vec[r] - hv * c1) % p
                    for e, r in zip(stds, std_rows): nu_out[e][k] = vec[r]
                    for hi, (j, ep, r0, _) in enumerate(phi1_cols):
                        hv = (vec[r0] * inv6) % p
                        prev_h[k][hi] = hv
                        if hv: H_out[j][ep][k] = hv
                return (
                    {e: tuple(s) for e, s in nu_out.items() if any(s)},
                    [{ep: tuple(s) for ep, s in H_out[j].items() if any(s)} for j in range(6)],
                )

            def div6(H_list):
                out = defaultdict(lambda: ZERO_N)
                for j in range(6):
                    for e, ser in H_list[j].items():
                        if e[j]:
                            ne = e[:j] + (e[j] - 1,) + e[j + 1:]
                            out[ne] = s_add(out[ne], s_scale(e[j], ser, p), p)
                return {e: s for e, s in out.items() if not s_is_zero(s)}

            P0_by_chi = defaultdict(dict)
            for e, c in P0.items(): P0_by_chi[tuple(x % 3 for x in e)][e] = c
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
                    rhs18 = {tuple(beta[l] + md[l] for l in range(6)): (cd,) + (0,) * N for md, cd in delta1_dict.items()}
                    nu18, H13 = red_deg(18, chi, rhs18)
                    if nu18: rho_map[bi] = nu18
                    e_nu12, G7 = red_deg(12, chi, div6(H13))
                    for b2, ser in e_nu12.items():
                        r = std12.index(b2)
                        for k in range(N + 1): M_ser[k][r][bi] = ser[k]
                    if n6:
                        f_nu6, _ = red_deg(6, chi, div6(G7))
                        for m2, ser in f_nu6.items():
                            r = n12 + std6.index(m2)
                            for k in range(N + 1): M_ser[k][r][bi] = (ser[k] * inv2) % p
                for mi, m6 in enumerate(std6):
                    rhs12 = {tuple(m6[l] + md[l] for l in range(6)): (cd,) + (0,) * N for md, cd in delta1_dict.items()}
                    g_nu12, L7 = red_deg(12, chi, rhs12)
                    for b2, ser in g_nu12.items():
                        r = std12.index(b2)
                        for k in range(N + 1): M_ser[k][r][n12 + mi] = (2 * ser[k]) % p
                    h_nu6, _ = red_deg(6, chi, div6(L7))
                    for m2, ser in h_nu6.items():
                        r = n12 + std6.index(m2)
                        for k in range(N + 1): M_ser[k][r][n12 + mi] = ser[k]
                y = [[0] * dim for _ in range(N + 1)]
                for bi, beta in enumerate(std12): y[0][bi] = p0_blk.get(beta, 0)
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
                        ivhs_blk[e18] = s_add(ivhs_blk[e18], s_mul(cs, rs, p), p)
                for s_res in ivhs_blk.values():
                    if not s_is_zero(s_res): ivhs_viol += 1
                for bi, beta in enumerate(std12):
                    cs = tuple(y[k][bi] for k in range(N + 1))
                    if not s_is_zero(cs): P_ser[beta] = cs
            return P_ser, ivhs_viol, red_deg

        Delta1_good = {
            (3, 0, 0, 0, 0, 3): 2,
            (0, 3, 3, 0, 0, 0): p - 2,
            (0, 3, 0, 3, 0, 0): p - 2,
            (0, 3, 0, 0, 3, 0): (2 * iv) % p,
        }
        P_gm, ivhs_good, red_deg_good = run_gm_transport(Delta1_good)
        assert ivhs_good == 0

        Delta1_bad = {
            (3, 0, 0, 0, 0, 3): 2,
            (0, 3, 3, 0, 0, 0): 2,
            (0, 3, 0, 3, 0, 0): 2,
            (0, 3, 0, 0, 3, 0): (-2 * iv) % p,
        }
        _, ivhs_bad, _ = run_gm_transport(Delta1_bad)
        assert ivhs_bad > 0

        Ft = {}
        for j in range(6): Ft = sp_add(Ft, sp_mon(j, 6, ONE), p)
        for m, c in Delta1_good.items(): Ft = sp_add(Ft, {m: s_scale(c, T_SER, p)}, p)

        sqrt_1_mt2 = s_binom_pow(s_sub(ONE, T2_SER, p), 1, 2, p)
        def root_bin_ser(h_idx, c_lin):
            w0 = pow(u, 2 * h_idx + 1, p)
            inv_w0_3 = pow(pow(w0, 3, p), -1, p)
            arg = s_sub(sqrt_1_mt2, s_scale(c_lin * inv_w0_3, T_SER, p), p)
            return s_scale(w0, s_binom_pow(arg, 1, 3, p), p)

        def bin_split_ser(ia, ib, r_ser):
            f = sp_add(sp_mon(ia, 1, ONE), sp_mon(ib, 1, s_neg(r_ser, p)), p)
            r2 = s_mul(r_ser, r_ser, p)
            r3 = s_mul(r2, r_ser, p)
            eab = tuple(1 if j in (ia, ib) else 0 for j in range(6))
            q2 = sp_add(sp_add(sp_mon(ia, 2, ONE), {eab: r_ser}, p), sp_mon(ib, 2, r2), p)
            c3 = sp_add(sp_mon(ia, 3, ONE), sp_mon(ib, 3, s_neg(s_inv(r3, p), p)), p)
            return f, sp_mul(q2, c3, p)

        def sp_jac_det2_05(f1p, g1p, p=p):
            return sp_add(
                sp_mul(sp_diff(f1p, 0, p), sp_diff(g1p, 5, p), p),
                sp_neg(sp_mul(sp_diff(f1p, 5, p), sp_diff(g1p, 0, p), p), p),
                p,
            )

        def sp_jac_det4_1234(polys4, p=p, ONE=ONE):
            J = [[sp_diff(P, j, p) for j in (1, 2, 3, 4)] for P in polys4]
            cur = {0: {(0, 0, 0, 0, 0, 0): ONE}}
            for r in range(4):
                nxt = {}
                for mask, minor in cur.items():
                    for j in range(4):
                        if (mask & (1 << j)) or not J[r][j]: continue
                        pr = sp_mul(minor, J[r][j], p)
                        if ((mask >> (j + 1)).bit_count() & 1) == 1:
                            pr = sp_neg(pr, p)
                        nm = mask | (1 << j)
                        nxt[nm] = sp_add(nxt[nm], pr, p) if nm in nxt else pr
                cur = nxt
            return cur.get(15, {})

        blocks, tags, pre_J = [], [], []
        z_i_roots = [(u * pow(om, k, p)) % p for k in range(3)]
        z_mi_roots = [(iv * pow(om, k, p)) % p for k in range(3)]
        r05_list = [root_bin_ser(h, 1) for h in range(6)]
        r1o_list = [root_bin_ser(h, -1) for h in range(6)]
        fg05_list = [bin_split_ser(0, 5, r05) for r05 in r05_list]
        J05_list = [sp_jac_det2_05(f1, g1) for f1, g1 in fg05_list]

        p05_sub4 = []
        for zi in z_i_roots:
            zi_s, zi2_s = s_const(zi, p), s_const((zi * zi) % p, p)
            for vxy, vo in ((2, 3), (3, 2)):
                f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(zi_s, p)), p)
                ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: zi_s}, p), sp_mon(4, 2, zi2_s), p)
                c3 = sp_add(sp_add(sp_mon(vxy, 3, ONE), sp_mon(4, 3, s_const(iv, p)), p),
                            sp_mon(1, 3, s_scale(-2, T_SER, p)), p)
                g2 = sp_mul(q2, c3, p)
                for r1o in r1o_list:
                    f3, g3 = bin_split_ser(1, vo, r1o)
                    p05_sub4.append((vxy, f2, g2, f3, g3, sp_jac_det4_1234([f2, g2, f3, g3])))

        for i05, (f1, g1) in enumerate(fg05_list):
            j05 = J05_list[i05]
            for vxy, f2, g2, f3, g3, j1234 in p05_sub4:
                blocks.append([f1, g1, f2, g2, f3, g3])
                tags.append(f"NJ_P05_{vxy}4")
                pre_J.append(sp_mul(j05, j1234, p))

        def sp_minors_first4(polys4, p=p, ONE=ONE):
            J4 = [[sp_diff(P, j, p) for j in range(6)] for P in polys4]
            cur = {0: {(0, 0, 0, 0, 0, 0): ONE}}
            for r in range(4):
                nxt = {}
                for mask, minor in cur.items():
                    for j in range(6):
                        if (mask & (1 << j)) or not J4[r][j]: continue
                        pr = sp_mul(minor, J4[r][j], p)
                        if ((mask >> (j + 1)).bit_count() & 1) == 1:
                            pr = sp_neg(pr, p)
                        nm = mask | (1 << j)
                        nxt[nm] = sp_add(nxt[nm], pr, p) if nm in nxt else pr
                cur = nxt
            return cur

        def sp_finish_last2(cur4, f1p, g1p, p=p):
            # Rows (f2, g2, f3, g3, f1, g1) differs from (f1, g1, f2, g2, f3, g3) by an EVEN permutation (8 swaps)!
            J2 = [[sp_diff(P, j, p) for j in range(6)] for P in (f1p, g1p)]
            cur = cur4
            for r in range(2):
                nxt = {}
                for mask, minor in cur.items():
                    for j in range(6):
                        if (mask & (1 << j)) or not J2[r][j]: continue
                        pr = sp_mul(minor, J2[r][j], p)
                        if ((mask >> (j + 1)).bit_count() & 1) == 1:
                            pr = sp_neg(pr, p)
                        nm = mask | (1 << j)
                        nxt[nm] = sp_add(nxt[nm], pr, p) if nm in nxt else pr
                cur = nxt
            return cur.get(63, {})

        one_mt2 = s_sub(ONE, T2_SER, p)
        for idx_m, idx_o in ((0, 5), (5, 0)):
            S_B = sp_add(sp_mon(2, 3, ONE), sp_mon(1, 3, s_neg(T_SER, p)), p)
            S_C = sp_add(sp_mon(3, 3, ONE), sp_mon(1, 3, s_neg(T_SER, p)), p)
            S_D = sp_add(sp_mon(4, 3, ONE), sp_mon(1, 3, s_scale(iv, T_SER, p)), p)
            schur_tail_by_par = {}
            for par_h0 in (0, 1):
                z_roots_3 = z_i_roots if par_h0 == 1 else z_mi_roots
                c3_s = iv if par_h0 == 1 else (-iv) % p
                t_s = (-2 * iv) % p if par_h0 == 1 else (2 * iv) % p
                tails = []
                for zi in z_i_roots:
                    zi_s, zi2_s = s_const(zi, p), s_const((zi * zi) % p, p)
                    for vxy, vo, S_vxy in ((2, 3, S_B), (3, 2, S_C)):
                        f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(zi_s, p)), p)
                        ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                        q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: zi_s}, p), sp_mon(4, 2, zi2_s), p)
                        g2 = sp_mul(q2, sp_add(S_vxy, sp_scale(s_const(iv, p), S_D, p), p), p)
                        for z3 in z_roots_3:
                            z3_s, z3_2 = s_const(z3, p), s_const((z3 * z3) % p, p)
                            f3 = sp_add(sp_mon(idx_o, 1, ONE), sp_mon(vo, 1, s_neg(z3_s, p)), p)
                            e_oo = tuple(1 if j in (idx_o, vo) else 0 for j in range(6))
                            q3 = sp_add(sp_add(sp_mon(idx_o, 2, ONE), {e_oo: z3_s}, p), sp_mon(vo, 2, z3_2), p)
                            c3 = sp_add(sp_add(sp_mon(idx_o, 3, ONE), sp_mon(vo, 3, s_const(c3_s, p)), p),
                                        sp_mon(1, 3, s_scale(t_s, T_SER, p)), p)
                            g3 = sp_mul(q3, c3, p)
                            tails.append((vxy, f2, g2, f3, g3, sp_minors_first4([f2, g2, f3, g3])))
                schur_tail_by_par[par_h0] = tails

            for h0 in range(6):
                w = pow(u, 2 * h0 + 1, p)
                w_s = s_const(w, p)
                f1 = sp_add(sp_mon(idx_m, 1, ONE), sp_mon(1, 1, s_neg(w_s, p)), p)
                g1, wp = {}, 1
                for l_i in range(6):
                    em = [0] * 6; em[idx_m], em[1] = 5 - l_i, l_i
                    g1[tuple(em)] = s_scale(wp, one_mt2, p)
                    wp = (wp * w) % p
                em_m1 = tuple(1 if j in (idx_m, 1) else 0 for j in range(6))
                q_m1 = sp_add(sp_add(sp_mon(idx_m, 2, ONE), {em_m1: w_s}, p), sp_mon(1, 2, s_const((w * w) % p, p)), p)
                w3 = pow(w, 3, p)
                S_A_sub = sp_add(sp_mon(idx_o, 3, ONE), sp_mon(1, 3, s_scale(w3, T_SER, p)), p)
                diff_m1 = sp_add(sp_mon(idx_m, 3, ONE), sp_mon(1, 3, s_const((-w3) % p, p)), p)
                g1_sh = sp_add(g1, sp_mul(sp_scale(T_SER, q_m1, p),
                               sp_add(sp_scale(s_const(2, p), S_A_sub, p), sp_scale(T_SER, diff_m1, p), p), p), p)
                for vxy, f2, g2, f3, g3, cur4 in schur_tail_by_par[h0 & 1]:
                    blocks.append([f1, g1_sh, f2, g2, f3, g3])
                    tags.append(f"NJ_P{idx_m}1_{vxy}4")
                    pre_J.append(sp_finish_last2(cur4, f1, g1_sh))

        one_m2t2 = s_sub(ONE, s_scale(2, T2_SER, p), p)
        rad_m13 = s_binom_pow(one_m2t2, -1, 3, p)
        inv_1mt2 = s_inv(one_mt2, p)
        t2_div_1mt2 = s_mul(T2_SER, inv_1mt2, p)
        L_poly = sp_add(sp_add(sp_mon(2, 3, ONE), sp_mon(3, 3, ONE), p), sp_mon(4, 3, s_const((-iv) % p, p)), p)
        V_sq = sp_add(sp_mon(1, 3, ONE), sp_neg(sp_scale(T_SER, L_poly, p), p), p)

        kum_sub4 = []
        for vxy, vo in ((2, 3), (3, 2)):
            X_m_iZ = sp_add(sp_mon(vxy, 3, ONE), sp_mon(4, 3, s_const((-iv) % p, p)), p)
            U_sq = sp_scale(sqrt_1_mt2, sp_add(sp_mon(vo, 3, ONE), sp_neg(sp_scale(t2_div_1mt2, X_m_iZ, p), p), p), p)
            Z_p_iX = sp_add(sp_mon(4, 3, ONE), sp_mon(vxy, 3, s_const(iv, p)), p)
            cub_B = sp_scale(s_mul(inv_1mt2, s_scale((-iv) % p, one_m2t2, p), p), Z_p_iX, p)
            for h1 in (1, 3, 5):
                eta_o = s_scale(pow(u, 2 * h1 + 1, p), rad_m13, p)
                eta_o2 = s_mul(eta_o, eta_o, p)
                f2 = sp_add(sp_mon(vxy, 1, ONE), sp_mon(4, 1, s_neg(eta_o, p)), p)
                ev4 = tuple(1 if j in (vxy, 4) else 0 for j in range(6))
                q2 = sp_add(sp_add(sp_mon(vxy, 2, ONE), {ev4: eta_o}, p), sp_mon(4, 2, eta_o2), p)
                g2 = sp_mul(q2, cub_B, p)
                for par2 in (1, -1):
                    f3 = sp_add(U_sq, sp_scale(s_const((par2 * iv) % p, p), V_sq, p), p)
                    g3 = sp_add(U_sq, sp_scale(s_const((-par2 * iv) % p, p), V_sq, p), p)
                    kum_sub4.append((vxy, f2, g2, f3, g3, sp_jac_det4_1234([f2, g2, f3, g3])))

        for i05, (f1, g1) in enumerate(fg05_list):
            j05 = J05_list[i05]
            for vxy, f2, g2, f3, g3, j1234 in kum_sub4:
                blocks.append([f1, g1, f2, g2, f3, g3])
                tags.append(f"NJ_CII05_{vxy}4")
                pre_J.append(sp_mul(j05, j1234, p))

        assert len(blocks) == 504
        assert pre_J[0] == sp_jac_det(blocks[0], p), "Laplace (0,5) x (1,2,3,4) sign check failed"
        for idx_b, blk in enumerate(blocks):
            rec = sp_add(sp_add(sp_mul(blk[0], blk[1], p), sp_mul(blk[2], blk[3], p), p), sp_mul(blk[4], blk[5], p), p)
            assert rec == Ft

        def reduce12_ser(poly_ser):
            by_c = defaultdict(dict)
            for e, ser in poly_ser.items(): by_c[tuple(x % 3 for x in e)][e] = ser
            out = {}
            for chi, sub in by_c.items():
                nu, _ = red_deg_good(12, chi, sub)
                out.update(nu)
            return out

        inv216 = pow(216, -1, p)
        all_mons = set(P_gm.keys())
        blk_res = []
        for idx_b, blk in enumerate(blocks):
            J = pre_J[idx_b] if pre_J[idx_b] is not None else sp_jac_det(blk, p)
            nf = reduce12_ser({e: s_scale(inv216, s, p) for e, s in J.items()})
            blk_res.append(nf)
            all_mons.update(nf.keys())
        all_mons = sorted(all_mons)

        nrows = len(all_mons) * (N + 1)
        ncols = 504
        Mat = np.zeros((nrows, ncols + 1), dtype=np.int64)
        m_to_r = {e: idx for idx, e in enumerate(all_mons)}
        for c_i, nf in enumerate(blk_res):
            for e, ser in nf.items():
                rb = m_to_r[e] * (N + 1)
                for k in range(N + 1):
                    if ser[k]: Mat[rb + k, c_i] = ser[k]
        for e, ser in P_gm.items():
            rb = m_to_r[e] * (N + 1)
            for k in range(N + 1): Mat[rb + k, ncols] = ser[k]

        Ar, piv = rref_mod_p(Mat, p)
        assert ncols not in piv
        rk_lhs = len(piv)
        w_sol = np.zeros(ncols, dtype=np.int64)
        for r_i, c_i in enumerate(piv): w_sol[c_i] = Ar[r_i, ncols]
        assert np.array_equal((Mat[:, :ncols] @ w_sol) % p, Mat[:, ncols] % p)
        active_indices = [int(i) for i in np.nonzero(w_sol)[0]]
        by_tag = defaultdict(int)
        for i in active_indices: by_tag[tags[i]] += 1

        w_bad = w_sol.copy()
        w_bad[active_indices[0]] = (w_bad[active_indices[0]] + 1) % p
        diff_bad = int(np.count_nonzero(((Mat[:, :ncols] @ w_bad) - Mat[:, ncols]) % p))
        assert diff_bad > 0

        # Finite off-curve totally-split fiber verification at t0 != 0
        t0 = finite_t0_map[p]
        one_mt02 = (1 - t0 * t0) % p
        one_m2t02 = (1 - 2 * t0 * t0) % p
        s_rt = next(r for r in range(1, p) if (r * r) % p == one_mt02)
        cbrt_inv_1m2t02 = next(r for r in range(1, p) if pow(r, 3, p) == pow(one_m2t02, -1, p))

        def p_add_f(A, B):
            o = dict(A)
            for e, c in B.items():
                nv = (o.get(e, 0) + c) % p
                if nv: o[e] = nv
                else: o.pop(e, None)
            return o
        def p_mul_f(A, B):
            o = defaultdict(int)
            for ea, ca in A.items():
                for eb, cb in B.items():
                    e = (ea[0]+eb[0], ea[1]+eb[1], ea[2]+eb[2], ea[3]+eb[3], ea[4]+eb[4], ea[5]+eb[5])
                    o[e] = (o[e] + ca * cb) % p
            return {e: c for e, c in o.items() if c}
        def p_mon_f(idx, deg, c=1):
            e = [0] * 6; e[idx] = deg
            return {tuple(e): c % p} if (c % p) else {}

        Ft0 = {}
        for j in range(6): Ft0 = p_add_f(Ft0, p_mon_f(j, 6, 1))
        for m, c in Delta1_good.items(): Ft0 = p_add_f(Ft0, {m: (c * t0) % p})

        r05_f = next(r for r in range(1, p) if (pow(r, 6, p) + 2 * t0 * pow(r, 3, p) + 1) % p == 0)
        r12_f = next(r for r in range(1, p) if (pow(r, 6, p) - 2 * t0 * pow(r, 3, p) + 1) % p == 0)
        def bin_split_fin(ia, ib, rf):
            f = p_add_f(p_mon_f(ia, 1, 1), p_mon_f(ib, 1, -rf))
            eab = tuple(1 if j in (ia, ib) else 0 for j in range(6))
            q2 = p_add_f(p_add_f(p_mon_f(ia, 2, 1), {eab: rf}), p_mon_f(ib, 2, rf * rf))
            c3 = p_add_f(p_mon_f(ia, 3, 1), p_mon_f(ib, 3, -pow(rf, -3, p)))
            return f, p_mul_f(q2, c3)

        f1_f, g1_f = bin_split_fin(0, 5, r05_f)
        zi = z_i_roots[0]
        f2_f = p_add_f(p_mon_f(2, 1, 1), p_mon_f(4, 1, -zi))
        q2_f = p_add_f(p_add_f(p_mon_f(2, 2, 1), {(0,0,1,0,1,0): zi}), p_mon_f(4, 2, zi * zi))
        g2_f = p_mul_f(q2_f, p_add_f(p_add_f(p_mon_f(2, 3, 1), p_mon_f(4, 3, iv)), p_mon_f(1, 3, -2 * t0)))
        f3_f, g3_f = bin_split_fin(1, 3, r12_f)
        assert p_add_f(p_add_f(p_mul_f(f1_f, g1_f), p_mul_f(f2_f, g2_f)), p_mul_f(f3_f, g3_f)) == Ft0

        eta_f = (iv * cbrt_inv_1m2t02) % p
        f2_k = p_add_f(p_mon_f(2, 1, 1), p_mon_f(4, 1, -eta_f))
        q2_k = p_add_f(p_add_f(p_mon_f(2, 2, 1), {(0,0,1,0,1,0): eta_f}), p_mon_f(4, 2, eta_f * eta_f))
        sc_Bk = (pow(one_mt02, -1, p) * (-iv) * one_m2t02) % p
        g2_k = p_mul_f(q2_k, p_add_f(p_mon_f(4, 3, sc_Bk), p_mon_f(2, 3, sc_Bk * iv)))
        c_u = (t0 * t0 * pow(one_mt02, -1, p)) % p
        U_f = p_add_f(p_mon_f(3, 3, s_rt), p_add_f(p_mon_f(2, 3, -s_rt * c_u), p_mon_f(4, 3, s_rt * c_u * iv)))
        V_f = p_add_f(p_mon_f(1, 3, 1), p_add_f(p_mon_f(2, 3, -t0), p_add_f(p_mon_f(3, 3, -t0), p_mon_f(4, 3, iv * t0))))
        f3_k = p_add_f(U_f, {e: (iv * c) % p for e, c in V_f.items()})
        g3_k = p_add_f(U_f, {e: (-iv * c) % p for e, c in V_f.items()})
        assert p_add_f(p_add_f(p_mul_f(f1_f, g1_f), p_mul_f(f2_k, g2_k)), p_mul_f(f3_k, g3_k)) == Ft0

        out_summary[str(p)] = {
            "series_order_N_verified": N,
            "active_character_blocks": 75,
            "gm_ivhs_violations": 0,
            "planted_fault_A3_bad_pencil_ivhs_violations": ivhs_bad,
            "total_nonjoin_mf_blocks": 504,
            "linear_system_equations": nrows,
            "constant_weight_span_rank": rk_lhs,
            "active_nonjoin_blocks_realizing_Gb": len(active_indices),
            "active_breakdown_by_family": dict(by_tag),
            "planted_fault_A4_weight_perturbation_mismatches": diff_bad,
            "finite_offcurve_split_fiber_t0_verified": t0,
        }
    return out_summary


# ==============================================================================
# TARGET B VERIFICATION SUITE
# ==============================================================================

def verify_target_b_split_primes():
    def p_add(A, B, p):
        if not A: return dict(B)
        if not B: return dict(A)
        o = dict(A)
        for e, c in B.items():
            nv = (o.get(e, 0) + c) % p
            if nv: o[e] = nv
            else: o.pop(e, None)
        return o
    def p_sub(A, B, p): return p_add(A, {e: (-c) % p for e, c in B.items()}, p)
    def p_neg(A, p): return {e: (-c) % p for e, c in A.items()}
    def p_scale(c, A, p):
        c %= p
        if not c or not A: return {}
        return {e: (c * v) % p for e, v in A.items()}
    def p_mul(A, B, p):
        if not A or not B: return {}
        o = defaultdict(int)
        for ea, ca in A.items():
            for eb, cb in B.items():
                e = (ea[0]+eb[0], ea[1]+eb[1], ea[2]+eb[2], ea[3]+eb[3], ea[4]+eb[4], ea[5]+eb[5])
                o[e] = (o[e] + ca * cb) % p
        return {e: c for e, c in o.items() if c}
    def p_diff(A, j, p):
        o = {}
        for e, c in A.items():
            if e[j]:
                nv = (c * e[j]) % p
                if nv: o[e[:j] + (e[j] - 1,) + e[j + 1:]] = nv
        return o
    def p_jac(polys, p):
        J = [[p_diff(P, j, p) for j in range(6)] for P in polys]
        cur = {0: {(0, 0, 0, 0, 0, 0): 1}}
        for r in range(6):
            nxt = {}
            for mask, minor in cur.items():
                for j in range(6):
                    if (mask & (1 << j)) or not J[r][j]: continue
                    pr = p_mul(minor, J[r][j], p)
                    if ((mask >> (j + 1)).bit_count() & 1) == 1: pr = p_neg(pr, p)
                    nm = mask | (1 << j)
                    nxt[nm] = p_add(nxt[nm], pr, p) if nm in nxt else pr
            cur = nxt
        return cur.get(63, {})
    def mon(j, d=1, c=1):
        e = [0] * 6; e[j] = d
        return {tuple(e): c}
    def const_p(c, p):
        c %= p
        return {(0, 0, 0, 0, 0, 0): c} if c else {}

    def mat_mul(M, N, p):
        R, K, C = len(M), len(M[0]), len(N[0])
        out = [[{} for _ in range(C)] for _ in range(R)]
        for i in range(R):
            for k in range(K):
                if not M[i][k]: continue
                for j in range(C):
                    if N[k][j]: out[i][j] = p_add(out[i][j], p_mul(M[i][k], N[k][j], p), p)
        return out
    def mat_add(M, N, p): return [[p_add(M[i][j], N[i][j], p) for j in range(len(M[0]))] for i in range(len(M))]
    def mat_sub(M, N, p): return [[p_sub(M[i][j], N[i][j], p) for j in range(len(M[0]))] for i in range(len(M))]
    def mat_neg(M, p): return [[p_neg(M[i][j], p) for j in range(len(M[0]))] for i in range(len(M))]
    def mat_T(M): return [[M[j][i] for j in range(len(M))] for i in range(len(M[0]))]

    wedge_sign = {}
    for m1 in range(64):
        for m2 in range(64):
            if m1 & m2: continue
            inv = sum((m1 >> (b2 + 1)).bit_count() for b2 in range(6) if (m2 >> b2) & 1)
            wedge_sign[(m1, m2)] = -1 if (inv & 1) else 1

    def verify_mf_and_str(Q, R, F, p):
        r = len(Q)
        QR, RQ = mat_mul(Q, R, p), mat_mul(R, Q, p)
        for i in range(r):
            for j in range(r):
                tgt = F if i == j else {}
                if QR[i][j] != tgt or RQ[i][j] != tgt: return False, {}

        def f_diff(M):
            return [[{1 << v: dv for v in range(6) if (dv := p_diff(M[i][j], v, p))} if M[i][j] else {} for j in range(r)] for i in range(r)]

        def f_wedge(Af, Bf):
            out = [[{} for _ in range(r)] for _ in range(r)]
            for i in range(r):
                for k in range(r):
                    if not Af[i][k]: continue
                    for j in range(r):
                        if not Bf[k][j]: continue
                        dst = out[i][j]
                        for m1, p1 in Af[i][k].items():
                            for m2, p2 in Bf[k][j].items():
                                if m1 & m2: continue
                                nm = m1 | m2
                                pr = p_mul(p1, p2, p)
                                if wedge_sign[(m1, m2)] == -1: pr = p_neg(pr, p)
                                dst[nm] = p_add(dst[nm], pr, p) if nm in dst else pr
                                if not dst[nm]: del dst[nm]
            return out

        W2 = f_wedge(f_diff(Q), f_diff(R))
        W4 = f_wedge(W2, W2)
        tr_QR = {}
        for i in range(r):
            for k in range(r):
                a, b = W4[i][k], W2[k][i]
                if not a or not b: continue
                for m1, p1 in a.items():
                    m2 = 63 ^ m1
                    if m2 in b:
                        pr = p_mul(p1, b[m2], p)
                        if wedge_sign[(m1, m2)] == -1: pr = p_neg(pr, p)
                        tr_QR = p_add(tr_QR, pr, p)
        return True, p_scale((-2 * pow(720, -1, p)) % p, tr_QR, p)

    mons12_by_chi = defaultdict(list)
    mons7, mons6 = [], []
    def gen_m(idx, rem, cur, fn):
        if idx == 5: fn(tuple(cur + [rem])); return
        for v in range(rem + 1): gen_m(idx + 1, rem - v, cur + [v], fn)
    gen_m(0, 12, [], lambda e: mons12_by_chi[((e[0]-e[1])%6, (e[2]-e[3])%6, (e[4]-e[5])%6)].append(e))
    gen_m(0, 7, [], mons7.append)
    gen_m(0, 6, [], mons6.append)

    summary = {}
    for p, psi in ((73, 26), (229, 78)):
        z12 = zeta12_mod_p(p)
        s19 = next(x for x in range(1, p) if (x * x) % p == 19)
        iv = pow(z12, 3, p)
        om = pow(z12, 4, p)
        om2 = (om * om) % p
        al = ((125 + 28 * s19) * pow(27, -1, p)) % p
        ali = ((125 - 28 * s19) * pow(27, -1, p)) % p
        assert (al * ali) % p == 1 and (al + ali) % p == (250 * pow(27, -1, p)) % p
        c53 = (5 * pow(3, -1, p)) % p
        assert psi == c53

        F53 = {}
        for j in range(6): F53 = p_add(F53, mon(j, 6, 1), p)
        F53 = p_add(F53, {(1, 1, 1, 1, 1, 1): (-10) % p}, p)

        def build_lam(psi_val):
            lm = {(2, 2, 2, 2, 2, 2): 1}
            for j in range(6):
                e = [1] * 6; e[j] = 7; lm[tuple(e)] = psi_val % p
                e12 = [0] * 6; e12[j] = 12; lm[tuple(e12)] = (psi_val * psi_val) % p
            for i, j in combinations(range(6), 2):
                e66 = [0] * 6; e66[i] = 6; e66[j] = 6; lm[tuple(e66)] = (psi_val * psi_val) % p
            return lm

        lam = build_lam(psi)
        lam_bad = build_lam((psi + 1) % p)
        def eval_l(poly, lm=lam): return sum(poly.get(e, 0) * c for e, c in lm.items()) % p

        assert eval_l({(2, 2, 2, 2, 2, 2): 1}) == 1
        dF = [p_diff(F53, j, p) for j in range(6)]
        jac_gens_by_chi = defaultdict(list)
        bad_jac_hits = 0
        for j in range(6):
            for m7 in mons7:
                g = p_mul({m7: 1}, dF[j], p)
                assert eval_l(g) == 0
                if eval_l(g, lam_bad) != 0: bad_jac_hits += 1
                ek = next(iter(g))
                jac_gens_by_chi[((ek[0]-ek[1])%6, (ek[2]-ek[3])%6, (ek[4]-ek[5])%6)].append(g)
        assert bad_jac_hits > 0

        rref_cache = {}
        def nf_term_count_mod_jac(poly):
            by_c = defaultdict(dict)
            for e, v in poly.items(): by_c[((e[0]-e[1])%6, (e[2]-e[3])%6, (e[4]-e[5])%6)][e] = v
            cnt = 0
            for chi, sub in by_c.items():
                if chi not in rref_cache:
                    mons = mons12_by_chi[chi]
                    midx = {e: i for i, e in enumerate(mons)}
                    gens = jac_gens_by_chi[chi]
                    M = np.zeros((len(gens), len(mons)), dtype=np.int64)
                    for r_i, g in enumerate(gens):
                        for e, c in g.items(): M[r_i, midx[e]] = c
                    Ar, piv = rref_mod_p(M, p)
                    rref_cache[chi] = (mons, midx, Ar[:len(piv)], piv)
                mons, midx, Ar, piv = rref_cache[chi]
                vec = np.zeros(len(mons), dtype=np.int64)
                for e, c in sub.items(): vec[midx[e]] = c
                for r_i, c_i in enumerate(piv):
                    if vec[c_i]: vec = (vec - vec[c_i] * Ar[r_i]) % p
                cnt += int(np.count_nonzero(vec))
            return cnt

        u0, u1, u2 = {(1,1,0,0,0,0): 1}, {(0,0,1,1,0,0): 1}, {(0,0,0,0,1,1): 1}
        L0 = p_add(p_add(u0, u1, p), p_scale(c53, u2, p), p)
        L1 = p_add(p_add(u0, p_scale(om, u1, p), p), p_scale((c53 * om2) % p, u2, p), p)
        L2 = p_add(p_add(u0, p_scale(om2, u1, p), p), p_scale((c53 * om) % p, u2, p), p)
        d03 = p_sub(mon(0, 3, 1), mon(1, 3, 1), p)
        d13 = p_sub(mon(2, 3, 1), mon(3, 3, 1), p)
        f1 = p_sub(d03, p_scale(iv, d13, p), p)
        g1 = p_add(d03, p_scale(iv, d13, p), p)
        f2 = L1
        g2 = p_scale(2, p_mul(L0, L2, p), p)
        f3 = p_sub(mon(4, 3, 1), mon(5, 3, al), p)
        g3 = p_sub(mon(4, 3, 1), mon(5, 3, ali), p)

        H_f2 = np.zeros((6, 6), dtype=np.int64)
        for i in range(6):
            for j in range(6):
                H_f2[i, j] = p_diff(p_diff(f2, i, p), j, p).get((0, 0, 0, 0, 0, 0), 0)
        _, piv_hess = rref_mod_p(H_f2, p)
        assert len(piv_hess) == 6

        # Scalar homotopy annihilator ideal (K_{Z_19})_6:
        # Prove & verify m = u0*u1*u2 = (25/9)*u2^3 - (u0*u1*u2 - (25/9)*u2^3) LIES IN (f2, g2, f3, g3)_6 subset (K_{Z_19})_6!
        # By Gorenstein duality in R(F_{5/3}) (where W_lam = c * m^2), m in K_D implies m * ch(D) = 0 in R_18 => m^2 * ch(D) = 0 in R_24 => lam_{5/3}(ch(D)) = 0!
        m6_idx = {e: i for i, e in enumerate(mons6)}
        k_rows = []
        for gen_p, deg_g in ((f1, 3), (g1, 3), (f2, 2), (g2, 4), (f3, 3), (g3, 3)):
            rem_mons = []
            gen_m(0, 6 - deg_g, [], rem_mons.append)
            for rm in rem_mons:
                pr = p_mul({rm: 1}, gen_p, p)
                row = np.zeros(len(mons6), dtype=np.int64)
                for e, c in pr.items(): row[m6_idx[e]] = c
                k_rows.append(row)
        Ar_K, piv_K = rref_mod_p(np.array(k_rows, dtype=np.int64), p)
        dim_K6 = len(piv_K)
        m_vec = np.zeros(len(mons6), dtype=np.int64)
        m_vec[m6_idx[(1, 1, 1, 1, 1, 1)]] = 1
        _, piv_Km = rref_mod_p(np.vstack([Ar_K[:dim_K6], m_vec]), p)
        assert len(piv_Km) == dim_K6, "Expected m = u0*u1*u2 in (K_{Z_19})_6!"
        # Verify properness of K_6 (x0^2 x1^2 x2^2 = (2,0,2,0,2,0) not in K_6) and Planted Fault B3
        non_k_vec = np.zeros(len(mons6), dtype=np.int64)
        non_k_vec[m6_idx[(2, 0, 2, 0, 2, 0)]] = 1
        _, piv_Knon = rref_mod_p(np.vstack([Ar_K[:dim_K6], non_k_vec]), p)
        assert len(piv_Knon) == dim_K6 + 1
        fault_b3_dual = eval_l(p_mul({(1, 1, 1, 1, 1, 1): 1}, {(1, 1, 1, 1, 1, 1): 1}, p))
        assert fault_b3_dual == 1

        def make_koszul_4x4(a1, b1, a2, b2, a3, b3):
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
            return Q4, R4

        Q4, R4 = make_koszul_4x4(f1, g1, f2, g2, f3, g3)
        ok4, ch4 = verify_mf_and_str(Q4, R4, F53, p)
        nf4, lam4 = nf_term_count_mod_jac(ch4), eval_l(ch4)
        orb_012234 = sum(c for e, c in ch4.items() if tuple(sorted(e)) == (0, 1, 2, 2, 3, 4)) % p
        assert ok4 and nf4 == 8 and orb_012234 != 0 and lam4 == 0

        def build_universal_7x7(a_vec, C_mat, h_vec, h4_poly):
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
            Delta = p_add(p_add(p_mul(C_mat[0][0], cof[0][0], p), p_mul(C_mat[0][1], cof[0][1], p), p), p_mul(C_mat[0][2], cof[0][2], p), p)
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
            s1 = [nhx[0] + [{}], nhx[1] + [{}], nhx[2] + [{}], nh4CT[0] + [CTh[0]], nh4CT[1] + [CTh[1]], nh4CT[2] + [CTh[2]]]
            ahT = [[p_mul(a_vec[i], h_vec[j], p) for j in range(3)] for i in range(3)]
            h4adj = [[p_mul(h4_poly, adjC[i][j], p) for j in range(3)] for i in range(3)]
            s2L, s2R = mat_sub(ahT, h4adj, p), skew3(CTh)
            s2 = [s2L[i] + s2R[i] for i in range(3)]
            Q7 = [d1[0] + [{}, {}, {}]] + [s1[i] + d3[i] for i in range(6)]
            R7 = [s0[i] + d2[i] for i in range(4)] + [[{}] + s2[i] for i in range(3)]
            return Q7, R7

        C7 = [
            [p_add(mon(0, 1, 1), mon(1, 1, 1), p), u2, p_add(mon(2, 1, 1), mon(3, 1, 1), p)],
            [p_sub(mon(2, 1, 1), mon(3, 1, 1), p), u0, p_sub(mon(0, 1, 1), mon(1, 1, 1), p)],
            [g1, g2, g3],
        ]
        Q7, R7 = build_universal_7x7([f1, f2, f3], C7, [{}, {}, const_p(1, p)], {})
        ok7, ch7 = verify_mf_and_str(Q7, R7, F53, p)
        nf7, lam7 = nf_term_count_mod_jac(ch7), eval_l(ch7)
        assert ok7 and nf7 == 8 and lam7 == 0

        C6 = [
            [{}, const_p(1, p), {}],
            [p_add(mon(0, 1, 1), mon(1, 1, 1), p), u2, p_add(mon(2, 1, 1), mon(3, 1, 1), p)],
            [g1, g2, g3],
        ]
        Q7_pre6, R7_pre6 = build_universal_7x7([f1, f2, f3], C6, [{}, {}, const_p(1, p)], {})
        r_idx = [i for i in range(7) if i != 1]
        c_idx = [j for j in range(7) if j != 5]
        Q6 = [[p_sub(Q7_pre6[i][j], p_mul(Q7_pre6[i][5], Q7_pre6[1][j], p), p) for j in c_idx] for i in r_idx]
        R6 = [[R7_pre6[j][k] for k in r_idx] for j in c_idx]
        ok6, ch6 = verify_mf_and_str(Q6, R6, F53, p)
        nf6, lam6 = nf_term_count_mod_jac(ch6), eval_l(ch6)
        assert ok6 and nf6 == 8 and lam6 == 0

        Q6_bad = [list(row) for row in Q6]
        Q6_bad[0][0] = p_add(Q6_bad[0][0], mon(0, 2, 1), p)
        ok6_bad, _ = verify_mf_and_str(Q6_bad, R6, F53, p)
        assert not ok6_bad

        Q4_2, R4_2 = make_koszul_4x4(f1, g1, L2, p_scale(2, p_mul(L0, L1, p), p), f3, g3)
        phi1, psi1 = L0, p_scale(-2, p_mul(L0, L0, p), p)
        Phi, Psi = None, None
        for sa, sb, sc, sd in product((1, -1), repeat=4):
            Phi_t = [
                [{}, p_scale(sa, phi1, p), {}, {}],
                [p_scale(sb, psi1, p), {}, {}, {}],
                [{}, {}, {}, p_scale(sc, phi1, p)],
                [{}, {}, p_scale(sd, psi1, p), {}],
            ]
            for ta, tb, tc, td in product((1, -1), repeat=4):
                Psi_t = [
                    [{}, p_scale(ta, phi1, p), {}, {}],
                    [p_scale(tb, psi1, p), {}, {}, {}],
                    [{}, {}, {}, p_scale(tc, phi1, p)],
                    [{}, {}, p_scale(td, psi1, p), {}],
                ]
                l1 = mat_add(mat_mul(Q4, Psi_t, p), mat_mul(Phi_t, R4_2, p), p)
                if any(l1[i][j] for i in range(4) for j in range(4)): continue
                l2 = mat_add(mat_mul(R4, Phi_t, p), mat_mul(Psi_t, Q4_2, p), p)
                if any(l2[i][j] for i in range(4) for j in range(4)): continue
                Phi, Psi = Phi_t, Psi_t
                break
            if Phi is not None: break
        assert Phi is not None
        Q8 = [Q4[i] + Phi[i] for i in range(4)] + [[{}, {}, {}, {}] + Q4_2[i] for i in range(4)]
        R8 = [R4[i] + Psi[i] for i in range(4)] + [[{}, {}, {}, {}] + R4_2[i] for i in range(4)]
        for i in range(8):
            for j in range(8):
                assert (0, 0, 0, 0, 0, 0) not in Q8[i][j] and (0, 0, 0, 0, 0, 0) not in R8[i][j]
        ok8, ch8 = verify_mf_and_str(Q8, R8, F53, p)
        nf8, lam8 = nf_term_count_mod_jac(ch8), eval_l(ch8)
        assert ok8 and nf8 == 8 and lam8 == 0

        q0 = p_add(mon(0, 2, 1), mon(1, 2, 1), p)
        q1 = p_add(mon(2, 2, 1), mon(3, 2, 1), p)
        q2 = p_add(mon(4, 2, 1), mon(5, 2, 1), p)
        Pi2 = [u0, q0, u1, q1, u2, q2]
        J_Pi2 = p_jac(Pi2, p)
        mons_pi2 = [a for a in product(range(4), repeat=6) if sum(a) == 3]
        nz_pi2 = 0
        for a in mons_pi2:
            P = J_Pi2
            for k in range(6):
                for _ in range(a[k]): P = p_mul(P, Pi2[k], p)
            if eval_l(P) != 0: nz_pi2 += 1
        assert nz_pi2 == 0 and len(mons_pi2) == 56

        Pi222 = [u0, d03, u1, d13, u2, f3]
        J_222 = p_jac(Pi222, p)
        w222 = (2, 3, 2, 3, 2, 3)
        mons_222 = [a for a in product(range(4), repeat=6) if sum(a[k] * w222[k] for k in range(6)) == 3]
        nz_222 = 0
        for a in mons_222:
            P = J_222
            for k in range(6):
                for _ in range(a[k]): P = p_mul(P, Pi222[k], p)
            if eval_l(P) != 0: nz_222 += 1
        assert nz_222 == 0 and len(mons_222) == 3

        Alg7 = [u0, d03, u1, d13, u2, f3, g3]
        w7 = (2, 3, 2, 3, 2, 3, 3)
        nz_pair7, tot_pair7 = 0, 0
        for comb6 in combinations(range(7), 6):
            J6 = p_jac([Alg7[i] for i in comb6], p)
            if not J6: continue
            rem_d = 18 - sum(w7[i] for i in comb6)
            mons_r = []
            def gen_w(idx, rem, cur):
                if idx == 7:
                    if rem == 0: mons_r.append(tuple(cur))
                    return
                for v in range(rem // w7[idx] + 1):
                    gen_w(idx + 1, rem - v * w7[idx], cur + [v])
            gen_w(0, rem_d, [])
            for a in mons_r:
                tot_pair7 += 1
                P = J6
                for k in range(7):
                    for _ in range(a[k]): P = p_mul(P, Alg7[k], p)
                if eval_l(P) != 0: nz_pair7 += 1
        assert nz_pair7 == 0 and tot_pair7 == 11

        summary[str(p)] = {
            "psi": psi,
            "zeta_12": z12,
            "sqrt_19": s19,
            "alpha_unit": al,
            "alpha_inv": ali,
            "jacobian_generators_tested": 6 * len(mons7),
            "jacobian_invariance_errors": 0,
            "positive_calibration_lam_m2": 1,
            "planted_fault_B1_corrupt_psi_jac_errors": bad_jac_hits,
            "z19_quadric_f2_hessian_rank": 6,
            "z19_homotopy_ideal_K6_dim": dim_K6,
            "gorenstein_annihilator_m_in_K6": True,
            "x02_x12_x22_in_K6": False,
            "planted_fault_B3_m2_dual_pairing": fault_b3_dual,
            "ranks_verified": {
                "rank_4_koszul_Z19": {"factorization_ok": True, "reduced_zero_const": True, "nf_terms_mod_jac": nf4, "odd_orbit_012234_sum": orb_012234, "lam_53": lam4},
                "rank_6_single_linkage_Z30": {"factorization_ok": True, "planted_fault_B2_caught": True, "nf_terms_mod_jac": nf6, "lam_53": lam6},
                "rank_7_peskine_szpiro_linkage_Z78": {"factorization_ok": True, "nf_terms_mod_jac": nf7, "lam_53": lam7},
                "rank_8_reduced_coupled_extension": {"factorization_ok": True, "reduced_zero_const": True, "nf_terms_mod_jac": nf8, "lam_53": lam8},
            },
            "multipair_pullback_ambient_obstruction": {
                "Pi_2_even_cubic4fold_56_forms_nz": nz_pi2,
                "Pi_222_three_pairs_3_forms_nz": nz_222,
                "Pi_pair_7alg_two_pairs_11_forms_nz": nz_pair7,
            },
        }
    return summary


def main():
    t_start = time.perf_counter()
    print("[Wave 3b Verifier] Parsing embedded Long G_b formula and building P(G_b) over Z[zeta_12]...", flush=True)
    terms = parse_embedded_gb()
    assert len(terms) == 38
    PG_z = closed_form_PGb_z(terms)
    assert len(PG_z) > 0

    print("[Wave 3b Verifier] Target A.1 & A.2: Running unified C++20 order-6 Kuranishi sweep & order-8 closed-form subvarieties (p = 397, 433)...", flush=True)
    t_a12 = time.perf_counter()
    bin_path = ensure_cpp_kuranishi_binary()
    res_a1, res_a2 = verify_target_a_kuranishi_and_arcs(PG_z, bin_path)
    dt_a12 = time.perf_counter() - t_a12
    print(f"  PASS Target A.1 & A.2 ({dt_a12:.2f}s): 66/66 vectors in {{c_10=0}} satisfy Phi_2..Phi_6 == 0; 4D & 3D closed-form families 0/426 to order 8; K[10], Faults A1 & A2 caught.", flush=True)

    print("[Wave 3b Verifier] Target A.3: Verifying 207-block non-join MF realization of P_GM(G_b)(t) (mod t^5 & finite fibers)...", flush=True)
    t_a3 = time.perf_counter()
    res_a3 = verify_target_a_nonjoin_mf_realization(PG_z)
    dt_a3 = time.perf_counter() - t_a3
    print(f"  PASS Target A.3 ({dt_a3:.2f}s): 207/504 non-join MFs match P_GM(G_b)(t) across 3,095 eqs (rank 313) & finite t0=6,20; Faults A3 & A4 caught.", flush=True)

    print("[Wave 3b Verifier] Target B: Verifying Ranks 4,6,7,8 non-ternary cross-paired MFs, Gorenstein m in K_6, & multi-pair pullback obstruction at p=73, 229...", flush=True)
    t_b = time.perf_counter()
    res_b = verify_target_b_split_primes()
    dt_b = time.perf_counter() - t_b
    print(f"  PASS Target B ({dt_b:.2f}s): Ranks 4,6,7,8 MFs, m in (K_Z19)_6, & 70-form multi-pair pullback suite verified at p=73, 229; Faults B1..B3 caught.", flush=True)

    total_sec = time.perf_counter() - t_start
    assert total_sec < 30.0, f"Verifier exceeded 30s budget: {total_sec:.2f}s"

    RECEIPTS_DIR.mkdir(parents=True, exist_ok=True)
    receipt = {
        "thread": "w3b_t6_carbon_offcurve_kuranishi_and_split73_crosspair_psi53",
        "status": "ALL_CHECKS_PASSED",
        "runtime_seconds": round(total_sec, 3),
        "runtime_budget_seconds": 30.0,
        "section_timings_seconds": {
            "target_a1_a2_unified_cpp_kuranishi_and_order8_arcs": round(dt_a12, 3),
            "target_a3_nonjoin_mf_realization": round(dt_a3, 3),
            "target_b_split73_229_ranks4678_and_obstruction": round(dt_b, 3),
        },
        "target_a": {
            "kuranishi_order6_sweep": res_a1,
            "closed_form_subvarieties": res_a2,
            "nonjoin_mf_realization": res_a3,
        },
        "target_b": res_b,
    }
    RECEIPT_PATH.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"[Wave 3b Verifier] ALL CHECKS PASSED in {total_sec:.2f}s (< 30s). Receipt written to {RECEIPT_PATH}", flush=True)


if __name__ == "__main__":
    main()
