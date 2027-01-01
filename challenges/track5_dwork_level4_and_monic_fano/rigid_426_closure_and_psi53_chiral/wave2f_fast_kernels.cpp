// wave2f_fast_kernels.cpp
// Standalone C++20 -O3 high-throughput verification kernels for Wave 2f Thread 5f:
//   Mode 1: f1_shielding <blind_input.txt> <out.json>
//           Builds R(F)_0..R(F)_24 over F_13, verifies M_P^{(0..12)} ranks, Macaulay colon (I_P)_6..9,
//           and Full-Rank Multiplier Shielding across H_6^k, Y_0^k, Y_7^k, N(Y_0), N(Y_0)^2, and generic controls.
//   Mode 2: f2_wplus_scan <out.json>
//           Exhaustively scans all 858,669,123 pairs in P^2(F_61) x F_61^3 for both remaining
//           (C_3 x C_3) character-paired 6-square partitions: (2,1,1,0,0) and (4,1,0,0,0).
//   Mode 3: f2_chiral_fourier <out.json>
//           Constructs and verifies Q_4^{chiral}, Q_6^{det}, Q_8^{chiral}, Q_{12}^{det,rat}, Q_{12}^{circ},
//           and the Fermat Cl_5 positive control at split primes p in {61, 73}, runs the exact 7,776-point
//           mu_6^5 Fourier V_0 projector, and computes exact Cl_5 (codim 141) and Pf_6 (codim 182) locus dimensions.

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

using Monom = std::array<int, 6>;

static int INV13[13];

void init_inv13() {
    INV13[0] = 0;
    for (int i = 1; i < 13; ++i) {
        int r = 1;
        for (int e = 0; e < 11; ++e) r = (r * i) % 13;
        INV13[i] = r;
    }
}

int mod_pow(int a, int e, int p) {
    long long r = 1, b = ((a % p) + p) % p;
    while (e > 0) {
        if (e & 1) r = (r * b) % p;
        b = (b * b) % p;
        e >>= 1;
    }
    return static_cast<int>(r);
}

void gen_monoms_rec(int idx, int rem, Monom& cur, std::vector<Monom>& out) {
    if (idx == 5) {
        cur[5] = rem;
        out.push_back(cur);
        return;
    }
    for (int v = rem; v >= 0; --v) {
        cur[idx] = v;
        gen_monoms_rec(idx + 1, rem - v, cur, out);
    }
}

std::vector<Monom> gen_monoms(int deg) {
    std::vector<Monom> out;
    Monom cur{};
    gen_monoms_rec(0, deg, cur, out);
    return out;
}

// ============================================================================
// MODE 1: Frontier 1 Jacobian Ring R(F)_0..24 & Multiplier Shielding Kernel
// ============================================================================
struct FP3 {
    int c0 = 0, c1 = 0, c2 = 0;
    bool is_zero() const { return c0 == 0 && c1 == 0 && c2 == 0; }
};

inline FP3 fp3_add(FP3 a, FP3 b) {
    return {(a.c0 + b.c0) % 13, (a.c1 + b.c1) % 13, (a.c2 + b.c2) % 13};
}
inline FP3 fp3_sub(FP3 a, FP3 b) {
    return {(a.c0 - b.c0 + 13) % 13, (a.c1 - b.c1 + 13) % 13, (a.c2 - b.c2 + 13) % 13};
}
inline FP3 fp3_mul(FP3 a, FP3 b) {
    return {
        (a.c0 * b.c0 + 2 * (a.c1 * b.c2 + a.c2 * b.c1)) % 13,
        (a.c0 * b.c1 + a.c1 * b.c0 + 2 * a.c2 * b.c2) % 13,
        (a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0) % 13
    };
}
inline FP3 fp3_inv(FP3 a) {
    FP3 res{1, 0, 0}, base = a;
    int e = 2195;
    while (e > 0) {
        if (e & 1) res = fp3_mul(res, base);
        base = fp3_mul(base, base);
        e >>= 1;
    }
    return res;
}

struct SparseRREF13 {
    int ncols;
    std::vector<std::vector<uint8_t>> piv_row;
    std::vector<bool> has_piv;
    std::vector<int> piv_cols;
    std::vector<int> work;

    explicit SparseRREF13(int n) : ncols(n), piv_row(n), has_piv(n, false), work(n, 0) {}

    bool insert_sparse(const std::vector<std::pair<int, int>>& pairs) {
        if (pairs.empty()) return false;
        int min_c = ncols;
        for (auto [c, v] : pairs) {
            int vm = ((v % 13) + 13) % 13;
            if (vm) {
                work[c] = (work[c] + vm) % 13;
                if (c < min_c) min_c = c;
            }
        }
        for (int c = min_c; c < ncols; ++c) {
            int pv = work[c] % 13;
            if (!pv) { work[c] = 0; continue; }
            if (!has_piv[c]) {
                int inv = INV13[pv];
                auto& row = piv_row[c];
                row.assign(ncols - c, 0);
                row[0] = 1;
                for (int j = c + 1; j < ncols; ++j) {
                    int wj = work[j] % 13;
                    if (wj) row[j - c] = static_cast<uint8_t>((wj * inv) % 13);
                    work[j] = 0;
                }
                work[c] = 0;
                has_piv[c] = true;
                piv_cols.push_back(c);
                return true;
            }
            int mult = 13 - pv;
            const auto& prow = piv_row[c];
            int len = ncols - c;
            const uint8_t* pr = prow.data();
            int* wk = work.data() + c;
            wk[0] = 0;
            for (int j = 1; j < len; ++j) {
                wk[j] += mult * pr[j];
            }
        }
        return false;
    }

    int rank() const { return static_cast<int>(piv_cols.size()); }

    void compute_free_projection(std::vector<int>& free_cols, std::vector<std::vector<uint8_t>>& proj) {
        std::vector<int> scols = piv_cols;
        std::sort(scols.begin(), scols.end());
        free_cols.clear();
        for (int c = 0; c < ncols; ++c) if (!has_piv[c]) free_cols.push_back(c);
        int nfree = static_cast<int>(free_cols.size());
        proj.assign(ncols, std::vector<uint8_t>(nfree, 0));
        if (nfree == 0) return;
        for (int fi = 0; fi < nfree; ++fi) proj[free_cols[fi]][fi] = 1;

        std::vector<uint32_t> acc(nfree, 0);
        for (int idx = static_cast<int>(scols.size()) - 1; idx >= 0; --idx) {
            int c = scols[idx];
            const auto& prow = piv_row[c];
            std::fill(acc.begin(), acc.end(), 0u);
            for (int fi = 0; fi < nfree; ++fi) {
                int fc = free_cols[fi];
                if (fc > c) acc[fi] = prow[fc - c];
            }
            for (int j = idx + 1; j < static_cast<int>(scols.size()); ++j) {
                int c2 = scols[j];
                uint32_t pv2 = prow[c2 - c];
                if (pv2) {
                    const uint8_t* pr2 = proj[c2].data();
                    uint32_t* ac = acc.data();
                    for (int fi = 0; fi < nfree; ++fi) {
                        ac[fi] += pv2 * pr2[fi];
                    }
                }
            }
            uint8_t* dst = proj[c].data();
            for (int fi = 0; fi < nfree; ++fi) {
                uint32_t m = acc[fi] % 13u;
                dst[fi] = m ? static_cast<uint8_t>(13u - m) : 0u;
            }
        }
    }
};

struct JacobianRing13 {
    static constexpr int SMOOTH_RDIM[26] = {
        1, 6, 21, 56, 126, 246, 426, 666, 951, 1246, 1506, 1686, 1751,
        1686, 1506, 1246, 951, 666, 426, 246, 126, 56, 21, 6, 1, 0
    };
    int r_dim[26]{};
    std::vector<Monom> B_mon[26];
    std::vector<std::vector<std::pair<int, uint8_t>>> X_sp[25][6];
    std::map<Monom, int> idx4;

    bool build(const std::map<Monom, int>& F_dict) {
        std::vector<Monom> Md[6];
        std::map<Monom, int> idxd[6];
        for (int d = 0; d < 6; ++d) {
            Md[d] = gen_monoms(d);
            for (int i = 0; i < static_cast<int>(Md[d].size()); ++i) idxd[d][Md[d][i]] = i;
        }
        idx4 = idxd[4];
        for (int d = 0; d < 5; ++d) {
            r_dim[d] = static_cast<int>(Md[d].size());
            B_mon[d] = Md[d];
        }
        for (int d = 0; d < 4; ++d) {
            for (int i = 0; i < 6; ++i) {
                X_sp[d][i].resize(r_dim[d]);
                for (int b = 0; b < r_dim[d]; ++b) {
                    Monom m = Md[d][b];
                    m[i] += 1;
                    X_sp[d][i][b] = {{idxd[d + 1][m], 1}};
                }
            }
        }
        SparseRREF13 J5(252);
        for (int k = 0; k < 6; ++k) {
            std::vector<std::pair<int, int>> sp;
            for (const auto& [m, c] : F_dict) {
                if (m[k] > 0) {
                    Monom dm = m;
                    dm[k] -= 1;
                    sp.push_back({idxd[5][dm], (c * m[k]) % 13});
                }
            }
            J5.insert_sparse(sp);
        }
        std::vector<int> free5;
        std::vector<std::vector<uint8_t>> proj5;
        J5.compute_free_projection(free5, proj5);
        r_dim[5] = static_cast<int>(free5.size());
        if (r_dim[5] != 246) return false;
        for (int fc : free5) B_mon[5].push_back(Md[5][fc]);

        for (int i = 0; i < 6; ++i) {
            X_sp[4][i].resize(r_dim[4]);
            for (int b = 0; b < r_dim[4]; ++b) {
                Monom m = Md[4][b];
                m[i] += 1;
                const auto& pv = proj5[idxd[5][m]];
                for (int t = 0; t < r_dim[5]; ++t) {
                    if (pv[t]) X_sp[4][i][b].push_back({t, pv[t]});
                }
            }
        }

        for (int d = 5; d <= 24; ++d) {
            std::map<Monom, int> act_idx;
            std::vector<Monom> act_mon;
            std::vector<int> mult_col[6];
            int rd = r_dim[d];
            for (int i = 0; i < 6; ++i) {
                mult_col[i].resize(rd);
                for (int b = 0; b < rd; ++b) {
                    Monom m = B_mon[d][b];
                    m[i] += 1;
                    auto it = act_idx.find(m);
                    int cid;
                    if (it == act_idx.end()) {
                        cid = static_cast<int>(act_mon.size());
                        act_idx[m] = cid;
                        act_mon.push_back(m);
                    } else {
                        cid = it->second;
                    }
                    mult_col[i][b] = cid;
                }
            }
            int ncols = static_cast<int>(act_mon.size());
            SparseRREF13 rr(ncols);
            int rd_prev = r_dim[d - 1];
            int target_rk = ncols - SMOOTH_RDIM[d + 1];
            bool done = (rr.rank() == target_rk);
            std::vector<std::pair<int, int>> pair_buf;
            for (int w = 0; w < rd_prev && !done; ++w) {
                for (int i = 0; i < 6 && !done; ++i) {
                    const auto& vi = X_sp[d - 1][i][w];
                    for (int j = i + 1; j < 6 && !done; ++j) {
                        const auto& vj = X_sp[d - 1][j][w];
                        if (vi.size() == 1 && vj.size() == 1 && vi[0].second == 1 && vj[0].second == 1 &&
                            mult_col[i][vj[0].first] == mult_col[j][vi[0].first]) {
                            continue;
                        }
                        pair_buf.clear();
                        for (auto [b, val] : vj) pair_buf.push_back({mult_col[i][b], val});
                        for (auto [b, val] : vi) pair_buf.push_back({mult_col[j][b], 13 - val});
                        if (rr.insert_sparse(pair_buf) && rr.rank() == target_rk) {
                            done = true;
                        }
                    }
                }
            }
            std::vector<int> frees;
            std::vector<std::vector<uint8_t>> proj;
            rr.compute_free_projection(frees, proj);
            r_dim[d + 1] = static_cast<int>(frees.size());
            if (r_dim[d + 1] != SMOOTH_RDIM[d + 1]) return false;
            B_mon[d + 1].clear();
            for (int fc : frees) B_mon[d + 1].push_back(act_mon[fc]);
            for (int i = 0; i < 6; ++i) {
                X_sp[d][i].assign(rd, {});
                for (int b = 0; b < rd; ++b) {
                    const auto& pv = proj[mult_col[i][b]];
                    for (int t = 0; t < r_dim[d + 1]; ++t) {
                        if (pv[t]) X_sp[d][i][b].push_back({t, pv[t]});
                    }
                }
            }
        }
        return r_dim[24] == 1 && r_dim[25] == 0;
    }

    std::vector<uint8_t> matvec(const std::vector<uint8_t>& v, int d, int var_i) const {
        int rdn = r_dim[d + 1];
        std::vector<int> acc(rdn, 0);
        const auto& mat = X_sp[d][var_i];
        for (int b = 0; b < r_dim[d]; ++b) {
            uint8_t vb = v[b];
            if (!vb) continue;
            for (auto [t, w] : mat[b]) acc[t] += vb * w;
        }
        std::vector<uint8_t> out(rdn);
        for (int t = 0; t < rdn; ++t) out[t] = static_cast<uint8_t>(acc[t] % 13);
        return out;
    }

    std::vector<FP3> matvec_fp3(const std::vector<FP3>& v, int d, int var_i) const {
        int rdn = r_dim[d + 1];
        std::vector<int> a0(rdn, 0), a1(rdn, 0), a2(rdn, 0);
        const auto& mat = X_sp[d][var_i];
        for (int b = 0; b < r_dim[d]; ++b) {
            FP3 vb = v[b];
            if (vb.is_zero()) continue;
            for (auto [t, w] : mat[b]) {
                a0[t] += vb.c0 * w;
                a1[t] += vb.c1 * w;
                a2[t] += vb.c2 * w;
            }
        }
        std::vector<FP3> out(rdn);
        for (int t = 0; t < rdn; ++t) out[t] = {a0[t] % 13, a1[t] % 13, a2[t] % 13};
        return out;
    }

    std::vector<uint8_t> project_poly12(const std::map<Monom, int>& poly12) const {
        std::map<Monom, std::vector<uint8_t>> buckets;
        for (const auto& [m12, c] : poly12) {
            int cm = ((c % 13) + 13) % 13;
            if (!cm) continue;
            int rem = 4;
            Monom m4{}, m8{};
            for (int k = 0; k < 6; ++k) {
                int take = std::min(rem, m12[k]);
                m4[k] = take;
                m8[k] = m12[k] - take;
                rem -= take;
            }
            auto& v4 = buckets[m8];
            if (v4.empty()) v4.assign(126, 0);
            int b4 = idx4.at(m4);
            v4[b4] = static_cast<uint8_t>((v4[b4] + cm) % 13);
        }
        for (int step = 0; step < 8; ++step) {
            int cur_d = 4 + step;
            int rdn = r_dim[cur_d + 1];
            std::map<Monom, std::vector<uint8_t>> nxt;
            for (auto& [m_rem, vec_d] : buckets) {
                int var_i = 0;
                while (m_rem[var_i] == 0) ++var_i;
                Monom nm = m_rem;
                nm[var_i] -= 1;
                auto pushed = matvec(vec_d, cur_d, var_i);
                auto& dst = nxt[nm];
                if (dst.empty()) dst = std::move(pushed);
                else {
                    for (int t = 0; t < rdn; ++t) dst[t] = static_cast<uint8_t>((dst[t] + pushed[t]) % 13);
                }
            }
            buckets = std::move(nxt);
        }
        Monom z{};
        auto it = buckets.find(z);
        return (it == buckets.end()) ? std::vector<uint8_t>(1751, 0) : it->second;
    }

    int mult_rank_f13(const std::vector<uint8_t>& vQ, int q, int d) const {
        std::vector<std::set<Monom>> prefixes(d + 1);
        for (const auto& m : B_mon[d]) prefixes[d].insert(m);
        for (int s = d - 1; s >= 0; --s) {
            for (const auto& m : prefixes[s + 1]) {
                for (int i = 0; i < 6; ++i) {
                    if (m[i] > 0) { Monom pm = m; pm[i] -= 1; prefixes[s].insert(pm); }
                }
            }
        }
        std::map<Monom, std::vector<uint8_t>> cur;
        cur[Monom{}] = vQ;
        for (int s = 0; s < d; ++s) {
            std::map<Monom, std::vector<uint8_t>> nxt;
            for (const auto& [m, va] : cur) {
                for (int i = 0; i < 6; ++i) {
                    Monom nm = m; nm[i] += 1;
                    if (prefixes[s + 1].count(nm) && !nxt.count(nm)) {
                        nxt[nm] = matvec(va, q + s, i);
                    }
                }
            }
            cur = std::move(nxt);
        }
        SparseRREF13 rr(r_dim[q + d]);
        std::vector<std::pair<int, int>> sp;
        for (const auto& m : B_mon[d]) {
            sp.clear();
            const auto& vec = cur.at(m);
            for (int c = 0; c < r_dim[q + d]; ++c) if (vec[c]) sp.push_back({c, vec[c]});
            rr.insert_sparse(sp);
        }
        return rr.rank();
    }

    int mult_rank_fp3(const std::vector<FP3>& vQ, int q, int d) const {
        std::vector<std::set<Monom>> prefixes(d + 1);
        for (const auto& m : B_mon[d]) prefixes[d].insert(m);
        for (int s = d - 1; s >= 0; --s) {
            for (const auto& m : prefixes[s + 1]) {
                for (int i = 0; i < 6; ++i) {
                    if (m[i] > 0) { Monom pm = m; pm[i] -= 1; prefixes[s].insert(pm); }
                }
            }
        }
        std::map<Monom, std::vector<FP3>> cur;
        cur[Monom{}] = vQ;
        for (int s = 0; s < d; ++s) {
            std::map<Monom, std::vector<FP3>> nxt;
            for (const auto& [m, va] : cur) {
                for (int i = 0; i < 6; ++i) {
                    Monom nm = m; nm[i] += 1;
                    if (prefixes[s + 1].count(nm) && !nxt.count(nm)) {
                        nxt[nm] = matvec_fp3(va, q + s, i);
                    }
                }
            }
            cur = std::move(nxt);
        }
        int ncols = r_dim[q + d];
        std::vector<std::vector<FP3>> piv_row(ncols);
        std::vector<bool> has_piv(ncols, false);
        int rk = 0;
        for (const auto& m : B_mon[d]) {
            auto row = cur.at(m);
            for (int c = 0; c < ncols; ++c) {
                if (row[c].is_zero()) continue;
                if (!has_piv[c]) {
                    FP3 inv = fp3_inv(row[c]);
                    for (int j = c; j < ncols; ++j) if (!row[j].is_zero()) row[j] = fp3_mul(row[j], inv);
                    piv_row[c] = std::move(row);
                    has_piv[c] = true;
                    ++rk;
                    break;
                }
                FP3 f = row[c];
                const auto& pr = piv_row[c];
                row[c] = {0, 0, 0};
                for (int j = c + 1; j < ncols; ++j) {
                    if (!pr[j].is_zero()) row[j] = fp3_sub(row[j], fp3_mul(f, pr[j]));
                }
            }
        }
        return rk;
    }

    std::vector<FP3> mult_by_linear_fp3(const std::vector<FP3>& v, int d, const std::array<FP3, 6>& L) const {
        int rdn = r_dim[d + 1];
        std::vector<FP3> out(rdn);
        for (int i = 0; i < 6; ++i) {
            if (L[i].is_zero()) continue;
            auto mv = matvec_fp3(v, d, i);
            for (int t = 0; t < rdn; ++t) {
                if (!mv[t].is_zero()) out[t] = fp3_add(out[t], fp3_mul(L[i], mv[t]));
            }
        }
        return out;
    }
};

int run_f1_shielding(const char* in_path, const char* out_path) {
    init_inv13();
    auto t0 = std::chrono::steady_clock::now();
    std::ifstream fin(in_path);
    if (!fin) return 1;
    int nF = 0;
    fin >> nF;
    std::map<Monom, int> F_dict;
    for (int i = 0; i < nF; ++i) {
        Monom m; int c;
        for (int k = 0; k < 6; ++k) fin >> m[k];
        fin >> c;
        F_dict[m] = ((c % 13) + 13) % 13;
    }
    int nP = 0;
    fin >> nP;
    std::map<Monom, int> P12_dict;
    for (int i = 0; i < nP; ++i) {
        Monom m; int c;
        for (int k = 0; k < 6; ++k) fin >> m[k];
        fin >> c;
        P12_dict[m] = ((c % 13) + 13) % 13;
    }

    JacobianRing13 JR;
    if (!JR.build(F_dict)) return 2;
    auto t_jr = std::chrono::steady_clock::now();

    auto vP = JR.project_poly12(P12_dict);
    std::vector<FP3> vP3(1751);
    for (int i = 0; i < 1751; ++i) vP3[i] = {vP[i], 0, 0};

    std::vector<int> base_ranks(13);
    for (int d = 0; d <= 12; ++d) base_ranks[d] = JR.mult_rank_f13(vP, 12, d);

    std::array<FP3, 6> H6{{{1,0,0},{2,0,0},{3,0,0},{4,0,0},{5,0,0},{1,0,0}}};
    std::array<FP3, 6> RL{{{1,0,0},{1,0,0},{2,0,0},{1,0,0},{3,0,0},{7,0,0}}};
    std::array<FP3, 6> Y0{{{1,0,0},{0,1,0},{0,0,1},{0,0,0},{0,0,0},{0,0,0}}};
    std::array<FP3, 6> Y0_s1{{{1,0,0},{0,3,0},{0,0,9},{0,0,0},{0,0,0},{0,0,0}}};
    std::array<FP3, 6> Y0_s2{{{1,0,0},{0,9,0},{0,0,3},{0,0,0},{0,0,0},{0,0,0}}};
    std::array<FP3, 6> Y7{{{1,0,0},{0,0,0},{0,0,0},{7,0,2},{3,12,8},{11,3,3}}};
    std::array<FP3, 6> Y7_s1{{{1,0,0},{0,0,0},{0,0,0},{7,0,5},{3,10,9},{11,9,1}}};
    std::array<FP3, 6> Y7_s2{{{1,0,0},{0,0,0},{0,0,0},{7,0,6},{3,4,11},{11,1,9}}};
    std::array<FP3, 6> RY{{{1,0,0},{0,1,1},{2,3,0},{0,0,1},{5,1,2},{3,4,5}}};
    std::array<FP3, 6> RY_s1{{{1,0,0},{0,3,9},{2,9,0},{0,0,9},{5,3,5},{3,12,6}}};
    std::array<FP3, 6> RY_s2{{{1,0,0},{0,9,3},{2,1,0},{0,0,3},{5,9,6},{3,10,2}}};

    auto power_ranks = [&](const std::array<FP3, 6>& L) {
        std::vector<int> rks;
        auto cur = vP3;
        for (int k = 1; k <= 6; ++k) {
            cur = JR.mult_by_linear_fp3(cur, 12 + k - 1, L);
            int q = 12 + k;
            int d_mid = (12 - k) / 2;
            rks.push_back(JR.mult_rank_fp3(cur, q, d_mid));
        }
        return rks;
    };

    auto rk_H6 = power_ranks(H6);
    auto rk_RL = power_ranks(RL);
    auto rk_Y0 = power_ranks(Y0);
    auto rk_Y7 = power_ranks(Y7);
    auto rk_RY = power_ranks(RY);

    auto norm_vec = [&](const std::vector<FP3>& v_in, int d0, const std::array<FP3,6>& a, const std::array<FP3,6>& b, const std::array<FP3,6>& c) {
        return JR.mult_by_linear_fp3(JR.mult_by_linear_fp3(JR.mult_by_linear_fp3(v_in, d0, a), d0 + 1, b), d0 + 2, c);
    };
    auto vN_Y0 = norm_vec(vP3, 12, Y0, Y0_s1, Y0_s2);
    auto vN_Y7 = norm_vec(vP3, 12, Y7, Y7_s1, Y7_s2);
    auto vN_RY = norm_vec(vP3, 12, RY, RY_s1, RY_s2);

    int rk_NY0[3], rk_NY7[3], rk_NRY[3];
    for (int i = 0; i < 3; ++i) {
        int d = 3 + i;
        rk_NY0[i] = JR.mult_rank_fp3(vN_Y0, 15, d);
        rk_NY7[i] = JR.mult_rank_fp3(vN_Y7, 15, d);
        rk_NRY[i] = JR.mult_rank_fp3(vN_RY, 15, d);
    }
    int rk_N2_Y0 = JR.mult_rank_fp3(norm_vec(vN_Y0, 15, Y0, Y0_s1, Y0_s2), 18, 3);
    int rk_N2_Y7 = JR.mult_rank_fp3(norm_vec(vN_Y7, 15, Y7, Y7_s1, Y7_s2), 18, 3);
    int rk_N2_RY = JR.mult_rank_fp3(norm_vec(vN_RY, 15, RY, RY_s1, RY_s2), 18, 3);

    auto t1 = std::chrono::steady_clock::now();
    auto fmt_vec = [](const std::vector<int>& v) {
        std::string s = "[";
        for (size_t i = 0; i < v.size(); ++i) { s += std::to_string(v[i]); if (i + 1 < v.size()) s += ","; }
        return s + "]";
    };

    std::ofstream fout(out_path);
    fout << "{\n"
         << "  \"jr_build_sec\": " << std::chrono::duration<double>(t_jr - t0).count() << ",\n"
         << "  \"total_sec\": " << std::chrono::duration<double>(t1 - t0).count() << ",\n"
         << "  \"base_ranks_0_to_12\": " << fmt_vec(base_ranks) << ",\n"
         << "  \"power_ranks_H6\": " << fmt_vec(rk_H6) << ",\n"
         << "  \"power_ranks_random_L\": " << fmt_vec(rk_RL) << ",\n"
         << "  \"power_ranks_Y0\": " << fmt_vec(rk_Y0) << ",\n"
         << "  \"power_ranks_Y7\": " << fmt_vec(rk_Y7) << ",\n"
         << "  \"power_ranks_random_Y\": " << fmt_vec(rk_RY) << ",\n"
         << "  \"norm_ranks_Y0_d345\": [" << rk_NY0[0] << "," << rk_NY0[1] << "," << rk_NY0[2] << "],\n"
         << "  \"norm_ranks_Y7_d345\": [" << rk_NY7[0] << "," << rk_NY7[1] << "," << rk_NY7[2] << "],\n"
         << "  \"norm_ranks_RY_d345\": [" << rk_NRY[0] << "," << rk_NRY[1] << "," << rk_NRY[2] << "],\n"
         << "  \"norm_sq_ranks_d3\": [" << rk_N2_Y0 << "," << rk_N2_Y7 << "," << rk_N2_RY << "]\n"
         << "}\n";
    return 0;
}

// ============================================================================
// MODE 2: Exhaustive 858,669,123-Pair P^2(F_61) x F_61^3 Scanner
// ============================================================================
int rank4_mod61(int M[4][4], int p, const std::vector<int>& inv) {
    int A[4][4];
    for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) A[i][j] = (M[i][j] % p + p) % p;
    int rk = 0;
    for (int c = 0; c < 4 && rk < 4; ++c) {
        int piv = -1;
        for (int r = rk; r < 4; ++r) if (A[r][c]) { piv = r; break; }
        if (piv == -1) continue;
        for (int j = c; j < 4; ++j) std::swap(A[rk][j], A[piv][j]);
        int iv = inv[A[rk][c]];
        for (int j = c; j < 4; ++j) A[rk][j] = (A[rk][j] * iv) % p;
        for (int r = rk + 1; r < 4; ++r) if (A[r][c]) {
            int f = A[r][c];
            for (int j = c; j < 4; ++j) A[r][j] = ((A[r][j] - f * A[rk][j]) % p + p) % p;
        }
        ++rk;
    }
    return rk;
}

int run_f2_wplus_scan(const char* out_path) {
    auto t0 = std::chrono::steady_clock::now();
    int p = 61;
    std::vector<int> inv(p, 0);
    for (int i = 1; i < p; ++i) inv[i] = mod_pow(i, p - 2, p);

    int Gpp_21100[4][4] = {{1,0,0,31},{0,0,30,0},{0,30,0,0},{31,0,0,6}};
    int Gpp_41000[4][4] = {{1,0,0,31},{0,0,30,0},{0,30,0,0},{31,0,0,24}};
    int BC[3][3][4][4] = {
        { {{1,0,0,16},{0,0,45,0},{0,45,0,0},{16,0,0,9}},
          {{0,46,0,0},{46,0,0,41},{0,0,46,0},{0,41,0,0}},
          {{0,0,27,0},{0,15,0,0},{27,0,0,45},{0,0,45,0}} },
        { {{0,46,0,0},{46,0,0,36},{0,0,12,0},{0,36,0,0}},
          {{0,0,0,0},{0,1,0,0},{0,0,0,45},{0,0,45,0}},
          {{0,0,0,42},{0,0,46,0},{0,46,0,0},{42,0,0,36}} },
        { {{0,0,49,0},{0,49,0,0},{49,0,0,45},{0,0,45,0}},
          {{0,0,0,3},{0,0,46,0},{0,46,0,0},{3,0,0,16}},
          {{0,0,0,0},{0,0,0,45},{0,0,1,0},{0,45,0,0}} }
    };

    std::vector<std::array<int, 3>> proj_u;
    proj_u.push_back({0, 0, 1});
    for (int u2 = 0; u2 < p; ++u2) proj_u.push_back({0, 1, u2});
    for (int u1 = 0; u1 < p; ++u1) for (int u2 = 0; u2 < p; ++u2) proj_u.push_back({1, u1, u2});

    int req_alpha = ((-10 * inv[16]) % p + p) % p; // 7 mod 61
    uint64_t total_pairs = 0;
    int rk1_21100 = 0, rk2_21100 = 0;
    std::vector<std::array<int, 14>> hits_21100;
    std::vector<std::array<int, 6>> hits_41000;

    for (auto [u0, u1, u2] : proj_u) {
        int P[3][4][4]{};
        int u_arr[3] = {u0, u1, u2};
        for (int b = 0; b < 3; ++b)
            for (int a = 0; a < 3; ++a) if (u_arr[a])
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        P[b][r][c] = (P[b][r][c] + u_arr[a] * BC[a][b][r][c]) % p;

        for (int v0 = 0; v0 < p; ++v0)
        for (int v1 = 0; v1 < p; ++v1) {
            int D01[4][4];
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    D01[r][c] = (Gpp_21100[r][c] - v0 * P[0][r][c] - v1 * P[1][r][c]) % p;
            for (int v2 = 0; v2 < p; ++v2) {
                ++total_pairs;
                int D[4][4];
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) {
                        int val = (D01[r][c] - v2 * P[2][r][c]) % p;
                        D[r][c] = val < 0 ? val + p : val;
                    }
                // Top-left 3x3 determinant d3 is identical for Gpp_21100 and Gpp_41000!
                int d3 = (1LL * D[0][0] * (D[1][1]*D[2][2] - D[1][2]*D[2][1])
                        - 1LL * D[0][1] * (D[1][0]*D[2][2] - D[1][2]*D[2][0])
                        + 1LL * D[0][2] * (D[1][0]*D[2][1] - D[1][1]*D[2][0])) % p;
                if (d3 != 0) continue;

                // 1) Check Partition III (2, 1, 1, 0, 0):
                int rk_a = rank4_mod61(D, p, inv);
                if (rk_a <= 1) ++rk1_21100;
                if (rk_a == 2) ++rk2_21100;
                if (rk_a <= 2) {
                    int r_bas[2] = {-1, -1}, nb = 0;
                    for (int r = 0; r < 4 && nb < 2; ++r) {
                        bool nz_r = false;
                        for (int c = 0; c < 4; ++c) if (D[r][c]) nz_r = true;
                        if (!nz_r) continue;
                        if (nb == 0) r_bas[nb++] = r;
                        else {
                            int r0 = r_bas[0];
                            bool indep = false;
                            for (int c1 = 0; c1 < 4; ++c1)
                                for (int c2 = c1 + 1; c2 < 4; ++c2)
                                    if ((D[r0][c1]*D[r][c2] - D[r0][c2]*D[r][c1]) % p != 0) indep = true;
                            if (indep) r_bas[nb++] = r;
                        }
                    }
                    int lim1 = (nb >= 2) ? p : 1;
                    for (int s0 = 0; s0 < p; ++s0) {
                        for (int s1 = 0; s1 < lim1; ++s1) {
                            int L1[4]{};
                            if (nb >= 1) for (int c = 0; c < 4; ++c) L1[c] = (L1[c] + s0 * D[r_bas[0]][c]) % p;
                            if (nb >= 2) for (int c = 0; c < 4; ++c) L1[c] = (L1[c] + s1 * D[r_bas[1]][c]) % p;
                            if (L1[1] != L1[2]) continue;
                            int al = ((3 * L1[0] - 3 * L1[1] + L1[3]) % p + p) % p;
                            if (al != req_alpha) continue;
                            int D2[4][4];
                            for (int r = 0; r < 4; ++r)
                                for (int c = 0; c < 4; ++c)
                                    D2[r][c] = ((D[r][c] - L1[r] * L1[c]) % p + p) % p;
                            if (rank4_mod61(D2, p, inv) <= 1) {
                                int r_nz = -1;
                                for (int r = 0; r < 4; ++r) if (D2[r][r] != 0) { r_nz = r; break; }
                                int L2[4]{};
                                bool sq_ok = false;
                                if (r_nz == -1) sq_ok = true;
                                else {
                                    int dv = D2[r_nz][r_nz];
                                    if (mod_pow(dv, (p - 1) / 2, p) == 1) {
                                        int rt = 1; while ((rt * rt) % p != dv) ++rt;
                                        int inv_rt = inv[rt];
                                        for (int c = 0; c < 4; ++c) L2[c] = (D2[r_nz][c] * inv_rt) % p;
                                        sq_ok = true;
                                    }
                                }
                                if (sq_ok) {
                                    hits_21100.push_back({u0,u1,u2,v0,v1,v2,L1[0],L1[1],L1[2],L1[3],L2[0],L2[1],L2[2],L2[3]});
                                }
                            }
                        }
                    }
                }

                // 2) Check Partition IV (4, 1, 0, 0, 0): D'[3][3] = D[3][3] + (24 - 6) = (D[3][3] + 18) % p
                int old33 = D[3][3];
                D[3][3] = (old33 + (Gpp_41000[3][3] - Gpp_21100[3][3])) % p;
                if (rank4_mod61(D, p, inv) <= 2) {
                    hits_41000.push_back({u0, u1, u2, v0, v1, v2});
                }
                D[3][3] = old33;
            }
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    std::ofstream fout(out_path);
    fout << "{\n"
         << "  \"elapsed_sec\": " << std::chrono::duration<double>(t1 - t0).count() << ",\n"
         << "  \"total_pairs_scanned\": " << total_pairs << ",\n"
         << "  \"rk1_hits_21100\": " << rk1_21100 << ",\n"
         << "  \"rk2_hits_21100\": " << rk2_21100 << ",\n"
         << "  \"hits_21100_count\": " << hits_21100.size() << ",\n"
         << "  \"hits_41000_count\": " << hits_41000.size() << ",\n"
         << "  \"hits_21100\": [\n";
    for (size_t i = 0; i < hits_21100.size(); ++i) {
        fout << "    [";
        for (int k = 0; k < 14; ++k) fout << hits_21100[i][k] << (k < 13 ? "," : "");
        fout << "]" << (i + 1 < hits_21100.size() ? ",\n" : "\n");
    }
    fout << "  ],\n  \"hits_41000\": [\n";
    for (size_t i = 0; i < hits_41000.size(); ++i) {
        fout << "    [";
        for (int k = 0; k < 6; ++k) fout << hits_41000[i][k] << (k < 5 ? "," : "");
        fout << "]" << (i + 1 < hits_41000.size() ? ",\n" : "\n");
    }
    fout << "  ]\n}\n";
    return 0;
}

// ============================================================================
// MODE 3: Frontier 2 Explicit A_6-Chiral MFs, mu_6^5 Fourier V_0, & Codimensions
// ============================================================================
using Poly = std::map<Monom, int>;
using PolyMat = std::vector<std::vector<Poly>>;

Poly poly_add(const Poly& a, const Poly& b, int p) {
    Poly out = a;
    for (const auto& [m, c] : b) {
        int nv = ((out[m] + c) % p + p) % p;
        if (nv) out[m] = nv; else out.erase(m);
    }
    return out;
}
Poly poly_sub(const Poly& a, const Poly& b, int p) {
    Poly out = a;
    for (const auto& [m, c] : b) {
        int nv = ((out[m] - c) % p + p) % p;
        if (nv) out[m] = nv; else out.erase(m);
    }
    return out;
}
Poly poly_scale(const Poly& a, int s, int p) {
    int sm = ((s % p) + p) % p;
    if (!sm) return {};
    Poly out;
    for (const auto& [m, c] : a) out[m] = static_cast<int>((1LL * c * sm) % p);
    return out;
}
Poly poly_mul(const Poly& a, const Poly& b, int p) {
    if (a.empty() || b.empty()) return {};
    Poly out;
    for (const auto& [ma, ca] : a) {
        for (const auto& [mb, cb] : b) {
            Monom mc;
            for (int k = 0; k < 6; ++k) mc[k] = ma[k] + mb[k];
            int nv = static_cast<int>((out[mc] + 1LL * ca * cb) % p);
            if (nv) out[mc] = nv; else out.erase(mc);
        }
    }
    return out;
}

bool verify_mf_symbolic(const PolyMat& A, const PolyMat& B, const Poly& F, int p) {
    int n = static_cast<int>(A.size());
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Poly ab, ba;
            for (int k = 0; k < n; ++k) {
                ab = poly_add(ab, poly_mul(A[i][k], B[k][j], p), p);
                ba = poly_add(ba, poly_mul(B[i][k], A[k][j], p), p);
            }
            const Poly& exp_p = (i == j) ? F : Poly{};
            if (ab != exp_p || ba != exp_p) return false;
        }
    }
    return true;
}

int eval_kl_pt(const PolyMat& A, const PolyMat& B, const std::array<int, 6>& pt, int p, int inv720) {
    int n = static_cast<int>(A.size());
    int pw[6][7];
    for (int k = 0; k < 6; ++k) {
        pw[k][0] = 1;
        int xk = ((pt[k] % p) + p) % p;
        for (int e = 1; e <= 6; ++e) pw[k][e] = (pw[k][e - 1] * xk) % p;
    }
    std::vector<std::vector<int>> dA[6], dB[6];
    for (int k = 0; k < 6; ++k) {
        dA[k].assign(n, std::vector<int>(n, 0));
        dB[k].assign(n, std::vector<int>(n, 0));
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            for (const auto& [m, c] : A[i][j])
                for (int k = 0; k < 6; ++k) if (m[k] > 0) {
                    long long pr = (1LL * c * m[k]) % p;
                    for (int u = 0; u < 6; ++u) { int ee = m[u] - (u == k ? 1 : 0); if (ee) pr = (pr * pw[u][ee]) % p; }
                    dA[k][i][j] = static_cast<int>((dA[k][i][j] + pr) % p);
                }
            for (const auto& [m, c] : B[i][j])
                for (int k = 0; k < 6; ++k) if (m[k] > 0) {
                    long long pr = (1LL * c * m[k]) % p;
                    for (int u = 0; u < 6; ++u) { int ee = m[u] - (u == k ? 1 : 0); if (ee) pr = (pr * pw[u][ee]) % p; }
                    dB[k][i][j] = static_cast<int>((dB[k][i][j] + pr) % p);
                }
        }
    auto mmul = [&](const std::vector<std::vector<int>>& X, const std::vector<std::vector<int>>& Y) {
        std::vector<std::vector<int>> Z(n, std::vector<int>(n, 0));
        for (int r = 0; r < n; ++r)
            for (int k = 0; k < n; ++k) if (X[r][k])
                for (int c = 0; c < n; ++c) Z[r][c] = static_cast<int>((Z[r][c] + 1LL * X[r][k] * Y[k][c]) % p);
        return Z;
    };
    std::vector<std::vector<std::vector<int>>> dp_e(64), dp_o(64);
    dp_e[0].assign(n, std::vector<int>(n, 0));
    dp_o[0].assign(n, std::vector<int>(n, 0));
    for (int i = 0; i < n; ++i) dp_e[0][i][i] = dp_o[0][i][i] = 1;
    for (int mask = 1; mask < 64; ++mask) {
        int step = __builtin_popcount(mask);
        dp_e[mask].assign(n, std::vector<int>(n, 0));
        dp_o[mask].assign(n, std::vector<int>(n, 0));
        for (int nxt = 0; nxt < 6; ++nxt) {
            if (!(mask & (1 << nxt))) continue;
            int pmask = mask ^ (1 << nxt);
            int sgn = (__builtin_popcount(pmask >> (nxt + 1)) & 1) ? (p - 1) : 1;
            auto Me = mmul(dp_e[pmask], (step & 1) ? dA[nxt] : dB[nxt]);
            auto Mo = mmul(dp_o[pmask], (step & 1) ? dB[nxt] : dA[nxt]);
            for (int r = 0; r < n; ++r)
                for (int c = 0; c < n; ++c) {
                    dp_e[mask][r][c] = static_cast<int>((dp_e[mask][r][c] + 1LL * sgn * Me[r][c]) % p);
                    dp_o[mask][r][c] = static_cast<int>((dp_o[mask][r][c] + 1LL * sgn * Mo[r][c]) % p);
                }
        }
    }
    int te = 0, to = 0;
    for (int i = 0; i < n; ++i) { te = (te + dp_e[63][i][i]) % p; to = (to + dp_o[63][i][i]) % p; }
    return static_cast<int>((1LL * ((te - to + p) % p) * inv720) % p);
}

int compute_lam_fourier(const PolyMat& A, const PolyMat& B, int p, int psi_mod_p, int& c2, int& s7, int& s6) {
    int g = 2;
    while (true) {
        int z = mod_pow(g, (p - 1) / 6, p);
        if (z != 1 && mod_pow(z, 2, p) != 1 && mod_pow(z, 3, p) != 1) { g = z; break; }
        ++g;
    }
    int z6[6]; z6[0] = 1;
    for (int k = 1; k < 6; ++k) z6[k] = static_cast<int>((1LL * z6[k - 1] * g) % p);
    int inv720 = mod_pow(720 % p, p - 2, p);
    int inv65 = mod_pow(7776 % p, p - 2, p);
    long long acc2 = 0, acc1 = 0, acc0 = 0;
    for (int a0 = 0; a0 < 6; ++a0)
    for (int a1 = 0; a1 < 6; ++a1)
    for (int a2 = 0; a2 < 6; ++a2)
    for (int a3 = 0; a3 < 6; ++a3)
    for (int a4 = 0; a4 < 6; ++a4) {
        std::array<int, 6> pt = {z6[a0], z6[a1], z6[a2], z6[a3], z6[a4], 1};
        int val = eval_kl_pt(A, B, pt, p, inv720);
        if (!val) continue;
        int sa = (a0 + a1 + a2 + a3 + a4) % 6;
        acc0 = (acc0 + val) % p;
        acc1 = (acc1 + 1LL * val * z6[(6 - sa) % 6]) % p;
        acc2 = (acc2 + 1LL * val * z6[(6 - (2 * sa) % 6) % 6]) % p;
    }
    c2 = static_cast<int>((acc2 * inv65) % p);
    s7 = static_cast<int>((acc1 * inv65) % p);
    s6 = static_cast<int>((acc0 * inv65) % p);
    int psi2 = static_cast<int>((1LL * psi_mod_p * psi_mod_p) % p);
    return static_cast<int>((c2 + 1LL * psi_mod_p * s7 + 1LL * psi2 * s6) % p);
}

using ZwPoly = std::map<Monom, std::pair<int, int>>;
using ZwMat = std::vector<std::vector<ZwPoly>>;

ZwPoly zw_mul(const ZwPoly& P, const ZwPoly& Q, int p) {
    ZwPoly out;
    for (const auto& [ma, a] : P) {
        for (const auto& [mb, b] : Q) {
            Monom mc;
            for (int k = 0; k < 6; ++k) mc[k] = ma[k] + mb[k];
            int c0 = ((1LL * a.first * b.first - 1LL * a.second * b.second) % p + p) % p;
            int c1 = ((1LL * a.first * b.second + 1LL * a.second * b.first - 1LL * a.second * b.second) % p + p) % p;
            auto [p0, p1] = out[mc];
            int n0 = (p0 + c0) % p, n1 = (p1 + c1) % p;
            if (n0 == 0 && n1 == 0) out.erase(mc);
            else out[mc] = {n0, n1};
        }
    }
    return out;
}
ZwPoly zw_sub(const ZwPoly& P, const ZwPoly& Q, int p) {
    ZwPoly out = P;
    for (const auto& [m, b] : Q) {
        auto [p0, p1] = out[m];
        int n0 = (p0 - b.first + p) % p, n1 = (p1 - b.second + p) % p;
        if (n0 == 0 && n1 == 0) out.erase(m);
        else out[m] = {n0, n1};
    }
    return out;
}
ZwPoly zw_neg(const ZwPoly& P, int p) {
    ZwPoly out;
    for (const auto& [m, a] : P) {
        int n0 = (p - a.first) % p, n1 = (p - a.second) % p;
        if (n0 || n1) out[m] = {n0, n1};
    }
    return out;
}
PolyMat weil_zw_to_rat(const ZwMat& M, int p) {
    int r = static_cast<int>(M.size());
    PolyMat out(2 * r, std::vector<Poly>(2 * r));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < r; ++j)
            for (const auto& [m, c] : M[i][j]) {
                int a00 = c.first % p;
                int a01 = (p - c.second) % p;
                int a10 = c.second % p;
                int a11 = (c.first - c.second + p) % p;
                if (a00) out[2*i][2*j][m] = a00;
                if (a01) out[2*i][2*j+1][m] = a01;
                if (a10) out[2*i+1][2*j][m] = a10;
                if (a11) out[2*i+1][2*j+1][m] = a11;
            }
    return out;
}

int matrix_rank_mod_p(std::vector<std::vector<int>> A, int p) {
    int m = static_cast<int>(A.size());
    int n = static_cast<int>(A[0].size());
    std::vector<int> inv(p, 0);
    for (int i = 1; i < p; ++i) inv[i] = mod_pow(i, p - 2, p);
    int rk = 0;
    for (int c = 0; c < n && rk < m; ++c) {
        int piv = -1;
        for (int r = rk; r < m; ++r) if (A[r][c] % p != 0) { piv = r; break; }
        if (piv == -1) continue;
        std::swap(A[rk], A[piv]);
        int iv = inv[(A[rk][c] % p + p) % p];
        for (int j = c; j < n; ++j) A[rk][j] = static_cast<int>((1LL * A[rk][j] * iv) % p);
        for (int r = rk + 1; r < m; ++r) if (A[r][c]) {
            int f = A[r][c];
            for (int j = c; j < n; ++j) {
                int nv = static_cast<int>((A[r][j] - 1LL * f * A[rk][j]) % p);
                A[r][j] = nv < 0 ? nv + p : nv;
            }
        }
        ++rk;
    }
    return rk;
}

int run_f2_chiral_fourier(const char* out_path) {
    auto t0 = std::chrono::steady_clock::now();
    auto M2 = gen_monoms(2);
    auto M3 = gen_monoms(3);
    auto M6 = gen_monoms(6);
    std::map<Monom, int> idx6;
    for (int i = 0; i < 462; ++i) idx6[M6[i]] = i;

    int mul33[56][56];
    for (int i = 0; i < 56; ++i)
        for (int j = 0; j < 56; ++j) {
            Monom m; for (int k = 0; k < 6; ++k) m[k] = M3[i][k] + M3[j][k];
            mul33[i][j] = idx6[m];
        }
    int mul222[21][21][21];
    for (int a = 0; a < 21; ++a)
        for (int b = 0; b < 21; ++b)
            for (int c = 0; c < 21; ++c) {
                Monom m; for (int k = 0; k < 6; ++k) m[k] = M2[a][k] + M2[b][k] + M2[c][k];
                mul222[a][b][c] = idx6[m];
            }

    std::ofstream fout(out_path);
    fout << "{\n  \"primes\": {\n";
    int primes[2] = {61, 73};
    for (int pi = 0; pi < 2; ++pi) {
        int p = primes[pi];
        int inv3 = mod_pow(3, p - 2, p);
        int inv720 = mod_pow(720 % p, p - 2, p);
        int psi = static_cast<int>((5LL * inv3) % p);

        int sq_m1 = 1; while ((sq_m1 * sq_m1) % p != p - 1) ++sq_m1;
        int sq_m3 = 1; while ((sq_m3 * sq_m3) % p != (p - 3) % p) ++sq_m3;
        int omega = static_cast<int>((1LL * ((p - 1 + sq_m3) % p) * ((p + 1) / 2)) % p);
        if (mod_pow(omega, 3, p) != 1 || omega == 1)
            omega = static_cast<int>((1LL * ((2 * p - 1 - sq_m3) % p) * ((p + 1) / 2)) % p);
        int omega2 = static_cast<int>((1LL * omega * omega) % p);

        Poly F53, F0;
        for (int k = 0; k < 6; ++k) { Monom m{}; m[k] = 6; F53[m] = 1; F0[m] = 1; }
        F53[{1, 1, 1, 1, 1, 1}] = p - 10;

        Poly a1{{{2,0,0,0,0,0},1}, {{0,2,0,0,0,0},1}, {{0,0,2,0,0,0},1}};
        Poly b1{{{2,0,0,0,0,0},1}, {{0,2,0,0,0,0},omega}, {{0,0,2,0,0,0},omega2}};
        Poly c1{{{2,0,0,0,0,0},1}, {{0,2,0,0,0,0},omega2}, {{0,0,2,0,0,0},omega}};
        Poly a2{{{0,0,0,2,0,0},1}, {{0,0,0,0,2,0},1}, {{0,0,0,0,0,2},1}};
        Poly b2{{{0,0,0,2,0,0},1}, {{0,0,0,0,2,0},omega}, {{0,0,0,0,0,2},omega2}};
        Poly c2{{{0,0,0,2,0,0},1}, {{0,0,0,0,2,0},omega2}, {{0,0,0,0,0,2},omega}};
        Poly U3{{{1,1,1,0,0,0},3}, {{0,0,0,1,1,1},(p - 9) % p}};
        Poly V3{{{1,1,1,0,0,0},1}, {{0,0,0,1,1,1},(p - inv3) % p}};
        Poly Qp1 = poly_mul(a1, c1, p), Qp2 = poly_mul(a2, c2, p), Z0{};
        auto negP = [&](const Poly& q) { return poly_scale(q, p - 1, p); };

        // 1) Q_4^{chiral} (4x4 over Q(sqrt(-3)))
        PolyMat A4 = {{b1, Z0, V3, negP(Qp2)}, {b2, negP(V3), Z0, Qp1}, {U3, Qp2, negP(Qp1), Z0}, {Z0, b1, b2, U3}};
        PolyMat B4 = {{Qp1, Qp2, V3, Z0}, {Z0, negP(U3), b2, Qp1}, {U3, Z0, negP(b1), Qp2}, {negP(b2), b1, Z0, V3}};

        // 2) Q_6^{det} (6x6 non-Koszul determinantal over Q(sqrt(-3)))
        PolyMat M3_det = {{b1, negP(b2), Z0}, {Z0, a1, negP(a2)}, {c2, Z0, c1}};
        PolyMat adjM3(3, std::vector<Poly>(3));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) {
                int r1 = (r + 1) % 3, r2 = (r + 2) % 3, c1i = (c + 1) % 3, c2i = (c + 2) % 3;
                adjM3[c][r] = poly_sub(poly_mul(M3_det[r1][c1i], M3_det[r2][c2i], p),
                                       poly_mul(M3_det[r1][c2i], M3_det[r2][c1i], p), p);
            }
        PolyMat A6_det(6, std::vector<Poly>(6)), B6_det(6, std::vector<Poly>(6));
        for (int i = 0; i < 3; ++i) {
            A6_det[i][i] = U3; A6_det[3+i][3+i] = V3;
            B6_det[i][i] = V3; B6_det[3+i][3+i] = U3;
            for (int j = 0; j < 3; ++j) {
                A6_det[i][3+j] = M3_det[i][j]; A6_det[3+i][j] = negP(adjM3[i][j]);
                B6_det[i][3+j] = negP(M3_det[i][j]); B6_det[3+i][j] = adjM3[i][j];
            }
        }

        // 3) Q_8^{chiral} (8x8 rational over Q via Weil restriction from Z[omega])
        // 4) Q_{12}^{det,rat} (12x12 rational non-Koszul determinantal over Q via Weil restriction)
        ZwPoly za1{{{2,0,0,0,0,0},{1,0}}, {{0,2,0,0,0,0},{1,0}}, {{0,0,2,0,0,0},{1,0}}};
        ZwPoly zb1{{{2,0,0,0,0,0},{1,0}}, {{0,2,0,0,0,0},{0,1}}, {{0,0,2,0,0,0},{p-1,p-1}}};
        ZwPoly zc1{{{2,0,0,0,0,0},{1,0}}, {{0,2,0,0,0,0},{p-1,p-1}}, {{0,0,2,0,0,0},{0,1}}};
        ZwPoly za2{{{0,0,0,2,0,0},{1,0}}, {{0,0,0,0,2,0},{1,0}}, {{0,0,0,0,0,2},{1,0}}};
        ZwPoly zb2{{{0,0,0,2,0,0},{1,0}}, {{0,0,0,0,2,0},{0,1}}, {{0,0,0,0,0,2},{p-1,p-1}}};
        ZwPoly zc2{{{0,0,0,2,0,0},{1,0}}, {{0,0,0,0,2,0},{p-1,p-1}}, {{0,0,0,0,0,2},{0,1}}};
        ZwPoly zU3{{{1,1,1,0,0,0},{3,0}}, {{0,0,0,1,1,1},{(p-9)%p,0}}};
        ZwPoly zV3{{{1,1,1,0,0,0},{1,0}}, {{0,0,0,1,1,1},{(p-inv3)%p,0}}};
        ZwPoly zQp1 = zw_mul(za1, zc1, p), zQp2 = zw_mul(za2, zc2, p), zZ0{};

        ZwMat zA4 = {{zb1, zZ0, zV3, zw_neg(zQp2, p)}, {zb2, zw_neg(zV3, p), zZ0, zQp1}, {zU3, zQp2, zw_neg(zQp1, p), zZ0}, {zZ0, zb1, zb2, zU3}};
        ZwMat zB4 = {{zQp1, zQp2, zV3, zZ0}, {zZ0, zw_neg(zU3, p), zb2, zQp1}, {zU3, zZ0, zw_neg(zb1, p), zQp2}, {zw_neg(zb2, p), zb1, zZ0, zV3}};
        PolyMat A8_rat = weil_zw_to_rat(zA4, p);
        PolyMat B8_rat = weil_zw_to_rat(zB4, p);

        ZwMat zM3 = {{zb1, zw_neg(zb2, p), zZ0}, {zZ0, za1, zw_neg(za2, p)}, {zc2, zZ0, zc1}};
        ZwMat zAdj3(3, std::vector<ZwPoly>(3));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) {
                int r1 = (r + 1) % 3, r2 = (r + 2) % 3, c1i = (c + 1) % 3, c2i = (c + 2) % 3;
                zAdj3[c][r] = zw_sub(zw_mul(zM3[r1][c1i], zM3[r2][c2i], p),
                                     zw_mul(zM3[r1][c2i], zM3[r2][c1i], p), p);
            }
        ZwMat zA6(6, std::vector<ZwPoly>(6)), zB6(6, std::vector<ZwPoly>(6));
        for (int i = 0; i < 3; ++i) {
            zA6[i][i] = zU3; zA6[3+i][3+i] = zV3;
            zB6[i][i] = zV3; zB6[3+i][3+i] = zU3;
            for (int j = 0; j < 3; ++j) {
                zA6[i][3+j] = zM3[i][j]; zA6[3+i][j] = zw_neg(zAdj3[i][j], p);
                zB6[i][3+j] = zw_neg(zM3[i][j], p); zB6[3+i][j] = zAdj3[i][j];
            }
        }
        PolyMat A12_rat = weil_zw_to_rat(zA6, p);
        PolyMat B12_rat = weil_zw_to_rat(zB6, p);

        // 5) Q_{12}^{circ} (12x12 circulant determinantal tensor MF where STr_24 == 0)
        PolyMat Cp = {
            {{{ {2,0,0,0,0,0}, 1 }}, {{ {0,2,0,0,0,0}, 1 }}, {{ {0,0,2,0,0,0}, 1 }}},
            {{{ {0,0,2,0,0,0}, 1 }}, {{ {2,0,0,0,0,0}, 1 }}, {{ {0,2,0,0,0,0}, 1 }}},
            {{{ {0,2,0,0,0,0}, 1 }}, {{ {0,0,2,0,0,0}, 1 }}, {{ {2,0,0,0,0,0}, 1 }}}
        };
        PolyMat adjCp(3, std::vector<Poly>(3));
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) {
                int r1 = (r + 1) % 3, r2 = (r + 2) % 3, c1i = (c + 1) % 3, c2i = (c + 2) % 3;
                adjCp[c][r] = poly_sub(poly_mul(Cp[r1][c1i], Cp[r2][c2i], p),
                                       poly_mul(Cp[r1][c2i], Cp[r2][c1i], p), p);
            }
        PolyMat A2_ch = {{b2, U3}, {negP(V3), Qp2}}, B2_ch = {{Qp2, negP(U3)}, {V3, b2}};
        PolyMat A12_circ(12, std::vector<Poly>(12)), B12_circ(12, std::vector<Poly>(12));
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int u = 0; u < 2; ++u) {
                    A12_circ[2*i+u][2*j+u] = Cp[i][j];
                    A12_circ[6+2*i+u][6+2*j+u] = adjCp[i][j];
                    B12_circ[2*i+u][2*j+u] = adjCp[i][j];
                    B12_circ[6+2*i+u][6+2*j+u] = Cp[i][j];
                }
        for (int i = 0; i < 3; ++i)
            for (int u = 0; u < 2; ++u)
                for (int v = 0; v < 2; ++v) {
                    A12_circ[2*i+u][6+2*i+v] = A2_ch[u][v];
                    A12_circ[6+2*i+u][2*i+v] = negP(B2_ch[u][v]);
                    B12_circ[2*i+u][6+2*i+v] = negP(A2_ch[u][v]);
                    B12_circ[6+2*i+u][2*i+v] = B2_ch[u][v];
                }

        // 6) Positive Control: Fermat psi = 0 6-square Cl_5 (4x4 over Q(i), f_a = x_a^3)
        // Standard 4x4 gamma_1..gamma_5 squaring to -I_4:
        int im = sq_m1;
        int G5[5][4][4]{};
        // G5[0] = i (sigma_x (x) I_2), G5[1] = i (sigma_y (x) I_2), G5[2..4] = i (sigma_z (x) sigma_{x,y,z})
        G5[0][0][2] = im; G5[0][1][3] = im; G5[0][2][0] = im; G5[0][3][1] = im;
        G5[1][0][2] = 1;  G5[1][1][3] = 1;  G5[1][2][0] = p - 1; G5[1][3][1] = p - 1;
        G5[2][0][1] = im; G5[2][1][0] = im; G5[2][2][3] = p - im; G5[2][3][2] = p - im;
        G5[3][0][1] = 1;  G5[3][1][0] = p - 1; G5[3][2][3] = p - 1; G5[3][3][2] = 1;
        G5[4][0][0] = im; G5[4][1][1] = p - im; G5[4][2][2] = p - im; G5[4][3][3] = im;
        PolyMat A4_cl5(4, std::vector<Poly>(4)), B4_cl5(4, std::vector<Poly>(4));
        for (int i = 0; i < 4; ++i) {
            A4_cl5[i][i][{3,0,0,0,0,0}] = 1;
            B4_cl5[i][i][{3,0,0,0,0,0}] = 1;
        }
        for (int a = 0; a < 5; ++a) {
            Monom ma{}; ma[a + 1] = 3;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) if (G5[a][i][j]) {
                    A4_cl5[i][j][ma] = (A4_cl5[i][j][ma] + G5[a][i][j]) % p;
                    B4_cl5[i][j][ma] = (B4_cl5[i][j][ma] + p - G5[a][i][j]) % p;
                }
        }

        std::array<int, 6> pt_ch = {2, 5, 7, 11, 13, 19};
        std::array<int, 6> pt_01 = {5, 2, 7, 11, 13, 19};

        struct MFRec { const char* key; const PolyMat* A; const PolyMat* B; const Poly* F; int psi_v; };
        std::vector<MFRec> recs = {
            {"Q4_chiral", &A4, &B4, &F53, psi},
            {"Q6_det_nonkoszul", &A6_det, &B6_det, &F53, psi},
            {"Q8_chiral_rational", &A8_rat, &B8_rat, &F53, psi},
            {"Q12_det_rational", &A12_rat, &B12_rat, &F53, psi},
            {"Q12_circ_zero_str", &A12_circ, &B12_circ, &F53, psi},
            {"Fermat_Cl5_pos_ctrl", &A4_cl5, &B4_cl5, &F0, 0}
        };

        // Exact Jacobian ranks for Cl_5 (336 vars -> 462) and Pf_6 (315 vars -> 462):
        std::mt19937 rng(2026 + p);
        std::vector<int> x336(336);
        for (int i = 0; i < 336; ++i) x336[i] = 1 + (rng() % (p - 1));
        std::vector<std::vector<int>> J_cl5(462, std::vector<int>(336, 0));
        for (int s = 0; s < 3; ++s) {
            const int* u = &x336[s * 112];
            const int* v = &x336[s * 112 + 56];
            for (int i = 0; i < 56; ++i)
                for (int j = 0; j < 56; ++j) {
                    int k = mul33[i][j];
                    J_cl5[k][s * 112 + i] = (J_cl5[k][s * 112 + i] + v[j]) % p;
                    J_cl5[k][s * 112 + 56 + j] = (J_cl5[k][s * 112 + 56 + j] + u[i]) % p;
                }
        }
        int dim_cl5 = matrix_rank_mod_p(std::move(J_cl5), p);

        static const int edges[15][2] = {
            {0,1},{0,2},{0,3},{0,4},{0,5},{1,2},{1,3},{1,4},{1,5},{2,3},{2,4},{2,5},{3,4},{3,5},{4,5}
        };
        int e_id[6][6]{};
        for (int e = 0; e < 15; ++e) { e_id[edges[e][0]][edges[e][1]] = e; e_id[edges[e][1]][edges[e][0]] = e; }
        struct Match6 { int e0, e1, e2, sgn; };
        std::vector<Match6> m15;
        for (int j0 = 1; j0 < 6; ++j0) {
            int rem[4], nr = 0;
            for (int k = 1; k < 6; ++k) if (k != j0) rem[nr++] = k;
            int s0 = ((j0 - 1) & 1) ? (p - 1) : 1;
            m15.push_back({e_id[0][j0], e_id[rem[0]][rem[1]], e_id[rem[2]][rem[3]], s0});
            m15.push_back({e_id[0][j0], e_id[rem[0]][rem[2]], e_id[rem[1]][rem[3]], static_cast<int>((1LL * s0 * (p - 1)) % p)});
            m15.push_back({e_id[0][j0], e_id[rem[0]][rem[3]], e_id[rem[1]][rem[2]], s0});
        }
        std::vector<std::array<int, 21>> K_rand(15);
        for (int e = 0; e < 15; ++e) for (int m = 0; m < 21; ++m) K_rand[e][m] = 1 + (rng() % (p - 1));
        std::vector<std::vector<int>> J_pf(462, std::vector<int>(315, 0));
        for (const auto& mt : m15) {
            for (int b = 0; b < 21; ++b)
                for (int c = 0; c < 21; ++c) {
                    int bc = static_cast<int>((1LL * mt.sgn * K_rand[mt.e1][b] % p * K_rand[mt.e2][c]) % p);
                    for (int a = 0; a < 21; ++a) J_pf[mul222[a][b][c]][mt.e0 * 21 + a] = (J_pf[mul222[a][b][c]][mt.e0 * 21 + a] + bc) % p;
                }
            for (int a = 0; a < 21; ++a)
                for (int c = 0; c < 21; ++c) {
                    int ac = static_cast<int>((1LL * mt.sgn * K_rand[mt.e0][a] % p * K_rand[mt.e2][c]) % p);
                    for (int b = 0; b < 21; ++b) J_pf[mul222[a][b][c]][mt.e1 * 21 + b] = (J_pf[mul222[a][b][c]][mt.e1 * 21 + b] + ac) % p;
                }
            for (int a = 0; a < 21; ++a)
                for (int b = 0; b < 21; ++b) {
                    int ab = static_cast<int>((1LL * mt.sgn * K_rand[mt.e0][a] % p * K_rand[mt.e1][b]) % p);
                    for (int c = 0; c < 21; ++c) J_pf[mul222[a][b][c]][mt.e2 * 21 + c] = (J_pf[mul222[a][b][c]][mt.e2 * 21 + c] + ab) % p;
                }
        }
        int dim_pf6 = matrix_rank_mod_p(std::move(J_pf), p);

        fout << "    \"" << p << "\": {\n"
             << "      \"cl5_affine_dim\": " << dim_cl5 << ",\n"
             << "      \"cl5_codim\": " << (462 - dim_cl5) << ",\n"
             << "      \"pf6_affine_dim\": " << dim_pf6 << ",\n"
             << "      \"pf6_codim\": " << (462 - dim_pf6) << ",\n"
             << "      \"mfs\": {\n";
        for (size_t ri = 0; ri < recs.size(); ++ri) {
            const auto& rc = recs[ri];
            bool ok_sym = verify_mf_symbolic(*rc.A, *rc.B, *rc.F, p);
            int v_pt = eval_kl_pt(*rc.A, *rc.B, pt_ch, p, inv720);
            int v_01 = eval_kl_pt(*rc.A, *rc.B, pt_01, p, inv720);
            int fc2 = 0, fs7 = 0, fs6 = 0;
            int lam_v = compute_lam_fourier(*rc.A, *rc.B, p, rc.psi_v, fc2, fs7, fs6);
            fout << "        \"" << rc.key << "\": {"
                 << "\"rank\": " << rc.A->size() << ", "
                 << "\"symbolic_valid\": " << (ok_sym ? "true" : "false") << ", "
                 << "\"P_pt\": " << v_pt << ", "
                 << "\"P_tau01_pt\": " << v_01 << ", "
                 << "\"c222222\": " << fc2 << ", "
                 << "\"s711111\": " << fs7 << ", "
                 << "\"s66_12\": " << fs6 << ", "
                 << "\"lam_val\": " << lam_v << "}"
                 << (ri + 1 < recs.size() ? ",\n" : "\n");
        }
        fout << "      }\n    }" << (pi == 0 ? ",\n" : "\n");
    }
    auto t1 = std::chrono::steady_clock::now();
    fout << "  },\n  \"elapsed_sec\": " << std::chrono::duration<double>(t1 - t0).count() << "\n}\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <mode> ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "f1_shielding") {
        if (argc < 4) return 1;
        return run_f1_shielding(argv[2], argv[3]);
    }
    if (mode == "f2_wplus_scan") {
        return run_f2_wplus_scan(argv[2]);
    }
    if (mode == "f2_chiral_fourier") {
        return run_f2_chiral_fourier(argv[2]);
    }
    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
