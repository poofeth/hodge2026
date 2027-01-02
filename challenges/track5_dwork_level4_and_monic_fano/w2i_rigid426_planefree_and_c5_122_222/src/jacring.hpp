// jacring.hpp
// Jacobian ring R(F) = F_13[x0..x5] / (dF/dx0, ..., dF/dx5) of a sextic, degree by degree up to 25.
//
// Construction (ported from the Wave 2g seed, re-indexed):
//   R_d = S_d for d <= 4, R_5 = S_5 / span(dF/dx_i).
//   For d >= 5 the Jacobian ideal has no generators in degree d+1, so
//     R_{d+1} = (S_1 (x) R_d) / span{ x_i (x) X_j(w) - x_j (x) X_i(w) : w in R_{d-1}, i < j },
//   where X_i : R_{d-1} -> R_d is multiplication by x_i. Elements x_i (x) b are identified with the
//   monomial x_i * b when b runs over a monomial basis of R_d.
// Relations are inserted until the rank reaches the value a complete intersection of six quintics
// would give. Stopping early only enlarges the computed quotient, so every computed dimension is an
// upper bound for the true one. Hence a computed R_25 = 0 proves R(F)_25 = 0, i.e. the partials have
// no common zero over the algebraic closure, i.e. V(F) is smooth (13 does not divide 6). When R_25 = 0
// the true Hilbert function is the complete-intersection one, so the computed quotients equal the
// true R_d in every degree and all multiplication maps are exact.
#pragma once

#include "ff13.hpp"

#include <unordered_map>

namespace h41 {

// Row-echelon accumulator with dense pivot rows and a sparse-input insert (exact mod 13).
struct QuotRREF {
    int ncols;
    std::vector<std::vector<uint8_t>> piv_row;   // piv_row[c][j - c] for j >= c
    std::vector<uint8_t> has;
    std::vector<int> piv_cols;
    std::vector<int> work;
    explicit QuotRREF(int n) : ncols(n), piv_row(n), has(n, 0), work(n, 0) {}
    int rank() const { return static_cast<int>(piv_cols.size()); }
    bool insert_sparse(const std::vector<std::pair<int, int>>& pairs) {
        if (pairs.empty()) return false;
        int min_c = ncols;
        for (auto [c, v] : pairs) {
            int vm = md(v);
            if (vm) { work[c] = (work[c] + vm) % 13; if (c < min_c) min_c = c; }
        }
        // Growth bound: each pivot application adds <= 12*12 to an entry and at most ncols
        // applications happen, so |work| <= 13 + 144 * ncols < 2^31 for ncols < 10^7.
        for (int c = min_c; c < ncols; ++c) {
            int pv = work[c] % 13;
            if (!pv) { work[c] = 0; continue; }
            if (!has[c]) {
                int iv = INV13[pv];
                auto& row = piv_row[c];
                row.assign(ncols - c, 0);
                row[0] = 1;
                for (int j = c + 1; j < ncols; ++j) {
                    int wj = work[j] % 13;
                    if (wj) row[j - c] = static_cast<uint8_t>((wj * iv) % 13);
                    work[j] = 0;
                }
                work[c] = 0;
                has[c] = 1;
                piv_cols.push_back(c);
                return true;
            }
            int mult = 13 - pv;
            const uint8_t* pr = piv_row[c].data();
            int* wk = work.data() + c;
            int len = ncols - c;
            wk[0] = 0;
            for (int j = 1; j < len; ++j) wk[j] += mult * pr[j];
        }
        return false;
    }
    // proj[c] = coordinates of column c in terms of the free (non-pivot) columns.
    void free_projection(std::vector<int>& free_cols, std::vector<std::vector<uint8_t>>& proj) const {
        std::vector<int> scols = piv_cols;
        std::sort(scols.begin(), scols.end());
        free_cols.clear();
        for (int c = 0; c < ncols; ++c) if (!has[c]) free_cols.push_back(c);
        int nfree = static_cast<int>(free_cols.size());
        proj.assign(ncols, std::vector<uint8_t>(nfree, 0));
        for (int fi = 0; fi < nfree; ++fi) proj[free_cols[fi]][fi] = 1;
        if (nfree == 0) return;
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
                    for (int fi = 0; fi < nfree; ++fi) acc[fi] += pv2 * pr2[fi];
                }
                // acc <= 12 + 144 * (#pivots) < 2^32
            }
            uint8_t* dst = proj[c].data();
            for (int fi = 0; fi < nfree; ++fi) {
                uint32_t m = acc[fi] % 13u;
                dst[fi] = m ? static_cast<uint8_t>(13u - m) : 0u;
            }
        }
    }
};

struct JacobianRing {
    static constexpr int CI_DIM[26] = {1, 6, 21, 56, 126, 246, 426, 666, 951, 1246, 1506, 1686, 1751,
                                       1686, 1506, 1246, 951, 666, 426, 246, 126, 56, 21, 6, 1, 0};
    int r_dim[26]{};
    bool smooth = false;
    int failed_degree = -1;
    std::vector<Mon> B[26];                                       // monomial basis of R_d
    std::vector<std::vector<std::pair<int, uint8_t>>> X[25][6];   // X[d][i][b] = x_i * B[d][b] in R_{d+1}

    static uint32_t key(const Mon& m) {
        uint32_t k = 0;
        for (int i = 0; i < 6; ++i) k = k * 32u + static_cast<uint32_t>(m[i]);
        return k;
    }

    bool build(const Sextic& F) {
        const auto& M = mons();
        for (int d = 0; d <= 4; ++d) { r_dim[d] = static_cast<int>(M[d].size()); B[d] = M[d]; }
        for (int d = 0; d <= 3; ++d)
            for (int i = 0; i < 6; ++i) {
                X[d][i].resize(r_dim[d]);
                for (int b = 0; b < r_dim[d]; ++b) {
                    Mon m = M[d][b]; m[i] += 1;
                    X[d][i][b] = {{mon_index(m), static_cast<uint8_t>(1)}};
                }
            }
        // R_5 = S_5 / <dF/dx_i>
        QuotRREF J5(252);
        const auto& M6 = M[6];
        for (int k = 0; k < 6; ++k) {
            std::vector<std::pair<int, int>> sp;
            for (int i = 0; i < 462; ++i) {
                int c = md(F[i]);
                if (c && M6[i][k] > 0) { Mon dm = M6[i]; dm[k] -= 1; sp.push_back({mon_index(dm), c * M6[i][k]}); }
            }
            J5.insert_sparse(sp);
        }
        std::vector<int> free5;
        std::vector<std::vector<uint8_t>> proj5;
        J5.free_projection(free5, proj5);
        r_dim[5] = static_cast<int>(free5.size());
        if (r_dim[5] != 246) { failed_degree = 5; return smooth = false; }
        for (int fc : free5) B[5].push_back(M[5][fc]);
        for (int i = 0; i < 6; ++i) {
            X[4][i].resize(r_dim[4]);
            for (int b = 0; b < r_dim[4]; ++b) {
                Mon m = M[4][b]; m[i] += 1;
                const auto& pv = proj5[mon_index(m)];
                for (int t = 0; t < r_dim[5]; ++t) if (pv[t]) X[4][i][b].push_back({t, pv[t]});
            }
        }
        for (int d = 5; d <= 24; ++d) {
            std::unordered_map<uint32_t, int> act_idx;
            std::vector<Mon> act_mon;
            std::vector<int> mult_col[6];
            int rd = r_dim[d];
            act_idx.reserve(static_cast<size_t>(rd) * 8);
            for (int i = 0; i < 6; ++i) {
                mult_col[i].resize(rd);
                for (int b = 0; b < rd; ++b) {
                    Mon m = B[d][b]; m[i] += 1;
                    uint32_t k = key(m);
                    auto it = act_idx.find(k);
                    int cid;
                    if (it == act_idx.end()) { cid = static_cast<int>(act_mon.size()); act_idx[k] = cid; act_mon.push_back(m); }
                    else cid = it->second;
                    mult_col[i][b] = cid;
                }
            }
            QuotRREF rr(static_cast<int>(act_mon.size()));
            int rd_prev = r_dim[d - 1];
            int target_rk = static_cast<int>(act_mon.size()) - CI_DIM[d + 1];
            bool done = (rr.rank() == target_rk);
            std::vector<std::pair<int, int>> buf;
            for (int w = 0; w < rd_prev && !done; ++w)
                for (int i = 0; i < 6 && !done; ++i) {
                    const auto& vi = X[d - 1][i][w];
                    for (int j = i + 1; j < 6 && !done; ++j) {
                        const auto& vj = X[d - 1][j][w];
                        if (vi.size() == 1 && vj.size() == 1 && vi[0].second == 1 && vj[0].second == 1 &&
                            mult_col[i][vj[0].first] == mult_col[j][vi[0].first]) continue;
                        buf.clear();
                        for (auto [b, val] : vj) buf.push_back({mult_col[i][b], val});
                        for (auto [b, val] : vi) buf.push_back({mult_col[j][b], 13 - val});
                        if (rr.insert_sparse(buf) && rr.rank() == target_rk) done = true;
                    }
                }
            std::vector<int> frees;
            std::vector<std::vector<uint8_t>> proj;
            rr.free_projection(frees, proj);
            r_dim[d + 1] = static_cast<int>(frees.size());
            if (r_dim[d + 1] != CI_DIM[d + 1]) { failed_degree = d + 1; return smooth = false; }
            B[d + 1].clear();
            for (int fc : frees) B[d + 1].push_back(act_mon[fc]);
            if (d + 1 <= 24) {
                for (int i = 0; i < 6; ++i) {
                    X[d][i].assign(rd, {});
                    for (int b = 0; b < rd; ++b) {
                        const auto& pv = proj[mult_col[i][b]];
                        for (int t = 0; t < r_dim[d + 1]; ++t) if (pv[t]) X[d][i][b].push_back({t, pv[t]});
                    }
                }
            }
        }
        smooth = (r_dim[24] == 1 && r_dim[25] == 0);
        return smooth;
    }

    // v in R_d  ->  x_i * v in R_{d+1}
    std::vector<uint8_t> times_var(const std::vector<uint8_t>& v, int d, int i) const {
        int rdn = r_dim[d + 1];
        std::vector<int> acc(rdn, 0);
        const auto& mat = X[d][i];
        for (int b = 0; b < r_dim[d]; ++b) {
            int vb = v[b];
            if (!vb) continue;
            for (auto [t, w] : mat[b]) acc[t] += vb * w;
        }
        std::vector<uint8_t> out(rdn);
        for (int t = 0; t < rdn; ++t) out[t] = static_cast<uint8_t>(acc[t] % 13);
        return out;
    }

    // Image in R_dd of a homogeneous polynomial of degree dd >= 4 given on monomials(dd).
    std::vector<uint8_t> project(const std::vector<int>& coeffs, int dd) const {
        const auto& Md = mons()[dd];
        std::map<Mon, std::vector<int>> buckets;   // remaining multiplier monomial -> vector in R_4
        for (size_t idx = 0; idx < Md.size(); ++idx) {
            int c = md(coeffs[idx]);
            if (!c) continue;
            const Mon& m = Md[idx];
            int rem = 4;
            Mon m4{}, mr{};
            for (int k = 0; k < 6; ++k) { int take = std::min(rem, m[k]); m4[k] = take; mr[k] = m[k] - take; rem -= take; }
            auto& v = buckets[mr];
            if (v.empty()) v.assign(126, 0);
            int b4 = mon_index(m4);
            v[b4] = (v[b4] + c) % 13;
        }
        std::map<Mon, std::vector<uint8_t>> cur;
        for (auto& [mr, v] : buckets) {
            std::vector<uint8_t> u(126);
            for (int t = 0; t < 126; ++t) u[t] = static_cast<uint8_t>(v[t]);
            cur[mr] = std::move(u);
        }
        for (int step = 0; step < dd - 4; ++step) {
            int cd = 4 + step, rdn = r_dim[cd + 1];
            std::map<Mon, std::vector<uint8_t>> nxt;
            for (auto& [mr, vec] : cur) {
                int vi = 0; while (mr[vi] == 0) ++vi;
                Mon nm = mr; nm[vi] -= 1;
                auto pushed = times_var(vec, cd, vi);
                auto& dst = nxt[nm];
                if (dst.empty()) dst = std::move(pushed);
                else for (int t = 0; t < rdn; ++t) dst[t] = static_cast<uint8_t>((dst[t] + pushed[t]) % 13);
            }
            cur = std::move(nxt);
        }
        auto it = cur.find(Mon{});
        return it == cur.end() ? std::vector<uint8_t>(r_dim[dd], 0) : it->second;
    }

    // Rank of multiplication by v (in R_q) as a map R_d -> R_{q+d}.
    int mult_rank(const std::vector<uint8_t>& v, int q, int d) const {
        std::vector<std::vector<Mon>> pre(d + 1);
        {
            std::vector<std::map<Mon, int>> seen(d + 1);
            for (const auto& m : B[d]) seen[d][m] = 1;
            for (int s = d - 1; s >= 0; --s)
                for (const auto& [m, one] : seen[s + 1])
                    for (int i = 0; i < 6; ++i) if (m[i] > 0) { Mon pm = m; pm[i] -= 1; seen[s][pm] = 1; }
            for (int s = 0; s <= d; ++s) for (const auto& [m, one] : seen[s]) pre[s].push_back(m);
        }
        std::map<Mon, std::vector<uint8_t>> cur;
        cur[Mon{}] = v;
        for (int s = 0; s < d; ++s) {
            std::map<Mon, std::vector<uint8_t>> nxt;
            std::map<Mon, int> want;
            for (const auto& m : pre[s + 1]) want[m] = 1;
            for (const auto& [m, va] : cur)
                for (int i = 0; i < 6; ++i) {
                    Mon nm = m; nm[i] += 1;
                    if (want.count(nm) && !nxt.count(nm)) nxt[nm] = times_var(va, q + s, i);
                }
            cur = std::move(nxt);
        }
        QuotRREF rr(r_dim[q + d]);
        std::vector<std::pair<int, int>> sp;
        for (const auto& m : B[d]) {
            sp.clear();
            const auto& vec = cur.at(m);
            for (int c = 0; c < r_dim[q + d]; ++c) if (vec[c]) sp.push_back({c, vec[c]});
            rr.insert_sparse(sp);
        }
        return rr.rank();
    }
};

}  // namespace h41
