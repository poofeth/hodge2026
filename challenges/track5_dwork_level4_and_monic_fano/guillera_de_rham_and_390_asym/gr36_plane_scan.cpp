// Cross-platform C++17 helper for `verify_guillera_de_rham_and_390_asym.py`:
//   Mode 1 (`--planes`): Exhaustive tangent-pruned Schubert-cell scan over all
//     |Gr(3, 6)(F_13)| = 11,561,414,060 F_13-rational 2-planes in P^5(F_13).
//     Input on stdin: N_terms followed by "e0 e1 e2 e3 e4 e5 coeff".
//     Output on stdout: "<plane_count> 11561414060"
//   Mode 2 (`--jring`): Full 26-degree Jacobian ring R_0..R_25 = (S / Jac(F))_d
//     over F_13 (certifying smoothness over F_13_bar via R_24=1, R_25=0),
//     First-Order MF Obstruction Law verification, and exact rank(H_P) out of 426.
//     Input on stdin:
//       max_d
//       N_F followed by "e0 e1 e2 e3 e4 e5 c"
//       N_polys (may be 0)
//       For each poly12: M_terms followed by "e0 e1 e2 e3 e4 e5 c"
//       N_mul_tests (may be 0)
//       For each test: poly_idx e0 e1 e2 e3 e4 e5
//     Output on stdout:
//       Line 1: 26 integers R_0 .. R_25
//       Line 2 (if N_polys > 0): N_polys integers rank(H_{P_idx})
//       Line 3 (if N_mul_tests > 0): N_mul_tests integers (1 if nonzero in R^18, 0 if zero)
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

using Monom = std::array<int, 6>;
using Poly = std::map<Monom, int>;

int mod_pow(long long a, long long e, int p) {
    long long r = 1;
    a %= p;
    if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = (r * a) % p;
        a = (a * a) % p;
        e >>= 1;
    }
    return (int)r;
}
int mod_inv(int a, int p) { return mod_pow(a, p - 2, p); }

void gen_rec(int idx, int rem, Monom& cur, std::vector<Monom>& out) {
    if (idx == 5) {
        cur[5] = rem;
        out.push_back(cur);
        return;
    }
    for (int v = rem; v >= 0; --v) {
        cur[idx] = v;
        gen_rec(idx + 1, rem - v, cur, out);
    }
}
std::vector<Monom> gen_monoms(int deg) {
    std::vector<Monom> out;
    Monom cur{};
    gen_rec(0, deg, cur, out);
    return out;
}

int count_fp_planes_exhaustive(const Poly& F, int p) {
    std::vector<std::pair<Monom, int>> terms(F.begin(), F.end());
    std::vector<std::array<int, 7>> pw(p);
    for (int x = 0; x < p; ++x) {
        pw[x][0] = 1;
        for (int e = 1; e <= 6; ++e) pw[x][e] = (pw[x][e - 1] * x) % p;
    }
    auto eval_F = [&](const std::array<int, 6>& pt) {
        long long acc = 0;
        for (auto& [m, c] : terms) {
            long long pr = c;
            for (int k = 0; k < 6; ++k) if (m[k]) pr = (pr * pw[pt[k]][m[k]]) % p;
            acc += pr;
        }
        return (int)(acc % p);
    };
    auto eval_grad = [&](const std::array<int, 6>& pt) {
        std::array<int, 6> g{};
        for (auto& [m, c] : terms)
            for (int j = 0; j < 6; ++j)
                if (m[j] > 0) {
                    long long pr = (1LL * c * m[j]) % p;
                    for (int k = 0; k < 6; ++k) {
                        int e = m[k] - (k == j ? 1 : 0);
                        if (e) pr = (pr * pw[pt[k]][e]) % p;
                    }
                    g[j] = (int)((g[j] + pr) % p);
                }
        return g;
    };
    std::array<std::vector<std::pair<std::array<int, 6>, std::array<int, 6>>>, 6> u2_by_p2;
    for (int p2 = 2; p2 <= 5; ++p2) {
        int rem = 5 - p2, total = 1;
        for (int i = 0; i < rem; ++i) total *= p;
        for (int mask = 0; mask < total; ++mask) {
            std::array<int, 6> pt{};
            pt[p2] = 1;
            int tmp = mask;
            for (int k = p2 + 1; k < 6; ++k) {
                pt[k] = tmp % p;
                tmp /= p;
            }
            if (eval_F(pt) == 0) u2_by_p2[p2].push_back({pt, eval_grad(pt)});
        }
    }
    struct RREFLine {
        int p1, p2;
        std::array<int, 6> u1, u2;
    };
    std::vector<RREFLine> lines;
    for (int p1 = 1; p1 <= 4; ++p1)
        for (int p2 = p1 + 1; p2 <= 5; ++p2) {
            if (u2_by_p2[p2].empty()) continue;
            std::vector<int> fc;
            for (int k = p1 + 1; k < 6; ++k) if (k != p2) fc.push_back(k);
            int total = 1;
            for (size_t i = 0; i < fc.size(); ++i) total *= p;
            for (int mask = 0; mask < total; ++mask) {
                std::array<int, 6> u1{};
                u1[p1] = 1;
                int tmp = mask;
                for (int k : fc) {
                    u1[k] = tmp % p;
                    tmp /= p;
                }
                if (eval_F(u1) != 0) continue;
                auto g1 = eval_grad(u1);
                for (auto& [u2, g2] : u2_by_p2[p2]) {
                    long long d12 = 0, d21 = 0;
                    for (int k = 0; k < 6; ++k) {
                        d12 += 1LL * g1[k] * u2[k];
                        d21 += 1LL * g2[k] * u1[k];
                    }
                    if ((d12 % p) != 0 || (d21 % p) != 0) continue;
                    bool ok = true;
                    for (int t = 1; t <= 5; ++t) {
                        std::array<int, 6> pt;
                        for (int k = 0; k < 6; ++k) pt[k] = (u1[k] + t * u2[k]) % p;
                        if (eval_F(pt) != 0) {
                            ok = false;
                            break;
                        }
                    }
                    if (ok) lines.push_back({p1, p2, u1, u2});
                }
            }
        }
    int plane_count = 0;
    for (auto& L : lines) {
        auto g1 = eval_grad(L.u1), g2 = eval_grad(L.u2);
        for (int p0 = 0; p0 < L.p1; ++p0) {
            std::vector<int> fc;
            for (int k = p0 + 1; k < 6; ++k) if (k != L.p1 && k != L.p2) fc.push_back(k);
            int total = 1;
            for (size_t i = 0; i < fc.size(); ++i) total *= p;
            for (int mask = 0; mask < total; ++mask) {
                std::array<int, 6> u0{};
                u0[p0] = 1;
                int tmp = mask;
                for (int k : fc) {
                    u0[k] = tmp % p;
                    tmp /= p;
                }
                long long d10 = 0, d20 = 0;
                for (int k = 0; k < 6; ++k) {
                    d10 += 1LL * g1[k] * u0[k];
                    d20 += 1LL * g2[k] * u0[k];
                }
                if ((d10 % p) != 0 || (d20 % p) != 0) continue;
                if (eval_F(u0) != 0) continue;
                bool ok = true;
                for (int a = 0; a <= 6 && ok; ++a)
                    for (int b = 0; a + b <= 6 && ok; ++b) {
                        std::array<int, 6> pt;
                        for (int k = 0; k < 6; ++k)
                            pt[k] = (u0[k] + (a + 1) * L.u1[k] + (b + 1) * L.u2[k]) % p;
                        if (eval_F(pt) != 0) ok = false;
                    }
                if (ok) plane_count++;
            }
        }
    }
    return plane_count;
}

struct FastFlatRREF {
    int ncols, p;
    std::vector<int> piv_row_for_col, piv_cols, flat_rows;
    std::vector<long long> work;
    FastFlatRREF(int ncols_, int p_)
        : ncols(ncols_), p(p_), piv_row_for_col(ncols_, -1), work(ncols_, 0) {}
    void insert_sparse(const std::vector<std::pair<int, int>>& sp) {
        if ((int)piv_cols.size() == ncols) return;
        int first_c = ncols;
        for (auto [c, v] : sp) {
            work[c] += v;
            if (c < first_c) first_c = c;
        }
        if (first_c == ncols) return;
        for (int c = first_c; c < ncols; ++c) {
            long long wc = work[c];
            if (!wc) continue;
            wc %= p;
            if (wc < 0) wc += p;
            work[c] = wc;
            if (!wc) continue;
            int pr = piv_row_for_col[c];
            if (pr != -1) {
                const int* __restrict prow = &flat_rows[(size_t)pr * ncols];
                long long* __restrict w = work.data();
                for (int j = c; j < ncols; ++j) w[j] -= wc * prow[j];
            } else {
                long long inv = mod_inv((int)wc, p);
                int idx = (int)piv_cols.size();
                piv_row_for_col[c] = idx;
                piv_cols.push_back(c);
                flat_rows.resize((size_t)(idx + 1) * ncols, 0);
                int* __restrict dst = &flat_rows[(size_t)idx * ncols];
                dst[c] = 1;
                work[c] = 0;
                for (int j = c + 1; j < ncols; ++j) {
                    long long v = work[j] % p;
                    if (v < 0) v += p;
                    dst[j] = (int)((v * inv) % p);
                    work[j] = 0;
                }
                return;
            }
        }
    }
    void finalize_rref() {
        int np = (int)piv_cols.size();
        std::vector<int> order(np);
        for (int i = 0; i < np; ++i) order[i] = i;
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return piv_cols[a] > piv_cols[b]; });
        for (int i = 1; i < np; ++i) {
            int r_low = order[i], pc_low = piv_cols[r_low];
            int* __restrict low_ptr = &flat_rows[(size_t)r_low * ncols];
            for (int j = pc_low; j < ncols; ++j) work[j] = low_ptr[j];
            for (int j = pc_low + 1; j < ncols; ++j) {
                int r_high = piv_row_for_col[j];
                if (r_high == -1) continue;
                long long f = work[j] % p;
                if (f < 0) f += p;
                work[j] = f;
                if (!f) continue;
                const int* __restrict high_ptr = &flat_rows[(size_t)r_high * ncols];
                long long* __restrict w = work.data();
                for (int k = j; k < ncols; ++k) w[k] -= f * high_ptr[k];
            }
            for (int j = pc_low; j < ncols; ++j) {
                long long v = work[j] % p;
                if (v < 0) v += p;
                low_ptr[j] = (int)v;
                work[j] = 0;
            }
        }
    }
};

struct JacobianRing {
    int p;
    std::vector<int> r_dim;
    std::vector<std::array<std::vector<std::vector<int>>, 6>> X;
    std::vector<std::vector<Monom>> B_mon;

    void build(const Poly& F6, int p_, int max_d = 24) {
        p = p_;
        r_dim.assign(26, 0);
        X.assign(25, {});
        B_mon.assign(26, {});
        std::vector<std::vector<Monom>> Md(6);
        std::vector<std::map<Monom, int>> idxd(6);
        for (int d = 0; d <= 5; ++d) {
            Md[d] = gen_monoms(d);
            for (int i = 0; i < (int)Md[d].size(); ++i) idxd[d][Md[d][i]] = i;
        }
        for (int d = 0; d <= 4; ++d) {
            r_dim[d] = (int)Md[d].size();
            B_mon[d] = Md[d];
        }
        for (int d = 0; d <= 3; ++d)
            for (int i = 0; i < 6; ++i) {
                X[d][i].assign(r_dim[d], std::vector<int>(r_dim[d + 1], 0));
                for (int b = 0; b < r_dim[d]; ++b) {
                    Monom m = Md[d][b];
                    m[i]++;
                    X[d][i][b][idxd[d + 1][m]] = 1;
                }
            }
        FastFlatRREF J5(252, p);
        for (int k = 0; k < 6; ++k) {
            std::vector<std::pair<int, int>> sp;
            for (auto& [m, c] : F6)
                if (m[k] > 0) {
                    Monom dm = m;
                    dm[k]--;
                    sp.push_back({idxd[5][dm], (int)((1LL * c * m[k]) % p)});
                }
            J5.insert_sparse(sp);
        }
        J5.finalize_rref();
        std::vector<int> free5, free5_pos(252, -1);
        for (int c = 0; c < 252; ++c)
            if (J5.piv_row_for_col[c] == -1) {
                free5_pos[c] = (int)free5.size();
                free5.push_back(c);
                B_mon[5].push_back(Md[5][c]);
            }
        r_dim[5] = (int)free5.size();
        std::vector<std::vector<int>> proj5(252, std::vector<int>(r_dim[5], 0));
        for (int c = 0; c < 252; ++c) {
            int pr = J5.piv_row_for_col[c];
            if (pr == -1)
                proj5[c][free5_pos[c]] = 1;
            else
                for (int fc : free5) {
                    int val = J5.flat_rows[(size_t)pr * 252 + fc];
                    if (val) proj5[c][free5_pos[fc]] = (p - val) % p;
                }
        }
        for (int i = 0; i < 6; ++i) {
            X[4][i].assign(r_dim[4], std::vector<int>(r_dim[5], 0));
            for (int b = 0; b < r_dim[4]; ++b) {
                Monom m = Md[4][b];
                m[i]++;
                X[4][i][b] = proj5[idxd[5][m]];
            }
        }
        for (int d = 5; d <= max_d; ++d) {
            if (r_dim[d] == 0) {
                r_dim[d + 1] = 0;
                continue;
            }
            std::map<Monom, int> act_idx;
            std::vector<Monom> act_mon;
            std::array<std::vector<int>, 6> mult_col;
            for (int i = 0; i < 6; ++i) {
                mult_col[i].resize(r_dim[d]);
                for (int b = 0; b < r_dim[d]; ++b) {
                    Monom m = B_mon[d][b];
                    m[i]++;
                    auto [it, ins] = act_idx.emplace(m, (int)act_mon.size());
                    if (ins) act_mon.push_back(m);
                    mult_col[i][b] = it->second;
                }
            }
            int ncols = (int)act_mon.size();
            FastFlatRREF rr(ncols, p);
            std::array<std::vector<int>, 6> single_b;
            for (int i = 0; i < 6; ++i) {
                single_b[i].assign(r_dim[d - 1], -2);
                for (int w = 0; w < r_dim[d - 1]; ++w) {
                    int cnt = 0, last_b = -1;
                    for (int b = 0; b < r_dim[d]; ++b)
                        if (X[d - 1][i][w][b]) {
                            cnt++;
                            last_b = b;
                            if (cnt > 1) break;
                        }
                    if (cnt == 1 && X[d - 1][i][w][last_b] == 1) single_b[i][w] = last_b;
                }
            }
            for (int w = 0; w < r_dim[d - 1]; ++w)
                for (int i = 0; i < 6; ++i) {
                    const auto& vi = X[d - 1][i][w];
                    int sbi = single_b[i][w];
                    for (int j = i + 1; j < 6; ++j) {
                        int sbj = single_b[j][w];
                        if (sbi >= 0 && sbj >= 0 && mult_col[i][sbj] == mult_col[j][sbi]) continue;
                        const auto& vj = X[d - 1][j][w];
                        std::vector<std::pair<int, int>> sp;
                        for (int b = 0; b < r_dim[d]; ++b) {
                            if (vj[b]) sp.push_back({mult_col[i][b], vj[b]});
                            if (vi[b]) sp.push_back({mult_col[j][b], p - vi[b]});
                        }
                        if (!sp.empty()) rr.insert_sparse(sp);
                    }
                }
            rr.finalize_rref();
            std::vector<int> frees, free_pos(ncols, -1);
            for (int c = 0; c < ncols; ++c)
                if (rr.piv_row_for_col[c] == -1) {
                    free_pos[c] = (int)frees.size();
                    frees.push_back(c);
                    B_mon[d + 1].push_back(act_mon[c]);
                }
            r_dim[d + 1] = (int)frees.size();
            std::vector<std::vector<int>> proj(ncols, std::vector<int>(r_dim[d + 1], 0));
            for (int c = 0; c < ncols; ++c) {
                int pr = rr.piv_row_for_col[c];
                if (pr == -1)
                    proj[c][free_pos[c]] = 1;
                else
                    for (int fc : frees) {
                        int val = rr.flat_rows[(size_t)pr * ncols + fc];
                        if (val) proj[c][free_pos[fc]] = (p - val) % p;
                    }
            }
            for (int i = 0; i < 6; ++i) {
                X[d][i].assign(r_dim[d], std::vector<int>(r_dim[d + 1], 0));
                for (int b = 0; b < r_dim[d]; ++b) X[d][i][b] = proj[mult_col[i][b]];
            }
        }
    }

    std::vector<int> mul_vec_by_monom(std::vector<int> v, int d, const Monom& m) const {
        int cur_d = d;
        for (int i = 0; i < 6; ++i)
            for (int e = 0; e < m[i]; ++e) {
                std::vector<int> nxt(r_dim[cur_d + 1], 0);
                for (int b = 0; b < r_dim[cur_d]; ++b) {
                    if (!v[b]) continue;
                    long long vb = v[b];
                    const auto& col = X[cur_d][i][b];
                    for (int t = 0; t < r_dim[cur_d + 1]; ++t)
                        if (col[t]) nxt[t] = (int)((nxt[t] + vb * col[t]) % p);
                }
                v = std::move(nxt);
                cur_d++;
            }
        return v;
    }

    std::vector<int> reduce_poly12(const Poly& P) const {
        // Bucket by degree-4 peel + 8 DAG steps (matching project_poly12_to_R12)
        auto M4 = gen_monoms(4);
        std::map<Monom, int> idx4;
        for (int i = 0; i < (int)M4.size(); ++i) idx4[M4[i]] = i;
        std::map<Monom, std::vector<int>> buckets;
        for (auto& [m12, c] : P) {
            int cm = ((c % p) + p) % p;
            if (!cm) continue;
            int rem = 4;
            Monom m4{}, m8{};
            for (int k = 0; k < 6; ++k) {
                int take = std::min(rem, m12[k]);
                m4[k] = take;
                m8[k] = m12[k] - take;
                rem -= take;
            }
            auto& vec = buckets[m8];
            if (vec.empty()) vec.assign(126, 0);
            int b4 = idx4[m4];
            vec[b4] = (vec[b4] + cm) % p;
        }
        for (int step = 0; step < 8; ++step) {
            int cur_d = 4 + step;
            int rd_next = r_dim[cur_d + 1];
            std::map<Monom, std::vector<int>> nxt;
            for (auto& [m_rem, vec_d] : buckets) {
                int var_i = 0;
                while (var_i < 6 && m_rem[var_i] == 0) ++var_i;
                Monom nm = m_rem;
                nm[var_i]--;
                auto& dst = nxt[nm];
                if (dst.empty()) dst.assign(rd_next, 0);
                for (int b = 0; b < r_dim[cur_d]; ++b) {
                    if (!vec_d[b]) continue;
                    long long vb = vec_d[b];
                    const auto& col = X[cur_d][var_i][b];
                    for (int t = 0; t < rd_next; ++t)
                        if (col[t]) dst[t] = (int)((dst[t] + vb * col[t]) % p);
                }
            }
            buckets = std::move(nxt);
        }
        Monom z{};
        auto it = buckets.find(z);
        if (it == buckets.end()) return std::vector<int>(r_dim[12], 0);
        return it->second;
    }

    int compute_H_P_rank(const std::vector<int>& vP) const {
        // 6-level BFS DAG from d=12 to d=18
        std::map<Monom, std::vector<int>> cur;
        cur[Monom{}] = vP;
        for (int step = 0; step < 6; ++step) {
            int cur_d = 12 + step;
            int rd_next = r_dim[cur_d + 1];
            std::map<Monom, std::vector<int>> nxt;
            for (auto& [m, va] : cur) {
                for (int i = 0; i < 6; ++i) {
                    Monom nm = m;
                    nm[i]++;
                    if (nxt.count(nm)) continue;
                    std::vector<int> pushed(rd_next, 0);
                    for (int b = 0; b < r_dim[cur_d]; ++b) {
                        if (!va[b]) continue;
                        long long vb = va[b];
                        const auto& col = X[cur_d][i][b];
                        for (int t = 0; t < rd_next; ++t)
                            if (col[t]) pushed[t] = (int)((pushed[t] + vb * col[t]) % p);
                    }
                    nxt[nm] = std::move(pushed);
                }
            }
            cur = std::move(nxt);
        }
        FastFlatRREF rr(r_dim[18], p);
        for (const auto& m6 : B_mon[6]) {
            const auto& v18 = cur[m6];
            std::vector<std::pair<int, int>> sp;
            for (int c = 0; c < r_dim[18]; ++c) if (v18[c]) sp.push_back({c, v18[c]});
            rr.insert_sparse(sp);
        }
        return (int)rr.piv_cols.size();
    }
};

Poly read_poly() {
    int n = 0;
    std::cin >> n;
    Poly P;
    for (int i = 0; i < n; ++i) {
        Monom m;
        int c;
        std::cin >> m[0] >> m[1] >> m[2] >> m[3] >> m[4] >> m[5] >> c;
        c = ((c % 13) + 13) % 13;
        if (c) P[m] = (P[m] + c) % 13;
    }
    return P;
}

struct Fp3 {
    int a0 = 0, a1 = 0, a2 = 0;
    bool is_zero() const { return a0 == 0 && a1 == 0 && a2 == 0; }
};
inline Fp3 fp3_add(const Fp3& x, const Fp3& y) {
    return {(x.a0 + y.a0) % 13, (x.a1 + y.a1) % 13, (x.a2 + y.a2) % 13};
}
inline Fp3 fp3_sub(const Fp3& x, const Fp3& y) {
    return {(x.a0 - y.a0 + 13) % 13, (x.a1 - y.a1 + 13) % 13, (x.a2 - y.a2 + 13) % 13};
}
inline Fp3 fp3_neg(const Fp3& x) {
    return {(13 - x.a0) % 13, (13 - x.a1) % 13, (13 - x.a2) % 13};
}
inline Fp3 fp3_mul(const Fp3& x, const Fp3& y) {
    // F_13[t] / (t^3 - 2)
    int c0 = (x.a0 * y.a0 + 2 * (x.a1 * y.a2 + x.a2 * y.a1)) % 13;
    int c1 = (x.a0 * y.a1 + x.a1 * y.a0 + 2 * x.a2 * y.a2) % 13;
    int c2 = (x.a0 * y.a2 + x.a1 * y.a1 + x.a2 * y.a0) % 13;
    return {c0, c1, c2};
}

void run_kl_batch() {
    auto M4 = gen_monoms(4);   // 126
    auto M8 = gen_monoms(8);   // 1287
    auto M12 = gen_monoms(12); // 6188
    std::map<Monom, int> idx4, idx8, idx12;
    for (int i = 0; i < (int)M4.size(); ++i) idx4[M4[i]] = i;
    for (int i = 0; i < (int)M8.size(); ++i) idx8[M8[i]] = i;
    for (int i = 0; i < (int)M12.size(); ++i) idx12[M12[i]] = i;

    std::vector<std::vector<int>> mul44(126, std::vector<int>(126));
    for (int i = 0; i < 126; ++i)
        for (int j = 0; j < 126; ++j) {
            Monom m;
            for (int k = 0; k < 6; ++k) m[k] = M4[i][k] + M4[j][k];
            mul44[i][j] = idx8[m];
        }
    std::vector<std::vector<int>> mul84(1287, std::vector<int>(126));
    for (int i = 0; i < 1287; ++i)
        for (int j = 0; j < 126; ++j) {
            Monom m;
            for (int k = 0; k < 6; ++k) m[k] = M8[i][k] + M4[j][k];
            mul84[i][j] = idx12[m];
        }

    const int PERMS3[6][4] = {
        {0, 1, 2, 1},  {0, 2, 1, -1}, {1, 0, 2, -1},
        {1, 2, 0, 1},  {2, 0, 1, 1},  {2, 1, 0, -1},
    };
    std::vector<std::array<int, 3>> combs3;
    for (int a = 0; a < 6; ++a)
        for (int b = a + 1; b < 6; ++b)
            for (int c = b + 1; c < 6; ++c) combs3.push_back({a, b, c});

    int n_orbs = 0;
    std::cin >> n_orbs;
    std::vector<Fp3> p01(1287), detQ(6188), total_det(6188);
    for (int oi = 0; oi < n_orbs; ++oi) {
        Fp3 L_mat[3][6];
        for (int r = 0; r < 3; ++r)
            for (int k = 0; k < 6; ++k) {
                int c0, c1, c2;
                std::cin >> c0 >> c1 >> c2;
                L_mat[r][k] = {((c0 % 13) + 13) % 13, ((c1 % 13) + 13) % 13, ((c2 % 13) + 13) % 13};
            }
        // dQ[3][6] as sparse list of (idx4, Fp3)
        std::vector<std::pair<int, Fp3>> dQ[3][6];
        std::array<std::array<Fp3, 126>, 6> dQ_acc[3]{};
        for (int r = 0; r < 3; ++r) {
            int nterms = 0;
            std::cin >> nterms;
            for (int t = 0; t < nterms; ++t) {
                Monom m;
                int c0, c1, c2;
                std::cin >> m[0] >> m[1] >> m[2] >> m[3] >> m[4] >> m[5] >> c0 >> c1 >> c2;
                Fp3 cf{((c0 % 13) + 13) % 13, ((c1 % 13) + 13) % 13, ((c2 % 13) + 13) % 13};
                for (int k = 0; k < 6; ++k)
                    if (m[k] > 0) {
                        Monom dm = m;
                        dm[k]--;
                        int id4 = idx4[dm];
                        Fp3 nv = fp3_mul(cf, {m[k] % 13, 0, 0});
                        dQ_acc[r][k][id4] = fp3_add(dQ_acc[r][k][id4], nv);
                    }
            }
            for (int k = 0; k < 6; ++k)
                for (int id4 = 0; id4 < 126; ++id4)
                    if (!dQ_acc[r][k][id4].is_zero()) dQ[r][k].push_back({id4, dQ_acc[r][k][id4]});
        }

        std::fill(total_det.begin(), total_det.end(), Fp3{});
        for (const auto& cols_L : combs3) {
            Fp3 detL{};
            for (int pi = 0; pi < 6; ++pi) {
                Fp3 pr = fp3_mul(fp3_mul(L_mat[0][cols_L[PERMS3[pi][0]]],
                                         L_mat[1][cols_L[PERMS3[pi][1]]]),
                                 L_mat[2][cols_L[PERMS3[pi][2]]]);
                detL = (PERMS3[pi][3] == 1) ? fp3_add(detL, pr) : fp3_sub(detL, pr);
            }
            if (detL.is_zero()) continue;
            std::array<int, 3> cols_Q{};
            int qi = 0;
            for (int c = 0; c < 6; ++c)
                if (c != cols_L[0] && c != cols_L[1] && c != cols_L[2]) cols_Q[qi++] = c;
            int perm6[6] = {cols_L[0], cols_L[1], cols_L[2], cols_Q[0], cols_Q[1], cols_Q[2]};
            int inv_cnt = 0;
            for (int a = 0; a < 6; ++a)
                for (int b = a + 1; b < 6; ++b)
                    if (perm6[a] > perm6[b]) inv_cnt++;
            if (inv_cnt & 1) detL = fp3_neg(detL);

            std::fill(detQ.begin(), detQ.end(), Fp3{});
            std::array<int, 1287> seen8{};
            int stamp = 0;
            for (int pi = 0; pi < 6; ++pi) {
                const auto& v0 = dQ[0][cols_Q[PERMS3[pi][0]]];
                const auto& v1 = dQ[1][cols_Q[PERMS3[pi][1]]];
                const auto& v2 = dQ[2][cols_Q[PERMS3[pi][2]]];
                if (v0.empty() || v1.empty() || v2.empty()) continue;
                ++stamp;
                std::vector<int> nz8;
                nz8.reserve(1287);
                for (const auto& [i0, c0] : v0)
                    for (const auto& [i1, c1] : v1) {
                        int i8 = mul44[i0][i1];
                        if (seen8[i8] != stamp) {
                            seen8[i8] = stamp;
                            p01[i8] = fp3_mul(c0, c1);
                            nz8.push_back(i8);
                        } else {
                            p01[i8] = fp3_add(p01[i8], fp3_mul(c0, c1));
                        }
                    }
                int sgn = PERMS3[pi][3];
                for (int i8 : nz8) {
                    const Fp3& c8 = p01[i8];
                    if (c8.is_zero()) continue;
                    for (const auto& [i2, c2] : v2) {
                        int i12 = mul84[i8][i2];
                        Fp3 pr = fp3_mul(c8, c2);
                        detQ[i12] = (sgn == 1) ? fp3_add(detQ[i12], pr) : fp3_sub(detQ[i12], pr);
                    }
                }
            }
            for (int i12 = 0; i12 < 6188; ++i12)
                if (!detQ[i12].is_zero())
                    total_det[i12] = fp3_add(total_det[i12], fp3_mul(detL, detQ[i12]));
        }

        std::vector<std::pair<int, int>> out_terms;
        for (int i12 = 0; i12 < 6188; ++i12) {
            int tr_val = (3 * total_det[i12].a0) % 13;
            if (tr_val) out_terms.push_back({i12, tr_val});
        }
        std::cout << out_terms.size() << "\n";
        for (auto [i12, c] : out_terms) {
            const auto& m = M12[i12];
            std::cout << m[0] << " " << m[1] << " " << m[2] << " " << m[3] << " " << m[4] << " " << m[5] << " " << c << "\n";
        }
    }
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::string mode = (argc >= 2) ? argv[1] : "--planes";
    if (mode == "--kl") {
        run_kl_batch();
        return 0;
    } else if (mode == "--planes") {
        Poly F = read_poly();
        int cnt = count_fp_planes_exhaustive(F, 13);
        std::cout << cnt << " 11561414060\n";
        return 0;
    } else if (mode == "--jring") {
        int max_d = 24;
        std::cin >> max_d;
        Poly F = read_poly();
        JacobianRing JR;
        JR.build(F, 13, max_d);
        for (int d = 0; d < 26; ++d) std::cout << JR.r_dim[d] << (d == 25 ? "\n" : " ");
        int n_polys = 0;
        std::cin >> n_polys;
        std::vector<std::vector<int>> vPs(n_polys);
        for (int i = 0; i < n_polys; ++i) {
            Poly P12 = read_poly();
            vPs[i] = JR.reduce_poly12(P12);
        }
        if (n_polys > 0) {
            for (int i = 0; i < n_polys; ++i) {
                std::cout << JR.compute_H_P_rank(vPs[i]) << (i + 1 == n_polys ? "\n" : " ");
            }
        }
        int n_lin = 0;
        std::cin >> n_lin;
        // Each linear-comb test in R^18: K terms "poly_idx coeff e0 e1 e2 e3 e4 e5", outputs 1 if nonzero else 0
        for (int t = 0; t < n_lin; ++t) {
            int k_terms = 0;
            std::cin >> k_terms;
            std::vector<int> acc(JR.r_dim[18], 0);
            for (int j = 0; j < k_terms; ++j) {
                int pidx, cf;
                Monom m6;
                std::cin >> pidx >> cf >> m6[0] >> m6[1] >> m6[2] >> m6[3] >> m6[4] >> m6[5];
                cf = ((cf % 13) + 13) % 13;
                auto v18 = JR.mul_vec_by_monom(vPs[pidx], 12, m6);
                for (int u = 0; u < (int)acc.size(); ++u)
                    acc[u] = (acc[u] + cf * v18[u]) % 13;
            }
            bool nz = false;
            for (int x : acc) if (x != 0) nz = true;
            std::cout << (nz ? 1 : 0) << (t + 1 == n_lin ? "\n" : " ");
        }
        return 0;
    }
    return 1;
}
