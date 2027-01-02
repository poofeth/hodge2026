// t2_core.cpp  -- implementation of the shared machinery, see t2_core.hpp
#include "t2_core.hpp"

namespace t2 {

std::array<std::array<MonTab, 13>, 7> g_tabs;
std::array<std::array<std::array<std::vector<int>, 13>, 13>, 7> g_mul;

static bool g_inited = false;

void init_tables() {
    if (g_inited) return;
    g_inited = true;
    for (int nv = 1; nv <= 6; ++nv) {
        int maxd = (nv >= 5) ? 12 : 12;
        for (int d = 0; d <= maxd; ++d) {
            MonTab& T = g_tabs[nv][d];
            T.nv = nv;
            T.deg = d;
            std::array<int, 6> cur{};
            gen_mon_rec(0, nv, d, cur, T.mons);
            for (int i = 0; i < int(T.mons.size()); ++i) T.idx[mon_key(T.mons[i], nv)] = i;
        }
    }
    // multiplication tables actually used
    const int pairs[][2] = {{0, 1}, {1, 1}, {2, 1}, {3, 1}, {4, 1}, {5, 1}, {6, 1}, {7, 1},
                            {8, 1}, {9, 1}, {10, 1}, {11, 1},
                            {2, 4}, {4, 2}, {1, 5}, {5, 1}, {2, 2}, {4, 4}, {3, 3}, {3, 9},
                            {6, 3}, {6, 6}, {5, 7}, {7, 5}, {2, 10}, {10, 2}, {4, 8}, {8, 4},
                            {1, 3}, {2, 8}, {8, 2}, {3, 6}, {9, 3}, {1, 2}, {1, 4}};
    for (int nv = 1; nv <= 6; ++nv) {
        for (const auto& pr : pairs) {
            int da = pr[0], db = pr[1];
            if (da + db > 12) continue;
            std::vector<int>& T = g_mul[nv][da][db];
            if (!T.empty()) continue;
            const MonTab& A = g_tabs[nv][da];
            const MonTab& B = g_tabs[nv][db];
            const MonTab& C = g_tabs[nv][da + db];
            T.assign(size_t(A.size()) * B.size(), 0);
            for (int i = 0; i < A.size(); ++i)
                for (int j = 0; j < B.size(); ++j) {
                    std::array<int, 6> m{};
                    for (int t = 0; t < nv; ++t) m[t] = A.mons[i][t] + B.mons[j][t];
                    T[size_t(i) * B.size() + j] = C.idx.at(mon_key(m, nv));
                }
        }
    }
}

std::vector<int> weight_indices(int nv, int d, const std::vector<int>& vw, int w) {
    std::vector<int> out;
    const MonTab& T = MT(nv, d);
    for (int i = 0; i < T.size(); ++i)
        if (mon_weight(T.mons[i], vw, nv) == w) out.push_back(i);
    return out;
}

// ---------------------------------------------------------------------------
static long long fact_tab[13] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320,
                                 362880, 3628800, 39916800, 479001600};

Dense build_F_fourier(int p, int six_psi) {
    const MonTab& T6 = MT(6, 6);
    Dense F(T6.size(), 0);
    int inv3125 = invm(powm(5, 5, p), p);

    {
        std::array<int, 6> m{};
        m[0] = 6;
        F[T6.idx.at(mon_key(m, 6))] = 1 % p;
    }
    // sum over degree-6 monomials in u_0..u_4 of weight 0 mod 5
    const MonTab& T5 = MT(5, 6);
    for (int i = 0; i < T5.size(); ++i) {
        const auto& c = T5.mons[i];
        int w = (c[1] + 2 * c[2] + 3 * c[3] + 4 * c[4]) % 5;
        if (w != 0) continue;
        long long mult = fact_tab[6];
        for (int k = 0; k < 5; ++k) mult /= fact_tab[c[k]];
        std::array<int, 6> m{};
        for (int k = 0; k < 5; ++k) m[1 + k] = c[k];
        int j = T6.idx.at(mon_key(m, 6));
        F[j] = addm(F[j], mulm(int(mult % p), inv3125, p), p);
    }
    // - six_psi/5^5 * x_5 * det Circ(u_0..u_4)
    if (six_psi % p != 0) {
        int neg_s = subm(0, mulm(((six_psi % p) + p) % p, inv3125, p), p);
        std::array<int, 5> perm = {0, 1, 2, 3, 4};
        do {
            int inv_cnt = 0;
            for (int a = 0; a < 5; ++a)
                for (int b = a + 1; b < 5; ++b)
                    if (perm[a] > perm[b]) ++inv_cnt;
            int term = (inv_cnt & 1) ? subm(0, neg_s, p) : neg_s;
            std::array<int, 6> m{};
            m[0] = 1;
            for (int r = 0; r < 5; ++r) m[1 + ((perm[r] - r + 5) % 5)] += 1;
            int j = T6.idx.at(mon_key(m, 6));
            F[j] = addm(F[j], term, p);
        } while (std::next_permutation(perm.begin(), perm.end()));
    }
    return F;
}

bool cross_check_fourier(const Dense& F, int p, int six_psi, std::string& msg) {
    if (p % 5 != 1) { msg = "p is not 1 mod 5"; return false; }
    int zeta = 0;
    for (int g = 2; g < p; ++g) {
        int z = powm(g, (p - 1) / 5, p);
        if (z != 1) { zeta = z; break; }
    }
    if (!zeta) { msg = "no primitive fifth root of unity"; return false; }
    if (powm(zeta, 5, p) != 1 % p) { msg = "zeta^5 != 1"; return false; }

    const MonTab& T6 = MT(6, 6);
    uint64_t st = 0x9E3779B97F4A7C15ull ^ uint64_t(p);
    auto nxt = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return int(st % uint64_t(p)); };
    for (int trial = 0; trial < 12; ++trial) {
        int xs[6];
        for (int i = 0; i < 6; ++i) xs[i] = nxt();
        int us[5];
        for (int k = 0; k < 5; ++k) {
            int acc = 0;
            for (int j = 0; j < 5; ++j)
                acc = addm(acc, mulm(powm(zeta, ((-j * k) % 5 + 5) % 5, p), xs[j], p), p);
            us[k] = acc;
        }
        int pt[6] = {xs[5], us[0], us[1], us[2], us[3], us[4]};
        int lhs = 0;
        for (int i = 0; i < T6.size(); ++i) {
            if (!F[i]) continue;
            int t = F[i];
            for (int v = 0; v < 6; ++v) t = mulm(t, powm(pt[v], T6.mons[i][v], p), p);
            lhs = addm(lhs, t, p);
        }
        int rhs = 0;
        for (int i = 0; i < 6; ++i) rhs = addm(rhs, powm(xs[i], 6, p), p);
        int pr = 1 % p;
        for (int i = 0; i < 6; ++i) pr = mulm(pr, xs[i], p);
        rhs = subm(rhs, mulm(((six_psi % p) + p) % p, pr, p), p);
        if (lhs != rhs) { msg = "Fourier substitution mismatch"; return false; }
    }
    msg = "ok";
    return true;
}

// ---------------------------------------------------------------------------
Dense restrict_form(const Dense& A, int d, const Sub& S, int p) {
    int nv = S.nv;
    // linear forms: for each ambient coordinate i, LF_i = sum_j basis[j][i] y_j
    std::vector<Dense> LF(6, Dense(MT(nv, 1).size(), 0));
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < nv; ++j) LF[i][j] = ((S.basis[j][i] % p) + p) % p;

    Dense out(MT(nv, d).size(), 0);
    const MonTab& TA = MT(6, d);
    for (int i = 0; i < TA.size(); ++i) {
        if (!A[i]) continue;
        Dense cur(MT(nv, 0).size(), 0);
        cur[0] = A[i];
        int deg = 0;
        for (int v = 0; v < 6; ++v) {
            for (int e = 0; e < TA.mons[i][v]; ++e) {
                cur = dmul(cur, deg, LF[v], 1, nv, p);
                deg += 1;
            }
        }
        if (deg != d) continue;
        for (size_t t = 0; t < out.size(); ++t)
            if (cur[t]) out[t] = addm(out[t], cur[t], p);
    }
    return out;
}

// ---------------------------------------------------------------------------
namespace {

struct GradedSystem {
    std::vector<int> rows;                 // indices of degree-6 weight-0 monomials
    std::vector<std::vector<int>> cols;    // dense columns in the row basis
    std::vector<std::pair<int, int>> colsrc;  // (generator index, degree-(6-deg) monomial index)
};

bool build_system(const std::vector<Dense>& gens, const std::vector<int>& genwt,
                  const std::vector<int>& gendeg, int nv, const std::vector<int>& vw,
                  int p, GradedSystem& out, int tdeg) {
    out.rows = weight_indices(nv, tdeg, vw, 0);
    std::vector<int> rowpos(MT(nv, tdeg).size(), -1);
    for (int i = 0; i < int(out.rows.size()); ++i) rowpos[out.rows[i]] = i;
    for (size_t g = 0; g < gens.size(); ++g) {
        int dg = gendeg[g];
        int dc = tdeg - dg;
        int want = (5 - (genwt[g] % 5)) % 5;
        std::vector<int> mids = weight_indices(nv, dc, vw, want);
        const std::vector<int>& MT_ = MUL(nv, dg, dc);
        if (MT_.empty()) return false;
        int nb = MT(nv, dc).size();
        for (int mi : mids) {
            std::vector<int> col(out.rows.size(), 0);
            bool any = false;
            for (int i = 0; i < int(gens[g].size()); ++i) {
                int a = gens[g][i];
                if (!a) continue;
                int k = MT_[size_t(i) * nb + mi];
                int rp = rowpos[k];
                if (rp < 0) return false;  // weight bookkeeping error
                col[rp] = addm(col[rp], a, p);
                any = true;
            }
            if (!any) continue;
            out.cols.push_back(std::move(col));
            out.colsrc.push_back({int(g), mi});
        }
    }
    return true;
}

}  // namespace

bool graded_member(const Dense& T, const std::vector<Dense>& gens,
                   const std::vector<int>& genwt, const std::vector<int>& gendeg,
                   int nv, const std::vector<int>& vw, int p,
                   std::vector<Dense>* coeffs) {
    return graded_member_deg(T, 6, gens, genwt, gendeg, nv, vw, p, coeffs);
}

bool graded_member_deg(const Dense& T, int tdeg, const std::vector<Dense>& gens,
                       const std::vector<int>& genwt, const std::vector<int>& gendeg,
                       int nv, const std::vector<int>& vw, int p,
                       std::vector<Dense>* coeffs) {
    GradedSystem GS;
    if (!build_system(gens, genwt, gendeg, nv, vw, p, GS, tdeg)) return false;
    int nr = int(GS.rows.size());
    int nc = int(GS.cols.size());
    // augmented matrix in row-major form: nr x (nc+1)
    std::vector<int> M(size_t(nr) * (nc + 1), 0);
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i) M[size_t(i) * (nc + 1) + j] = GS.cols[j][i];
    for (int i = 0; i < nr; ++i) M[size_t(i) * (nc + 1) + nc] = T[GS.rows[i]];
    // check that T has no component outside weight 0
    {
        std::vector<char> inrow(MT(nv, tdeg).size(), 0);
        for (int r : GS.rows) inrow[r] = 1;
        for (int i = 0; i < int(T.size()); ++i)
            if (T[i] && !inrow[i]) return false;
    }

    std::vector<int> pivrow(nc, -1);
    int rk = 0;
    for (int c = 0; c < nc && rk < nr; ++c) {
        int piv = -1;
        for (int r = rk; r < nr; ++r)
            if (M[size_t(r) * (nc + 1) + c]) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rk)
            for (int j = c; j <= nc; ++j)
                std::swap(M[size_t(rk) * (nc + 1) + j], M[size_t(piv) * (nc + 1) + j]);
        int iv = invm(M[size_t(rk) * (nc + 1) + c], p);
        for (int j = c; j <= nc; ++j)
            M[size_t(rk) * (nc + 1) + j] = mulm(M[size_t(rk) * (nc + 1) + j], iv, p);
        for (int r = 0; r < nr; ++r) {
            if (r == rk) continue;
            int f = M[size_t(r) * (nc + 1) + c];
            if (!f) continue;
            for (int j = c; j <= nc; ++j)
                M[size_t(r) * (nc + 1) + j] =
                    subm(M[size_t(r) * (nc + 1) + j], mulm(f, M[size_t(rk) * (nc + 1) + j], p), p);
        }
        pivrow[c] = rk;
        ++rk;
    }
    for (int r = rk; r < nr; ++r)
        if (M[size_t(r) * (nc + 1) + nc]) return false;
    if (coeffs) {
        coeffs->assign(gens.size(), Dense());
        for (size_t g = 0; g < gens.size(); ++g)
            (*coeffs)[g].assign(MT(nv, tdeg - gendeg[g]).size(), 0);
        for (int c = 0; c < nc; ++c) {
            if (pivrow[c] < 0) continue;
            int val = M[size_t(pivrow[c]) * (nc + 1) + nc];
            if (!val) continue;
            (*coeffs)[GS.colsrc[c].first][GS.colsrc[c].second] = val;
        }
    }
    return true;
}

Dense ideal_projection(const Dense& T, const std::vector<Dense>& gens,
                       const std::vector<int>& genwt, const std::vector<int>& gendeg,
                       int nv, const std::vector<int>& vw, int p) {
    GradedSystem GS;
    Dense out(T.size(), 0);
    if (!build_system(gens, genwt, gendeg, nv, vw, p, GS, 6)) return out;
    int nr = int(GS.rows.size());
    int nc = int(GS.cols.size());
    // row reduce the column span, stored as rows of an nc x nr matrix
    std::vector<int> M(size_t(nc) * nr, 0);
    for (int j = 0; j < nc; ++j)
        for (int i = 0; i < nr; ++i) M[size_t(j) * nr + i] = GS.cols[j][i];
    std::vector<int> pivcol;
    int rk = 0;
    for (int c = 0; c < nr && rk < nc; ++c) {
        int piv = -1;
        for (int r = rk; r < nc; ++r)
            if (M[size_t(r) * nr + c]) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rk)
            for (int j = 0; j < nr; ++j) std::swap(M[size_t(rk) * nr + j], M[size_t(piv) * nr + j]);
        int iv = invm(M[size_t(rk) * nr + c], p);
        for (int j = c; j < nr; ++j) M[size_t(rk) * nr + j] = mulm(M[size_t(rk) * nr + j], iv, p);
        for (int r = 0; r < nc; ++r) {
            if (r == rk) continue;
            int f = M[size_t(r) * nr + c];
            if (!f) continue;
            for (int j = c; j < nr; ++j)
                M[size_t(r) * nr + j] = subm(M[size_t(r) * nr + j], mulm(f, M[size_t(rk) * nr + j], p), p);
        }
        pivcol.push_back(c);
        ++rk;
    }
    // reduce T against the echelon basis: the remainder is supported off the pivots
    std::vector<int> v(nr, 0);
    for (int i = 0; i < nr; ++i) v[i] = T[GS.rows[i]];
    for (int r = 0; r < rk; ++r) {
        int c = pivcol[r];
        int f = v[c];
        if (!f) continue;
        for (int j = c; j < nr; ++j) v[j] = subm(v[j], mulm(f, M[size_t(r) * nr + j], p), p);
    }
    // out = T - remainder  (this lies in the ideal)
    out = T;
    for (int i = 0; i < nr; ++i)
        if (v[i]) out[GS.rows[i]] = subm(out[GS.rows[i]], v[i], p);
    return out;
}

// ---------------------------------------------------------------------------
long long gaussian_binom(int k, int n, int p) {
    if (k < 0 || k > n) return 0;
    // Exact integer evaluation through the recurrence [n,k]_p = [n-1,k-1]_p + p^k [n-1,k]_p, which
    // replaces the earlier long double product. The old version called powl without including
    // <cmath>, so it compiled under Apple clang and failed under GCC, and it was inexact besides.
    // Returns -1 when the value would overflow a signed 64 bit integer.
    const long long LIM = 9223372036854775807LL;
    std::vector<long long> row(static_cast<size_t>(k) + 1, 0);
    row[0] = 1;
    for (int m = 1; m <= n; ++m) {
        int jmax = (k < m) ? k : m;
        for (int j = jmax; j >= 1; --j) {
            long long a = row[static_cast<size_t>(j) - 1];
            long long b = row[static_cast<size_t>(j)];
            for (int t = 0; t < j; ++t) {
                if (b > LIM / p) return -1;
                b *= p;
            }
            if (a > LIM - b) return -1;
            row[static_cast<size_t>(j)] = a + b;
        }
    }
    return row[static_cast<size_t>(k)];
}

static void enum_rref_rec(int k, int n, int p, std::vector<int>& piv, int pi, int start,
                          std::vector<std::vector<int>>& out) {
    if (pi == k) {
        // free positions: for row r, columns c > piv[r] with c not a pivot
        std::vector<char> ispiv(n, 0);
        for (int c : piv) ispiv[c] = 1;
        std::vector<std::pair<int, int>> frees;  // (row, col)
        for (int r = 0; r < k; ++r)
            for (int c = piv[r] + 1; c < n; ++c)
                if (!ispiv[c]) frees.push_back({r, c});
        int nf = int(frees.size());
        std::vector<int> val(nf, 0);
        while (true) {
            std::vector<int> M(size_t(k) * n, 0);
            for (int r = 0; r < k; ++r) M[size_t(r) * n + piv[r]] = 1 % p;
            for (int i = 0; i < nf; ++i) M[size_t(frees[i].first) * n + frees[i].second] = val[i];
            out.push_back(std::move(M));
            int i = 0;
            while (i < nf) {
                if (++val[i] < p) break;
                val[i] = 0;
                ++i;
            }
            if (i == nf) break;
        }
        return;
    }
    for (int c = start; c <= n - (k - pi); ++c) {
        piv[pi] = c;
        enum_rref_rec(k, n, p, piv, pi + 1, c + 1, out);
    }
}

void enum_grassmannian(int k, int n, int p, std::vector<std::vector<int>>& out) {
    out.clear();
    if (k == 0) {
        out.push_back(std::vector<int>());
        return;
    }
    if (k > n) return;
    std::vector<int> piv(k, 0);
    enum_rref_rec(k, n, p, piv, 0, 0, out);
}

}  // namespace t2
